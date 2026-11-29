"""Plan and (optionally) apply primer registration into a directory of .dna files."""

from __future__ import annotations

import datetime as dt
import os
import re
import shutil
from dataclasses import dataclass, field

from . import dna_format, matching, primers_xml
from .melting_temp import estimate_tm
from .oligo_source import OligoRecord


class VerificationError(RuntimeError):
    """Raised when a computed binding-site position does not reproduce the
    expected sequence when re-extracted from the plasmid. This should never
    trigger if matching.py is correct; it exists as a hard safety net so a
    logic bug can never silently write a wrong primer position."""


@dataclass
class RegistrationEntry:
    oligo: OligoRecord
    matches: list[matching.MatchLocation]


@dataclass
class FileResult:
    dna_path: str
    circular: bool = False
    seq_len: int = 0
    to_register: list[RegistrationEntry] = field(default_factory=list)
    already_registered: list[OligoRecord] = field(default_factory=list)
    error: str | None = None
    applied: bool = False
    backup_path: str | None = None


def _oligo_id_token(oligo_id: str) -> re.Pattern[str]:
    return re.compile(r"\(" + re.escape(oligo_id) + r"\)")


def _load_sequence_and_existing(
    data: bytes,
) -> tuple[dna_format.SequenceInfo, list, list["dna_format.Block"]]:
    blocks = dna_format.parse_blocks(data)
    seq_block = dna_format.find_block(blocks, dna_format.SEQUENCE_BLOCK_TYPE)
    if seq_block is None:
        raise VerificationError("DNA sequence block (type 0) not found")
    seq_info = dna_format.read_sequence_block(seq_block)

    primers_block = dna_format.find_block(blocks, dna_format.PRIMERS_BLOCK_TYPE)
    if primers_block is not None:
        _, existing = primers_xml.parse_existing_primers(
            primers_block.payload.decode("utf-8")
        )
    else:
        existing = []
    return seq_info, existing, blocks


def plan_file(dna_path: str, oligos: list[OligoRecord]) -> FileResult:
    """Read-only pass: decide, for each oligo, whether it is already
    registered in this file, matches and should be newly registered, or
    doesn't match at all (in which case it is simply omitted)."""
    try:
        data = open(dna_path, "rb").read()
        seq_info, existing, _blocks = _load_sequence_and_existing(data)
    except (dna_format.DnaFormatError, VerificationError) as exc:
        return FileResult(dna_path, error=str(exc))

    result = FileResult(dna_path, circular=seq_info.circular, seq_len=len(seq_info.sequence))

    for oligo in oligos:
        token = _oligo_id_token(oligo.oligo_id)
        if any(token.search(p.name) for p in existing):
            result.already_registered.append(oligo)
            continue
        matches = matching.find_primer_matches(
            seq_info.sequence, seq_info.circular, oligo.sequence
        )
        if matches:
            _verify_matches(seq_info.sequence, oligo, matches)
            result.to_register.append(RegistrationEntry(oligo, matches))

    return result


def _verify_matches(
    plasmid_seq: str, oligo: OligoRecord, matches: list[matching.MatchLocation]
) -> None:
    """Re-extract the bases at each computed location and confirm they
    really do equal the oligo's sequence (or its reverse complement,
    depending on strand) before we ever trust that location."""
    plen = len(oligo.sequence)
    for match in matches:
        bases = matching.expected_bases(plasmid_seq, match, plen)
        expected = (
            matching.reverse_complement(oligo.sequence)
            if match.bound_strand == 1
            else oligo.sequence
        )
        if bases.lower() != expected.lower():
            raise VerificationError(
                f"Position verification error: the bases re-extracted at "
                f"{match.location} (boundStrand={match.bound_strand}) for "
                f"{oligo.concat_name} are '{bases}', not the expected '{expected}'. "
                "Registration aborted."
            )


def _backup_relative_path(dna_path: str, source_root: str | None) -> str:
    """Where, below the backup directory, the pre-write copy of ``dna_path``
    goes. Keeping the path relative to ``source_root`` means two files with
    the same name in different subfolders get different backups."""
    if source_root is not None:
        try:
            return os.path.relpath(os.path.abspath(dna_path), os.path.abspath(source_root))
        except ValueError:  # different drives: no relative path exists
            pass
    return os.path.basename(dna_path)


def apply_file(
    result: FileResult, *, backup_dir: str, source_root: str | None = None
) -> None:
    """Write ``result.to_register`` into the .dna file on disk.

    Safety sequence: re-read + re-verify from disk -> back up the original
    (never over an existing backup) -> atomic write -> re-read the file that
    actually landed on disk and verify it *again*, restoring the backup if
    anything is wrong.

    ``source_root`` is the folder that was scanned; the backup keeps the file's
    path relative to it.
    """
    if not result.to_register:
        return

    data = open(result.dna_path, "rb").read()
    seq_info, _existing, blocks = _load_sequence_and_existing(data)

    for entry in result.to_register:
        entry.matches = matching.find_primer_matches(
            seq_info.sequence, seq_info.circular, entry.oligo.sequence
        )
        if not entry.matches:
            raise VerificationError(
                f"{entry.oligo.concat_name}: the match disappeared when the file was "
                "searched again just before writing (the file may have changed since planning)"
            )
        _verify_matches(seq_info.sequence, entry.oligo, entry.matches)

    primers_idx = next(
        (i for i, b in enumerate(blocks) if b.type_id == dna_format.PRIMERS_BLOCK_TYPE),
        None,
    )
    xml_text = (
        blocks[primers_idx].payload.decode("utf-8")
        if primers_idx is not None
        else primers_xml.empty_primers_block()
    )
    next_valid_id, _ = primers_xml.parse_existing_primers(xml_text)

    date_added = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fragments = []
    for entry in result.to_register:
        sites = [
            primers_xml.BindingSiteSpec(
                location=m.location,
                bound_strand=m.bound_strand,
                annealed_bases=entry.oligo.sequence,
                melting_temperature=estimate_tm(entry.oligo.sequence),
            )
            for m in entry.matches
        ]
        fragments.append(
            primers_xml.render_primer_element(
                recent_id=next_valid_id,
                name=entry.oligo.concat_name,
                sequence=entry.oligo.sequence,
                date_added=date_added,
                binding_sites=sites,
            )
        )
        next_valid_id += 1

    new_xml = primers_xml.insert_primers(xml_text, fragments, next_valid_id)
    new_block = dna_format.Block(dna_format.PRIMERS_BLOCK_TYPE, new_xml.encode("utf-8"))

    if primers_idx is not None:
        blocks[primers_idx] = new_block
    else:
        blocks.insert(dna_format.insertion_index_for_primers_block(blocks), new_block)

    new_data = dna_format.serialize_blocks(blocks)

    backup_path = os.path.join(
        backup_dir, _backup_relative_path(result.dna_path, source_root)
    )
    if os.path.exists(backup_path):
        raise FileExistsError(
            f"A backup already exists at '{backup_path}'; refusing to overwrite it. "
            "Nothing was written."
        )
    os.makedirs(os.path.dirname(backup_path), exist_ok=True)
    shutil.copy2(result.dna_path, backup_path)
    result.backup_path = backup_path

    tmp_path = result.dna_path + ".tmp_write"
    try:
        with open(tmp_path, "wb") as fh:
            fh.write(new_data)
        os.replace(tmp_path, result.dna_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise

    try:
        _verify_written_file(result)
    except Exception:
        shutil.copy2(backup_path, result.dna_path)
        raise

    result.applied = True


def _verify_written_file(result: FileResult) -> None:
    """Independently re-read the bytes that actually landed on disk (not
    anything held in memory) and confirm every newly written primer's name,
    sequence, and binding-site positions round-trip correctly. The positions
    compared are the ones parsed back out of the written XML, not the ones
    held in memory."""
    data = open(result.dna_path, "rb").read()
    seq_info, existing, _blocks = _load_sequence_and_existing(data)
    by_name = {p.name: p for p in existing}

    for entry in result.to_register:
        primer = by_name.get(entry.oligo.concat_name)
        if primer is None:
            raise VerificationError(
                f"Post-write verification failed: '{entry.oligo.concat_name}' "
                "could not be read back"
            )
        if primer.sequence != entry.oligo.sequence:
            raise VerificationError(
                f"Post-write verification failed: the sequence of "
                f"'{entry.oligo.concat_name}' differs "
                f"(on disk='{primer.sequence}' / expected='{entry.oligo.sequence}')"
            )
        written = sorted(primer.binding_sites)
        planned = sorted((m.location, m.bound_strand) for m in entry.matches)
        if written != planned:
            raise VerificationError(
                f"Post-write verification failed: the binding sites of "
                f"'{entry.oligo.concat_name}' differ "
                f"(on disk={written} / planned={planned})"
            )
        _verify_matches(seq_info.sequence, entry.oligo, entry.matches)
