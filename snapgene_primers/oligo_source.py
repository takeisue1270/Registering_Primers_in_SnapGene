"""Read candidate primer sequences from the "Oligo" sheet of a Nucleotide List workbook."""

from __future__ import annotations

from dataclasses import dataclass, field

import openpyxl

# Only A, C, G and T are accepted. Degenerate bases (N, R, Y, ...) cannot be
# matched exactly against a plasmid, so such rows are skipped and reported.
_VALID_BASES = set("ACGTacgt")


class OligoSheetError(ValueError):
    pass


@dataclass(frozen=True)
class OligoRecord:
    oligo_id: str
    name: str
    sequence: str
    row: int

    @property
    def concat_name(self) -> str:
        """Reproduces the sheet's ``Concat.`` column formula: ``=Name&" ("&ID&")"``."""
        return f"{self.name} ({self.oligo_id})"


@dataclass(frozen=True)
class SkippedOligo:
    """A row that has an ID, a name and a sequence, but whose sequence has
    characters other than A, C, G and T."""

    oligo_id: str
    row: int
    invalid_characters: str


@dataclass
class OligoSheet:
    records: list[OligoRecord] = field(default_factory=list)
    skipped: list[SkippedOligo] = field(default_factory=list)


def load_oligo_sheet(xlsx_path: str, sheet_name: str = "Oligo") -> OligoSheet:
    """Read the oligo sheet. Rows with an empty ID, name or sequence are
    ignored silently (they are blank or unfinished rows). Rows whose sequence
    contains anything other than A, C, G or T are left out of ``records`` and
    listed in ``skipped`` so the caller can report them."""
    try:
        wb = openpyxl.load_workbook(xlsx_path, data_only=True, read_only=True)
    except PermissionError as exc:
        raise OligoSheetError(
            f"Could not open '{xlsx_path}'. Check that it is not still open in Excel."
        ) from exc

    if sheet_name not in wb.sheetnames:
        raise OligoSheetError(f"Sheet '{sheet_name}' not found in '{xlsx_path}'.")
    ws = wb[sheet_name]

    header_row = next(ws.iter_rows(min_row=1, max_row=1))
    header = {cell.value: idx for idx, cell in enumerate(header_row) if cell.value}
    for required in ("Name", "Sequence"):
        if required not in header:
            raise OligoSheetError(
                f"Required column '{required}' not found in the header row: {list(header)}"
            )
    # Column A holds the oligo ID (e.g. "O01-01"); the sheet labels this
    # column "Oligo" as a section header rather than a per-column name, so it
    # is addressed positionally rather than by header lookup.
    id_col = 0
    name_col = header["Name"]
    seq_col = header["Sequence"]

    sheet = OligoSheet()
    for row_idx, row in enumerate(ws.iter_rows(min_row=2), start=2):
        oligo_id = row[id_col].value if id_col < len(row) else None
        name = row[name_col].value if name_col < len(row) else None
        sequence = row[seq_col].value if seq_col < len(row) else None
        if not oligo_id or not name or not sequence:
            continue
        sequence = str(sequence).strip()
        if not sequence:
            continue
        if not set(sequence) <= _VALID_BASES:
            invalid = "".join(sorted(set(sequence) - _VALID_BASES))
            sheet.skipped.append(SkippedOligo(str(oligo_id).strip(), row_idx, invalid))
            continue
        sheet.records.append(
            OligoRecord(
                oligo_id=str(oligo_id).strip(),
                name=str(name).strip(),
                sequence=sequence,
                row=row_idx,
            )
        )
    return sheet


def load_oligos(xlsx_path: str, sheet_name: str = "Oligo") -> list[OligoRecord]:
    """The usable oligo records only; see :func:`load_oligo_sheet` for the
    rows that were skipped."""
    return load_oligo_sheet(xlsx_path, sheet_name).records
