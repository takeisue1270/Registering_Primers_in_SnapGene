import openpyxl

import register_primers
from snapgene_primers import dna_format, primers_xml
from tests.helpers import build_dna_bytes

PLASMID_SEQ = "TTTT" + "ACGTACGTAC" + "GGGG"  # primer sits at 0-based 4-13


def _make_workbook(path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Oligo"
    ws.append(["Oligo", "Name", "Sequence", "Concat."])
    ws.append(["O01-01", "Fwd", "ACGTACGTAC", None])
    wb.save(path)


def test_file_option_targets_only_the_given_files_and_ignores_the_rest_of_the_dir(tmp_path):
    plasmid_dir = tmp_path / "PlasmidList"
    plasmid_dir.mkdir()
    target = plasmid_dir / "target.dna"
    target.write_bytes(build_dna_bytes(PLASMID_SEQ, circular=False))
    untouched = plasmid_dir / "other.dna"
    untouched.write_bytes(build_dna_bytes(PLASMID_SEQ, circular=False))

    xlsx = tmp_path / "nucleotides.xlsx"
    _make_workbook(xlsx)

    report = tmp_path / "report.csv"
    exit_code = register_primers.main(
        [
            "--excel",
            str(xlsx),
            "--file",
            str(target),
            "--apply",
            "--report",
            str(report),
        ]
    )
    assert exit_code == 0

    data = target.read_bytes()
    blocks = dna_format.parse_blocks(data)
    pb = dna_format.find_block(blocks, dna_format.PRIMERS_BLOCK_TYPE)
    _, primers = primers_xml.parse_existing_primers(pb.payload.decode("utf-8"))
    assert [p.name for p in primers] == ["Fwd (O01-01)"]

    # The other file in the same directory must be completely untouched.
    assert untouched.read_bytes() == build_dna_bytes(PLASMID_SEQ, circular=False)


def test_missing_file_argument_reports_error(tmp_path, capsys):
    xlsx = tmp_path / "nucleotides.xlsx"
    _make_workbook(xlsx)

    exit_code = register_primers.main(
        ["--excel", str(xlsx), "--file", str(tmp_path / "does_not_exist.dna")]
    )
    assert exit_code == 1
    assert "do not exist" in capsys.readouterr().err


def test_degenerate_base_rows_are_skipped_and_reported(tmp_path, capsys):
    xlsx = tmp_path / "nucleotides.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Oligo"
    ws.append(["Oligo", "Name", "Sequence", "Concat."])
    ws.append(["O01-01", "Fwd", "ACGTACGTAC", None])
    ws.append(["O01-02", "Degenerate", "ACGTNCGTAC", None])
    wb.save(xlsx)

    target = tmp_path / "target.dna"
    target.write_bytes(build_dna_bytes(PLASMID_SEQ, circular=False))

    exit_code = register_primers.main(
        ["--excel", str(xlsx), "--file", str(target), "--report", str(tmp_path / "r.csv")]
    )
    out = capsys.readouterr().out
    assert exit_code == 0
    assert "Read 1 oligo sequence(s)" in out
    assert "Skipped 1 row(s)" in out
    assert "O01-02 (row 3)" in out


def test_plasmid_dir_scan_leaves_backup_folders_and_bak_files_untouched(tmp_path):
    plasmid_dir = tmp_path / "PlasmidList"
    (plasmid_dir / "Backup").mkdir(parents=True)
    real = plasmid_dir / "real.dna"
    stale_folder = plasmid_dir / "Backup" / "old.dna"
    stale_file = plasmid_dir / "real.bak_20260101.dna"
    for p in (real, stale_folder, stale_file):
        p.write_bytes(build_dna_bytes(PLASMID_SEQ, circular=False))
    before = stale_folder.read_bytes()

    xlsx = tmp_path / "nucleotides.xlsx"
    _make_workbook(xlsx)

    exit_code = register_primers.main(
        [
            "--excel", str(xlsx),
            "--plasmid-dir", str(plasmid_dir),
            "--apply",
            "--report", str(tmp_path / "r.csv"),
        ]
    )
    assert exit_code == 0
    assert real.read_bytes() != before
    assert stale_folder.read_bytes() == before
    assert stale_file.read_bytes() == before


def test_same_named_files_in_subfolders_each_get_their_own_backup(tmp_path):
    plasmid_dir = tmp_path / "PlasmidList"
    (plasmid_dir / "a").mkdir(parents=True)
    (plasmid_dir / "b").mkdir()
    for sub in ("a", "b"):
        (plasmid_dir / sub / "same.dna").write_bytes(build_dna_bytes(PLASMID_SEQ, circular=False))
    xlsx = tmp_path / "nucleotides.xlsx"
    _make_workbook(xlsx)
    backups = tmp_path / "bk"

    exit_code = register_primers.main(
        [
            "--excel", str(xlsx),
            "--plasmid-dir", str(plasmid_dir),
            "--backup-dir", str(backups),
            "--apply",
            "--report", str(tmp_path / "r.csv"),
        ]
    )
    assert exit_code == 0
    original = build_dna_bytes(PLASMID_SEQ, circular=False)
    assert (backups / "a" / "same.dna").read_bytes() == original
    assert (backups / "b" / "same.dna").read_bytes() == original
