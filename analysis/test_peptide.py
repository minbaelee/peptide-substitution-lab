"""독립 산술 기준 및 정상·경계·오류·파일 연결 검사."""
import csv
import tempfile
from pathlib import Path
from peptide_tools import analyze_peptide, validate_design, COLUMNS, REFERENCE
from run_analysis import read_and_analyze, write_summary
from plot_results import load_plot_data, make_plot

# 실행 결과에서 역산하지 않은 조성/점수 합계 기준.
IDS = ["reference", "variant_K2E", "variant_E4K", "variant_L3D", "variant_S7L"]
SEQUENCES = ["AKLEVGSFDAKL", "AELEVGSFDAKL", "AKLKVGSFDAKL", "AKDEVGSFDAKL", "AKLEVGLFDAKL"]
SCORE_SUMS = [2.2, 2.6, 1.8, -5.1, 6.8]
K_COUNTS = [2, 1, 3, 2, 2]
E_COUNTS = [1, 2, 0, 1, 1]
D_COUNTS = [1, 1, 1, 2, 1]


def close(actual, expected):
    assert abs(actual - expected) < 1e-10, (actual, expected)


def independent_charge(k, e, d):
    # Henderson–Hasselbalch 식. 모든 실험 서열은 A 시작, L 끝.
    # 상수는 Biopython 1.85 공식 소스와 대조했고 라이브러리 함수를 재호출하지 않는다.
    n_term = 1 / (1 + 10 ** (7.0 - 7.59))
    c_term = 1 / (1 + 10 ** (3.55 - 7.0))
    lys = k / (1 + 10 ** (7.0 - 10.0))
    glu = e / (1 + 10 ** (4.45 - 7.0))
    asp = d / (1 + 10 ** (4.05 - 7.0))
    return n_term + lys - c_term - glu - asp


def test_composition_and_gravy():
    for i in range(5):
        row = analyze_peptide(IDS[i], SEQUENCES[i])
        assert row["status"] == "ok" and row["aa_length"] == 12
        assert row["K_count"] == K_COUNTS[i] and row["E_count"] == E_COUNTS[i]
        close(row["gravy"], SCORE_SUMS[i] / 12)


def test_charge_independent():
    for i in range(5):
        close(analyze_peptide(IDS[i], SEQUENCES[i])["charge_pH7"],
              independent_charge(K_COUNTS[i], E_COUNTS[i], D_COUNTS[i]))


def test_delta_predictions():
    ref = analyze_peptide("reference", REFERENCE)
    for i, delta in enumerate([0, 0.4 / 12, -0.4 / 12, -7.3 / 12, 4.6 / 12]):
        row = analyze_peptide(IDS[i], SEQUENCES[i])
        close(row["gravy"] - ref["gravy"], delta)
    assert independent_charge(1, 2, 1) < ref["charge_pH7"]
    assert independent_charge(3, 0, 1) > ref["charge_pH7"]
    assert independent_charge(2, 1, 2) < ref["charge_pH7"]
    close(analyze_peptide(IDS[4], SEQUENCES[4])["charge_pH7"], ref["charge_pH7"])


def test_normalization():
    assert analyze_peptide("x", "  aklevgsfdakl\n") == analyze_peptide("x", REFERENCE)


def test_minimum():
    row = analyze_peptide("one", "A")
    assert row["aa_length"] == 1 and row["status"] == "ok"
    close(row["gravy"], 1.8)
    assert validate_design("reference", "A") == "length_mismatch"


def test_invalid_sequences():
    for sequence, status in [("", "empty_sequence"), ("  ", "empty_sequence"),
                             ("AKX", "invalid_character"), ("AK*", "invalid_character"),
                             ("AK U", "invalid_character"), ("A1", "invalid_character")]:
        row = analyze_peptide("bad", sequence)
        assert row["status"] == status
        for key in ["K_count", "E_count", "charge_pH7", "gravy"]:
            assert row[key] == ""


def test_design():
    for i in range(5):
        assert validate_design(IDS[i], SEQUENCES[i]) == "ok"
    for id_, sequence, expected in [
        ("unknown", REFERENCE, "unknown_id"),
        ("reference", REFERENCE[:-1], "length_mismatch"),
        ("reference", SEQUENCES[1], "reference_mismatch"),
        ("variant_K2E", REFERENCE, "not_single_substitution"),
        ("variant_K2E", "AEDEVGSFDAKL", "not_single_substitution"),
        ("variant_K2E", SEQUENCES[2], "mutation_label_mismatch")]:
        assert validate_design(id_, sequence) == expected


def test_actual_fasta_csv():
    rows = read_and_analyze("peptides.fasta")
    assert len(rows) == 5
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "summary.csv"
        write_summary(rows, path)
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle)
            assert reader.fieldnames == COLUMNS
            saved = list(reader)
        for i, row in enumerate(saved):
            assert row["record_no"] == str(i + 1)
            assert row["sequence_id"] == IDS[i] and row["sequence"] == SEQUENCES[i]
            assert row["aa_length"] == "12" and row["status"] == "ok"
            assert int(row["K_count"]) == K_COUNTS[i] and int(row["E_count"]) == E_COUNTS[i]
            close(float(row["gravy"]), SCORE_SUMS[i] / 12)
            close(float(row["charge_pH7"]), independent_charge(K_COUNTS[i], E_COUNTS[i], D_COUNTS[i]))


def test_edge_fasta_csv_plot():
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        fasta = folder / "edge.fasta"
        fasta.write_text(">reference\nAKLEVG\nSFDAKL\n>reference\nAKLEVGSFDAKL\n"
                         ">empty\n>bad\nAKX\n>variant_S7L\nAKLEVGLFDAKL\n")
        rows = read_and_analyze(fasta)
        expected = ["ok", "duplicate_id", "empty_sequence", "invalid_character", "ok"]
        assert len(rows) == 5
        for i, row in enumerate(rows):
            assert row["status"] == expected[i] and row["record_no"] == i + 1
        path = folder / "edge.csv"
        write_summary(rows, path)
        with path.open() as handle:
            saved = list(csv.DictReader(handle))
        for i in [1, 2, 3]:
            assert saved[i]["charge_pH7"] == "" and saved[i]["gravy"] == ""
        labels, charges, gravies = load_plot_data(path)
        assert labels == ["1: reference", "5: S7L"]
        close(gravies[0], 2.2 / 12)
        close(gravies[1], 6.8 / 12)


def test_empty_malformed_files():
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "bad.fasta"
        for content in ["", "AKLEVGSFDAKL\n", "junk\n>reference\nAKLEVGSFDAKL\n"]:
            path.write_text(content)
            try:
                read_and_analyze(path)
            except ValueError:
                pass
            else:
                raise AssertionError("Malformed/empty file was accepted")


def test_plot_connection():
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        csv_path, image = folder / "summary.csv", folder / "plot.png"
        write_summary(read_and_analyze("peptides.fasta"), csv_path)
        labels, charges, gravies = make_plot(csv_path, image)
        assert len(labels) == 5
        for i in range(5):
            close(gravies[i], SCORE_SUMS[i] / 12)
            close(charges[i], independent_charge(K_COUNTS[i], E_COUNTS[i], D_COUNTS[i]))
        assert image.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        old = image.read_bytes()
        row = analyze_peptide("empty", "")
        row["record_no"] = 1
        write_summary([row], csv_path)
        assert make_plot(csv_path, image) == ([], [], [])
        assert image.read_bytes() != old


def test_bad_csv():
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "bad.csv"
        path.write_text("wrong,columns\n1,2\n")
        try:
            load_plot_data(path)
        except ValueError:
            pass
        else:
            raise AssertionError("Bad CSV header accepted")
        row = analyze_peptide("reference", REFERENCE)
        row["record_no"] = 1
        for value in ["", "NaN", "inf", "abc"]:
            row["gravy"] = value
            write_summary([row], path)
            try:
                load_plot_data(path)
            except ValueError:
                pass
            else:
                raise AssertionError("Invalid numeric CSV value accepted")


if __name__ == "__main__":
    tests = [test_composition_and_gravy, test_charge_independent, test_delta_predictions,
             test_normalization, test_minimum, test_invalid_sequences, test_design,
             test_actual_fasta_csv, test_edge_fasta_csv_plot, test_empty_malformed_files,
             test_plot_connection, test_bad_csv]
    for test in tests:
        test()
        print("PASS", test.__name__)
    print("PASS: all", len(tests), "test groups")
