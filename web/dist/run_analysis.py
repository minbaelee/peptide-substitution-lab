"""FASTA → 설계 검사 → CSV. 오류행도 순서대로 보존한다."""
import argparse
import csv
from Bio.SeqIO.FastaIO import SimpleFastaParser
from peptide_tools import analyze_peptide, validate_design, COLUMNS


def read_fasta_rows(path):
    rows = []
    seen = set()
    with open(path, encoding="utf-8-sig") as handle:
        # 헤더 앞의 쓰레기 문자가 조용히 무시되지 않도록 확인한다.
        for line in handle:
            if line.strip():
                if not line.startswith(">"):
                    raise ValueError("FASTA must start with a header (>)")
                break
        handle.seek(0)
        for number, (header, sequence) in enumerate(SimpleFastaParser(handle), start=1):
            words = header.split(maxsplit=1)
            sequence_id = words[0] if words else ""
            row = analyze_peptide(sequence_id, "".join(sequence.split()))
            row["record_no"] = number
            if not sequence_id:
                row["status"] = "empty_id"
            elif sequence_id in seen and row["status"] == "ok":
                row["status"] = "duplicate_id"
            seen.add(sequence_id)
            rows.append(row)
    if not rows:
        raise ValueError("No FASTA records")
    return rows


def clear_failed_values(rows):
    for row in rows:
        if row["status"] != "ok":
            for field in ("K_count", "E_count", "charge_pH7", "gravy"):
                row[field] = ""


def read_and_analyze(path):
    """원래 과제의 고정 설계로 검사하는 명령줄 진입점."""
    rows = read_fasta_rows(path)
    for row in rows:
        if row["status"] == "ok":
            row["status"] = validate_design(row["sequence_id"], row["sequence"])
    clear_failed_values(rows)
    return rows


def compare_input_reference(path, *, multiple=False):
    """같은 길이의 서열을 대조한다. multiple=True이면 바뀐 모든 위치를 반환한다."""
    rows = read_fasta_rows(path)
    reference = next((r for r in rows if r["sequence_id"] == "reference"), rows[0])
    base = reference["sequence"]
    changes = {}
    for row in rows:
        if row is reference or row["status"] != "ok":
            continue
        sequence = row["sequence"]
        if reference["status"] != "ok":
            row["status"] = "invalid_reference"
        elif len(sequence) != len(base):
            row["status"] = "length_mismatch"
        else:
            sites = [
                {"position": pos, "old": old, "new": new}
                for pos, (old, new) in enumerate(zip(base, sequence), start=1)
                if old != new
            ]
            if not sites:
                row["status"] = "identical_to_reference"
            elif len(sites) > 1 and not multiple:
                row["status"] = "not_single_substitution"
            else:
                changes[row["record_no"]] = sites if multiple else sites[0]
    clear_failed_values(rows)
    return rows, reference["record_no"], changes


def write_summary(rows, path):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="peptides.fasta")
    parser.add_argument("--output", default="summary.csv")
    parser.add_argument("--example-design", action="store_true",
                        help="기본 예제의 고정 ID·길이·치환 위치도 검사합니다.")
    args = parser.parse_args()
    if args.example_design:
        rows = read_and_analyze(args.input)
    else:
        rows, _, _ = compare_input_reference(args.input, multiple=True)
    write_summary(rows, args.output)
    print("Saved", args.output, "records:", len(rows))
    for row in rows:
        print(row["sequence_id"], row["status"])


if __name__ == "__main__":
    main()
