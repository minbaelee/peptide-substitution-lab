"""FASTA → 설계 검사 → CSV. 오류행도 순서대로 보존한다."""
import argparse
import csv
from Bio import SeqIO
from peptide_tools import analyze_peptide, validate_design, COLUMNS


def read_and_analyze(path):
    rows = []
    seen = set()
    with open(path, encoding="utf-8") as handle:
        # 헤더 앞의 쓰레기 문자가 조용히 무시되지 않도록 확인한다.
        for line in handle:
            if line.strip():
                if not line.startswith(">"):
                    raise ValueError("FASTA must start with a header (>)")
                break
        handle.seek(0)
        for number, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
            row = analyze_peptide(record.id, str(record.seq))
            row["record_no"] = number
            if row["status"] == "ok":
                if record.id in seen:
                    row["status"] = "duplicate_id"
                else:
                    row["status"] = validate_design(record.id, row["sequence"])
            seen.add(record.id)
            if row["status"] != "ok":
                for field in ["K_count", "E_count", "charge_pH7", "gravy"]:
                    row[field] = ""
            rows.append(row)
    if not rows:
        raise ValueError("No FASTA records")
    return rows


def write_summary(rows, path):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="peptides.fasta")
    parser.add_argument("--output", default="summary.csv")
    args = parser.parse_args()
    rows = read_and_analyze(args.input)
    write_summary(rows, args.output)
    print("Saved", args.output, "records:", len(rows))
    for row in rows:
        print(row["sequence_id"], row["status"])


if __name__ == "__main__":
    main()
