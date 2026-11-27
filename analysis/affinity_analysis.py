"""Compare measured Kd values with sequence-derived properties."""
import argparse
import csv
import io
import json
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from peptide_tools import analyze_peptide


def ranks(values):
    ordered = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered) and values[ordered[start]] == values[ordered[end]]:
            end += 1
        for index in ordered[start:end]:
            result[index] = (start + end + 1) / 2
        start = end
    return result


def spearman(first, second):
    x, y = ranks(first), ranks(second)
    mid = (len(x) + 1) / 2
    norm = math.sqrt(sum((v - mid) ** 2 for v in x) * sum((v - mid) ** 2 for v in y))
    if not norm:
        return None
    return sum((a - mid) * (b - mid) for a, b in zip(x, y)) / norm


def differing_sites(first, second):
    if len(first) == len(second):
        return sum(a != b for a, b in zip(first, second))
    return None


def finite_ratio(a, b):
    ratio = a / b
    return ratio if math.isfinite(ratio) and ratio > 0 else None


def analyze_affinities(csv_text, reference_id=None):
    reader = csv.DictReader(io.StringIO(csv_text.lstrip("\ufeff")), strict=True)
    seen = set()
    rows = []
    metadata = {}
    try:
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not {"sequence_id", "sequence", "kd_uM"}.issubset(fields):
            raise ValueError("서로 다른 열 이름과 필수 열 sequence_id, sequence, kd_uM이 필요합니다.")
        for record in reader:
            line = reader.line_num
            if None in record or None in record.values():
                raise ValueError(f"{line}행의 열 개수가 헤더와 다릅니다.")
            identity = record["sequence_id"].strip()
            if not identity or identity in seen:
                raise ValueError(f"{line}행의 서열 ID가 비어 있거나 중복입니다.")
            seen.add(identity)
            for field in ("target", "condition"):
                if field in record:
                    value = record[field].strip()
                    if not value or metadata.setdefault(field, value) != value:
                        raise ValueError(f"{line}행의 {field}을 확인하세요. 한 실험 조건과 결합 상대의 데이터만 함께 비교합니다.")
            peptide = analyze_peptide(identity, "".join(record["sequence"].split()))
            if peptide["status"] != "ok":
                raise ValueError(f"{line}행의 서열을 확인하세요. 표준 아미노산 20종만 입력할 수 있습니다.")
            try:
                kd = float(record["kd_uM"])
                if not math.isfinite(kd) or kd <= 0:
                    raise ValueError()
            except ValueError:
                raise ValueError(f"{line}행의 kd_uM에는 µM 단위의 유한한 양수를 입력하세요.") from None
            rows.append({"sequence_id": identity, "sequence": peptide["sequence"], "kd_uM": kd,
                         "length": peptide["aa_length"], "charge_pH7": peptide["charge_pH7"],
                         "gravy": peptide["gravy"]})
    except csv.Error as error:
        raise ValueError(f"CSV {reader.line_num}행의 따옴표나 구분자를 확인하세요.") from error
    if not rows:
        raise ValueError("측정값을 가진 서열을 한 줄 이상 입력하세요.")
    if reference_id is None:
        reference_id = "reference" if "reference" in seen else rows[0]["sequence_id"]
    if reference_id not in seen:
        raise ValueError("기준으로 고른 ID가 입력 데이터에 없습니다.")
    base = next(row for row in rows if row["sequence_id"] == reference_id)
    for row in rows:
        row["differences"] = differing_sites(base["sequence"], row["sequence"])
        row["kd_ratio"] = finite_ratio(row["kd_uM"], base["kd_uM"])
        row["log2_kd_ratio"] = math.log2(row["kd_uM"]) - math.log2(base["kd_uM"])
    kd_values = [row["kd_uM"] for row in rows]
    # Equivalent chemical scores with different summation order share a rank.
    return {"rows": rows, "reference_id": reference_id, "n": len(rows),
            "rho_charge": spearman([round(r["charge_pH7"], 8) for r in rows], kd_values),
            "rho_gravy": spearman([round(r["gravy"], 8) for r in rows], kd_values)}


def distance_summary(rows):
    by_length = defaultdict(list)
    for row in rows:
        by_length[row["length"]].append(row)
    pair_counts = {k: len(v) * (len(v) - 1) // 2 for k, v in by_length.items()}
    count = sum(pair_counts.values())
    reason = None
    if not count:
        reason = "비교할 수 있는 같은 길이의 서열 쌍이 없습니다."
    elif count > 150000 or sum(k * n for k, n in pair_counts.items()) > 5000000:
        reason = "이 데이터는 전체 쌍 비교 범위를 넘습니다. 기준 대비 비교와 상관은 계속 확인할 수 있습니다."
    if reason:
        return {"groups": [], "n_pairs": count, "available": False, "reason": reason}
    groups = defaultdict(list)
    for group in by_length.values():
        for a, b in combinations(group, 2):
            diff = differing_sites(a["sequence"], b["sequence"])
            log_fold = abs(math.log2(a["kd_uM"]) - math.log2(b["kd_uM"]))
            groups[diff].append(log_fold)
    result = []
    for diff, values in sorted(groups.items()):
        values.sort()
        # Average the middle two fold values in the original (linear) units.
        lo, hi = values[(len(values) - 1) // 2], values[len(values) // 2]
        mid_log = hi + math.log2((1 + 2 ** (lo - hi)) / 2)
        try:
            fold = 2 ** mid_log
        except OverflowError:
            fold = None
        result.append({"differences": diff, "pairs": len(values), "median_fold": fold})
    return {"groups": result, "n_pairs": count, "available": True, "reason": None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="affinity_example.csv")
    parser.add_argument("--reference")
    parser.add_argument("--output", help="서열별 결과 CSV 파일")
    args = parser.parse_args()
    if args.output and Path(args.output).resolve() == Path(args.input).resolve():
        parser.error("결과 파일과 입력 파일 이름을 다르게 지정하세요.")
    try:
        analysis = analyze_affinities(Path(args.input).read_text(encoding="utf-8-sig"), args.reference)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    rows = analysis.pop("rows")
    if args.output:
        with Path(args.output).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    analysis["distance"] = distance_summary(rows)
    print(json.dumps(analysis, ensure_ascii=False, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
