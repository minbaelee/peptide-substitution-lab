"""빈 작업 사본에서 예제와 새 FASTA를 실제 명령줄로 분석한다."""
import csv
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image, ImageChops


def run(folder, script, *arguments):
    subprocess.run([sys.executable, script, *arguments], cwd=folder, check=True)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle))


def compare_csv(actual, expected):
    assert actual[0] == expected[0] and len(actual) == len(expected)
    for left, right in zip(actual[1:], expected[1:]):
        assert len(left) == len(right) and left[:-2] == right[:-2]
        for a, b in zip(left[-2:], right[-2:]):
            assert math.isclose(float(a), float(b), rel_tol=0, abs_tol=1e-10), (a, b)


def main():
    root = Path(__file__).resolve().parent
    files = ["peptides.fasta", "new_peptides.fasta", "peptide_tools.py", "run_analysis.py",
             "plot_results.py", "test_step1.py", "test_peptide.py"]
    with tempfile.TemporaryDirectory(prefix="peptide-reproduce-") as directory:
        folder = Path(directory)
        for name in files:
            shutil.copy2(root / name, folder / name)
        for script in ("test_step1.py", "run_analysis.py", "plot_results.py", "test_peptide.py"):
            run(folder, script)
        compare_csv(read_csv(folder / "summary.csv"), read_csv(root / "summary.csv"))
        print("PASS example CSV: all rows and columns (numeric tolerance 1e-10)")

        run(folder, "plot_results.py", "--output", "repeat.png")
        with Image.open(folder / "peptide_comparison.png") as original, Image.open(folder / "repeat.png") as repeat:
            assert original.size == repeat.size and original.width > 0 and original.height > 0
            assert ImageChops.difference(original.convert("RGB"), repeat.convert("RGB")).getbbox() is None
        print("PASS example PNG: two fresh renders have identical pixels in this environment")

        run(folder, "run_analysis.py", "--input", "new_peptides.fasta", "--output", "new.csv")
        with (folder / "new.csv").open(encoding="utf-8", newline="") as handle:
            base, neutral, charged = csv.DictReader(handle)
        assert [r["status"] for r in (base, neutral, charged)] == ["ok"] * 3
        assert [r["sequence_id"] for r in (base, neutral, charged)] == ["my_base", "neutral_change", "charge_change"]
        assert all(int(r["aa_length"]) == 6 for r in (base, neutral, charged))
        for row, expected in ((neutral, (3.8 + 0.8) / 6), (charged, (-3.5 + 3.9) / 6)):
            assert abs(float(row["gravy"]) - float(base["gravy"]) - expected) < 1e-10
        assert float(neutral["charge_pH7"]) == float(base["charge_pH7"])
        # K와 E가 pH 7에서 이온화되는 비율. 이 내부 치환에서는 두 말단의 기여가 상쇄된다.
        expected_charge_delta = -1 / (1 + 10 ** (7 - 10.0)) - 1 / (1 + 10 ** (4.45 - 7))
        assert abs(float(charged["charge_pH7"]) - float(base["charge_pH7"]) - expected_charge_delta) < 1e-10
        run(folder, "plot_results.py", "--input", "new.csv", "--output", "new.png")
        with Image.open(folder / "new.png") as image:
            image.verify()
        print("PASS custom FASTA: three free IDs, two substitutions, independent deltas and PNG")


if __name__ == "__main__":
    main()
