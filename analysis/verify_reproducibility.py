"""출력 없는 새 작업 사본에서 README의 실행 순서를 검증한다."""
import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from PIL import Image, ImageChops


def main():
    root = Path(__file__).resolve().parent
    files = ["peptides.fasta", "peptide_tools.py", "run_analysis.py", "plot_results.py",
             "test_step1.py", "test_peptide.py"]
    with tempfile.TemporaryDirectory(prefix="peptide-reproduce-") as directory:
        folder = Path(directory)
        for name in files:
            shutil.copy2(root / name, folder / name)
        assert not (folder / "summary.csv").exists()
        assert not (folder / "peptide_comparison.png").exists()
        for script in ["test_step1.py", "run_analysis.py", "plot_results.py", "test_peptide.py"]:
            result = subprocess.run([sys.executable, script], cwd=folder,
                                    capture_output=True, text=True, check=True)
            print("PASS fresh copy:", script)
            print(result.stdout.strip())
        with (root / "summary.csv").open(newline="") as first:
            with (folder / "summary.csv").open(newline="") as second:
                assert list(csv.reader(first)) == list(csv.reader(second))
        print("PASS CSV: all headers, rows and values identical")
        with Image.open(root / "peptide_comparison.png") as first:
            with Image.open(folder / "peptide_comparison.png") as second:
                assert first.size == second.size
                assert ImageChops.difference(first.convert("RGB"), second.convert("RGB")).getbbox() is None
        print("PASS PNG: rendered pixels identical in same installed environment")
    print("LIMIT: existing environment reused; new installation and target versions untested")


if __name__ == "__main__":
    main()
