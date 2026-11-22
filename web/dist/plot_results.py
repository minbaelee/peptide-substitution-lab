"""저장된 CSV만 읽어 두 지표를 시각화한다."""
import argparse
import csv
import math
import os
import tempfile
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "peptide-mpl-cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from peptide_tools import COLUMNS


def load_plot_data(path):
    labels, charges, gravies = [], [], []
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != COLUMNS:
            raise ValueError("CSV column names/order do not match specification")
        for row in reader:
            if row["status"] != "ok":
                print("Skipped record", row["record_no"], row["status"])
                continue
            charge, gravy = float(row["charge_pH7"]), float(row["gravy"])
            if not math.isfinite(charge) or not math.isfinite(gravy):
                raise ValueError("Non-finite plot value")
            labels.append(row["record_no"] + ": " + row["sequence_id"].replace("variant_", ""))
            charges.append(charge)
            gravies.append(gravy)
    return labels, charges, gravies


def make_plot(csv_path, output):
    labels, charges, gravies = load_plot_data(csv_path)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), layout="constrained")
    if not labels:
        # 이전 결과가 정상 출력처럼 남지 않도록 명확한 빈 결과 그림으로 교체한다.
        for ax in axes:
            ax.text(0.5, 0.5, "No valid rows", ha="center", va="center")
            ax.set_axis_off()
    else:
        for ax, values, title, ylabel in zip(
                axes, [charges, gravies], ["Estimated net charge at pH 7", "Kyte-Doolittle GRAVY"],
                ["Net charge (elementary charge units)", "Mean hydropathy score (dimensionless)"]):
            bars = ax.bar(labels, values, color=["#687c91", "#337eb8", "#d48836", "#479485", "#926caf"])
            ax.axhline(0, color="#444444", linewidth=0.8)
            ax.bar_label(bars, fmt="%.4f", padding=5, fontsize=10)
            ax.margins(y=0.25)
            ax.set_title(title)
            ax.set_ylabel(ylabel)
            ax.tick_params(axis="x", rotation=25)
            ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Single amino acid substitutions in a synthetic 12-aa peptide", fontsize=14)
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print("Saved", output, "valid rows:", len(labels))
    return labels, charges, gravies


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="summary.csv")
    parser.add_argument("--output", default="peptide_comparison.png")
    args = parser.parse_args()
    make_plot(args.input, args.output)
