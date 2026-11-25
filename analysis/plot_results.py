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
            name = row["sequence_id"]
            if name.startswith("variant_"):
                name = name[len("variant_"):]
            labels.append(row["record_no"] + ": " + name)
            charges.append(charge)
            gravies.append(gravy)
    return labels, charges, gravies


def make_plot(csv_path, output):
    labels, charges, gravies = load_plot_data(csv_path)
    horizontal = len(labels) > 8 or any(len(label) > 18 for label in labels)
    height = max(4.8, 1.6 + 0.28 * len(labels)) if horizontal else 4.8
    fig, axes = plt.subplots(1, 2, figsize=(11, height), layout="constrained")
    if not labels:
        # 이전 결과가 정상 출력처럼 남지 않도록 명확한 빈 결과 그림으로 교체한다.
        for ax in axes:
            ax.text(0.5, 0.5, "No valid rows", ha="center", va="center")
            ax.set_axis_off()
    else:
        for ax, values, title, ylabel in zip(
                axes, [charges, gravies], ["Estimated net charge at pH 7", "Kyte-Doolittle GRAVY"],
                ["Net charge (elementary charge units)", "Mean hydropathy score (dimensionless)"]):
            colors = ["#687c91", "#337eb8", "#d48836", "#479485", "#926caf"]
            if horizontal:
                names = [label if len(label) <= 28 else label[:25] + "..." for label in labels]
                bars = ax.barh(range(len(names)), values, color=colors)
                ax.set_yticks(range(len(names)), labels=names, parse_math=False)
                ax.invert_yaxis()
                ax.axvline(0, color="#444444", linewidth=0.8)
                ax.set_xlabel(ylabel)
                ax.margins(x=0.28, y=0.025)
                if ax is axes[1]:
                    ax.tick_params(axis="y", labelleft=False)
            else:
                bars = ax.bar(range(len(labels)), values, color=colors)
                ax.set_xticks(range(len(labels)), labels=labels, rotation=25, parse_math=False)
                ax.axhline(0, color="#444444", linewidth=0.8)
                ax.set_ylabel(ylabel)
                ax.margins(y=0.25)
            ax.bar_label(bars, fmt="%.4f", padding=4, fontsize=9)
            ax.set_title(title)
            ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Peptide comparison: net charge and mean hydropathy", fontsize=14)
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
