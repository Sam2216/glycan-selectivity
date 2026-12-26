"""Plot the four primary docking scores and the matched selectivity contrasts."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = ("#395c9b", "#08705c", "#e07829", "#782f66")
LABELS = {
    "primary": "Primary Vina",
    "scoring": "Vinardo",
    "box": "Whole peptide",
    "rotamer": "Alternate χ1",
    "search_depth": "Deeper search",
}


def plot(results, output):
    with results.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    fig, (scores, contrasts) = plt.subplots(1, 2, figsize=(12, 5.8))
    fig.subplots_adjust(left=.14, right=.972, bottom=.18, top=.77, wspace=.55)
    fig.text(.035, .93, "Does N11S change modeled Neu5Gc selectivity?",
             fontsize=19, weight="bold", color="#142a27")
    fig.text(.035, .872, "Rigid-receptor docking of free α-sialic acids to the 2JQW NMR ensemble",
             fontsize=10.5, color="#435b55")

    conditions = ["wt_ac", "wt_gc", "n11s_ac", "n11s_gc"]
    condition_labels = ["WT · Neu5Ac", "WT · Neu5Gc", "N11S · Neu5Ac", "N11S · Neu5Gc"]
    primary = [row for row in rows if row["scenario"] == "primary"]
    for i, (column, color) in enumerate(zip(conditions, COLORS)):
        values = [float(row[column]) for row in primary]
        scores.scatter(values, [i + ((j % 5) - 2) * .055 for j in range(len(values))],
                       color=color, alpha=.58, s=26)
        scores.scatter([median(values)], [i], color=color, marker="D",
                       edgecolor="white", linewidth=.8, s=72, zorder=4)
    scores.set_yticks(range(4), condition_labels)
    scores.invert_yaxis()
    scores.set_title("A   Four primary docking conditions", loc="left", weight="bold", fontsize=11)
    scores.set_xlabel("Top Vina score (nominal kcal/mol)")

    grouped = defaultdict(list)
    for row in rows:
        grouped[row["scenario"]].append(float(row["delta_delta"]))
    for i, (scenario, label) in enumerate(LABELS.items()):
        values = grouped[scenario]
        contrasts.scatter(values, [i + ((j % 5) - 2) * .055 for j in range(len(values))],
                          color="#08705c", alpha=.55, s=26)
        contrasts.scatter([median(values)], [i], color="#074b3e", marker="D",
                          edgecolor="white", linewidth=.8, s=75, zorder=4)
    contrasts.axvline(0, color="#647970", linestyle="--", alpha=.8, linewidth=1)
    contrasts.set_yticks(range(len(LABELS)), LABELS.values())
    contrasts.invert_yaxis()
    contrasts.set_title("B   Mutant selectivity shift", loc="left", weight="bold", fontsize=11)
    contrasts.set_xlabel("ΔΔ score (positive favors N11S selectivity)")
    for axis in (scores, contrasts):
        axis.grid(axis="x", alpha=.2)
        axis.spines[["top", "right"]].set_visible(False)
    fig.text(.035, .053,
             "Dots represent model–seed runs. Diamonds are medians. Scores describe the docking models.",
             fontsize=9, color="#435b55")
    fig.savefig(output, dpi=190, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("results/docking/paired_contrasts.csv"))
    parser.add_argument("--output", type=Path, default=Path("docs/peptide-docking.png"))
    args = parser.parse_args()
    plot(args.input, args.output)
