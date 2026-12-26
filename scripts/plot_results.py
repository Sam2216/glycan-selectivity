"""Generate the static two-panel study figure from the computed CSV files."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def load(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def plot(results, output):
    identity = [
        row for row in load(results / "paired_scores.csv")
        if row["status"] == "primary" and row["lectin"] == "SNA.V"
    ]
    linkages = [
        row for row in load(results / "linkage_scores.csv")
        if row["source_flagged"] == "False" and row["lectin"] == "SNA.V"
    ]
    ac, gc, ink, gray = "#395c9b", "#08705c", "#142a27", "#b0c0b8"
    figure, (paired, control) = plt.subplots(1, 2, figsize=(11, 5.15))
    figure.subplots_adjust(left=.15, right=.965, top=.76, bottom=.22, wspace=.56)
    figure.text(.035, .93, "Sialic acid identity and linkage", color=ink,
                fontsize=20, weight="bold")
    figure.text(.035, .865, "Matched comparisons of SNA.V scores in the CFG v5 array",
                color="#435b55", fontsize=11)

    ypositions = list(range(len(identity) - 1, -1, -1))
    for y, row in zip(ypositions, identity):
        a, g = float(row["ac_z"]), float(row["gc_z"])
        paired.plot([a, g], [y, y], color=gray)
        paired.scatter(a, y + .045, color=ac, marker="o", s=45, zorder=3)
        paired.scatter(g, y - .045, color=gc, marker="D", s=45, zorder=3)
    paired.set_yticks(ypositions, [f'{r["ac_id"]} / {r["gc_id"]}' for r in identity])
    paired.set_ylim(-.52, len(identity) - .48)
    paired.set_xlabel("Published array score (Z)")
    paired.set_ylabel("CFG IDs (Ac / Gc)")
    paired.set_title("A   Change sialic acid identity", loc="left", color=ink, weight="bold")

    linkage_values = []
    for row in linkages:
        color = ac if row["identity"] == "Neu5Ac" else gc
        marker = "o" if row["identity"] == "Neu5Ac" else "D"
        a23, a26 = float(row["a23_z"]), float(row["a26_z"])
        linkage_values.extend((a23, a26))
        control.scatter(a23, a26, marker=marker, color=color, s=42, zorder=3)
    lower, upper = min(linkage_values) - .6, max(linkage_values) + .6
    control.plot([lower, upper], [lower, upper], color=gray, linestyle="--")
    control.set_xlim(lower, upper)
    control.set_ylim(lower, upper)
    control.set_xlabel("α2–3 score (Z)")
    control.set_ylabel("α2–6 score (Z)")
    control.set_title("B   Change linkage", loc="left", color=ink, weight="bold")
    for axis in (paired, control):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(alpha=.16)

    legend = [
        Line2D([], [], marker="o", linestyle="none", color=ac, label="Neu5Ac"),
        Line2D([], [], marker="D", linestyle="none", color=gc, label="Neu5Gc"),
    ]
    figure.legend(handles=legend, loc="lower center", ncol=2, frameon=False,
                  bbox_to_anchor=(.5, .075))
    figure.text(.035, .035, "Data adapted from Bojar et al., Table S5 (CC BY-NC 4.0).",
                color="#435b55", fontsize=9)
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=200, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--output", type=Path, default=Path("docs/sna-matched-pairs.png"))
    args = parser.parse_args()
    plot(args.results, args.output)
