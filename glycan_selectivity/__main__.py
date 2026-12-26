"""Reproduce the analysis tables and standalone viewer."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from .analysis import linkage_control, linkage_scores, pair_audit, pair_scores, summarize
from .report import render
from .source import SOURCE_DOI, SOURCE_SHA256, download, read_table


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("data/table-s5.xlsx"))
    parser.add_argument("--download", action="store_true", help="Fetch the pinned Table S5.")
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--report", type=Path, default=Path("docs/index.html"))
    args = parser.parse_args()
    if args.download and not args.input.exists():
        download(args.input)
    try:
        glycans = read_table(args.input)
    except FileNotFoundError:
        parser.error(f"Input missing at {args.input}. Use --download or supply the original workbook.")

    audit = pair_audit(glycans)
    scores = pair_scores(glycans, audit)
    summary = summarize(scores)
    linkage = linkage_scores(glycans)
    sna = [r for r in linkage if r["lectin"] == "SNA.V" and not r["source_flagged"]]
    meta = {
        "source": SOURCE_DOI, "source_sha256": SOURCE_SHA256,
        "glycans": len(glycans),
        "source_flagged_glycans": sum(glycan.excluded_by_source for glycan in glycans),
        "candidates": len(audit), "pair_status": dict(Counter(row["status"] for row in audit)),
        "sna_linkage_delta_z": linkage_control(scores),
        "unflagged_linkage_pairs": len(sna),
        "sna_linkage_positive": sum(r["delta_z"] is not None and r["delta_z"] > 0 for r in sna),
    }
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "pair_audit.csv", audit)
    write_csv(args.output / "paired_scores.csv", scores)
    write_csv(args.output / "sensitivity.csv", summary)
    write_csv(args.output / "linkage_scores.csv", linkage)
    (args.output / "run.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(render(meta, scores, summary), encoding="utf-8")
    print(f"Analyzed {meta['glycans']} glycans. Pair audit: {meta['pair_status']}")
    print(f"Tables: {args.output}. Standalone report: {args.report}.")


if __name__ == "__main__":
    main()
