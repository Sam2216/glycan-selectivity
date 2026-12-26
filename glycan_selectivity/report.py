"""Generate a portable HTML report with an offline pair explorer."""

from html import escape
import json
from pathlib import Path

from .source import LECTINS

REPORT_TEMPLATE = Path(__file__).with_name("report.html")


def render(meta, scores, summary):
    primary = meta["pair_status"]["primary"]
    options = "".join(f'<option>{escape(lectin)}</option>' for lectin in LECTINS)
    sensitivity = []
    for lectin in LECTINS:
        panels = [row for row in summary if row["lectin"] == lectin]
        values = (
            f'<td>{row["median_delta_z"]:+.3f}</td>'
            if row["median_delta_z"] is not None else "<td>Missing</td>"
            for row in panels
        )
        sensitivity.append(f"<tr><th scope=\"row\">{escape(lectin)}</th>{''.join(values)}</tr>")

    return (
        REPORT_TEMPLATE.read_text(encoding="utf-8")
        .replace("{{GLYCANS}}", str(meta["glycans"]))
        .replace("{{PRIMARY}}", str(primary))
        .replace("{{EXACT}}", str(sum(meta["pair_status"].get(key, 0) for key in (
            "primary", "source-flagged", "additional-sialic-acid"
        ))))
        .replace("{{LINKAGE_PAIRS}}", str(meta["unflagged_linkage_pairs"]))
        .replace("{{LINKAGE_POSITIVE}}", str(meta["sna_linkage_positive"]))
        .replace("{{AC_LINKAGE}}", f'{meta["sna_linkage_delta_z"]["Neu5Ac"]:+.2f}')
        .replace("{{GC_LINKAGE}}", f'{meta["sna_linkage_delta_z"]["Neu5Gc"]:+.2f}')
        .replace("{{OPTIONS}}", options)
        .replace("{{SENSITIVITY}}", "".join(sensitivity))
        .replace("{{DATA}}", json.dumps(scores, separators=(",", ":")).replace("<", "\\u003c"))
    )
