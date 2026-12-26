"""Find exact text matches and compute descriptive paired contrasts."""

from collections import defaultdict
from statistics import median
import re

from .source import LECTINS

TERMINAL = re.compile(r"^Neu5(Gc|Ac)([ab])(?:2-([0-9]+))?(?=[A-Z-])")
NEU = re.compile(r"Neu[0-9]", re.ASCII)


def pair_audit(glycans):
    by_structure = defaultdict(list)
    for glycan in glycans:
        by_structure[glycan.structure].append(glycan)

    audit = []
    for gc in sorted(glycans, key=lambda g: g.chart_id):
        terminal = TERMINAL.match(gc.structure)
        if not terminal or terminal[1] != "Gc":
            continue
        expected = "Neu5Ac" + gc.structure[len("Neu5Gc"):]
        matches = by_structure[expected]
        repeated_gc = len(by_structure[gc.structure]) != 1
        ac = matches[0] if len(matches) == 1 and not repeated_gc else None
        linkage = (
            f"{terminal[2]}2-{terminal[3]}"
            if terminal[3] else f"{terminal[2]}-spacer"
        )
        additional_neu = len(NEU.findall(gc.structure)) > 1
        source_flag = gc.excluded_by_source or (ac is not None and ac.excluded_by_source)
        status = "primary"
        if repeated_gc or len(matches) > 1:
            status = "ambiguous"
        elif not matches:
            status = "unmatched"
        elif source_flag:
            status = "source-flagged"
        elif additional_neu:
            status = "additional-sialic-acid"
        audit.append({
            "gc_id": gc.chart_id, "ac_id": ac.chart_id if ac else None,
            "ac_candidate_ids": "|".join(str(match.chart_id) for match in matches),
            "gc_structure": gc.structure, "expected_ac_structure": expected,
            "linkage": linkage, "additional_sialic_acid": additional_neu,
            "gc_source_flag": gc.excluded_by_source,
            "ac_source_flag": ac.excluded_by_source if ac else None,
            "status": status,
        })
    return audit


def pair_scores(glycans, audit):
    by_id = {glycan.chart_id: glycan for glycan in glycans}
    rows = []
    for pair in audit:
        if pair["ac_id"] is None:
            continue
        gc, ac = by_id[pair["gc_id"]], by_id[pair["ac_id"]]
        for lectin in LECTINS:
            a, g = ac.scores[lectin], gc.scores[lectin]
            rows.append({
                "lectin": lectin, "gc_id": gc.chart_id, "ac_id": ac.chart_id,
                "linkage": pair["linkage"], "status": pair["status"],
                "expected_ac_structure": pair["expected_ac_structure"],
                "ac_z": a, "gc_z": g,
                "delta_z": g - a if a is not None and g is not None else None,
            })
    return rows


def linkage_control(scores):
    """Compare SNA linkage while holding the LacNAc scaffold and spacer fixed."""
    scaffold = "Galb1-4GlcNAcb-Sp0"
    rows = {
        row["linkage"]: row for row in scores
        if row["lectin"] == "SNA.V" and row["status"] == "primary"
        and row["expected_ac_structure"].endswith(scaffold)
    }
    if set(rows) != {"a2-3", "a2-6"}:
        return {}
    return {
        identity: rows["a2-6"][field] - rows["a2-3"][field]
        for identity, field in (("Neu5Ac", "ac_z"), ("Neu5Gc", "gc_z"))
        if rows["a2-6"][field] is not None and rows["a2-3"][field] is not None
    }


def summarize(scores):
    summary = []
    panels = {
        "primary": {"primary"},
        "plus_additional_sialic_acid": {"primary", "additional-sialic-acid"},
        "all_exact": {"primary", "additional-sialic-acid", "source-flagged"},
    }
    for lectin in LECTINS:
        for panel, statuses in panels.items():
            selected = [
                row for row in scores if row["lectin"] == lectin and row["status"] in statuses
            ]
            deltas = [row["delta_z"] for row in selected if row["delta_z"] is not None]
            summary.append({
                "lectin": lectin, "panel": panel, "pairs_expected": len(selected),
                "pairs_measured": len(deltas),
                "median_delta_z": median(deltas) if deltas else None,
                "min_delta_z": min(deltas) if deltas else None,
                "max_delta_z": max(deltas) if deltas else None,
                "gc_higher": sum(delta > 0 for delta in deltas),
                "ac_higher": sum(delta < 0 for delta in deltas),
                "ties": sum(delta == 0 for delta in deltas),
            })
    return summary


def linkage_scores(glycans):
    """Swap α2–3 for α2–6 while keeping identity, scaffold and spacer fixed."""
    by_structure = defaultdict(list)
    for glycan in glycans:
        by_structure[glycan.structure].append(glycan)

    rows = []
    for three in sorted(glycans, key=lambda glycan: glycan.chart_id):
        terminal = TERMINAL.match(three.structure)
        if not terminal or terminal.groups()[1:] != ("a", "3"):
            continue
        if len(NEU.findall(three.structure)) != 1:
            continue
        scaffold = three.structure[terminal.end():]
        identity = "Neu5" + terminal[1]
        matches = by_structure[identity + "a2-6" + scaffold]
        if len(matches) != 1 or len(by_structure[three.structure]) != 1:
            continue
        six = matches[0]
        for lectin in LECTINS:
            low, high = three.scores[lectin], six.scores[lectin]
            rows.append({
                "lectin": lectin, "identity": identity, "scaffold_and_spacer": scaffold,
                "a23_id": three.chart_id, "a26_id": six.chart_id,
                "source_flagged": three.excluded_by_source or six.excluded_by_source,
                "a23_z": low, "a26_z": high,
                "delta_z": high - low if low is not None and high is not None else None,
            })
    return rows
