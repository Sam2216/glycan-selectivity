from pathlib import Path
import unittest

from glycan_selectivity.analysis import linkage_scores, pair_audit, pair_scores, summarize
from glycan_selectivity.source import Glycan, LECTINS, read_table, verify


def glycan(chart_id, structure, score=1, flagged=False):
    return Glycan(chart_id, structure, flagged, dict.fromkeys(LECTINS, score))


class MatchingTest(unittest.TestCase):
    def test_match_changes_only_terminal_identity(self):
        audit = pair_audit([
            glycan(1, "Neu5Gca2-3Galb1-4GlcNAcb-Sp0"),
            glycan(2, "Neu5Aca2-3Galb1-4GlcNAcb-Sp8"),
            glycan(3, "Neu5Aca2-6Galb1-4GlcNAcb-Sp0"),
            glycan(4, "Neu5Aca2-3Galb1-4GlcNAcb-Sp0"),
        ])
        self.assertEqual([(4, "primary")], [(p["ac_id"], p["status"]) for p in audit])

    def test_flagged_and_multisialylated_pairs_are_auditable(self):
        items = [
            glycan(1, "Neu5Gca2-3Galb-Sp0"),
            glycan(2, "Neu5Aca2-3Galb-Sp0", flagged=True),
            glycan(3, "Neu5Gca2-8Neu5Gca2-3Galb-Sp0"),
            glycan(4, "Neu5Aca2-8Neu5Gca2-3Galb-Sp0"),
            glycan(5, "Neu5Aca2-8Neu5Aca2-3Galb-Sp0"),
        ]
        audit = pair_audit(items)
        self.assertEqual(["source-flagged", "additional-sialic-acid"],
                         [p["status"] for p in audit])
        self.assertEqual(4, audit[1]["ac_id"])

    def test_ambiguous_both_directions_and_missing_scores(self):
        items = [
            glycan(1, "Neu5Gca2-3Galb-Sp0"), glycan(2, "Neu5Gca2-3Galb-Sp0"),
            glycan(3, "Neu5Aca2-3Galb-Sp0"),
            glycan(4, "Neu5Gca2-3Galb-Sp8"),
            glycan(5, "Neu5Aca2-3Galb-Sp8"), glycan(6, "Neu5Aca2-3Galb-Sp8"),
            glycan(7, "Neu5Gca2-6Galb-Sp0", score=None),
            glycan(8, "Neu5Aca2-6Galb-Sp0"),
        ]
        audit = pair_audit(items)
        self.assertEqual(["ambiguous"] * 3 + ["primary"], [p["status"] for p in audit])
        summary = summarize(pair_scores(items, audit))[0]
        self.assertEqual((1, 0, None),
                         (summary["pairs_expected"], summary["pairs_measured"],
                          summary["median_delta_z"]))

    def test_linkage_control_keeps_identity_and_spacer(self):
        rows = linkage_scores([
            glycan(1, "Neu5Aca2-3Galb-Sp0", score=2),
            glycan(2, "Neu5Gca2-6Galb-Sp0", score=12),
            glycan(3, "Neu5Aca2-6Galb-Sp8", score=10),
            glycan(4, "Neu5Aca2-6Galb-Sp0", score=8),
        ])
        self.assertEqual(len(LECTINS), len(rows))
        self.assertEqual({(1, 4, 6)}, {(r["a23_id"], r["a26_id"], r["delta_z"]) for r in rows})

    def test_unpinned_workbook_rejected(self):
        with self.assertRaisesRegex(ValueError, "checksum"):
            verify(b"foreign workbook")

    @unittest.skipUnless(Path("data/table-s5.xlsx").exists(), "requires archived Table S5")
    def test_archived_table(self):
        items = read_table(Path("data/table-s5.xlsx"))
        audit = pair_audit(items)
        self.assertEqual([(255, 283), (260, 284), (269, 287)],
                         [(p["ac_id"], p["gc_id"]) for p in audit if p["status"] == "primary"])
        sna = [r for r in linkage_scores(items) if r["lectin"] == "SNA.V" and not r["source_flagged"]]
        self.assertEqual(11, len(sna))
        self.assertTrue(all(r["delta_z"] > 0 for r in sna))


if __name__ == "__main__":
    unittest.main()
