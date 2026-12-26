import unittest

from docking.summarize import contrasts, pose_audit, summarize


def row(variant, ligand, score):
    return {"scenario": "primary", "model": "1", "seed": 104729,
            "variant": variant, "ligand": ligand, "best_score": score}


class DockingContrastTest(unittest.TestCase):
    def test_gc_improvement_requires_ac_control(self):
        runs = [row("WT", "NGC", -4), row("WT", "SIA", -3),
                row("N11S", "NGC", -5), row("N11S", "SIA", -5)]
        paired, = contrasts(runs)
        self.assertEqual(paired["gc_improvement"], 1)
        self.assertEqual(paired["ac_improvement"], 2)
        self.assertEqual(paired["delta_delta"], -1)
        self.assertEqual(summarize([paired])[0]["negative_runs"], 1)

    def test_reject_missing_or_duplicate_cell(self):
        with self.assertRaisesRegex(ValueError, "complete"):
            contrasts([row("WT", "NGC", -4)])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            contrasts([row("WT", "NGC", -4)] * 2)

    def test_pose_audit_excludes_hydrogens(self):
        receptor = [(res, "CA", (8, 0, 0), "C") for res in (5, 6, 7, 16, 17)]
        receptor.extend([(5, "HN", (1, 0, 0), "HD"), (11, "OG", (3, 0, 0), "OA")])
        result = pose_audit([(0, 0, 0)], receptor)
        self.assertEqual(result["site_contact_count"], 0)
        self.assertEqual(result["site_min_distance_a"], 8)
        self.assertEqual(result["res11_polar_min_distance_a"], 3)
