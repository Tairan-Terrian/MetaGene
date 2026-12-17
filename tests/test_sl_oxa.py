"""In-memory checks for matched-dose and baseline single-gene evidence."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from oxa_sl_evidence import drug_screens


CFG = dict(min_control_count=30, min_guides=2, drug_lfc=.5, guide_fraction=.75,
           baseline_floor=-1.)


def tables(rows):
    """Rows contain gene, T0, T20, RKO drug, SW620 low and high dose counts."""
    frame = pd.DataFrame(rows, columns=["Gene", "T0", "T20", "OXAL", "OXAL038", "OXAL050"])
    frame["sgRNA"] = range(len(rows))
    return frame.drop(columns=["OXAL038", "OXAL050"]), frame.drop(columns="OXAL")


CONTROL = ("Non-Targeting", 63, 63, 63, 63, 63)


def evaluate(rows, genes):
    with patch("oxa_sl_evidence.pd.read_csv", side_effect=tables(rows)):
        return drug_screens(Path("."), genes, CFG)


class OxaliplatinTests(unittest.TestCase):
    def test_direction_and_missing_genes(self):
        rows = [CONTROL, ("down", 63, 63, 31, 31, 31),
                ("up", 63, 63, 127, 127, 127), ("mixed", 63, 63, 31, 127, 31),
                ("partial", 63, 63, 31, 63, 31)] * 2
        genes = ["down", "up", "mixed", "partial", "missing"]
        result = evaluate(rows, genes)
        self.assertEqual(result.index.tolist(), genes)
        self.assertEqual(result.screen_status.tolist(),
                         ["depleted", "enriched", "discordant", "inconclusive", "incomplete"])
        self.assertEqual(result.at["missing", "rko_n"], 0)
        self.assertTrue(pd.isna(result.at["missing", "rko_lfc"]))
        self.assertTrue(pd.isna(result.at["missing", "sw038_depleted_fraction"]))
        self.assertEqual(result.at["down", "rko_lfc"], -1.)
        self.assertEqual(result.at["up", "sw050_enriched_fraction"], 1.)

    def test_control_centering_and_guides(self):
        # Drug control ratio 2, untreated control ratio 1/2. One outlier control.
        controls = [("Non-Targeting", 127, 63, 127, 127, 127)] * 2 + [CONTROL]
        rows = controls + [("A", 127, 63, 63, 63, 63)] * 3 + [("A", 127, 63, 255, 255, 255)]
        rows += [("B", 127, 63, 63, 63, 63)] * 2 + [("B", 127, 63, 255, 255, 255)]
        result = evaluate(rows, ["A", "B"])
        self.assertEqual(result.at["A", "sw_baseline_lfc"], 0.)
        self.assertEqual(result.at["A", "rko_lfc"], -1.)
        self.assertEqual(result.at["A", "sw038_depleted_fraction"], .75)
        self.assertEqual(result.at["A", "screen_status"], "depleted")
        self.assertEqual(result.at["B", "screen_status"], "inconclusive")

    def test_untreated_floor_and_asymmetric_filters(self):
        rows = [CONTROL, ("floor", 63, 31, 15, 15, 15), ("low", 63, 0, 0, 0, 0)] * 2
        rows += [("A", 30, 30, 0, 0, 0), ("A", 29, 30, 0, 0, 0), ("A", 30, 29, 0, 0, 0)]
        result = evaluate(rows, ["floor", "low", "A"])
        self.assertEqual(result.screen_status.tolist(), ["baseline_depleted", "baseline_depleted",
                                                       "incomplete"])
        self.assertEqual(result.at["floor", "rko_status"], "depleted")
        self.assertEqual(result.at["low", "sw038_n"], 0)
        self.assertEqual(result.at["A", "rko_n"], 1)
        self.assertEqual(result.at["A", "rko_baseline_n"], 2)
        self.assertEqual(result.at["A", "rko_status"], "incomplete")

    def test_no_eligible_controls_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "no eligible"):
            evaluate([("A", 63, 63, 31, 31, 31)], ["A"])


if __name__ == "__main__":
    unittest.main()
