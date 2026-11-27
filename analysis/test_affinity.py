import json
import math
import unittest
from pathlib import Path

from affinity_analysis import analyze_affinities, distance_summary, spearman
from peptide_tools import analyze_peptide


class AffinityTest(unittest.TestCase):
    def test_published_measurements(self):
        result = analyze_affinities(Path(__file__).with_name("affinity_example.csv").read_text())
        self.assertEqual((result["reference_id"], result["n"]), ("HFFTRF", 290))
        self.assertAlmostEqual(result["rho_gravy"], -0.1761643884262111)
        self.assertAlmostEqual(result["rho_charge"], 0.27785112515747573)
        by_id = {row["sequence_id"]: row for row in result["rows"]}
        self.assertEqual(by_id["HFFTRL"]["differences"], 1)
        self.assertEqual(by_id["AFDTYL"]["differences"], 4)
        self.assertAlmostEqual(by_id["HFFTRL"]["kd_ratio"], 39.900249 / 13.082726)
        self.assertAlmostEqual(by_id["AFDTYL"]["kd_ratio"], 14.295248 / 13.082726)
        grouped = distance_summary(result["rows"])
        self.assertEqual(grouped["n_pairs"], 290 * 289 // 2)
        self.assertEqual([g["pairs"] for g in grouped["groups"]], [1194, 4961, 11034, 13619, 8780, 2317])
        self.assertEqual([round(g["median_fold"], 2) for g in grouped["groups"]], [1.79, 2.13, 2.39, 2.52, 2.70, 2.77])

    def test_custom_csv_and_reference(self):
        data = '\ufeffsequence_id,sequence,kd_uM,target\r\nb,al,8,X\r\nreference,AA,2,X\r\nc,AAA,4,X\r\n'
        out = analyze_affinities(data)
        self.assertEqual(out["reference_id"], "reference")
        self.assertEqual([r["differences"] for r in out["rows"]], [1, 0, None])
        self.assertEqual([r["kd_ratio"] for r in out["rows"]], [4, 1, 2])
        other = analyze_affinities(data, "b")
        self.assertEqual(other["rows"][1]["kd_ratio"], 0.25)
        self.assertEqual(distance_summary(out["rows"]),distance_summary(other["rows"]))
        self.assertEqual(distance_summary(out["rows"])["groups"], [{"differences": 1,"pairs": 1,"median_fold": 4}])

    def test_ties_and_constant(self):
        self.assertAlmostEqual(spearman([1, 1, 3], [1, 2, 3]), math.sqrt(3) / 2)
        self.assertIsNone(spearman([1, 1], [2, 3]))
        out = analyze_affinities("sequence_id,sequence,kd_uM\na,AK,2")
        self.assertIsNone(out["rho_gravy"])
        self.assertFalse(distance_summary(out["rows"])["available"])

    def test_validation(self):
        for records in ("a,AA,0", "a,AX,1", "a,AA,inf", "a,AA,NaN", "a,AA,1\na,AL,2", "a,AA"):
            with self.subTest(records=records), self.assertRaises(ValueError):
                analyze_affinities("sequence_id,sequence,kd_uM\n" + records)
        for field in ("target", "condition"):
            with self.assertRaises(ValueError):
                analyze_affinities(f"sequence_id,sequence,kd_uM,{field}\na,AA,1,X\nb,AL,2,Y")
        with self.assertRaises(ValueError):
            analyze_affinities("sequence_id,sequence,kd_uM\na,AA,1", "unknown")

    def test_distance_median_in_linear_units_and_large_inputs(self):
        data = "sequence_id,sequence,kd_uM\na,AA,1\nb,AK,4\nc,KL,16"
        out = analyze_affinities(data)
        self.assertAlmostEqual(distance_summary(out["rows"])["groups"][-1]["median_fold"], 10)
        large = out["rows"] * 200
        self.assertFalse(distance_summary(large)["available"])
        extreme = analyze_affinities("sequence_id,sequence,kd_uM\na,AA,1e-300\nb,AK,1e300")
        json.dumps([extreme, distance_summary(extreme["rows"])], allow_nan=False)

    def test_folding_example(self):
        a, b = [analyze_peptide("p", seq) for seq in ("SWTWEGNKWTWK", "SWTWENGKWTWK")]
        self.assertEqual((a["gravy"], b["gravy"]), (-1.75, -1.75))
        self.assertEqual(a["charge_pH7"], b["charge_pH7"])


if __name__ == "__main__":
    unittest.main()
