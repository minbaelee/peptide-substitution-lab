"""웹에서 사용하는 분석 경로를 임시 폴더에서 검사한다."""
import csv
import io
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

DIST = Path(__file__).resolve().parent / "dist"
sys.path.insert(0, str(DIST))
from web_bridge import run_lab


class InputReferenceTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(directory.name)

    def run_fasta(self, text):
        data = json.loads(run_lab(text))
        self.assertEqual(list(csv.DictReader(io.StringIO(data["csv"]))), data["rows"])
        return data

    def test_assignment_example(self):
        data = self.run_fasta((DIST / "peptides.fasta").read_text())
        self.assertEqual([r["status"] for r in data["rows"]], ["ok"] * 5)
        self.assertEqual([m["position"] for m in data["changes"].values()], [2, 4, 3, 7])
        self.assertAlmostEqual(float(data["rows"][1]["charge_pH7"]), -2.1983827283)

    def test_custom_first_id_and_independent_variants(self):
        data = self.run_fasta(">mine\nga stK\n>one\nGALTK\n>two\nGAETK\n")
        base, leucine, glutamate = data["rows"]
        self.assertEqual(data["reference_no"], "1")
        self.assertEqual(data["changes"], {"2": {"position": 3, "old": "S", "new": "L"},
                                          "3": {"position": 3, "old": "S", "new": "E"}})
        self.assertEqual(base["charge_pH7"], leucine["charge_pH7"])
        # Kyte–Doolittle의 S=-0.8, L=3.8, E=-3.5로 별도 계산한다.
        self.assertAlmostEqual(float(leucine["gravy"]) - float(base["gravy"]), (3.8 + 0.8) / 5)
        self.assertAlmostEqual(float(glutamate["gravy"]) - float(base["gravy"]), (-3.5 + 0.8) / 5)

    def test_explicit_reference_after_variant(self):
        data = self.run_fasta(">any_name\nY\n>reference\nF\n")
        self.assertEqual(data["reference_no"], "2")
        self.assertEqual(data["changes"]["1"], {"position": 1, "old": "F", "new": "Y"})

    def test_invalid_rows_have_no_metrics(self):
        data = self.run_fasta(">base\nACD\n>same\nACD\n>short\nAC\n>two\nYYD\n"
                              ">bad\nA?D\n>base\nACE\n>\nADD\n>empty\n>unicode\nAßD\n")
        expected = ["ok", "identical_to_reference", "length_mismatch", "not_single_substitution",
                    "invalid_character", "duplicate_id", "empty_id", "empty_sequence", "invalid_character"]
        self.assertEqual([r["status"] for r in data["rows"]], expected)
        self.assertFalse(data["changes"])
        self.assertTrue(all(not r["charge_pH7"] and not r["gravy"] for r in data["rows"][1:]))

    def test_invalid_reference_does_not_compare_other_rows(self):
        data = self.run_fasta(">a\nGAG\n>reference\nG?G\n")
        self.assertEqual([r["status"] for r in data["rows"]], ["invalid_reference", "invalid_character"])
        self.assertFalse(data["changes"])

    def test_single_record_and_longer_sequence(self):
        seq = "ACDEFGHIKLMNPQRSTVWY"
        data = self.run_fasta(">my_reference\n" + seq + "\n")
        self.assertEqual(data["rows"][0]["status"], "ok")
        self.assertFalse(data["changes"])
        data = self.run_fasta(">my_reference\n" + seq + "\n>end\n" + seq[:-1] + "A\n")
        self.assertEqual(data["changes"]["2"], {"position": 20, "old": "Y", "new": "A"})


    def test_multiple_sites_and_matched_composition(self):
        data = json.loads(run_lab(">trpzip1\nSWTWEGNKWTWK\n>trpzip2\nSWTWENGKWTWK", multiple=True))
        self.assertEqual(data["changes"]["2"], [{"position": 6, "old": "G", "new": "N"},
                                               {"position": 7, "old": "N", "new": "G"}])
        for metric in ("gravy", "charge_pH7"):
            self.assertAlmostEqual(float(data["rows"][0][metric]), float(data["rows"][1][metric]))
        self.assertAlmostEqual(float(data["rows"][1]["gravy"]), -1.75)

    def test_multiple_sites_in_unrelated_fasta(self):
        data = json.loads(run_lab(">mine\nACDEF\n>other\nVCDEK\n>short\nACD\n>bad\nAXDEF", multiple=True))
        self.assertEqual([r["status"] for r in data["rows"]], ["ok", "ok", "length_mismatch", "invalid_character"])
        self.assertEqual([x["position"] for x in data["changes"]["2"]], [1, 5])


if __name__ == "__main__":
    unittest.main()
