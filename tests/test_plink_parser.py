from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plink_parser import parse_plink_directory


class PlinkParserTests(unittest.TestCase):
    def test_parses_core_tables_and_filters_logistic_covariates(self) -> None:
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            (root / "AsyAllfreq.frq").write_text(
                "CHR SNP A1 A2 MAF NCHROBS\n"
                "1 rs1 C T 0.02 1300\n"
                "1 rs2 A G 0.10 1300\n",
                encoding="utf-8",
            )
            (root / "AsyAllhardy.hwe").write_text(
                "CHR SNP TEST A1 A2 GENO O(HET) E(HET) P\n"
                "1 rs1 ALL C T 0/26/624 0.040 0.039 0.92\n"
                "1 rs1 AFF C T 0/10/200 0.047 0.039 0.11\n"
                "1 rs2 ALL A G 2/40/608 0.062 0.180 0.03\n",
                encoding="utf-8",
            )
            (root / "AsyAll.ped").write_text(
                "F1 I1 0 0 1 1 CT AG\n"
                "F2 I2 0 0 2 1 TT GG\n",
                encoding="utf-8",
            )
            (root / "AsyAllassoc.assoc").write_text(
                "CHR SNP BP A1 F_A F_U A2 CHISQ P OR\n"
                "1 rs1 10 C 0.2 0.1 T 4.1 0.042 1.70\n"
                "1 rs2 20 A 0.2 0.1 G 0.5 0.480 0.88\n",
                encoding="utf-8",
            )
            (root / "AsyAlllogsex").write_text(
                "CHR SNP BP A1 TEST NMISS OR L95 U95 STAT P\n"
                "1 rs1 10 C ADD 650 1.50 1.01 2.20 4.0 0.045\n"
                "1 rs1 10 C SEX 650 0.80 0.50 1.10 1.1 0.300\n",
                encoding="utf-8",
            )

            result = parse_plink_directory(root, ["AsyAll"])

        table2_rs1 = result["table2"]["rows"][0]
        self.assertEqual(table2_rs1["minorHom"]["display"], "0.000")
        self.assertEqual(table2_rs1["heterozygote"]["display"], "0.040")
        self.assertEqual(table2_rs1["majorHom"]["display"], "0.960")

        table3_rs1 = result["table3"]["rows"][0]["groups"]["AsyAll"]
        self.assertEqual(table3_rs1["genotypes"]["heterozygote"]["display"], "1 (50.0)")
        self.assertTrue(table3_rs1["assoc"]["p"]["sig"])

        table4_rs1 = result["table4"]["rows"][0]["groups"]["AsyAll"]["sex"]["ADD"]
        self.assertEqual(table4_rs1["display"], "1.50 (1.01-2.20); p=0.045")
        self.assertTrue(table4_rs1["sig"])

        table4_rs1_rec = result["table4"]["rows"][0]["groups"]["AsyAll"]["sex"]["REC"]
        self.assertEqual(table4_rs1_rec["status"], "na")


if __name__ == "__main__":
    unittest.main()
