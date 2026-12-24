"""Comprehensive unit, biophysical accuracy, and edge-case test suite for Hasan Primer Studio."""

from __future__ import annotations

import json
import pathlib
import subprocess
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import hasan_primer_studio as hps  # noqa: E402


GAPDH_EXON = (
    "ATGGGGAAGGTGAAGGTCGGAGTCAACGGATTTGGTCGTATTGGGCGCCTGGTCACCAGGGCTGCTTTTAACTCTGGTAA"
    "AGTGGATATTGTTGCCATCAATGACCCCTTCATTGACCTCAACTACATGGTTTACATGTTCCAATATGATTCCACCCATG"
    "GCAAATTCCATGGCACCGTCAAGGCTGAGAACGGGAAGCTTGTCATCAATGGAAATCCCATCACCATCTTCCAGGAGCGA"
    "GATCCCTCCAAAATCAAGTGGGGCGATGCTGGCGCTGAGTACGTCGTGGAGTCCACTGGCGTCTTCACCACCATGGAGAA"
    "GGCTGGGGCTCATTTGCAGGGGGGAGCCAAAAGGGTCATCATCTCTGCCCCCTCTGCTGATGCCCCCATGTTCGTCATGG"
    "GTGTGAACCATGAGAAGTATGACAACAGCCTCAAGATCATCAGCAATGCCTCCTGCACCACCAACTGCTTAGCACCCCTG"
    "GCCAAGGTCATCCATGACAACTTTGGTATCGTGGAAGGACTCATGACCACAGTCCATGCCATCACTGCCACCCAGAAGAC"
    "TGTGGATGGCCCCTCCGGGAAACTGTGGCGTGATGGCCGCGGGGCTCTCCAGAACATCATCCCTGCCTCTACTGGCGCTG"
    "CCAAGGCTGTGGGCAAGGTCATCCCTGAGCTGAACGGGAAGCTCACTGGCATGGCCTTCCGTGTCCCCACTGCCAACGTG"
    "TCAGTGGTGGACCTGACCTGCCGTCTAGAAAAACCTGCCAAATATGATGACATCAAGAAGGTGGTGAAGCAGGCGTCGGA"
)


class TestThermodynamics(unittest.TestCase):
    def test_santalucia_1m_and_symmetry(self):
        # Palindromic self-complementary sequence must apply symmetry dS = -1.4 and x = 1
        pal = hps.calc_tm("GCGATCGC", oligo_nm=1000.0, na_mm=1000.0, mg_mm=0.0, dntp_mm=0.0)
        non_pal = hps.calc_tm("GCGATCCG", oligo_nm=1000.0, na_mm=1000.0, mg_mm=0.0, dntp_mm=0.0)
        self.assertTrue(pal["self_complementary"])
        self.assertFalse(non_pal["self_complementary"])
        self.assertGreater(pal["nn_1m_c"], 20.0)
        self.assertNotAlmostEqual(pal["nn_1m_c"], non_pal["nn_1m_c"], places=2)

    def test_owczarzy_three_regimes_and_chelation(self):
        seq = "CAGGAGCGAGATCCCTCCAA"
        # Regime 1: monovalent only (R = 0)
        r1 = hps.calc_tm(seq, oligo_nm=250.0, na_mm=50.0, mg_mm=0.0, dntp_mm=0.0)
        self.assertIn("2004", r1["regime"])
        self.assertEqual(r1["free_mg_mm"], 0.0)

        # Regime 2: mixed monovalent + Mg2+ (50 mM Na+, 1.5 mM Mg2+, 0.6 mM dNTP -> free Mg 0.9 mM, R ~ 0.60)
        r2 = hps.calc_tm(seq, oligo_nm=50.0, na_mm=50.0, mg_mm=1.5, dntp_mm=0.6)
        self.assertIn("Mixed", r2["regime"])
        self.assertAlmostEqual(r2["free_mg_mm"], 0.9, places=6)
        self.assertGreater(r2["owczarzy_R"], 0.22)
        self.assertLess(r2["owczarzy_R"], 6.0)
        # Mg2+ stabilizes DNA duplex -> higher Tm than zero-Mg2+ at comparable salt
        self.assertGreater(r2["nn_c"], r1["nn_c"])

        # Regime 3: Mg2+ dominated (5 mM Na+, 5 mM Mg2+ -> R = sqrt(0.005)/0.005 = 14.14 >= 6.0)
        r3 = hps.calc_tm(seq, oligo_nm=200.0, na_mm=5.0, mg_mm=5.0, dntp_mm=0.0)
        self.assertIn("Mg2+-Dominated", r3["regime"])
        self.assertGreaterEqual(r3["owczarzy_R"], 6.0)

        # Complete dNTP chelation: dNTP >= Mg -> free Mg = 0 -> falls back to monovalent
        r_chel = hps.calc_tm(seq, oligo_nm=250.0, na_mm=50.0, mg_mm=1.0, dntp_mm=1.2)
        self.assertEqual(r_chel["free_mg_mm"], 0.0)
        self.assertAlmostEqual(r_chel["nn_c"], r1["nn_c"], places=9)

    def test_dmso_correction(self):
        seq = "CAGGAGCGAGATCCCTCCAA"
        t0 = hps.calc_tm(seq, dmso_pct=0.0)["nn_c"]
        t5 = hps.calc_tm(seq, dmso_pct=5.0)["nn_c"]
        self.assertAlmostEqual(t0 - t5, 3.0, places=9)

    def test_condition_harmonizer_spread(self):
        rows = hps.harmonize_conditions("GAGTCAACGGATTTGGTCGT")
        self.assertEqual(len(rows), 5)
        tms = {r["preset_id"]: r["nn_c"] for r in rows}
        # Q5 (500 nM, 2 mM Mg2+) must have significantly higher Tm than IDT default (250 nM, 0 mM Mg2+)
        self.assertGreater(tms["q5"] - tms["idt"], 4.0)

    def test_degenerate_iupac_range(self):
        res = hps.calc_degenerate_tm("ATGRYTGGCCAAWTTGG", oligo_nm=200.0, na_mm=50.0, mg_mm=1.5, dntp_mm=0.2)
        self.assertTrue(res["is_degenerate"])
        self.assertEqual(res["degeneracy"], 8)
        self.assertLess(res["tm_min"], res["tm_mean"])
        self.assertLess(res["tm_mean"], res["tm_max"])

    def test_physical_properties(self):
        props = hps.oligo_physical_props("ACGTACGTACGTACGTACGT")
        self.assertGreater(props["mw_da"], 5800.0)
        self.assertLess(props["mw_da"], 6400.0)
        self.assertGreater(props["eps260"], 150000.0)
        self.assertGreater(props["nmol_per_od"], 3.0)


class TestSecondaryStructures(unittest.TestCase):
    def test_hairpin_detection(self):
        # Strong 6-bp GC stem with 4-nt loop
        hp = hps.calc_hairpin("AAAGGCGCCTTTTGGCGCCAAA")
        self.assertTrue(hp["found"])
        self.assertLess(hp["dg_kcal"], -3.5)
        self.assertGreaterEqual(hp["stem_len"], 6)

        # Unstructured sequence should have no strong hairpin
        clean = hps.calc_hairpin("ATGAAACCCAAACCCAAA")
        self.assertGreater(clean["dg_kcal"], -2.0)

    def test_dimer_and_3prime_extension_flag(self):
        # Two oligos with 8-bp 3'-end complementarity
        d = hps.calc_dimer("AAAAAAAAAAAAAAAAAGCGCGCGC", "TTTTTTTTTTTTTTTTTGCGCGCGC")
        self.assertLess(d["dg_kcal"], -8.0)
        self.assertTrue(d["touches_3prime"])
        self.assertEqual(d["risk"], "critical")


class TestVariantDropoutAndRedesign(unittest.TestCase):
    def test_3prime_variant_heavier_than_5prime(self):
        v_near = hps.parse_variants("120 A>C 0.10 AFR=0.25,NFE=0.02")
        v_far = hps.parse_variants("101 A>C 0.10 AFR=0.25,NFE=0.02")
        r_near = hps.score_primer_variants(101, 120, "+", v_near)
        r_far = hps.score_primer_variants(101, 120, "+", v_far)
        self.assertGreater(r_near["dropout_grpmax"], r_far["dropout_grpmax"] * 5.0)
        self.assertEqual(r_near["worst_ancestry"], "AFR")

    def test_variant_aware_redesign_reduces_dropout(self):
        # First find baseline top pair on GAPDH without variants, then place high-AF SNPs right on its 3' ends!
        base = hps.design_primers(GAPDH_EXON, task="standard_pcr", avoid_variants=False, top_n=1)
        self.assertTrue(base["ok"])
        p0 = base["pairs"][0]
        snp_text = (
            f"{p0['f_end']} G>C 0.12 AFR=0.28,NFE=0.05\n"
            f"{p0['r_start']} C>G 0.10 EAS=0.22,NFE=0.03\n"
        )
        redesigned = hps.design_primers(
            GAPDH_EXON, task="standard_pcr", variants_text=snp_text, avoid_variants=True, top_n=3
        )
        self.assertTrue(redesigned["ok"])
        cmp = redesigned["redesign_comparison"]
        self.assertIsNotNone(cmp)
        self.assertGreater(cmp["baseline_dropout_grpmax"], 0.20)
        self.assertLess(cmp["redesigned_dropout_grpmax"], cmp["baseline_dropout_grpmax"])
        self.assertGreater(cmp["risk_reduction_pct"], 80.0)


class TestSpecificityAndModes(unittest.TestCase):
    def test_thermodynamic_specificity_detects_paralog(self):
        res = hps.design_primers(GAPDH_EXON, task="qpcr_sybr", top_n=1)
        self.assertTrue(res["ok"])
        p0 = res["pairs"][0]
        # Construct a synthetic pseudogene containing a 1-mismatch copy of the amplicon
        amp = list(p0["amplicon_seq"])
        amp[len(amp) // 2] = "T" if amp[len(amp) // 2] != "T" else "A"
        bg = ">GAPDH_pseudogene\n" + "ACGT" * 20 + "".join(amp) + "TGCA" * 20
        spec = hps.scan_thermodynamic_specificity(
            p0["forward"]["sequence_core"],
            p0["reverse"]["sequence_core"],
            GAPDH_EXON,
            background_records=hps.parse_fasta_multi(bg),
            intended_start=p0["f_start"],
            intended_end=p0["r_end"],
        )
        self.assertTrue(spec["intended_found"])
        self.assertGreaterEqual(len(spec["off_target_amplicons"]), 1)
        self.assertEqual(spec["off_target_amplicons"][0]["record"], "GAPDH_pseudogene")

    def test_qpcr_probe_and_crispr_and_cloning_tails(self):
        qp = hps.design_primers(GAPDH_EXON, task="qpcr_probe", top_n=1)
        self.assertTrue(qp["ok"])
        self.assertIsNotNone(qp["pairs"][0]["probe"])
        self.assertFalse(qp["pairs"][0]["probe"]["sequence"].startswith("G"))

        cr = hps.design_primers(GAPDH_EXON, task="crispr", crispr_cut=360, top_n=1)
        self.assertTrue(cr["ok"])
        cinfo = cr["pairs"][0]["crispr"]
        self.assertIsNotNone(cinfo)
        self.assertEqual(cinfo["t7e1_frag_left_bp"] + cinfo["t7e1_frag_right_bp"], cinfo["wt_band_bp"])

        cl = hps.design_primers(GAPDH_EXON, task="cloning", tail_f="CGGAATTC", tail_r="CGGGATCC", top_n=1)
        self.assertTrue(cl["ok"])
        f = cl["pairs"][0]["forward"]
        self.assertTrue(f["sequence_full"].startswith("CGGAATTC"))
        self.assertGreater(f["tm_full"]["nn_c"], f["tm"]["nn_c"])

    def test_edge_cases_and_cli(self):
        short = hps.design_primers("ATGCGTACGTA", task="standard_pcr")
        self.assertFalse(short["ok"])
        self.assertIn("shorter", short["error"])

        empty_tm = hps.calc_tm("")
        self.assertEqual(empty_tm["nn_c"], 0.0)

        out = subprocess.check_output(
            [sys.executable, str(ROOT / "hasan_primer_studio.py"), "harmonize", "CAGGAGCGAGATCCCTCCAA", "--json"],
            text=True,
        )
        parsed = json.loads(out)
        self.assertEqual(len(parsed), 5)


if __name__ == "__main__":
    unittest.main()
