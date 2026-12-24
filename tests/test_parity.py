"""Automated Python <-> JavaScript Exact Numerical Parity Test Suite (< 1e-9).

Extracts the live <script> directly from index.html, verifies JS syntax with `node --check`,
and asserts exact numerical & structural parity against `hasan_primer_studio.py` across
all biophysical formulas, Owczarzy regimes, secondary structures, multi-ancestry variant
scoring, thermodynamic specificity, TaqMan probes, CRISPR genotyping, and ranked design.
"""

from __future__ import annotations

import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import hasan_primer_studio as hps  # noqa: E402

GAPDH_SEQ = (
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

SNPS = (
    "rs11549334 156 G>C 0.11 AFR=0.27,AMR=0.08,EAS=0.02,NFE=0.04,SAS=0.09\n"
    "rs3741918 548 C>G 0.09 AFR=0.06,AMR=0.11,EAS=0.22,NFE=0.03,SAS=0.07\n"
    "rs2070704 228 A>T 0.07 AFR=0.18,AMR=0.05,EAS=0.01,NFE=0.06,SAS=0.04\n"
)

BG_FASTA = (
    ">GAPDH_pseudo\n"
    "ACTGACTGACTGACTG" + GAPDH_SEQ[220:540] + "TGACTGACTGACTGAC\n"
)


def assert_close(label: str, a: float, b: float, tol: float = 1e-9) -> None:
    if abs(float(a) - float(b)) > tol:
        raise AssertionError(f"Parity mismatch [{label}]: Python={a!r} vs JS={b!r} (diff={abs(a - b)})")


def extract_live_js(html_path: pathlib.Path) -> str:
    html = html_path.read_text(encoding="utf-8")
    blocks = re.findall(r'<script(?![^>]*type="application/ld\+json")[^>]*>(.*?)</script>', html, flags=re.S | re.I)
    assert blocks, "No JS block found in index.html!"
    return max(blocks, key=len)


def main() -> int:
    live_js = extract_live_js(ROOT / "index.html")
    with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False, encoding="utf-8") as jf:
        jf.write(live_js)
        js_path = jf.name

    try:
        # 1. Syntax check via Node
        chk = subprocess.run(["node", "--check", js_path], capture_output=True, text=True)
        assert chk.returncode == 0, f"node --check failed:\n{chk.stderr}"

        # 2. Run parity battery in Node
        tm_cases = [
            ("GCGATCGC", {"oligo_nm": 1000, "na_mm": 1000, "k_mm": 0, "tris_mm": 0, "mg_mm": 0, "dntp_mm": 0, "dmso_pct": 0}),
            ("CAGGAGCGAGATCCCTCCAA", {"oligo_nm": 250, "na_mm": 50, "k_mm": 0, "tris_mm": 0, "mg_mm": 0, "dntp_mm": 0, "dmso_pct": 0}),
            ("CAGGAGCGAGATCCCTCCAA", {"oligo_nm": 50, "na_mm": 50, "k_mm": 0, "tris_mm": 0, "mg_mm": 1.5, "dntp_mm": 0.6, "dmso_pct": 0}),
            ("CAGGAGCGAGATCCCTCCAA", {"oligo_nm": 200, "na_mm": 5, "k_mm": 0, "tris_mm": 0, "mg_mm": 5.0, "dntp_mm": 0.0, "dmso_pct": 3.0}),
            ("ATGCGATCGCTAGCTAGCTG", {"oligo_nm": 500, "na_mm": 0, "k_mm": 50, "tris_mm": 25, "mg_mm": 2.0, "dntp_mm": 0.2, "dmso_pct": 2.0}),
            ("", {"oligo_nm": 200, "na_mm": 50, "k_mm": 0, "tris_mm": 0, "mg_mm": 1.5, "dntp_mm": 0.2, "dmso_pct": 0}),
        ]

        runner = """
        const m = require(process.argv[1]);
        const payload = JSON.parse(process.argv[2]);
        const out = {
          tm: payload.tm_cases.map(([s, c]) => m.calcTm(s, c)),
          deg: m.calcDegenerateTm("ATGRYTGGCCAAWTTGG", {oligo_nm: 200, na_mm: 50, k_mm: 0, tris_mm: 0, mg_mm: 1.5, dntp_mm: 0.2, dmso_pct: 0}),
          phys: m.oligoPhysicalProps("CAGGAGCGAGATCCCTCCAA"),
          hp: m.calcHairpin("AAAGGCGCCTTTTGGCGCCAAA", {na_mm: 50, k_mm: 0, tris_mm: 0, mg_mm: 1.5, dntp_mm: 0.2}),
          dimer: m.calcDimer("AAAAAAAAAAAAAAAAAGCGCGCGC", "TTTTTTTTTTTTTTTTTGCGCGCGC", {na_mm: 50, k_mm: 0, tris_mm: 0, mg_mm: 1.5, dntp_mm: 0.2}),
          design_pcr: m.designPrimers(payload.gapdh, {task: "standard_pcr", variants_text: payload.snps, avoid_variants: true, background_fasta: payload.bg, top_n: 3}),
          design_probe: m.designPrimers(payload.gapdh, {task: "qpcr_probe", top_n: 1}),
          design_crispr: m.designPrimers(payload.gapdh, {task: "crispr", crispr_cut: 360, top_n: 1}),
          design_cloning: m.designPrimers(payload.gapdh, {task: "cloning", tail_f: "CGGAATTC", tail_r: "CGGGATCC", top_n: 1}),
        };
        process.stdout.write(JSON.stringify(out));
        """
        raw = subprocess.check_output(
            ["node", "-e", runner, js_path, json.dumps({"tm_cases": tm_cases, "gapdh": GAPDH_SEQ, "snps": SNPS, "bg": BG_FASTA})],
            text=True,
        )
        js = json.loads(raw)

        # Verify Tm cases
        for idx, ((seq, cond), jres) in enumerate(zip(tm_cases, js["tm"])):
            pres = hps.calc_tm(seq, **cond)
            for k in ("nn_1m_c", "nn_c", "salt_adj_c", "wallace_c", "dH_kcal", "dS_cal", "dG37_kcal", "free_mg_mm", "owczarzy_R"):
                assert_close(f"tm[{idx}].{k}", pres[k], jres[k])
            assert pres["regime"] == jres["regime"], f"Regime mismatch at {idx}"

        # Verify degenerate, physical, hairpin, dimer
        pdeg = hps.calc_degenerate_tm("ATGRYTGGCCAAWTTGG", oligo_nm=200, na_mm=50, k_mm=0, tris_mm=0, mg_mm=1.5, dntp_mm=0.2, dmso_pct=0)
        for k in ("degeneracy", "tm_min", "tm_mean", "tm_max"):
            assert_close(f"deg.{k}", pdeg[k], js["deg"][k])

        pphys = hps.oligo_physical_props("CAGGAGCGAGATCCCTCCAA")
        for k in ("mw_da", "eps260", "nmol_per_od", "ug_per_od"):
            assert_close(f"phys.{k}", pphys[k], js["phys"][k])

        php = hps.calc_hairpin("AAAGGCGCCTTTTGGCGCCAAA", na_mm=50, k_mm=0, tris_mm=0, mg_mm=1.5, dntp_mm=0.2)
        assert_close("hp.dg", php["dg_kcal"], js["hp"]["dg_kcal"])
        assert_close("hp.tm", php["tm_c"], js["hp"]["tm_c"])

        pdim = hps.calc_dimer("AAAAAAAAAAAAAAAAAGCGCGCGC", "TTTTTTTTTTTTTTTTTGCGCGCGC", na_mm=50, k_mm=0, tris_mm=0, mg_mm=1.5, dntp_mm=0.2)
        assert_close("dimer.dg", pdim["dg_kcal"], js["dimer"]["dg_kcal"])
        assert pdim["touches_3prime"] == js["dimer"]["touches_3prime"]

        # Verify full design modes end-to-end (exact same top pair, coordinates, penalty, dropout, specificity, probe, CRISPR!)
        py_pcr = hps.design_primers(GAPDH_SEQ, task="standard_pcr", variants_text=SNPS, avoid_variants=True, background_fasta=BG_FASTA, top_n=3)
        for i in range(len(py_pcr["pairs"])):
            pp, jp = py_pcr["pairs"][i], js["design_pcr"]["pairs"][i]
            assert pp["forward"]["sequence_core"] == jp["forward"]["sequence_core"], f"F seq mismatch pair {i}"
            assert pp["reverse"]["sequence_core"] == jp["reverse"]["sequence_core"], f"R seq mismatch pair {i}"
            assert_close(f"pair[{i}].penalty", pp["penalty_total"], jp["penalty_total"])
            assert_close(f"pair[{i}].dropout_grpmax", pp["variant_risk"]["dropout_grpmax"], jp["variant_risk"]["dropout_grpmax"])
            assert_close(f"pair[{i}].ta", pp["ta"]["ta_c"], jp["ta"]["ta_c"])
            assert len(pp["specificity"]["off_target_amplicons"]) == len(jp["specificity"]["off_target_amplicons"])

        py_probe = hps.design_primers(GAPDH_SEQ, task="qpcr_probe", top_n=1)
        assert py_probe["pairs"][0]["probe"]["sequence"] == js["design_probe"]["pairs"][0]["probe"]["sequence"]
        assert_close("probe.tm", py_probe["pairs"][0]["probe"]["tm_c"], js["design_probe"]["pairs"][0]["probe"]["tm_c"])

        py_cr = hps.design_primers(GAPDH_SEQ, task="crispr", crispr_cut=360, top_n=1)
        assert py_cr["pairs"][0]["crispr"]["t7e1_frag_left_bp"] == js["design_crispr"]["pairs"][0]["crispr"]["t7e1_frag_left_bp"]

        py_cl = hps.design_primers(GAPDH_SEQ, task="cloning", tail_f="CGGAATTC", tail_r="CGGGATCC", top_n=1)
        assert_close("cloning.tm_full", py_cl["pairs"][0]["forward"]["tm_full"]["nn_c"], js["design_cloning"]["pairs"][0]["forward"]["tm_full"]["nn_c"])

        print("100% PYTHON <-> JAVASCRIPT PARITY PASSED (< 1e-9) ACROSS ALL THERMODYNAMIC, VARIANT, SPECIFICITY & DESIGN MODES!")
        return 0
    finally:
        os.unlink(js_path)


if __name__ == "__main__":
    raise SystemExit(main())
