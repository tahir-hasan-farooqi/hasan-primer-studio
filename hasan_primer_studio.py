"""Hasan Primer Studio — Publication-Grade PCR, qPCR, Cloning & CRISPR Primer Engine.

Author: Tahir Hasan (tahir-hasan-farooqi)
Affiliation: MSc Molecular & Medical Biotechnology, University of Verona
License: MIT
Version: 1.0.0

Zero-dependency Python 3 core designed for exact (< 1e-9) numerical parity with
the Hasan Primer Studio browser workstation (index.html).

Scientific References:
- SantaLucia J Jr (1998) Unified view of polymer, dumbbell, and oligonucleotide
  DNA nearest-neighbor thermodynamics. PNAS 95(4):1460-1465.
- SantaLucia J Jr & Hicks D (2004) The thermodynamics of DNA structural motifs.
  Annu Rev Biophys Biomol Struct 33:415-440.
- Owczarzy R et al. (2004) Effects of sodium ions on DNA duplex oligomers.
  Biochemistry 43(12):3537-3554.
- Owczarzy R et al. (2008) Predicting stability of DNA duplexes in solutions
  containing magnesium and monovalent cations. Biochemistry 47(19):5336-5353.
- von Ahsen N, Wittwer CT, Schütz E (2001) Oligonucleotide melting temperatures
  under PCR conditions. Clin Chem 47(11):1956-1961.
- Tataurov AV, You Y, Owczarzy R (2008) Predicting ultraviolet spectrum of
  single stranded and double stranded deoxyribonucleic acids. Biophys Chem 133:66-70.
- Stadhouders R et al. (2010) The effect of primer-template mismatches on the
  detection and quantification of nucleic acids. J Mol Diagn 12(1):109-117.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import re
import sys
from typing import Any

VERSION = "1.0.0"
R_GAS = 1.987  # cal / (K * mol)
T37_K = 310.15  # 37.0 C in Kelvin

# SantaLucia (1998) PNAS 95:1460-1465 Table 2 unified NN parameters (1 M NaCl)
# Values: (dH kcal/mol, dS cal/(K*mol))
HASAN_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2),
    "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}

# Terminal initiation parameters (SantaLucia 1998 Table 2)
INIT_GC = (0.1, -2.8)
INIT_AT = (2.3, 4.1)
SYMMETRY_DS = -1.4

# Hairpin loop initiation free energies at 37 C (kcal/mol, SantaLucia & Hicks 2004)
HAIRPIN_LOOP_DG: dict[int, float] = {
    3: 3.5,
    4: 3.5,
    5: 3.3,
    6: 4.0,
    7: 4.2,
    8: 4.3,
    9: 4.5,
}

# Nearest-neighbor ssDNA molar extinction coefficients at 260 nm (L / (mol * cm))
# Cavaluzzi & Borer (2004) / Tataurov et al. (2008) / IDT standard values
EXT_MONO: dict[str, float] = {
    "A": 15400.0,
    "C": 7400.0,
    "G": 11500.0,
    "T": 8700.0,
}
EXT_DI: dict[str, float] = {
    "AA": 27400.0, "AC": 21200.0, "AG": 25000.0, "AT": 22800.0,
    "CA": 21200.0, "CC": 14600.0, "CG": 18000.0, "CT": 15200.0,
    "GA": 25200.0, "GC": 17600.0, "GG": 21600.0, "GT": 20000.0,
    "TA": 23400.0, "TC": 16200.0, "TG": 19000.0, "TT": 16800.0,
}

# Anhydrous ssDNA nucleotide weights (Da); subtract 61.96 Da for 5'-OH
MW_BASE: dict[str, float] = {
    "A": 313.21,
    "T": 304.20,
    "G": 329.21,
    "C": 289.18,
}

IUPAC_MAP: dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
    "H": "ACT", "V": "ACG", "N": "ACGT",
}

COMP_MAP = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)

CLONING_TAILS: dict[str, dict[str, str]] = {
    "none": {"label": "None (No 5' Tail)", "seq": "", "enzyme": "None"},
    "EcoRI": {"label": "EcoRI (CGGAATTC)", "seq": "CGGAATTC", "enzyme": "EcoRI"},
    "BamHI": {"label": "BamHI (CGGGATCC)", "seq": "CGGGATCC", "enzyme": "BamHI"},
    "HindIII": {"label": "HindIII (CCAAGCTT)", "seq": "CCAAGCTT", "enzyme": "HindIII"},
    "XhoI": {"label": "XhoI (CCCTCGAG)", "seq": "CCCTCGAG", "enzyme": "XhoI"},
    "NotI": {"label": "NotI (ATGCGGCCGC)", "seq": "ATGCGGCCGC", "enzyme": "NotI"},
    "NdeI": {"label": "NdeI (GGAATTCCATATG)", "seq": "GGAATTCCATATG", "enzyme": "NdeI"},
    "KpnI": {"label": "KpnI (CGGGTACC)", "seq": "CGGGTACC", "enzyme": "KpnI"},
    "BsaI": {"label": "BsaI Golden Gate (GGTCTCA)", "seq": "GGTCTCA", "enzyme": "BsaI"},
    "BsmBI": {"label": "BsmBI Golden Gate (CGTCTCA)", "seq": "CGTCTCA", "enzyme": "BsmBI"},
}

POLYMERASE_PRESETS: dict[str, dict[str, Any]] = {
    "primer3": {
        "label": "Primer3 Default",
        "oligo_nm": 50.0,
        "na_mm": 50.0,
        "k_mm": 0.0,
        "tris_mm": 0.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.6,
        "dmso_pct": 0.0,
        "ta_rule": "taq_minus_3",
        "ta_note": "Ta = min(Tm_F, Tm_R) - 3.0 C",
        "denat_c": 95,
        "ext_c": 72,
        "ext_sec_per_kb": 60,
    },
    "idt": {
        "label": "IDT OligoAnalyzer Default",
        "oligo_nm": 250.0,
        "na_mm": 50.0,
        "k_mm": 0.0,
        "tris_mm": 0.0,
        "mg_mm": 0.0,
        "dntp_mm": 0.0,
        "dmso_pct": 0.0,
        "ta_rule": "taq_minus_4",
        "ta_note": "Ta = min(Tm_F, Tm_R) - 4.0 C",
        "denat_c": 95,
        "ext_c": 72,
        "ext_sec_per_kb": 60,
    },
    "taq": {
        "label": "NEB Standard Taq / OneTaq",
        "oligo_nm": 200.0,
        "na_mm": 0.0,
        "k_mm": 50.0,
        "tris_mm": 10.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.2,
        "dmso_pct": 0.0,
        "ta_rule": "taq_minus_4",
        "ta_note": "Ta = min(Tm_F, Tm_R) - 4.0 C (Taq standard)",
        "denat_c": 95,
        "ext_c": 68,
        "ext_sec_per_kb": 60,
    },
    "q5": {
        "label": "NEB Q5 High-Fidelity",
        "oligo_nm": 500.0,
        "na_mm": 0.0,
        "k_mm": 50.0,
        "tris_mm": 25.0,
        "mg_mm": 2.0,
        "dntp_mm": 0.2,
        "dmso_pct": 0.0,
        "ta_rule": "q5_plus_3",
        "ta_note": "Ta = min(min(Tm_F, Tm_R) + 3 C, 72 C) if len >= 20 nt else min(Tm_F, Tm_R)",
        "denat_c": 98,
        "ext_c": 72,
        "ext_sec_per_kb": 30,
    },
    "phusion": {
        "label": "NEB Phusion HF",
        "oligo_nm": 500.0,
        "na_mm": 0.0,
        "k_mm": 50.0,
        "tris_mm": 25.0,
        "mg_mm": 1.5,
        "dntp_mm": 0.2,
        "dmso_pct": 0.0,
        "ta_rule": "phusion_plus_3",
        "ta_note": "Ta = min(min(Tm_F, Tm_R) + 3 C, 72 C) if len >= 20 nt else min(Tm_F, Tm_R)",
        "denat_c": 98,
        "ext_c": 72,
        "ext_sec_per_kb": 30,
    },
}

TASK_PRESETS: dict[str, dict[str, Any]] = {
    "standard_pcr": {
        "label": "Standard Endpoint PCR",
        "len_min": 18, "len_opt": 20, "len_max": 25,
        "tm_min": 57.0, "tm_opt": 60.0, "tm_max": 65.0, "max_tm_diff": 2.5,
        "gc_min": 40.0, "gc_opt": 50.0, "gc_max": 60.0,
        "prod_min": 150, "prod_opt": 400, "prod_max": 1000,
        "polymerase": "taq",
    },
    "qpcr_sybr": {
        "label": "qPCR (SYBR Green)",
        "len_min": 18, "len_opt": 20, "len_max": 24,
        "tm_min": 58.0, "tm_opt": 60.0, "tm_max": 63.0, "max_tm_diff": 1.5,
        "gc_min": 45.0, "gc_opt": 50.0, "gc_max": 60.0,
        "prod_min": 70, "prod_opt": 120, "prod_max": 200,
        "polymerase": "primer3",
    },
    "qpcr_probe": {
        "label": "qPCR (TaqMan Probe)",
        "len_min": 18, "len_opt": 20, "len_max": 24,
        "tm_min": 58.0, "tm_opt": 60.0, "tm_max": 62.0, "max_tm_diff": 1.5,
        "gc_min": 40.0, "gc_opt": 50.0, "gc_max": 60.0,
        "prod_min": 75, "prod_opt": 120, "prod_max": 180,
        "polymerase": "primer3",
    },
    "cloning": {
        "label": "Molecular Cloning (5' Tails)",
        "len_min": 18, "len_opt": 21, "len_max": 26,
        "tm_min": 58.0, "tm_opt": 62.0, "tm_max": 68.0, "max_tm_diff": 3.0,
        "gc_min": 40.0, "gc_opt": 52.0, "gc_max": 65.0,
        "prod_min": 200, "prod_opt": 500, "prod_max": 2000,
        "polymerase": "q5",
    },
    "crispr": {
        "label": "CRISPR Genotyping (T7E1 / Indel)",
        "len_min": 19, "len_opt": 21, "len_max": 25,
        "tm_min": 58.0, "tm_opt": 61.0, "tm_max": 65.0, "max_tm_diff": 2.0,
        "gc_min": 40.0, "gc_opt": 50.0, "gc_max": 60.0,
        "prod_min": 250, "prod_opt": 450, "prod_max": 750,
        "polymerase": "q5",
    },
}

ANCESTRY_POPS = ("AFR", "AMR", "EAS", "NFE", "SAS")


def clean_dna(seq: str, allow_iupac: bool = False) -> str:
    """Clean raw text or FASTA input into uppercase DNA bases."""
    if not seq:
        return ""
    lines = [ln.strip() for ln in str(seq).splitlines() if ln.strip() and not ln.strip().startswith(">")]
    joined = "".join(lines).upper().replace("U", "T")
    allowed = IUPAC_MAP if allow_iupac else {"A", "C", "G", "T"}
    return "".join(ch for ch in joined if ch in allowed)


def parse_fasta_multi(text: str, allow_iupac: bool = False) -> list[dict[str, str]]:
    """Parse single- or multi-record FASTA text into [{id, sequence}]."""
    if not text or not text.strip():
        return []
    records: list[dict[str, str]] = []
    cur_id = "Sequence_1"
    cur_chunks: list[str] = []
    has_header = False
    for raw in str(text).splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if has_header or cur_chunks:
                cleaned = clean_dna("".join(cur_chunks), allow_iupac=allow_iupac)
                if cleaned:
                    records.append({"id": cur_id, "sequence": cleaned})
            has_header = True
            cur_id = line[1:].strip().split()[0] if line[1:].strip() else f"Sequence_{len(records) + 1}"
            cur_chunks = []
        else:
            cur_chunks.append(line)
    if cur_chunks:
        cleaned = clean_dna("".join(cur_chunks), allow_iupac=allow_iupac)
        if cleaned:
            records.append({"id": cur_id, "sequence": cleaned})
    return records


def revcomp(seq: str) -> str:
    """Return reverse complement preserving IUPAC codes."""
    return seq.translate(COMP_MAP)[::-1]


def gc_content(seq: str) -> float:
    """Return GC percentage (0..100). For IUPAC bases uses expected GC fraction."""
    if not seq:
        return 0.0
    gc_sum = 0.0
    for ch in seq.upper():
        opts = IUPAC_MAP.get(ch, "")
        if opts:
            gc_sum += sum(1.0 for b in opts if b in ("G", "C")) / len(opts)
    return 100.0 * gc_sum / len(seq)


def gc_clamp_count(seq: str) -> int:
    """Count G/C bases in the last 5 nt (3' end)."""
    tail = seq.upper()[-5:]
    return sum(1 for ch in tail if ch in ("G", "C"))


def max_homopolymer(seq: str) -> int:
    """Return longest contiguous single-base run."""
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def max_dinuc_repeat(seq: str) -> int:
    """Return max consecutive repeats of any dinucleotide unit (e.g. ATATAT -> 3)."""
    n = len(seq)
    if n < 4:
        return 1
    best = 1
    for i in range(n - 1):
        di = seq[i : i + 2]
        if di[0] == di[1]:
            continue
        cnt = 1
        pos = i + 2
        while pos + 2 <= n and seq[pos : pos + 2] == di:
            cnt += 1
            pos += 2
        if cnt > best:
            best = cnt
    return best


def oligo_physical_props(seq: str) -> dict[str, float]:
    """Compute exact ssDNA MW (Da), extinction coefficient (M^-1 cm^-1), nmol/OD, ug/OD."""
    s = clean_dna(seq, allow_iupac=False)
    n = len(s)
    if n == 0:
        return {"mw_da": 0.0, "eps260": 0.0, "nmol_per_od": 0.0, "ug_per_od": 0.0}
    mw = sum(MW_BASE[b] for b in s) - 61.96
    if n == 1:
        eps = EXT_MONO[s[0]]
    else:
        di_sum = sum(EXT_DI[s[i : i + 2]] for i in range(n - 1))
        inner_mono = sum(EXT_MONO[s[i]] for i in range(1, n - 1))
        eps = di_sum - inner_mono
    nmol_per_od = 1e6 / eps if eps > 0 else 0.0
    ug_per_od = nmol_per_od * mw / 1000.0
    return {
        "mw_da": mw,
        "eps260": eps,
        "nmol_per_od": nmol_per_od,
        "ug_per_od": ug_per_od,
    }


def _nn_dh_ds(seq: str) -> tuple[float, float, bool]:
    """SantaLucia (1998) unified 1 M Na+ enthalpy (kcal/mol) and entropy (cal/K/mol)."""
    n = len(seq)
    if n == 0:
        return 0.0, 0.0, False
    dh = 0.0
    ds = 0.0
    for end_base in (seq[0], seq[-1]):
        if end_base in ("G", "C"):
            dh += INIT_GC[0]
            ds += INIT_GC[1]
        else:
            dh += INIT_AT[0]
            ds += INIT_AT[1]
    for i in range(n - 1):
        step_dh, step_ds = HASAN_NN[seq[i : i + 2]]
        dh += step_dh
        ds += step_ds
    is_self_comp = seq == revcomp(seq)
    if is_self_comp:
        ds += SYMMETRY_DS
    return dh, ds, is_self_comp


def calc_tm(
    seq: str,
    oligo_nm: float = 200.0,
    na_mm: float = 50.0,
    k_mm: float = 0.0,
    tris_mm: float = 0.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
    dmso_pct: float = 0.0,
) -> dict[str, Any]:
    """Compute Wallace, Marmur-Schildkraut salt-adjusted, and SantaLucia 1998 + Owczarzy 2004/2008 NN Tm."""
    s = clean_dna(seq, allow_iupac=False)
    n = len(s)
    if n == 0:
        return {
            "length": 0,
            "gc_pct": 0.0,
            "wallace_c": 0.0,
            "salt_adj_c": 0.0,
            "nn_1m_c": 0.0,
            "nn_c": 0.0,
            "dH_kcal": 0.0,
            "dS_cal": 0.0,
            "dG37_kcal": 0.0,
            "free_mg_mm": 0.0,
            "monovalent_mm": 0.0,
            "owczarzy_R": 0.0,
            "regime": "none",
            "self_complementary": False,
        }

    n_at = sum(1 for b in s if b in ("A", "T"))
    n_gc = n - n_at
    f_gc = n_gc / n
    gc_pct = 100.0 * f_gc

    mon_mm = max(0.0, float(na_mm) + float(k_mm) + float(tris_mm) / 2.0)
    free_mg_mm = max(0.0, float(mg_mm) - float(dntp_mm))
    mon_m = mon_mm / 1000.0
    mg_m = free_mg_mm / 1000.0
    ct_m = max(1e-12, float(oligo_nm) * 1e-9)

    wallace = float(2 * n_at + 4 * n_gc)

    # Effective monovalent for classic salt-adjusted & SantaLucia dG37 (von Ahsen 2001)
    eff_mon_m = mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0)
    eff_mon_safe = max(eff_mon_m, 1e-6)
    salt_adj = 81.5 + 16.6 * math.log10(eff_mon_safe) + 0.41 * gc_pct - (675.0 / n) - 0.6 * float(dmso_pct)

    dh, ds, is_self_comp = _nn_dh_ds(s)
    x_sym = 1.0 if is_self_comp else 4.0
    denom = ds + R_GAS * math.log(ct_m / x_sym)
    tm_1m_k = (dh * 1000.0) / denom if denom != 0.0 else 273.15
    tm_1m_c = tm_1m_k - 273.15

    # Three-regime Owczarzy (2004/2008) salt correction
    if mg_m <= 0.0:
        r_ratio = 0.0
        regime = "Owczarzy 2004 (Monovalent)"
        ln_mon = math.log(max(mon_m, 1e-6))
        inv_tm = (
            (1.0 / tm_1m_k)
            + (4.29 * f_gc - 3.95) * 1e-5 * ln_mon
            + 9.40e-6 * (ln_mon ** 2)
        )
    else:
        r_ratio = (math.sqrt(mg_m) / mon_m) if mon_m > 0.0 else 1e9
        ln_mg = math.log(mg_m)
        if r_ratio < 0.22:
            regime = "Owczarzy 2004 (Monovalent-Dominated)"
            ln_mon = math.log(max(mon_m, 1e-6))
            inv_tm = (
                (1.0 / tm_1m_k)
                + (4.29 * f_gc - 3.95) * 1e-5 * ln_mon
                + 9.40e-6 * (ln_mon ** 2)
            )
        else:
            b = -9.11e-6
            c = 6.26e-5
            e = -4.82e-4
            f_coef = 5.25e-4
            if r_ratio < 6.0:
                regime = "Owczarzy 2008 (Mixed Monovalent + Mg2+)"
                ln_mon = math.log(max(mon_m, 1e-6))
                a = 3.92e-5 * (0.843 - 0.352 * math.sqrt(mon_m) * ln_mon)
                d = 1.42e-5 * (1.279 - 4.03e-3 * ln_mon - 8.03e-3 * (ln_mon ** 2))
                g = 8.31e-5 * (0.486 - 0.258 * ln_mon + 5.25e-3 * (ln_mon ** 3))
            else:
                regime = "Owczarzy 2008 (Mg2+-Dominated)"
                a = 3.92e-5
                d = 1.42e-5
                g = 8.31e-5
            n_term = (1.0 / (2.0 * (n - 1))) if n > 1 else 0.0
            inv_tm = (
                (1.0 / tm_1m_k)
                + a
                + b * ln_mg
                + f_gc * (c + d * ln_mg)
                + n_term * (e + f_coef * ln_mg + g * (ln_mg ** 2))
            )

    tm_nn_c = (1.0 / inv_tm) - 273.15 - 0.6 * float(dmso_pct)

    # Salt-adjusted duplex free energy at 37 C (SantaLucia 1998 Eq. 7)
    ds_salt = ds + (0.368 * (n - 1) * math.log(eff_mon_safe) if n > 1 else 0.0)
    dg37 = dh - T37_K * (ds_salt / 1000.0)

    return {
        "length": n,
        "gc_pct": gc_pct,
        "wallace_c": wallace,
        "salt_adj_c": salt_adj,
        "nn_1m_c": tm_1m_c,
        "nn_c": tm_nn_c,
        "dH_kcal": dh,
        "dS_cal": ds_salt,
        "dG37_kcal": dg37,
        "free_mg_mm": free_mg_mm,
        "monovalent_mm": mon_mm,
        "owczarzy_R": 0.0 if r_ratio >= 1e8 else r_ratio,
        "regime": regime,
        "self_complementary": is_self_comp,
    }


def calc_degenerate_tm(seq: str, **cond: Any) -> dict[str, Any]:
    """Handle IUPAC degenerate primers by evaluating concrete variants (exact up to 64-fold)."""
    raw = clean_dna(seq, allow_iupac=True)
    if not raw:
        return {"is_degenerate": False, "degeneracy": 0, "tm_min": 0.0, "tm_mean": 0.0, "tm_max": 0.0}
    fold = 1
    deg_positions: list[tuple[int, str]] = []
    for idx, ch in enumerate(raw):
        opts = IUPAC_MAP[ch]
        if len(opts) > 1:
            fold *= len(opts)
            deg_positions.append((idx, opts))
    if not deg_positions:
        res = calc_tm(raw, **cond)
        return {
            "is_degenerate": False,
            "degeneracy": 1,
            "tm_min": res["nn_c"],
            "tm_mean": res["nn_c"],
            "tm_max": res["nn_c"],
            "evaluated": 1,
        }

    variants: list[str] = []
    if fold <= 64:
        variants = [""]
        for ch in raw:
            opts = IUPAC_MAP[ch]
            variants = [v + b for v in variants for b in opts]
    else:
        # Deterministic extremes (lowest GC, highest GC) + evenly strided samples
        low_gc = "".join(
            ("A" if "A" in IUPAC_MAP[ch] else ("T" if "T" in IUPAC_MAP[ch] else IUPAC_MAP[ch][0]))
            for ch in raw
        )
        high_gc = "".join(
            ("G" if "G" in IUPAC_MAP[ch] else ("C" if "C" in IUPAC_MAP[ch] else IUPAC_MAP[ch][0]))
            for ch in raw
        )
        variants = [low_gc, high_gc]
        for k in range(30):
            chars = list(raw)
            cur = k
            for pos, opts in deg_positions:
                chars[pos] = opts[cur % len(opts)]
                cur = (cur // len(opts)) + pos + 1
            variants.append("".join(chars))

    tms = [calc_tm(v, **cond)["nn_c"] for v in variants]
    return {
        "is_degenerate": True,
        "degeneracy": fold,
        "tm_min": min(tms),
        "tm_mean": sum(tms) / len(tms),
        "tm_max": max(tms),
        "evaluated": len(tms),
    }


def end_stability_3prime(seq: str, na_mm: float = 50.0, k_mm: float = 0.0, tris_mm: float = 0.0, mg_mm: float = 1.5, dntp_mm: float = 0.2) -> float:
    """Compute 3'-end pentamer duplex stability dG37 (kcal/mol); Primer3 flags < -9.0 kcal/mol."""
    s = clean_dna(seq, allow_iupac=False)
    tail = s[-5:]
    if len(tail) < 2:
        return 0.0
    mon_m = max(0.0, (na_mm + k_mm + tris_mm / 2.0) / 1000.0)
    mg_m = max(0.0, (mg_mm - dntp_mm) / 1000.0)
    eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)
    dh, ds, _ = _nn_dh_ds(tail)
    ds_salt = ds + 0.368 * (len(tail) - 1) * math.log(eff_mon)
    return dh - T37_K * (ds_salt / 1000.0)


def _hairpin_loop_penalty(loop_len: int) -> float:
    if loop_len in HAIRPIN_LOOP_DG:
        return HAIRPIN_LOOP_DG[loop_len]
    if loop_len < 3:
        return 10.0
    return HAIRPIN_LOOP_DG[9] + 1.75 * (R_GAS / 1000.0) * T37_K * math.log(loop_len / 9.0)


def calc_hairpin(
    seq: str,
    na_mm: float = 50.0,
    k_mm: float = 0.0,
    tris_mm: float = 0.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
) -> dict[str, Any]:
    """Scan all unimolecular DNA hairpins (stem >= 3 bp, loop 3..12 nt) using SantaLucia stacking + loop penalty."""
    s = clean_dna(seq, allow_iupac=False)
    n = len(s)
    if n < 9:
        return {
            "found": False, "dg_kcal": 0.0, "tm_c": 0.0,
            "stem_len": 0, "loop_len": 0, "stem_5": "", "loop": "", "stem_3": "", "diagram": "No stable hairpin",
        }
    mon_m = max(0.0, (na_mm + k_mm + tris_mm / 2.0) / 1000.0)
    mg_m = max(0.0, (mg_mm - dntp_mm) / 1000.0)
    eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)
    ln_salt = math.log(eff_mon)

    best: dict[str, Any] | None = None
    wc = {"A": "T", "T": "A", "C": "G", "G": "C"}

    for i in range(n - 8):
        for loop_len in range(3, 13):
            max_stem = min((n - i - loop_len) // 2, 12)
            if max_stem < 3:
                continue
            for stem_len in range(3, max_stem + 1):
                # 5' stem: s[i : i+stem_len] pairs antiparallel with 3' stem: s[j : j+stem_len]
                j = i + stem_len + loop_len
                if j + stem_len > n:
                    break
                left = s[i : i + stem_len]
                right = s[j : j + stem_len]
                if not all(wc[left[k]] == right[stem_len - 1 - k] for k in range(stem_len)):
                    continue
                dh = 0.0
                ds = 0.0
                for k in range(stem_len - 1):
                    sdh, sds = HASAN_NN[left[k : k + 2]]
                    dh += sdh
                    ds += sds
                # Terminal AT penalty at closing/opening stem ends
                if left[0] in ("A", "T"):
                    dh += 0.5
                if left[-1] in ("A", "T"):
                    dh += 0.5
                ds_salt = ds + 0.368 * (stem_len - 1) * ln_salt
                loop_dg = _hairpin_loop_penalty(loop_len)
                # Loop entropy contribution at 37 C
                dg = (dh - T37_K * (ds_salt / 1000.0)) + loop_dg
                ds_eff = ds_salt - (loop_dg * 1000.0 / T37_K)
                tm_hp = ((dh * 1000.0) / ds_eff - 273.15) if ds_eff < 0 else 0.0
                if best is None or dg < best["dg_kcal"]:
                    loop_seq = s[i + stem_len : j]
                    right_rev = right[::-1]
                    bonds = "|" * stem_len
                    diagram = (
                        f"5'-{s[:i]}{left}──╮\n"
                        f"{' ' * (3 + i)}{bonds}  ({loop_seq})\n"
                        f"3'-{s[j + stem_len:][::-1]}{right_rev}──╯"
                    )
                    best = {
                        "found": dg < 0.0,
                        "dg_kcal": dg,
                        "tm_c": tm_hp if dg < 0.0 else 0.0,
                        "stem_len": stem_len,
                        "loop_len": loop_len,
                        "stem_5": left,
                        "loop": loop_seq,
                        "stem_3": right,
                        "diagram": diagram,
                    }

    if best is None or best["dg_kcal"] >= 0.0:
        return {
            "found": False, "dg_kcal": 0.0, "tm_c": 0.0,
            "stem_len": 0, "loop_len": 0, "stem_5": "", "loop": "", "stem_3": "", "diagram": "No stable hairpin",
        }
    return best


def calc_dimer(
    seq_a: str,
    seq_b: str,
    na_mm: float = 50.0,
    k_mm: float = 0.0,
    tris_mm: float = 0.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
) -> dict[str, Any]:
    """Compute optimal antiparallel duplex dimer dG37 (kcal/mol), 3'-end pairing flag, and alignment diagram."""
    a = clean_dna(seq_a, allow_iupac=False)
    b = clean_dna(seq_b, allow_iupac=False)
    if not a or not b:
        return {
            "dg_kcal": 0.0, "longest_run": 0, "matches": 0,
            "touches_3prime": False, "risk": "safe", "diagram": "No dimer",
        }
    b_rev = b[::-1]  # 3' -> 5' orientation aligned beneath a (5' -> 3')
    wc = {"A": "T", "T": "A", "C": "G", "G": "C"}
    mon_m = max(0.0, (na_mm + k_mm + tris_mm / 2.0) / 1000.0)
    mg_m = max(0.0, (mg_mm - dntp_mm) / 1000.0)
    eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)
    ln_salt = math.log(eff_mon)

    la, lb = len(a), len(b_rev)
    best_dg = 0.0
    best_info: dict[str, Any] | None = None

    for shift in range(-(lb - 2), la - 1):
        # Overlap indices: idx_a = pos, idx_b_rev = pos - shift
        start_a = max(0, shift)
        end_a = min(la, lb + shift)
        ov_len = end_a - start_a
        if ov_len < 2:
            continue
        match_vec = [wc[a[p]] == b_rev[p - shift] for p in range(start_a, end_a)]
        if not any(match_vec):
            continue

        # Evaluate contiguous matched segments & single-mismatch bridged segments
        # Use Kadane-like segment scoring on SantaLucia nearest-neighbor free energy
        # Exact contiguous blocks first (plus 1-mismatch bridge with +1.2 kcal/mol penalty)
        seg_best_dg = 0.0
        seg_best_span = (0, 0)
        for s_idx in range(ov_len):
            if not match_vec[s_idx]:
                continue
            dh = INIT_GC[0] if a[start_a + s_idx] in ("G", "C") else INIT_AT[0]
            ds = INIT_GC[1] if a[start_a + s_idx] in ("G", "C") else INIT_AT[1]
            mismatches_in_seg = 0
            pairs_in_seg = 1
            for e_idx in range(s_idx + 1, ov_len):
                p_prev = start_a + e_idx - 1
                p_curr = start_a + e_idx
                if match_vec[e_idx] and match_vec[e_idx - 1]:
                    sdh, sds = HASAN_NN[a[p_prev : p_curr + 1]]
                    dh += sdh
                    ds += sds
                    pairs_in_seg += 1
                elif match_vec[e_idx] and not match_vec[e_idx - 1]:
                    # Closed a 1-base internal mismatch bubble
                    pairs_in_seg += 1
                    dh += 1.2
                elif not match_vec[e_idx]:
                    mismatches_in_seg += 1
                    if mismatches_in_seg > 1 or e_idx == ov_len - 1 or not match_vec[e_idx + 1]:
                        break
                    continue

                if match_vec[e_idx] and pairs_in_seg >= 2:
                    end_dh, end_ds = INIT_GC if a[p_curr] in ("G", "C") else INIT_AT
                    tot_dh = dh + end_dh
                    tot_ds = ds + end_ds + 0.368 * (pairs_in_seg - 1) * ln_salt
                    dg = tot_dh - T37_K * (tot_ds / 1000.0)
                    if dg < seg_best_dg:
                        seg_best_dg = dg
                        seg_best_span = (s_idx, e_idx)

        if seg_best_dg < best_dg:
            best_dg = seg_best_dg
            s_i, e_i = seg_best_span
            # Longest contiguous run inside overlap
            longest_run = 0
            cur_run = 0
            for m in match_vec:
                cur_run = cur_run + 1 if m else 0
                if cur_run > longest_run:
                    longest_run = cur_run
            # Check whether an extendable 3' end is base-paired (last 2 bases of a or last 2 bases of b -> first 2 of b_rev)
            end_a_paired = any(
                match_vec[k] and (start_a + k) >= la - 2
                for k in range(s_i, e_i + 1)
            ) and (start_a + e_i == la - 1)
            end_b_paired = any(
                match_vec[k] and (start_a + k - shift) <= 1
                for k in range(s_i, e_i + 1)
            ) and (start_a + s_i - shift == 0)
            touches_3 = bool(end_a_paired or end_b_paired)

            # Build crisp alignment diagram
            pad_a = max(0, -shift)
            pad_b = max(0, shift)
            line_a = "5'-" + (" " * pad_a) + a + "-3'"
            line_b = "3'-" + (" " * pad_b) + b_rev + "-5'"
            bond_chars = [" "] * (max(len(a) + pad_a, len(b_rev) + pad_b))
            for k in range(ov_len):
                col = pad_a + start_a + k
                if match_vec[k]:
                    bond_chars[col] = "|" if (s_i <= k <= e_i) else ":"
            line_m = "   " + "".join(bond_chars).rstrip()
            best_info = {
                "dg_kcal": best_dg,
                "longest_run": longest_run,
                "matches": sum(1 for m in match_vec if m),
                "touches_3prime": touches_3,
                "risk": "critical" if best_dg <= -9.0 or (touches_3 and best_dg <= -5.5) else ("caution" if best_dg <= -5.0 else "safe"),
                "diagram": f"{line_a}\n{line_m}\n{line_b}",
            }

    if best_info is None:
        return {
            "dg_kcal": 0.0, "longest_run": 0, "matches": 0,
            "touches_3prime": False, "risk": "safe", "diagram": "No stable dimer",
        }
    return best_info


def recommended_ta(tm_f: float, tm_r: float, len_f: int, len_r: int, polymerase: str = "taq") -> dict[str, Any]:
    """Compute polymerase-specific annealing temperature Ta (C)."""
    preset = POLYMERASE_PRESETS.get(polymerase, POLYMERASE_PRESETS["taq"])
    rule = preset["ta_rule"]
    tm_low = min(tm_f, tm_r)
    if rule in ("q5_plus_3", "phusion_plus_3"):
        ta = min(tm_low + 3.0, 72.0) if min(len_f, len_r) >= 20 else min(tm_low, 72.0)
    elif rule == "taq_minus_3":
        ta = tm_low - 3.0
    else:
        ta = tm_low - 4.0
    return {
        "ta_c": ta,
        "polymerase": preset["label"],
        "rule": preset["ta_note"],
        "denat_c": preset["denat_c"],
        "ext_c": preset["ext_c"],
        "ext_sec_per_kb": preset["ext_sec_per_kb"],
    }


def harmonize_conditions(seq: str, custom_cond: dict[str, float] | None = None) -> list[dict[str, Any]]:
    """Run the exact same primer across IDT, Primer3, NEB Q5, Phusion, Taq, and Custom buffer presets."""
    rows: list[dict[str, Any]] = []
    for key in ("idt", "primer3", "taq", "phusion", "q5"):
        p = POLYMERASE_PRESETS[key]
        res = calc_tm(
            seq,
            oligo_nm=p["oligo_nm"],
            na_mm=p["na_mm"],
            k_mm=p["k_mm"],
            tris_mm=p["tris_mm"],
            mg_mm=p["mg_mm"],
            dntp_mm=p["dntp_mm"],
            dmso_pct=p["dmso_pct"],
        )
        rows.append({
            "preset_id": key,
            "label": p["label"],
            "oligo_nm": p["oligo_nm"],
            "monovalent_mm": res["monovalent_mm"],
            "mg_mm": p["mg_mm"],
            "dntp_mm": p["dntp_mm"],
            "free_mg_mm": res["free_mg_mm"],
            "dmso_pct": p["dmso_pct"],
            "nn_c": res["nn_c"],
            "salt_adj_c": res["salt_adj_c"],
            "wallace_c": res["wallace_c"],
            "regime": res["regime"],
            "owczarzy_R": res["owczarzy_R"],
        })
    if custom_cond is not None:
        res = calc_tm(seq, **custom_cond)
        rows.append({
            "preset_id": "custom",
            "label": "Active Studio Conditions",
            "oligo_nm": custom_cond.get("oligo_nm", 200.0),
            "monovalent_mm": res["monovalent_mm"],
            "mg_mm": custom_cond.get("mg_mm", 1.5),
            "dntp_mm": custom_cond.get("dntp_mm", 0.2),
            "free_mg_mm": res["free_mg_mm"],
            "dmso_pct": custom_cond.get("dmso_pct", 0.0),
            "nn_c": res["nn_c"],
            "salt_adj_c": res["salt_adj_c"],
            "wallace_c": res["wallace_c"],
            "regime": res["regime"],
            "owczarzy_R": res["owczarzy_R"],
        })
    return rows


# ---------------------------------------------------------------------------
# P0-1: Quantitative Population-Variant Allele Dropout Risk Scoring
# ---------------------------------------------------------------------------

def parse_variants(text: str) -> list[dict[str, Any]]:
    """Parse VCF or simple tabular/gnomAD-style SNP lines into structured variant records.

    Supported formats (1-based template coordinates):
      - Tabular: `125 A>G 0.08` or `rs12345 125 A G 0.08 AFR=0.19,NFE=0.04,EAS=0.01`
      - VCF: `chr1 125 rs12345 A G . PASS AF=0.08;AF_afr=0.19;AF_nfe=0.04`
    """
    if not text or not text.strip():
        return []
    variants: list[dict[str, Any]] = []
    for raw in str(text).splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = re.split(r"[\t,; ]+", line)
        pos: int | None = None
        var_id = ""
        ref = "N"
        alt = "N"
        af_overall: float | None = None
        pop_afs: dict[str, float] = {}

        # Extract key=value fields first (VCF INFO or pop AFs)
        for tok in parts:
            if "=" in tok:
                k, v = tok.split("=", 1)
                ku = k.strip().upper()
                try:
                    fv = float(v.split(",")[0])
                except ValueError:
                    continue
                if fv < 0.0 or fv > 1.0:
                    continue
                if ku == "AF":
                    af_overall = fv
                else:
                    for pop in ANCESTRY_POPS:
                        if ku in (pop, f"AF_{pop}"):
                            pop_afs[pop] = fv

        # Parse positional tokens
        clean_toks = [t for t in parts if "=" not in t]
        for idx, tok in enumerate(clean_toks):
            if tok.lower().startswith("rs") and tok[2:].isdigit():
                var_id = tok
                continue
            m_chg = re.fullmatch(r"([ACGTacgt]+)>([ACGTacgt]+)", tok)
            if m_chg:
                ref, alt = m_chg.group(1).upper(), m_chg.group(2).upper()
                continue
            if pos is None and tok.isdigit():
                pos = int(tok)
                continue
            if ref == "N" and re.fullmatch(r"[ACGTacgt]", tok):
                ref = tok.upper()
                continue
            if ref != "N" and alt == "N" and re.fullmatch(r"[ACGTacgt]", tok):
                alt = tok.upper()
                continue
            if af_overall is None:
                try:
                    fv = float(tok)
                    if 0.0 <= fv <= 1.0:
                        af_overall = fv
                except ValueError:
                    pass

        if pos is None or pos < 1:
            continue
        if af_overall is None:
            af_overall = max(pop_afs.values()) if pop_afs else 0.05
        if not pop_afs:
            pop_afs = {pop: af_overall for pop in ANCESTRY_POPS}
        else:
            for pop in ANCESTRY_POPS:
                pop_afs.setdefault(pop, af_overall)

        grpmax = max(pop_afs.values()) if pop_afs else af_overall
        variants.append({
            "pos": pos,
            "id": var_id or f"var_{pos}",
            "ref": ref,
            "alt": alt,
            "af": af_overall,
            "pop_afs": pop_afs,
            "grpmax": grpmax,
        })
    variants.sort(key=lambda v: (v["pos"], -v["grpmax"]))
    return variants


def _mismatch_severity(dist_from_3prime: int, ref: str, alt: str) -> float:
    """Position- and mismatch-class-weighted extension failure probability given a variant is present.

    Grounded in Stadhouders et al. (2010) and Lefever et al. (2013):
    3'-terminal 1-5 nt mismatches severely impair Taq/Q5 polymerase extension,
    with transversions (especially C:C / purine:purine) more destabilizing than transitions.
    """
    d = max(1, int(dist_from_3prime))
    if d <= 5:
        pos_w = math.exp(-0.42 * (d - 1))
    else:
        pos_w = 0.16 * math.exp(-0.22 * (d - 5))
    pos_w = max(0.015, pos_w)

    pair = {ref.upper(), alt.upper()}
    if pair in ({"A", "G"}, {"C", "T"}):
        # Transition: forms G:T or A:C mismatch at primer-template interface
        mm_mult = 0.72
    elif pair in ({"G", "C"}, {"A", "T"}):
        # Purine-purine or pyrimidine-pyrimidine (C:C / G:G / A:A / T:T)
        mm_mult = 1.00
    else:
        mm_mult = 0.90
    return min(0.99, pos_w * mm_mult)


def score_primer_variants(
    start_1based: int,
    end_1based: int,
    strand: str,
    variants: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute quantitative multi-ancestry allele-dropout probability for a single primer binding window."""
    overlaps: list[dict[str, Any]] = []
    surv_overall = 1.0
    surv_pop = {pop: 1.0 for pop in ANCESTRY_POPS}
    near_3prime_count = 0

    for v in variants:
        pos = v["pos"]
        if start_1based <= pos <= end_1based:
            # Distance from 3' end: for '+' primer, 3' end is end_1based; for '-' primer, 3' end is start_1based
            dist_3 = (end_1based - pos + 1) if strand == "+" else (pos - start_1based + 1)
            sev = _mismatch_severity(dist_3, v["ref"], v["alt"])
            if dist_3 <= 5:
                near_3prime_count += 1
            p_over = min(0.999, v["af"] * sev)
            surv_overall *= (1.0 - p_over)
            pop_risks: dict[str, float] = {}
            for pop in ANCESTRY_POPS:
                p_pop = min(0.999, v["pop_afs"].get(pop, v["af"]) * sev)
                surv_pop[pop] *= (1.0 - p_pop)
                pop_risks[pop] = p_pop
            overlaps.append({
                "id": v["id"],
                "pos": pos,
                "change": f"{v['ref']}>{v['alt']}",
                "dist_from_3prime": dist_3,
                "af": v["af"],
                "grpmax": v["grpmax"],
                "severity": sev,
                "dropout_contrib": p_over,
                "pop_risks": pop_risks,
            })

    p_overall = 1.0 - surv_overall
    p_by_pop = {pop: 1.0 - surv_pop[pop] for pop in ANCESTRY_POPS}
    p_grpmax = max(p_by_pop.values()) if p_by_pop else p_overall
    worst_pop = max(ANCESTRY_POPS, key=lambda pop: p_by_pop[pop]) if overlaps else "None"

    tier = "high" if p_grpmax >= 0.05 else ("moderate" if p_grpmax >= 0.01 else "low")
    return {
        "overlap_count": len(overlaps),
        "near_3prime_count": near_3prime_count,
        "dropout_overall": p_overall,
        "dropout_grpmax": p_grpmax,
        "worst_ancestry": worst_pop,
        "dropout_by_pop": p_by_pop,
        "tier": tier,
        "overlaps": overlaps,
    }


def combine_pair_variant_risk(f_risk: dict[str, Any], r_risk: dict[str, Any]) -> dict[str, Any]:
    """Combine F and R primer variant risks into haplotype-compounded pair allele-dropout probabilities."""
    p_overall = 1.0 - (1.0 - f_risk["dropout_overall"]) * (1.0 - r_risk["dropout_overall"])
    by_pop = {
        pop: 1.0 - (1.0 - f_risk["dropout_by_pop"][pop]) * (1.0 - r_risk["dropout_by_pop"][pop])
        for pop in ANCESTRY_POPS
    }
    p_grpmax = max(by_pop.values()) if by_pop else p_overall
    total_ov = f_risk["overlap_count"] + r_risk["overlap_count"]
    worst_pop = max(ANCESTRY_POPS, key=lambda pop: by_pop[pop]) if total_ov > 0 else "None"
    tier = "high" if p_grpmax >= 0.05 else ("moderate" if p_grpmax >= 0.01 else "low")
    return {
        "overlap_count": total_ov,
        "near_3prime_count": f_risk["near_3prime_count"] + r_risk["near_3prime_count"],
        "dropout_overall": p_overall,
        "dropout_grpmax": p_grpmax,
        "worst_ancestry": worst_pop,
        "dropout_by_pop": by_pop,
        "tier": tier,
        "forward": f_risk,
        "reverse": r_risk,
    }


# ---------------------------------------------------------------------------
# P0-2: Pair-Aware Thermodynamic Off-Target Specificity Scanner
# ---------------------------------------------------------------------------

def _duplex_binding_dg(primer_5to3: str, target_5to3: str, ln_salt: float) -> tuple[float, int, int]:
    """Compute SantaLucia mismatch-penalized duplex dG37 between primer and matched target strand (same 5'->3')."""
    n = len(primer_5to3)
    mismatches = 0
    mm_3prime = 0
    dh = INIT_GC[0] if primer_5to3[0] in ("G", "C") else INIT_AT[0]
    ds = INIT_GC[1] if primer_5to3[0] in ("G", "C") else INIT_AT[1]
    dh += INIT_GC[0] if primer_5to3[-1] in ("G", "C") else INIT_AT[0]
    ds += INIT_GC[1] if primer_5to3[-1] in ("G", "C") else INIT_AT[1]

    matches = [primer_5to3[i] == target_5to3[i] for i in range(n)]
    for i, ok in enumerate(matches):
        if not ok:
            mismatches += 1
            if i >= n - 5:
                mm_3prime += 1

    matched_steps = 0
    mismatch_penalty_dg = 0.0
    for i in range(n - 1):
        if matches[i] and matches[i + 1]:
            sdh, sds = HASAN_NN[primer_5to3[i : i + 2]]
            dh += sdh
            ds += sds
            matched_steps += 1
        elif not matches[i]:
            # Internal mismatch destabilization (SantaLucia & Hicks 2004 average ~+1.4 kcal/mol; 3' end stricter)
            mismatch_penalty_dg += 2.2 if i >= n - 5 else 1.4

    if not matches[-1]:
        mismatch_penalty_dg += 2.6

    ds_salt = ds + 0.368 * matched_steps * ln_salt
    dg = (dh - T37_K * (ds_salt / 1000.0)) + mismatch_penalty_dg
    return dg, mismatches, mm_3prime


def _scan_binding_sites_on_record(
    primer_seq: str,
    primer_label: str,
    rec_id: str,
    seq: str,
    ln_salt: float,
    max_mismatches: int = 4,
    dg_cutoff: float = -10.5,
) -> list[dict[str, Any]]:
    """Find thermodynamically plausible binding sites on both + and - strands of a sequence using a 7-mer 3' anchor."""
    p = clean_dna(primer_seq, allow_iupac=False)
    plen = len(p)
    slen = len(seq)
    if plen < 10 or slen < plen:
        return []

    hits: list[dict[str, Any]] = []
    # Index 7-mers of + strand and - strand via a fast exact+1mm anchor check
    anchor_k = 7
    p_anchor = p[-anchor_k:]  # 3' anchor of primer (on + strand match, aligns at pos + plen - 7)
    rc_p = revcomp(p)
    rc_anchor = rc_p[:anchor_k]  # On + strand where - primer binds, 3' anchor is at pos..pos+7

    # Fast exact substring scan + 1-mismatch anchor variants (only 21 variants for 7-mer!)
    def _anchor_variants(kmer: str) -> set[str]:
        out = {kmer}
        for i in range(len(kmer)):
            for b in "ACGT":
                if b != kmer[i]:
                    out.add(kmer[:i] + b + kmer[i + 1 :])
        return out

    plus_anchors = _anchor_variants(p_anchor)
    minus_anchors = _anchor_variants(rc_anchor)

    # Scan sequence once with sliding 7-mer window (O(N) fast in both Python & JS!)
    seen_plus: set[int] = set()
    seen_minus: set[int] = set()
    for pos in range(slen - anchor_k + 1):
        sub = seq[pos : pos + anchor_k]
        if sub in plus_anchors:
            start = pos - (plen - anchor_k)
            if start >= 0 and start + plen <= slen and start not in seen_plus:
                seen_plus.add(start)
                target = seq[start : start + plen]
                dg, mm, mm3 = _duplex_binding_dg(p, target, ln_salt)
                if mm <= max_mismatches and mm3 <= 1 and dg <= dg_cutoff:
                    hits.append({
                        "record": rec_id,
                        "primer": primer_label,
                        "strand": "+",
                        "start": start + 1,
                        "end": start + plen,
                        "dg_kcal": dg,
                        "mismatches": mm,
                        "mismatches_3prime": mm3,
                        "target_seq": target,
                    })
        if sub in minus_anchors:
            start = pos
            if start + plen <= slen and start not in seen_minus:
                seen_minus.add(start)
                target_rc = revcomp(seq[start : start + plen])
                dg, mm, mm3 = _duplex_binding_dg(p, target_rc, ln_salt)
                if mm <= max_mismatches and mm3 <= 1 and dg <= dg_cutoff:
                    hits.append({
                        "record": rec_id,
                        "primer": primer_label,
                        "strand": "-",
                        "start": start + 1,
                        "end": start + plen,
                        "dg_kcal": dg,
                        "mismatches": mm,
                        "mismatches_3prime": mm3,
                        "target_seq": target_rc,
                    })
    return hits


def scan_thermodynamic_specificity(
    fwd_seq: str,
    rev_seq: str,
    template_seq: str,
    background_records: list[dict[str, str]] | None = None,
    intended_start: int | None = None,
    intended_end: int | None = None,
    max_amplicon_bp: int = 3000,
    na_mm: float = 50.0,
    k_mm: float = 0.0,
    tris_mm: float = 0.0,
    mg_mm: float = 1.5,
    dntp_mm: float = 0.2,
) -> dict[str, Any]:
    """Pair-aware thermodynamic specificity scanner across template + user background FASTA."""
    mon_m = max(0.0, (na_mm + k_mm + tris_mm / 2.0) / 1000.0)
    mg_m = max(0.0, (mg_mm - dntp_mm) / 1000.0)
    eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)
    ln_salt = math.log(eff_mon)

    records: list[dict[str, str]] = []
    t_clean = clean_dna(template_seq, allow_iupac=False)
    if t_clean:
        records.append({"id": "Template", "sequence": t_clean})
    if background_records:
        for rec in background_records:
            s = clean_dna(rec.get("sequence", ""), allow_iupac=False)
            if s:
                records.append({"id": rec.get("id", "Background"), "sequence": s})

    all_hits: list[dict[str, Any]] = []
    amplicons: list[dict[str, Any]] = []
    for rec in records:
        rec_hits = _scan_binding_sites_on_record(fwd_seq, "F", rec["id"], rec["sequence"], ln_salt)
        rec_hits.extend(_scan_binding_sites_on_record(rev_seq, "R", rec["id"], rec["sequence"], ln_salt))
        all_hits.extend(rec_hits)

        plus_hits = [h for h in rec_hits if h["strand"] == "+"]
        minus_hits = [h for h in rec_hits if h["strand"] == "-"]
        for ph in plus_hits:
            for mh in minus_hits:
                if mh["end"] <= ph["start"]:
                    continue
                size = mh["end"] - ph["start"] + 1
                if 40 <= size <= max_amplicon_bp:
                    is_intended = (
                        rec["id"] == "Template"
                        and intended_start is not None
                        and intended_end is not None
                        and ph["start"] == intended_start
                        and mh["end"] == intended_end
                        and ph["primer"] == "F"
                        and mh["primer"] == "R"
                    )
                    amplicons.append({
                        "record": rec["id"],
                        "orientation": f"{ph['primer']}+{mh['primer']}",
                        "start": ph["start"],
                        "end": mh["end"],
                        "size_bp": size,
                        "is_intended": is_intended,
                        "dg_left": ph["dg_kcal"],
                        "dg_right": mh["dg_kcal"],
                        "total_mismatches": ph["mismatches"] + mh["mismatches"],
                        "mismatches_3prime": ph["mismatches_3prime"] + mh["mismatches_3prime"],
                    })

    amplicons.sort(key=lambda a: (not a["is_intended"], a["total_mismatches"], a["dg_left"] + a["dg_right"]))
    off_targets = [a for a in amplicons if not a["is_intended"]]
    return {
        "records_scanned": len(records),
        "total_binding_sites": len(all_hits),
        "intended_found": any(a["is_intended"] for a in amplicons),
        "off_target_amplicons": off_targets,
        "all_amplicons": amplicons,
        "binding_sites": all_hits[:40],
        "scope_note": (
            "Thermodynamic specificity scanned across template"
            + (f" + {len(records) - 1} background FASTA sequence(s)." if len(records) > 1 else " only.")
            + " For whole-genome screening, use the one-click NCBI Primer-BLAST / UCSC isPcr export."
        ),
    }


# ---------------------------------------------------------------------------
# Single-Primer QC & Explainable Scoring
# ---------------------------------------------------------------------------

def evaluate_primer(
    seq: str,
    cond: dict[str, float],
    tail_seq: str = "",
    opts: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Complete thermodynamic, physical, structural, degenerate, and tail-aware QC for one primer."""
    raw_iupac = clean_dna(seq, allow_iupac=True)
    core = clean_dna(raw_iupac, allow_iupac=False)
    tail = clean_dna(tail_seq, allow_iupac=False)
    full_seq = tail + core

    # If primer has IUPAC degeneracy, use consensus concrete sequence for structure/MW + exact IUPAC Tm range
    deg = calc_degenerate_tm(raw_iupac, **cond)
    concrete = "".join(IUPAC_MAP[ch][0] for ch in raw_iupac) if raw_iupac else ""
    tm_core = calc_tm(concrete, **cond)
    tm_full = calc_tm(tail + concrete, **cond) if tail else tm_core
    phys = oligo_physical_props(tail + concrete)
    salt_only = {k: cond[k] for k in ("na_mm", "k_mm", "tris_mm", "mg_mm", "dntp_mm") if k in cond}
    hp = calc_hairpin(tail + concrete, **salt_only)
    sd = calc_dimer(tail + concrete, tail + concrete, **salt_only)
    end3_dg = end_stability_3prime(concrete, **salt_only)
    clamp = gc_clamp_count(concrete)
    poly_x = max_homopolymer(concrete)
    dinuc = max_dinuc_repeat(concrete)

    # Explainable penalty breakdown
    cfg = opts or TASK_PRESETS["standard_pcr"]
    penalties: dict[str, float] = {}
    penalties["tm_dev"] = abs(tm_core["nn_c"] - cfg.get("tm_opt", 60.0)) * 1.0
    penalties["len_dev"] = abs(len(concrete) - cfg.get("len_opt", 20)) * 0.5
    penalties["gc_dev"] = abs(tm_core["gc_pct"] - cfg.get("gc_opt", 50.0)) * 0.12
    penalties["gc_clamp"] = 0.0 if 1 <= clamp <= 2 else (1.5 if clamp == 0 else (clamp - 2) * 1.2)
    penalties["poly_x"] = 0.0 if poly_x <= 3 else (poly_x - 3) * 2.0
    penalties["dinuc"] = 0.0 if dinuc <= 3 else (dinuc - 3) * 1.2
    penalties["end_3prime"] = max(0.0, (-9.0 - end3_dg) * 1.5)
    penalties["hairpin"] = max(0.0, (-2.0 - hp["dg_kcal"]) * 1.2)
    penalties["self_dimer"] = max(0.0, (-5.0 - sd["dg_kcal"]) * 1.1) + (2.5 if sd["touches_3prime"] and sd["dg_kcal"] <= -4.5 else 0.0)
    total_penalty = sum(penalties.values())

    warnings: list[str] = []
    if clamp == 0:
        warnings.append("No 3' GC clamp (last 5 nt have 0 G/C)")
    elif clamp > 3:
        warnings.append(f"Heavy 3' GC clamp ({clamp}/5 G/C) — mispriming risk")
    if poly_x >= 4:
        warnings.append(f"Homopolymer run of {poly_x} identical bases")
    if end3_dg < -9.0:
        warnings.append(f"Sticky 3' end (ΔG = {end3_dg:.2f} kcal/mol < -9.0)")
    if hp["dg_kcal"] <= -3.0:
        warnings.append(f"Stable hairpin (ΔG = {hp['dg_kcal']:.2f} kcal/mol, Tm {hp['tm_c']:.1f} °C)")
    if sd["dg_kcal"] <= -9.0 or (sd["touches_3prime"] and sd["dg_kcal"] <= -5.5):
        warnings.append(f"High self-dimer risk (ΔG = {sd['dg_kcal']:.2f} kcal/mol)")
    elif sd["dg_kcal"] <= -5.0:
        warnings.append(f"Moderate self-dimer (ΔG = {sd['dg_kcal']:.2f} kcal/mol)")

    return {
        "sequence_core": raw_iupac,
        "sequence_full": tail + raw_iupac,
        "tail_seq": tail,
        "length_core": len(raw_iupac),
        "length_full": len(tail) + len(raw_iupac),
        "gc_pct": tm_core["gc_pct"],
        "gc_clamp_3prime": clamp,
        "max_homopolymer": poly_x,
        "max_dinuc_repeat": dinuc,
        "end_3prime_dg": end3_dg,
        "tm": tm_core,
        "tm_full": tm_full,
        "degenerate": deg,
        "physical": phys,
        "hairpin": hp,
        "self_dimer": sd,
        "penalties": penalties,
        "penalty_total": total_penalty,
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# qPCR TaqMan Internal Probe Picker
# ---------------------------------------------------------------------------

def pick_taqman_probe(
    amplicon_seq: str,
    fwd_len: int,
    rev_len: int,
    target_tm_min: float,
    cond: dict[str, float],
) -> dict[str, Any] | None:
    """Select an optimal TaqMan hydrolysis probe inside the amplicon (no 5'-G, Tm 6-10 C above primers, C >= G)."""
    inner = amplicon_seq[fwd_len + 2 : len(amplicon_seq) - rev_len - 2]
    if len(inner) < 18:
        return None
    salt_only = {k: cond[k] for k in ("na_mm", "k_mm", "tris_mm", "mg_mm", "dntp_mm") if k in cond}
    best: dict[str, Any] | None = None
    tm_opt = target_tm_min + 8.0

    for strand, seq_src in (("+", inner), ("-", revcomp(inner))):
        n = len(seq_src)
        for start in range(0, n - 17):
            if seq_src[start] == "G":
                continue  # Avoid 5'-G fluorescence quenching!
            for plen in range(18, min(30, n - start) + 1):
                cand = seq_src[start : start + plen]
                if max_homopolymer(cand) >= 4:
                    continue
                n_g = cand.count("G")
                n_c = cand.count("C")
                if n_g > n_c:
                    continue  # Prefer C >= G strand
                gc = 100.0 * (n_g + n_c) / plen
                if gc < 35.0 or gc > 68.0:
                    continue
                tm = calc_tm(cand, **cond)["nn_c"]
                if tm < target_tm_min + 4.0 or tm > target_tm_min + 13.0:
                    continue
                hp = calc_hairpin(cand, **salt_only)
                pen = abs(tm - tm_opt) * 1.2 + abs(gc - 50.0) * 0.1 + max(0.0, (-2.5 - hp["dg_kcal"]) * 1.5)
                if best is None or pen < best["penalty"]:
                    offset = (fwd_len + 3 + start) if strand == "+" else (len(amplicon_seq) - rev_len - 2 - start - plen + 1)
                    best = {
                        "sequence": cand,
                        "strand": strand,
                        "amplicon_offset": offset,
                        "length": plen,
                        "tm_c": tm,
                        "gc_pct": gc,
                        "hairpin_dg": hp["dg_kcal"],
                        "no_5prime_g": True,
                        "c_ge_g": True,
                        "penalty": pen,
                    }
    return best


# ---------------------------------------------------------------------------
# Explainable Pair Scoring & Automated Primer Designer
# ---------------------------------------------------------------------------

def _explain_pair(pair: dict[str, Any]) -> list[str]:
    notes: list[str] = []
    tm_diff = pair["tm_diff_c"]
    notes.append(
        f"Tm balance ΔTm = {tm_diff:.2f} °C ({'tight match' if tm_diff <= 1.5 else 'acceptable' if tm_diff <= 3.0 else 'wide gap'})"
    )
    xd = pair["cross_dimer"]
    notes.append(
        f"Cross-dimer ΔG = {xd['dg_kcal']:.2f} kcal/mol ({'safe' if xd['risk'] == 'safe' else xd['risk'] + (' — 3′ end paired!' if xd['touches_3prime'] else '')})"
    )
    vr = pair["variant_risk"]
    if vr["overlap_count"] > 0:
        notes.append(
            f"Population variant risk: {vr['overlap_count']} overlapping SNP(s), "
            f"grpmax dropout = {vr['dropout_grpmax'] * 100:.2f}% (highest in {vr['worst_ancestry']})"
        )
    else:
        notes.append("Population variant risk: 0 overlapping SNPs (0.00% allele dropout risk)")
    spec = pair.get("specificity")
    if spec is not None:
        ot = len(spec["off_target_amplicons"])
        notes.append(
            "Thermodynamic specificity: 0 off-target amplicons in scanned sequences"
            if ot == 0
            else f"Thermodynamic specificity: {ot} potential off-target amplicon(s) flagged"
        )
    return notes


def check_primer_pair(
    fwd_seq: str,
    rev_seq: str,
    template_seq: str = "",
    polymerase: str = "taq",
    cond: dict[str, float] | None = None,
    tail_f: str = "",
    tail_r: str = "",
    variants: list[dict[str, Any]] | None = None,
    background_records: list[dict[str, str]] | None = None,
    task: str = "standard_pcr",
    crispr_cut: int | None = None,
) -> dict[str, Any]:
    """Full QC, Condition Harmonizer, Variant Dropout Risk, and Thermodynamic Specificity check for a user primer pair."""
    preset = POLYMERASE_PRESETS.get(polymerase, POLYMERASE_PRESETS["taq"])
    active_cond = cond or {
        "oligo_nm": preset["oligo_nm"],
        "na_mm": preset["na_mm"],
        "k_mm": preset["k_mm"],
        "tris_mm": preset["tris_mm"],
        "mg_mm": preset["mg_mm"],
        "dntp_mm": preset["dntp_mm"],
        "dmso_pct": preset["dmso_pct"],
    }
    task_cfg = TASK_PRESETS.get(task, TASK_PRESETS["standard_pcr"])
    f_eval = evaluate_primer(fwd_seq, active_cond, tail_seq=tail_f, opts=task_cfg)
    r_eval = evaluate_primer(rev_seq, active_cond, tail_seq=tail_r, opts=task_cfg)

    salt_only = {k: active_cond[k] for k in ("na_mm", "k_mm", "tris_mm", "mg_mm", "dntp_mm") if k in active_cond}
    xdimer = calc_dimer(f_eval["sequence_full"], r_eval["sequence_full"], **salt_only)
    tm_diff = abs(f_eval["tm"]["nn_c"] - r_eval["tm"]["nn_c"])
    ta_info = recommended_ta(
        f_eval["tm"]["nn_c"], r_eval["tm"]["nn_c"],
        f_eval["length_core"], r_eval["length_core"],
        polymerase=polymerase,
    )

    t_clean = clean_dna(template_seq, allow_iupac=False)
    f_start = f_end = r_start = r_end = None
    amplicon_seq = ""
    amplicon_gc = 0.0
    amplicon_tm = 0.0
    if t_clean and f_eval["sequence_core"] and r_eval["sequence_core"]:
        f_core = "".join(IUPAC_MAP[c][0] for c in f_eval["sequence_core"])
        r_core_rc = revcomp("".join(IUPAC_MAP[c][0] for c in r_eval["sequence_core"]))
        idx_f = t_clean.find(f_core)
        idx_r = t_clean.find(r_core_rc, idx_f + 1 if idx_f >= 0 else 0)
        if idx_f >= 0 and idx_r >= 0:
            f_start = idx_f + 1
            f_end = idx_f + len(f_core)
            r_start = idx_r + 1
            r_end = idx_r + len(r_core_rc)
            amplicon_seq = t_clean[idx_f : idx_r + len(r_core_rc)]
            amplicon_gc = gc_content(amplicon_seq)
            mon_m = max(0.0, (active_cond["na_mm"] + active_cond["k_mm"] + active_cond["tris_mm"] / 2.0) / 1000.0)
            mg_m = max(0.0, (active_cond["mg_mm"] - active_cond["dntp_mm"]) / 1000.0)
            eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)
            amplicon_tm = 81.5 + 16.6 * math.log10(eff_mon) + 0.41 * amplicon_gc - (675.0 / len(amplicon_seq))

    var_list = variants or []
    f_var = (
        score_primer_variants(f_start, f_end, "+", var_list)
        if (f_start is not None and f_end is not None)
        else score_primer_variants(-1, -1, "+", [])
    )
    r_var = (
        score_primer_variants(r_start, r_end, "-", var_list)
        if (r_start is not None and r_end is not None)
        else score_primer_variants(-1, -1, "-", [])
    )
    pair_var = combine_pair_variant_risk(f_var, r_var)

    spec = (
        scan_thermodynamic_specificity(
            f_eval["sequence_core"],
            r_eval["sequence_core"],
            t_clean,
            background_records=background_records,
            intended_start=f_start,
            intended_end=r_end,
            **salt_only,
        )
        if (t_clean or background_records)
        else None
    )

    probe = (
        pick_taqman_probe(
            amplicon_seq,
            f_eval["length_core"],
            r_eval["length_core"],
            max(f_eval["tm"]["nn_c"], r_eval["tm"]["nn_c"]),
            active_cond,
        )
        if (task == "qpcr_probe" and amplicon_seq)
        else None
    )

    crispr_info = None
    if crispr_cut is not None and f_start is not None and r_end is not None and f_start < crispr_cut < r_end:
        frag_left = crispr_cut - f_start + 1
        frag_right = r_end - crispr_cut
        crispr_info = {
            "cut_pos": crispr_cut,
            "wt_band_bp": len(amplicon_seq),
            "t7e1_frag_left_bp": frag_left,
            "t7e1_frag_right_bp": frag_right,
            "asymmetry_ratio": max(frag_left, frag_right) / max(1, min(frag_left, frag_right)),
            "dist_to_fwd": crispr_cut - f_end,
            "dist_to_rev": r_start - crispr_cut,
        }

    penalties = {
        "forward_primer": f_eval["penalty_total"],
        "reverse_primer": r_eval["penalty_total"],
        "tm_diff": tm_diff * 1.5,
        "cross_dimer": max(0.0, (-5.0 - xdimer["dg_kcal"]) * 1.3) + (3.0 if xdimer["touches_3prime"] and xdimer["dg_kcal"] <= -4.5 else 0.0),
        "variant_dropout": pair_var["dropout_grpmax"] * 60.0 + pair_var["near_3prime_count"] * 4.0,
        "off_target": (len(spec["off_target_amplicons"]) * 8.0) if spec else 0.0,
    }
    total_penalty = sum(penalties.values())

    pair_out = {
        "rank": 1,
        "forward": f_eval,
        "reverse": r_eval,
        "f_start": f_start,
        "f_end": f_end,
        "r_start": r_start,
        "r_end": r_end,
        "amplicon_size_bp": len(amplicon_seq),
        "amplicon_gc_pct": amplicon_gc,
        "amplicon_tm_c": amplicon_tm,
        "amplicon_seq": amplicon_seq,
        "tm_diff_c": tm_diff,
        "ta": ta_info,
        "cross_dimer": xdimer,
        "variant_risk": pair_var,
        "specificity": spec,
        "probe": probe,
        "crispr": crispr_info,
        "penalties": penalties,
        "penalty_total": total_penalty,
        "harmonizer_forward": harmonize_conditions(f_eval["sequence_core"], active_cond),
        "harmonizer_reverse": harmonize_conditions(r_eval["sequence_core"], active_cond),
    }
    pair_out["explanations"] = _explain_pair(pair_out)
    return pair_out


def _design_candidates(
    template: str,
    cfg: dict[str, Any],
    cond: dict[str, float],
    variants: list[dict[str, Any]],
    avoid_variants: bool,
    target_start: int | None,
    target_end: int | None,
    crispr_cut: int | None,
    tail_f: str,
    tail_r: str,
    polymerase: str,
    background_records: list[dict[str, str]] | None,
    top_n: int,
) -> list[dict[str, Any]]:
    n = len(template)
    salt_only = {k: cond[k] for k in ("na_mm", "k_mm", "tris_mm", "mg_mm", "dntp_mm") if k in cond}
    len_min = int(cfg["len_min"])
    len_max = int(cfg["len_max"])
    tm_min = float(cfg["tm_min"])
    tm_max = float(cfg["tm_max"])
    gc_min = float(cfg["gc_min"])
    gc_max = float(cfg["gc_max"])
    prod_min = int(cfg["prod_min"])
    prod_max = int(cfg["prod_max"])
    prod_opt = int(cfg["prod_opt"])
    max_tm_diff = float(cfg["max_tm_diff"])

    # Determine valid search intervals for forward and reverse 5'->3' coordinates
    f_min_idx = 0
    f_max_idx = n - prod_min
    r_min_end = prod_min - 1
    r_max_end = n - 1

    if crispr_cut is not None and 1 <= crispr_cut <= n:
        flank = min(100, max(35, prod_min // 3))
        f_max_idx = min(f_max_idx, crispr_cut - flank - len_min)
        r_min_end = max(r_min_end, crispr_cut + flank + len_min - 1)
    elif target_start is not None and target_end is not None and 1 <= target_start <= target_end <= n:
        f_max_idx = min(f_max_idx, target_start - len_min)
        r_min_end = max(r_min_end, target_end + len_min - 1)

    if f_max_idx < f_min_idx or r_min_end > r_max_end:
        return []

    # Adaptive stride for very long templates so interactive design stays < 150 ms
    stride = 1 if n <= 1800 else (2 if n <= 4500 else 4)

    def _collect_single(is_fwd: bool) -> list[dict[str, Any]]:
        cands: list[dict[str, Any]] = []
        if is_fwd:
            positions = range(f_min_idx, f_max_idx + 1, stride)
        else:
            positions = range(r_min_end, r_max_end + 1, stride)

        for pos in positions:
            best_at_pos: dict[str, Any] | None = None
            for plen in range(len_min, len_max + 1):
                if is_fwd:
                    s0, e0 = pos, pos + plen
                    if e0 > n:
                        break
                    pseq = template[s0:e0]
                else:
                    e0 = pos + 1
                    s0 = e0 - plen
                    if s0 < 0:
                        continue
                    pseq = revcomp(template[s0:e0])

                # Fast filters before NN Tm
                poly_x = max_homopolymer(pseq)
                if poly_x > 5:
                    continue
                gc = 100.0 * (pseq.count("G") + pseq.count("C")) / plen
                if gc < gc_min - 2.0 or gc > gc_max + 2.0:
                    continue
                tm_res = calc_tm(pseq, **cond)
                tm_val = tm_res["nn_c"]
                if tm_val < tm_min - 1.5 or tm_val > tm_max + 1.5:
                    continue

                clamp = gc_clamp_count(pseq)
                end3 = end_stability_3prime(pseq, **salt_only)
                vr = score_primer_variants(s0 + 1, e0, "+" if is_fwd else "-", variants)
                pen = (
                    abs(tm_val - cfg["tm_opt"]) * 1.1
                    + abs(plen - cfg["len_opt"]) * 0.45
                    + abs(gc - cfg["gc_opt"]) * 0.12
                    + (0.0 if 1 <= clamp <= 2 else (1.5 if clamp == 0 else (clamp - 2) * 1.3))
                    + (0.0 if poly_x <= 3 else (poly_x - 3) * 2.0)
                    + max(0.0, (-9.0 - end3) * 1.4)
                )
                if avoid_variants:
                    pen += vr["dropout_grpmax"] * 90.0 + vr["near_3prime_count"] * 8.0 + vr["overlap_count"] * 2.0

                if best_at_pos is None or pen < best_at_pos["fast_pen"]:
                    best_at_pos = {
                        "seq": pseq,
                        "start": s0 + 1,
                        "end": e0,
                        "tm": tm_val,
                        "gc": gc,
                        "fast_pen": pen,
                        "vr": vr,
                    }
            if best_at_pos is not None:
                cands.append(best_at_pos)

        cands.sort(key=lambda c: (c["fast_pen"], c["start"]))
        # Keep well-spaced top candidates to cover diverse amplicon positions
        selected: list[dict[str, Any]] = []
        for c in cands:
            if len(selected) >= 32:
                break
            if all(abs(c["start"] - s["start"]) >= 4 for s in selected) or len(selected) < 10:
                selected.append(c)
        return selected

    fwd_pool = _collect_single(True)
    rev_pool = _collect_single(False)
    if not fwd_pool or not rev_pool:
        return []

    # Pre-compute full QC for shortlisted candidates
    for c in fwd_pool:
        c["eval"] = evaluate_primer(c["seq"], cond, tail_seq=tail_f, opts=cfg)
    for c in rev_pool:
        c["eval"] = evaluate_primer(c["seq"], cond, tail_seq=tail_r, opts=cfg)

    pre_pairs: list[dict[str, Any]] = []
    mon_m = max(0.0, (cond["na_mm"] + cond["k_mm"] + cond["tris_mm"] / 2.0) / 1000.0)
    mg_m = max(0.0, (cond["mg_mm"] - cond["dntp_mm"]) / 1000.0)
    eff_mon = max(mon_m + (0.12 * math.sqrt(mg_m) if mg_m > 0.0 else 0.0), 1e-6)

    for fc in fwd_pool:
        for rc in rev_pool:
            prod_len = rc["end"] - fc["start"] + 1
            if prod_len < prod_min or prod_len > prod_max:
                continue
            tm_diff = abs(fc["eval"]["tm"]["nn_c"] - rc["eval"]["tm"]["nn_c"])
            if tm_diff > max_tm_diff + 1.5:
                continue

            # For CRISPR genotyping, reward clean asymmetric T7E1 cleavage (~1.4x - 2.6x)
            crispr_pen = 0.0
            crispr_info = None
            if crispr_cut is not None and fc["end"] < crispr_cut < rc["start"]:
                fl = crispr_cut - fc["start"] + 1
                fr = rc["end"] - crispr_cut
                ratio = max(fl, fr) / max(1, min(fl, fr))
                if ratio < 1.25:
                    crispr_pen = (1.25 - ratio) * 6.0
                crispr_info = {
                    "cut_pos": crispr_cut,
                    "wt_band_bp": prod_len,
                    "t7e1_frag_left_bp": fl,
                    "t7e1_frag_right_bp": fr,
                    "asymmetry_ratio": ratio,
                    "dist_to_fwd": crispr_cut - fc["end"],
                    "dist_to_rev": rc["start"] - crispr_cut,
                }

            pair_var = combine_pair_variant_risk(fc["vr"], rc["vr"])
            amp_dev = abs(prod_len - prod_opt) / max(100.0, float(prod_opt)) * 2.0
            var_pen = (pair_var["dropout_grpmax"] * 90.0 + pair_var["near_3prime_count"] * 8.0) if avoid_variants else 0.0
            pre_pen = fc["eval"]["penalty_total"] + rc["eval"]["penalty_total"] + tm_diff * 1.6 + amp_dev + crispr_pen + var_pen
            pre_pairs.append({
                "fc": fc,
                "rc": rc,
                "prod_len": prod_len,
                "tm_diff": tm_diff,
                "amp_dev": amp_dev,
                "crispr_pen": crispr_pen,
                "crispr_info": crispr_info,
                "pair_var": pair_var,
                "var_pen": var_pen,
                "pre_pen": pre_pen,
            })

    pre_pairs.sort(key=lambda x: (x["pre_pen"], x["fc"]["start"], x["rc"]["end"]))

    pairs: list[dict[str, Any]] = []
    for item in pre_pairs[:80]:
        fc, rc = item["fc"], item["rc"]
        prod_len = item["prod_len"]
        xdimer = calc_dimer(fc["eval"]["sequence_full"], rc["eval"]["sequence_full"], **salt_only)
        amp_seq = template[fc["start"] - 1 : rc["end"]]
        amp_gc = gc_content(amp_seq)
        amp_tm = 81.5 + 16.6 * math.log10(eff_mon) + 0.41 * amp_gc - (675.0 / prod_len)
        xd_pen = max(0.0, (-5.0 - xdimer["dg_kcal"]) * 1.4) + (3.5 if xdimer["touches_3prime"] and xdimer["dg_kcal"] <= -4.5 else 0.0)

        penalties = {
            "forward_primer": fc["eval"]["penalty_total"],
            "reverse_primer": rc["eval"]["penalty_total"],
            "tm_diff": item["tm_diff"] * 1.6,
            "amplicon_dev": item["amp_dev"],
            "cross_dimer": xd_pen,
            "crispr_asymmetry": item["crispr_pen"],
            "variant_dropout": item["var_pen"],
        }
        total_pen = sum(penalties.values())
        pairs.append({
            "forward": fc["eval"],
            "reverse": rc["eval"],
            "f_start": fc["start"],
            "f_end": fc["end"],
            "r_start": rc["start"],
            "r_end": rc["end"],
            "amplicon_size_bp": prod_len,
            "amplicon_gc_pct": amp_gc,
            "amplicon_tm_c": amp_tm,
            "amplicon_seq": amp_seq,
            "tm_diff_c": item["tm_diff"],
            "ta": recommended_ta(
                fc["eval"]["tm"]["nn_c"], rc["eval"]["tm"]["nn_c"],
                fc["eval"]["length_core"], rc["eval"]["length_core"],
                polymerase=polymerase,
            ),
            "cross_dimer": xdimer,
            "variant_risk": item["pair_var"],
            "crispr": item["crispr_info"],
            "penalties": penalties,
            "penalty_total": total_pen,
        })

    pairs.sort(key=lambda p: (p["penalty_total"], p["f_start"], p["r_end"]))

    # Select diverse top-N pairs and attach full thermodynamic specificity + TaqMan probe + harmonizer
    top_pairs: list[dict[str, Any]] = []
    for p in pairs:
        if len(top_pairs) >= top_n:
            break
        if all(abs(p["f_start"] - q["f_start"]) >= 8 or abs(p["r_end"] - q["r_end"]) >= 8 for q in top_pairs):
            spec = scan_thermodynamic_specificity(
                p["forward"]["sequence_core"],
                p["reverse"]["sequence_core"],
                template,
                background_records=background_records,
                intended_start=p["f_start"],
                intended_end=p["r_end"],
                **salt_only,
            )
            p["specificity"] = spec
            p["penalties"]["off_target"] = len(spec["off_target_amplicons"]) * 8.0
            p["penalty_total"] += p["penalties"]["off_target"]
            p["probe"] = (
                pick_taqman_probe(
                    p["amplicon_seq"],
                    p["forward"]["length_core"],
                    p["reverse"]["length_core"],
                    max(p["forward"]["tm"]["nn_c"], p["reverse"]["tm"]["nn_c"]),
                    cond,
                )
                if cfg.get("_pick_probe")
                else None
            )
            p["harmonizer_forward"] = harmonize_conditions(p["forward"]["sequence_core"], cond)
            p["harmonizer_reverse"] = harmonize_conditions(p["reverse"]["sequence_core"], cond)
            p["explanations"] = _explain_pair(p)
            top_pairs.append(p)

    top_pairs.sort(key=lambda p: (p["penalty_total"], p["f_start"], p["r_end"]))
    for idx, p in enumerate(top_pairs, 1):
        p["rank"] = idx
    return top_pairs


def design_primers(
    template_seq: str,
    task: str = "standard_pcr",
    polymerase: str | None = None,
    cond: dict[str, float] | None = None,
    overrides: dict[str, Any] | None = None,
    variants_text: str = "",
    avoid_variants: bool = True,
    background_fasta: str = "",
    target_start: int | None = None,
    target_end: int | None = None,
    crispr_cut: int | None = None,
    tail_f: str = "",
    tail_r: str = "",
    top_n: int = 5,
) -> dict[str, Any]:
    """Run full variant-aware primer design with baseline vs. redesigned dropout comparison and provenance."""
    template = clean_dna(template_seq, allow_iupac=False)
    base_cfg = dict(TASK_PRESETS.get(task, TASK_PRESETS["standard_pcr"]))
    if overrides:
        for k, v in overrides.items():
            if v is not None:
                base_cfg[k] = v
    base_cfg["_pick_probe"] = (task == "qpcr_probe")

    poly_id = polymerase or base_cfg.get("polymerase", "taq")
    poly = POLYMERASE_PRESETS.get(poly_id, POLYMERASE_PRESETS["taq"])
    active_cond = {
        "oligo_nm": poly["oligo_nm"],
        "na_mm": poly["na_mm"],
        "k_mm": poly["k_mm"],
        "tris_mm": poly["tris_mm"],
        "mg_mm": poly["mg_mm"],
        "dntp_mm": poly["dntp_mm"],
        "dmso_pct": poly["dmso_pct"],
    }
    if cond:
        active_cond.update(cond)

    variants = parse_variants(variants_text)
    bg_records = parse_fasta_multi(background_fasta, allow_iupac=False)

    if len(template) < max(50, int(base_cfg["prod_min"])):
        return {
            "ok": False,
            "error": f"Template length ({len(template)} bp) is shorter than minimum product size ({base_cfg['prod_min']} bp).",
            "template_length": len(template),
            "template_gc_pct": gc_content(template),
            "variants_count": len(variants),
            "pairs": [],
            "redesign_comparison": None,
        }

    pairs = _design_candidates(
        template=template,
        cfg=base_cfg,
        cond=active_cond,
        variants=variants,
        avoid_variants=avoid_variants,
        target_start=target_start,
        target_end=target_end,
        crispr_cut=crispr_cut,
        tail_f=tail_f,
        tail_r=tail_r,
        polymerase=poly_id,
        background_records=bg_records,
        top_n=top_n,
    )

    # Measure quantitative before vs after allele-dropout reduction when variants exist
    redesign_cmp = None
    if variants and avoid_variants and pairs:
        baseline_pairs = _design_candidates(
            template=template,
            cfg=base_cfg,
            cond=active_cond,
            variants=variants,
            avoid_variants=False,
            target_start=target_start,
            target_end=target_end,
            crispr_cut=crispr_cut,
            tail_f=tail_f,
            tail_r=tail_r,
            polymerase=poly_id,
            background_records=bg_records,
            top_n=1,
        )
        if baseline_pairs:
            b0 = baseline_pairs[0]
            a0 = pairs[0]
            b_risk = b0["variant_risk"]["dropout_grpmax"]
            a_risk = a0["variant_risk"]["dropout_grpmax"]
            reduction = ((b_risk - a_risk) / b_risk * 100.0) if b_risk > 0 else 0.0
            redesign_cmp = {
                "baseline_fwd": b0["forward"]["sequence_core"],
                "baseline_rev": b0["reverse"]["sequence_core"],
                "baseline_dropout_grpmax": b_risk,
                "baseline_overlaps": b0["variant_risk"]["overlap_count"],
                "baseline_3prime_overlaps": b0["variant_risk"]["near_3prime_count"],
                "redesigned_fwd": a0["forward"]["sequence_core"],
                "redesigned_rev": a0["reverse"]["sequence_core"],
                "redesigned_dropout_grpmax": a_risk,
                "redesigned_overlaps": a0["variant_risk"]["overlap_count"],
                "redesigned_3prime_overlaps": a0["variant_risk"]["near_3prime_count"],
                "risk_reduction_pct": reduction,
            }

    provenance = {
        "tool": "Hasan Primer Studio",
        "version": VERSION,
        "author": "Tahir Hasan (tahir-hasan-farooqi)",
        "tm_model": "SantaLucia (1998) Unified NN + Owczarzy (2004/2008) 3-Regime Salt Correction",
        "task": task,
        "polymerase": poly["label"],
        "conditions": active_cond,
        "template_sha256_12": hashlib.sha256(template.encode("ascii")).hexdigest()[:12],
        "avoid_variants": avoid_variants,
        "research_use_only": True,
    }

    if not pairs:
        return {
            "ok": False,
            "error": (
                "No primer pairs satisfied the active length, GC%, Tm, and product-size windows. "
                "Try widening Tm range by ±2 C, expanding GC% bounds, or adjusting product size."
            ),
            "template_length": len(template),
            "template_gc_pct": gc_content(template),
            "variants": variants,
            "variants_count": len(variants),
            "pairs": [],
            "redesign_comparison": None,
            "provenance": provenance,
        }

    return {
        "ok": True,
        "template_length": len(template),
        "template_gc_pct": gc_content(template),
        "variants": variants,
        "variants_count": len(variants),
        "background_count": len(bg_records),
        "pairs": pairs,
        "redesign_comparison": redesign_cmp,
        "provenance": provenance,
    }


def export_order_csv(pairs: list[dict[str, Any]], project_name: str = "HasanPrimer") -> str:
    """Generate vendor-ready oligo order CSV (IDT/Eurofins/Sigma compatible columns)."""
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow([
        "Name", "Sequence_5to3", "Length_nt", "Scale", "Purification",
        "Tm_Annealed_C", "Tm_Full_C", "GC_Pct", "MW_Da", "nmol_per_OD", "Ta_Recommended_C",
    ])
    for p in pairs:
        r = p.get("rank", 1)
        ta_c = f"{p['ta']['ta_c']:.1f}"
        for tag, pr in (("F", p["forward"]), ("R", p["reverse"])):
            purif = "HPLC" if pr["length_full"] >= 40 else "Standard Desalted"
            writer.writerow([
                f"{project_name}_P{r}_{tag}",
                pr["sequence_full"],
                pr["length_full"],
                "25nm",
                purif,
                f"{pr['tm']['nn_c']:.2f}",
                f"{pr['tm_full']['nn_c']:.2f}",
                f"{pr['gc_pct']:.1f}",
                f"{pr['physical']['mw_da']:.1f}",
                f"{pr['physical']['nmol_per_od']:.2f}",
                ta_c,
            ])
        if p.get("probe"):
            prb = p["probe"]
            writer.writerow([
                f"{project_name}_P{r}_Probe",
                prb["sequence"],
                prb["length"],
                "100nm",
                "HPLC (5'-FAM / 3'-BHQ1)",
                f"{prb['tm_c']:.2f}",
                f"{prb['tm_c']:.2f}",
                f"{prb['gc_pct']:.1f}",
                "—",
                "—",
                ta_c,
            ])
    return buf.getvalue()


def export_lab_report(result: dict[str, Any]) -> str:
    """Generate MIQE-aligned plain-text wet-lab report, cycling protocol, provenance, and limitations."""
    prov = result.get("provenance", {})
    cond = prov.get("conditions", {})
    lines = [
        "======================================================================",
        f"HASAN PRIMER STUDIO v{VERSION} — WET-LAB & MIQE ASSAY REPORT",
        "Author: Tahir Hasan (MSc Molecular & Medical Biotechnology, Univ. of Verona)",
        "Notice: Research-use-only. Validate experimentally before diagnostic use.",
        "======================================================================",
        f"Task: {prov.get('task', 'custom')} | Polymerase: {prov.get('polymerase', 'custom')}",
        f"Tm Engine: {prov.get('tm_model', 'SantaLucia 1998 + Owczarzy 2004/2008')}",
        (
            f"Conditions: Oligo {cond.get('oligo_nm', 200)} nM | Na+ {cond.get('na_mm', 50)} mM | "
            f"K+ {cond.get('k_mm', 0)} mM | Tris {cond.get('tris_mm', 0)} mM | "
            f"Mg2+ {cond.get('mg_mm', 1.5)} mM | dNTP {cond.get('dntp_mm', 0.2)} mM | DMSO {cond.get('dmso_pct', 0)}%"
        ),
        f"Template: {result.get('template_length', 0)} bp (GC {result.get('template_gc_pct', 0.0):.2f}%) | Variants loaded: {result.get('variants_count', 0)}",
        "",
    ]

    for p in result.get("pairs", []):
        f, r = p["forward"], p["reverse"]
        ta = p["ta"]
        ext_sec = max(15, int(math.ceil((p["amplicon_size_bp"] / 1000.0) * ta["ext_sec_per_kb"])))
        lines.extend([
            f"--- PAIR #{p['rank']} (Penalty {p['penalty_total']:.2f} | Amplicon {p['amplicon_size_bp']} bp | GC {p['amplicon_gc_pct']:.1f}%) ---",
            f"Forward (5'->3'): {f['sequence_full']}  [{f['length_core']} nt core | Tm {f['tm']['nn_c']:.2f} C | GC {f['gc_pct']:.1f}% | Clamp {f['gc_clamp_3prime']}/5]",
            f"Reverse (5'->3'): {r['sequence_full']}  [{r['length_core']} nt core | Tm {r['tm']['nn_c']:.2f} C | GC {r['gc_pct']:.1f}% | Clamp {r['gc_clamp_3prime']}/5]",
            f"ΔTm: {p['tm_diff_c']:.2f} C | Recommended Ta: {ta['ta_c']:.1f} C ({ta['rule']})",
            f"Structures: F hairpin {f['hairpin']['dg_kcal']:.2f}, R hairpin {r['hairpin']['dg_kcal']:.2f}, Cross-dimer {p['cross_dimer']['dg_kcal']:.2f} kcal/mol",
            f"Allele Dropout Risk: grpmax {p['variant_risk']['dropout_grpmax'] * 100:.2f}% ({p['variant_risk']['worst_ancestry']}) | Overlaps: {p['variant_risk']['overlap_count']}",
            f"Cycling Protocol ({ta['polymerase']}): 95/98 C initial 30s -> 35x [{ta['denat_c']} C 10s, {ta['ta_c']:.1f} C 20s, {ta['ext_c']} C {ext_sec}s] -> {ta['ext_c']} C 2m",
            "",
        ])
    lines.extend([
        "HONEST LIMITATIONS:",
        "- Thermodynamic specificity scans template + user-uploaded background FASTA only (use NCBI Primer-BLAST for whole-genome screening).",
        "- qPCR wet-lab validation (standard curve efficiency 90-110%, R^2 >= 0.98, single melt peak) remains required per MIQE guidelines.",
    ])
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="hasan_primer_studio",
        description="Hasan Primer Studio — Variant-Aware, Thermodynamically Harmonized Primer Design CLI.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_des = sub.add_parser("design", help="Design ranked primer pairs from a DNA template or FASTA file")
    p_des.add_argument("template", help="DNA sequence or path to FASTA file")
    p_des.add_argument("--task", choices=tuple(TASK_PRESETS.keys()), default="standard_pcr")
    p_des.add_argument("--polymerase", choices=tuple(POLYMERASE_PRESETS.keys()), default=None)
    p_des.add_argument("--variants", default="", help="Path to VCF/SNP file or inline variant spec")
    p_des.add_argument("--background", default="", help="Path to background FASTA file for thermodynamic specificity")
    p_des.add_argument("--crispr-cut", type=int, default=None, help="1-based CRISPR cut coordinate for flanking genotyping")
    p_des.add_argument("--tail-f", default="", help="5' tail name (EcoRI, BamHI, ...) or DNA sequence for forward primer")
    p_des.add_argument("--tail-r", default="", help="5' tail name or DNA sequence for reverse primer")
    p_des.add_argument("--top", type=int, default=5)
    p_des.add_argument("--json", action="store_true", help="Print full JSON result")
    p_des.add_argument("--order-csv", type=pathlib.Path, help="Write oligo order sheet CSV")
    p_des.add_argument("--report", type=pathlib.Path, help="Write MIQE lab report TXT")

    p_chk = sub.add_parser("check", help="QC an existing Forward/Reverse primer pair")
    p_chk.add_argument("forward", help="Forward primer (5'->3')")
    p_chk.add_argument("reverse", help="Reverse primer (5'->3')")
    p_chk.add_argument("--template", default="", help="Optional template sequence or FASTA path")
    p_chk.add_argument("--polymerase", choices=tuple(POLYMERASE_PRESETS.keys()), default="taq")
    p_chk.add_argument("--variants", default="", help="Optional VCF/SNP file path")
    p_chk.add_argument("--json", action="store_true")

    p_har = sub.add_parser("harmonize", help="Compare one primer across IDT, Primer3, Taq, Phusion & Q5 presets")
    p_har.add_argument("primer", help="Primer sequence (5'->3')")
    p_har.add_argument("--json", action="store_true")

    args = parser.parse_args(argv)

    def _read_maybe_file(val: str) -> str:
        if not val:
            return ""
        p = pathlib.Path(val)
        return p.read_text(encoding="utf-8", errors="replace") if p.is_file() else val

    if args.cmd == "harmonize":
        rows = harmonize_conditions(args.primer)
        if args.json:
            sys.stdout.write(json.dumps(rows, indent=2) + "\n")
        else:
            for r in rows:
                sys.stdout.write(
                    f"{r['label']:28s} | NN Tm {r['nn_c']:6.2f} C | Salt {r['salt_adj_c']:6.2f} C | "
                    f"Wallace {r['wallace_c']:5.1f} C | Free Mg {r['free_mg_mm']:.2f} mM | {r['regime']}\n"
                )
        return 0

    if args.cmd == "check":
        t_txt = _read_maybe_file(args.template)
        v_txt = _read_maybe_file(args.variants)
        res = check_primer_pair(
            args.forward, args.reverse,
            template_seq=t_txt,
            polymerase=args.polymerase,
            variants=parse_variants(v_txt),
        )
        if args.json:
            sys.stdout.write(json.dumps(res, indent=2) + "\n")
        else:
            sys.stdout.write(
                f"Forward Tm: {res['forward']['tm']['nn_c']:.2f} C | Reverse Tm: {res['reverse']['tm']['nn_c']:.2f} C | "
                f"ΔTm: {res['tm_diff_c']:.2f} C | Ta ({res['ta']['polymerase']}): {res['ta']['ta_c']:.1f} C\n"
                f"Cross-Dimer ΔG: {res['cross_dimer']['dg_kcal']:.2f} kcal/mol ({res['cross_dimer']['risk']}) | "
                f"Allele Dropout (grpmax): {res['variant_risk']['dropout_grpmax'] * 100:.2f}%\n"
            )
        return 0

    t_txt = _read_maybe_file(args.template)
    v_txt = _read_maybe_file(args.variants)
    b_txt = _read_maybe_file(args.background)
    tf = CLONING_TAILS[args.tail_f]["seq"] if args.tail_f in CLONING_TAILS else args.tail_f
    tr = CLONING_TAILS[args.tail_r]["seq"] if args.tail_r in CLONING_TAILS else args.tail_r

    res = design_primers(
        t_txt,
        task=args.task,
        polymerase=args.polymerase,
        variants_text=v_txt,
        background_fasta=b_txt,
        crispr_cut=args.crispr_cut,
        tail_f=tf,
        tail_r=tr,
        top_n=args.top,
    )
    if args.order_csv and res.get("pairs"):
        args.order_csv.write_text(export_order_csv(res["pairs"]), encoding="utf-8")
    if args.report:
        args.report.write_text(export_lab_report(res), encoding="utf-8")
    if args.json:
        sys.stdout.write(json.dumps(res, indent=2) + "\n")
    else:
        sys.stdout.write(export_lab_report(res))
    return 0 if res.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
