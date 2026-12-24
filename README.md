<div align="center">

<img src="assets/banner.svg" width="100%" alt="Hasan Primer Studio — Variant-Aware PCR, qPCR, Cloning and CRISPR Primer Workstation"/>

<br>

<img src="logo.webp" width="126" alt="Hasan Primer Studio embroidered emblem"/>

<br>

<img src="https://readme-typing-svg.demolab.com?font=Rajdhani&weight=700&size=21&duration=3000&pause=900&color=A855F7&center=true&vCenter=true&width=780&height=34&lines=Variant-Aware+PCR+%C2%B7+qPCR+TaqMan+%C2%B7+Cloning+%C2%B7+CRISPR+Genotyping;SantaLucia+1998+%2B+Owczarzy+2004%2F2008+3-Regime+Salt+Thermodynamics;Cross-Tool+Tm+Harmonizer+%C2%B7+IDT+%C2%B7+Primer3+%C2%B7+NEB+Q5+%C2%B7+Phusion+%C2%B7+Taq;Zero-Login+Web+Studio+%2B+Python+CLI+with+%3C+1e-9+Numerical+Parity" alt="Hasan Primer Studio highlights"/>

<br>

[![Live Studio](https://img.shields.io/badge/LIVE-Hasan_Primer_Studio-8B5CF6?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/hasan-primer-studio/)
[![CI Parity](https://img.shields.io/github/actions/workflow/status/tahir-hasan-farooqi/hasan-primer-studio/ci.yml?branch=main&style=for-the-badge&label=CI%20%26%20PARITY&color=34E69A)](https://github.com/tahir-hasan-farooqi/hasan-primer-studio/actions/workflows/ci.yml)
[![Release](https://img.shields.io/badge/Release-v1.0.0-E879F9?style=for-the-badge)](https://github.com/tahir-hasan-farooqi/hasan-primer-studio/releases/tag/v1.0.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-38BDF8?style=for-the-badge)](LICENSE)

[![Portfolio](https://img.shields.io/badge/Portfolio-Tahir_Hasan-4C1D95?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/)
[![Codon Studio](https://img.shields.io/badge/Sister_Tool-Hasan_Codon_Studio-6D28D9?style=for-the-badge)](https://tahir-hasan-farooqi.github.io/hasan-codon-studio/)
[![GitHub](https://img.shields.io/badge/GitHub-tahir--hasan--farooqi-1A1336?style=for-the-badge&logo=github)](https://github.com/tahir-hasan-farooqi)

**by Tahir Hasan** — Biotechnologist · Bioinformatician · MSc Molecular &amp; Medical Biotechnology, University of Verona  
`WE SEEK · WE GAIN · WE GIVE`

</div>

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Overview

Existing primer tools force researchers to juggle 3–4 disconnected websites with conflicting buffer defaults: **Primer3** designs without genome or population-variant awareness, **NCBI Primer-BLAST** ignores thermodynamic mismatch stability, and **IDT OligoAnalyzer** (`250 nM`, `0 mM Mg²⁺`) vs. **NEB Q5 / Primer3** (`50–500 nM`, `1.5–2.0 mM Mg²⁺`) can differ by **4–10 °C** on the exact same oligonucleotide without explaining why.

**Hasan Primer Studio** brings variant-aware primer design, 3-regime mixed-ion thermodynamics, pair-aware off-target specificity, secondary-structure alignment diagrams, interactive maps, and a virtual agarose gel into one **free, zero-login, client-side web workstation** paired with an identical **zero-dependency Python CLI** (`< 1e-9` numerical parity verified in CI).

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## What It Computes

| Domain | Validated Capabilities &amp; Scientific Features |
| :--- | :--- |
| **Thermodynamics &amp; Harmonizer** | **SantaLucia (1998)** unified nearest-neighbor `ΔH° / ΔS° / ΔG°₃₇` (terminal A·T/G·C initiation + palindromic symmetry), full **3-regime Owczarzy (2004/2008)** monovalent/mixed/Mg²⁺ salt correction (`R = √[Mg²⁺]_free / [Mon⁺]`), 1:1 dNTP Mg²⁺ chelation, DMSO adjustment (`−0.6 °C/%`), Marmur–Schildkraut salt-adjusted Tm, Wallace rule, and side-by-side **IDT / Primer3 / NEB Taq / Phusion HF / Q5** harmonizer with polymerase-specific Ta rules |
| **Population-Variant Dropout (P0-1)** | Parses VCF and gnomAD-style multi-ancestry allele frequency tables (`AFR`, `AMR`, `EAS`, `NFE`, `SAS`, `grpmax`), applies 3′-distance decay and mismatch-class severity (Stadhouders et al., 2010), computes haplotype-compounded dropout probability (`P_dropout`), and runs **one-click auto-redesign** reporting exact Before vs. After `ΔP` reduction |
| **Thermodynamic Specificity (P0-2)** | Client-side &amp; CLI 7-mer 3′-anchor scanner + SantaLucia mismatch-penalized `ΔG°₃₇` across your template and uploaded **background FASTA** (paralogs, pseudogenes, isoforms, viral strains) to flag convergent off-target amplicons (`F+R`, `F+F`, `R+R`), plus one-click **NCBI Primer-BLAST** &amp; **UCSC isPcr** export |
| **Molecular Workflows** | **Standard PCR**, **qPCR SYBR**, **qPCR TaqMan probe picker** (no 5′-G quenching, `C ≥ G`, Tm +6 to +10 °C), **Cloning 5′-tails** (*EcoRI, BamHI, HindIII, XhoI, NotI, NdeI, KpnI, BsaI, BsmBI* — annealed-core Tm computed separately from full tailed Tm), **CRISPR-Cas9 genotyping** (asymmetric T7E1/Surveyor cleavage prediction), and **degenerate IUPAC** min/mean/max Tm ranges |
| **Structures &amp; Physical QC** | Hairpin stem–loop `ΔG°₃₇` &amp; Tm (SantaLucia &amp; Hicks 2004 loop penalties), self-dimer &amp; cross-dimer alignment diagrams with **3′-end extension risk** flagging, 3′-pentamer stability, GC clamp, poly-X &amp; dinucleotide repeat detection, anhydrous MW (Da), nearest-neighbor `ε₂₆₀`, `nmol/OD`, and `µg/OD` |
| **Interactive Visuals &amp; Exports** | High-DPI dark/light **Template, SNP &amp; Primer Map**, **Virtual 1.5% Agarose Gel** (100 bp + 1 kb ladders, WT, CRISPR T7E1 &amp; off-target lanes), explainable score breakdown, vendor-ready **Order Sheet CSV**, **MIQE Lab Report &amp; Cycling Protocol (.txt)**, and **Provenance JSON** |

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Reproducible Open Benchmark Results (`v1.0.0`)

Re-run locally anytime with `python benchmarks/benchmark_suite.py --verify` (full data in [`benchmarks/benchmark_results.json`](benchmarks/benchmark_results.json) and comparative literature review in [`docs/RESEARCH.md`](docs/RESEARCH.md)):

| Benchmark Tier | Metric | Verified Result |
| :--- | :--- | :--- |
| **Tier 1 · 100 Diverse Primers** | NEB Q5 vs. IDT Default mean Tm shift | **+7.95 °C** (max **+10.04 °C**) |
| **Tier 1 · 100 Diverse Primers** | Wallace Rule MAE vs. SantaLucia NN | **3.19 °C** (max **8.09 °C**) |
| **Tier 2 · 10 Multi-Kingdom Genes** | Design success rate (*H. sapiens, M. musculus, E. coli, A. thaliana, P. mirabilis*, viral) | **100.0%** (10 / 10) |
| **Tier 2 · 10 Multi-Kingdom Genes** | Mean worst-ancestry (`grpmax`) dropout: Baseline → Redesigned | **16.94% → 0.01%** (**−99.94%** reduction) |
| **Tier 2 · 10 Multi-Kingdom Genes** | Redesigned Top-1 pairs with zero 3′-anchor SNP overlap | **100.0%** (10 / 10) |
| **Tier 3 · Thermodynamic Specificity** | 5′-mismatch paralog (extendable) flagged vs. 3′-double-mismatch paralog filtered | **100% accurate** |
| **Parity Gate (`tests/test_parity.py`)** | Python ↔ Browser JavaScript numerical agreement across all modes | **`< 1e-9`** |

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Quick Start

- **Web Studio (Zero Install / Zero Login):** Open **[https://tahir-hasan-farooqi.github.io/hasan-primer-studio/](https://tahir-hasan-farooqi.github.io/hasan-primer-studio/)** or double-click [`index.html`](index.html) offline.
- **Python CLI (Zero External Dependencies — Python 3.10+):**

```bash
# Design variant-aware primers with order sheet CSV + MIQE lab report
python hasan_primer_studio.py design template.fasta \
  --task standard_pcr \
  --polymerase q5 \
  --variants snps.vcf \
  --background paralogs.fasta \
  --order-csv order_sheet.csv \
  --report miqe_report.txt

# Check an existing primer pair (supports IUPAC degenerate bases & tails)
python hasan_primer_studio.py check CAGGAGCGAGATCCCTCCAA GGACTCATGACCACAGTCCA \
  --template template.fasta --polymerase phusion

# Harmonize one primer across IDT, Primer3, NEB Taq, Phusion & Q5 presets
python hasan_primer_studio.py harmonize GAGTCAACGGATTTGGTCGT
```

- **Run Verification, Parity & Benchmarks:**

```bash
python -m unittest discover -s tests -p "test_primer_studio.py" -v
python tests/test_parity.py
python benchmarks/benchmark_suite.py --verify
```

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

## Honest Scope &amp; Limitations

> [!NOTE]
> **Research &amp; Educational Use Only**
> - **Specificity Boundary:** In-browser and CLI thermodynamic specificity scans your template plus any user-supplied background FASTA (paralogs, pseudogenes, isoforms, related strains). It does **not** index the 3.1 Gb human genome in-browser — use the one-click **NCBI Primer-BLAST** / **UCSC isPcr** export for whole-genome screening.
> - **Experimental Validation:** qPCR assays require standard-curve validation (90–110% efficiency, `R² ≥ 0.98`, single melt peak) per MIQE guidelines before clinical or diagnostic use.
> - **Transparent Computation:** Every score is deterministic and backed by cited biophysical equations and provenance JSON — no unvalidated AI black-box claims.

<details>
<summary><b>Scientific References (click to expand)</b></summary>
<br>

1. SantaLucia J Jr (1998). Unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS* 95(4):1460–1465.
2. SantaLucia J Jr &amp; Hicks D (2004). The thermodynamics of DNA structural motifs. *Annu Rev Biophys Biomol Struct* 33:415–440.
3. Owczarzy R et al. (2004). Effects of sodium ions on DNA duplex oligomers. *Biochemistry* 43(12):3537–3554.
4. Owczarzy R et al. (2008). Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry* 47(19):5336–5353.
5. von Ahsen N, Wittwer CT, Schütz E (2001). Oligonucleotide melting temperatures under PCR conditions. *Clin Chem* 47(11):1956–1961.
6. Tataurov AV, You Y, Owczarzy R (2008). Predicting ultraviolet spectrum of single stranded and double stranded deoxyribonucleic acids. *Biophys Chem* 133:66–70.
7. Stadhouders R et al. (2010). The effect of primer-template mismatches on the detection and quantification of nucleic acids. *J Mol Diagn* 12(1):109–117.

</details>

<p align="center"><img src="assets/divider.svg" width="100%" alt="DNA divider"/></p>

<div align="center">

Use GitHub's **Cite this repository** button or [`CITATION.cff`](CITATION.cff) to cite **Hasan Primer Studio v1.0.0**.

**Hasan Primer Studio** · Crafted by **Tahir Hasan** · `WE SEEK · WE GAIN · WE GIVE` · والسلام

</div>
