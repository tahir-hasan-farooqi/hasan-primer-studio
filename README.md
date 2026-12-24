# Hasan Primer Studio

[![Verification & Parity CI](https://github.com/tahir-hasan-farooqi/hasan-primer-studio/actions/workflows/ci.yml/badge.svg)](https://github.com/tahir-hasan-farooqi/hasan-primer-studio/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-8b5cf6.svg)](LICENSE)
[![Live Studio](https://img.shields.io/badge/Live_Web_Studio-GitHub_Pages-38bdf8.svg)](https://tahir-hasan-farooqi.github.io/hasan-primer-studio/)

**Variant-Aware, Thermodynamically Harmonized PCR, qPCR, Cloning & CRISPR Primer Design Workstation**  
Created by **Tahir Hasan** (`tahir-hasan-farooqi`) · MSc Molecular & Medical Biotechnology, University of Verona

- **Live Web App (Zero Login, 100% Client-Side):** https://tahir-hasan-farooqi.github.io/hasan-primer-studio/
- **Zero-Dependency Python Core & CLI:** [`hasan_primer_studio.py`](hasan_primer_studio.py)
- **Open Benchmarks & Research Analysis:** [`benchmarks/benchmark_suite.py`](benchmarks/benchmark_suite.py) · [`docs/RESEARCH.md`](docs/RESEARCH.md)

---

## Why Hasan Primer Studio?

Existing primer tools split essential checks across disconnected websites with incompatible buffer defaults:
- **Primer3** designs primers cleanly but is genome- and variant-blind and hides penalty math behind numeric totals.
- **NCBI Primer-BLAST** screens genome similarity but scores GC and AT mismatches equivalently without nearest-neighbor thermodynamics.
- **IDT OligoAnalyzer** (`250 nM`, `0 mM Mg²⁺`) and **NEB Q5 / Phusion / Primer3** (`50–500 nM`, `1.5–2.0 mM Mg²⁺`) report **$T_m$ shifts of 4–10 °C** on the exact same primer without showing why.
- Population variants overlapping the 3′-terminal 5 nt of a primer cause **allele dropout**, yet routine web primer designers do not quantify multi-ancestry dropout risk or auto-redesign around it.

**Hasan Primer Studio** bridges these gaps inside one free, open-source, zero-login client-side web studio and identical Python engine (`< 1e-9` numerical parity verified in CI):

1. **Quantitative Multi-Ancestry Allele-Dropout Scoring + Auto-Redesign:** Parses VCF/gnomAD-style allele frequency tables (`AFR`, `AMR`, `EAS`, `NFE`, `SAS`, `grpmax`), models 3′-end distance decay and mismatch-class severity (Stadhouders et al., 2010), computes haplotype-compounded dropout probabilities ($P_{\text{dropout}}$), and automatically redesigns primer pairs with an explicit **Before vs. After $\Delta P$ reduction** readout.
2. **Pair-Aware Thermodynamic Off-Target Specificity:** Indexes user-supplied background FASTA sequences (paralogs, pseudogenes, isoforms, related strains) using a 7-mer 3′-anchor scanner + SantaLucia mismatch-penalized $\Delta G_{37}^\circ$ to predict convergent off-target amplicons (`F+R`, `F+F`, `R+R`) directly in the browser or Python CLI.
3. **Cross-Tool $T_m$ Condition Harmonizer:** Computes **SantaLucia (1998)** unified nearest-neighbor thermodynamics with full **3-regime Owczarzy (2004/2008)** monovalent/mixed/$\text{Mg}^{2+}$ salt correction (`R = sqrt([Mg²⁺]_free)/[Mon⁺]`), 1:1 dNTP $\text{Mg}^{2+}$ chelation, and DMSO correction (`−0.6 °C/%`) side-by-side across **IDT, Primer3, NEB Taq/OneTaq, NEB Phusion HF, NEB Q5**, and custom buffers.
4. **Complete Wet-Lab & Molecular Workflows:** Standard PCR, qPCR SYBR, qPCR **TaqMan hydrolysis probe** picker (no 5′-G quenching, `C ≥ G`), **Cloning 5′-tails** (separate annealed-core vs. full-primer $T_m$), **CRISPR-Cas9 genotyping** (flanking primers + asymmetric T7E1 cleavage band prediction), **degenerate IUPAC** $T_m$ range, hairpin/self-dimer/cross-dimer diagrams, interactive template/SNP map, virtual agarose gel, vendor-ready **Order Sheet CSV**, **MIQE Lab Report & Cycling Protocol**, and **Provenance JSON**.

---

## Reproducible Open Benchmark Results (`v1.0.0`)

Re-run locally anytime with `python benchmarks/benchmark_suite.py --verify`:

| Benchmark Tier | Metric | Verified Result |
|---|---|---|
| **Tier 1 (100 Diverse Primers)** | NEB Q5 vs. IDT Default mean $T_m$ shift | **+7.95 °C** (max **+10.04 °C**) |
| **Tier 1 (100 Diverse Primers)** | Wallace Rule MAE vs. SantaLucia NN | **3.19 °C** (max **8.09 °C**) |
| **Tier 2 (10 Multi-Kingdom Targets)** | Design success rate | **100.0%** (10 / 10) |
| **Tier 2 (10 Multi-Kingdom Targets)** | Mean worst-ancestry (`grpmax`) dropout: Baseline → Redesigned | **16.94% → 0.01%** (**−99.94%** reduction) |
| **Tier 2 (10 Multi-Kingdom Targets)** | Redesigned Top-1 pairs with zero 3′-anchor SNP overlap | **100.0%** (10 / 10) |
| **Tier 3 (Thermodynamic Specificity)** | 5′-mismatch paralog (extendable) flagged vs. 3′-double-mismatch paralog filtered | **100% accurate** |
| **Parity Gate (`tests/test_parity.py`)** | Python ↔ Browser JavaScript numerical agreement across all equations & modes | **`< 1e-9`** |

---

## Python CLI Quickstart (Zero External Dependencies)

Requires Python 3.10+ (standard library only):

```bash
# Design variant-aware primers with order CSV + MIQE lab report
python hasan_primer_studio.py design template.fasta \
  --task standard_pcr \
  --polymerase q5 \
  --variants snps.vcf \
  --background paralogs.fasta \
  --order-csv order_sheet.csv \
  --report miqe_report.txt

# Check an existing primer pair
python hasan_primer_studio.py check CAGGAGCGAGATCCCTCCAA GGACTCATGACCACAGTCCA \
  --template template.fasta --polymerase phusion

# Harmonize one primer across IDT, Primer3, Taq, Phusion & Q5 buffers
python hasan_primer_studio.py harmonize GAGTCAACGGATTTGGTCGT
```

---

## Verification & Tests

```bash
python -m unittest discover -s tests -p "test_primer_studio.py" -v
python tests/test_parity.py
python benchmarks/benchmark_suite.py --verify
```

---

## Honest Scope & Limitations

- **Specificity Boundary:** In-browser and local CLI thermodynamic specificity scans the template plus any user-supplied background FASTA sequences (paralogs, pseudogenes, isoforms, viral strains). It does **not** index the 3.1 Gb human reference genome inside the browser; use the built-in **one-click NCBI Primer-BLAST / UCSC isPcr** export for whole-genome screening.
- **Research & Educational Use Only:** Multi-ancestry allele-dropout probabilities and thermodynamic models are intended for research and teaching. Clinical or diagnostic assays require experimental validation (MIQE standard curves: 90–110% efficiency, $R^2 \ge 0.98$, single melt peak, and gel/sequencing confirmation).
- **No Unverified AI Claims:** All rankings and probabilities are deterministic biophysical and statistical formulas with transparent citations and provenance JSON.

---

## Scientific References

1. SantaLucia J Jr (1998). Unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *PNAS* 95(4):1460–1465.
2. SantaLucia J Jr & Hicks D (2004). The thermodynamics of DNA structural motifs. *Annu Rev Biophys Biomol Struct* 33:415–440.
3. Owczarzy R et al. (2004). Effects of sodium ions on DNA duplex oligomers. *Biochemistry* 43(12):3537–3554.
4. Owczarzy R et al. (2008). Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry* 47(19):5336–5353.
5. von Ahsen N, Wittwer CT, Schütz E (2001). Oligonucleotide melting temperatures under PCR conditions. *Clin Chem* 47(11):1956–1961.
6. Tataurov AV, You Y, Owczarzy R (2008). Predicting ultraviolet spectrum of single stranded and double stranded deoxyribonucleic acids. *Biophys Chem* 133:66–70.
7. Stadhouders R et al. (2010). The effect of primer-template mismatches on the detection and quantification of nucleic acids. *J Mol Diagn* 12(1):109–117.

## Citation

Please use GitHub's **"Cite this repository"** button or [`CITATION.cff`](CITATION.cff).

<p align="center"><i>“WE SEEK · WE GAIN · WE GIVE”</i></p>
