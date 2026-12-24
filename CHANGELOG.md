# Changelog

All notable changes to **Hasan Primer Studio** are documented in this file.

## [1.0.0] - 2026-12-24

### Added
- **Unified Python & Browser Thermodynamic Engine (`< 1e-9` parity):** SantaLucia (1998) unified nearest-neighbor enthalpy/entropy with terminal initiation & self-complementary symmetry, full 3-regime Owczarzy (2004/2008) monovalent/divalent/mixed-ion salt correction (`R = sqrt([Mg2+]_free) / [Mon+]`), dNTP $\text{Mg}^{2+}$ chelation, DMSO cosolvent correction, Marmur–Schildkraut salt-adjusted $T_m$, and Wallace rule.
- **Cross-Tool Condition Harmonizer:** Instant side-by-side $T_m$ and polymerase-specific $T_a$ across IDT OligoAnalyzer, Primer3, NEB Q5, NEB Phusion HF, NEB Taq/OneTaq, and custom buffer settings.
- **Quantitative Population-Variant Allele Dropout Scoring & Auto-Redesign:** Parses VCF/tabular SNP/gnomAD-style allele frequency tables (including multi-ancestry `AFR/AMR/EAS/NFE/SAS/grpmax`), computes position-weighted 3'-anchor dropout probability ($P_{\text{dropout}}$), and automatically redesigns primer pairs to minimize dropout risk with before/after comparison.
- **Pair-Aware Thermodynamic Off-Target Specificity Scanner:** 3'-anchor $k$-mer index + nearest-neighbor $\Delta G_{37}^\circ$ mismatch scoring for convergent amplicons (F+R, F+F, R+R) against custom background FASTA sequences, plus one-click NCBI Primer-BLAST and UCSC isPcr export.
- **Full Design & Check Modes:** Automated ranked primer pair design with explainable component-by-component penalty breakdown, manual primer pair QC, qPCR SYBR & TaqMan probe picker, cloning 5'-tail dual-$T_m$ (annealed vs. full), CRISPR genotyping flanking mode (WT vs. edited band prediction), and degenerate IUPAC primer range analysis.
- **Secondary Structure Diagrams & Physical Properties:** Hairpin stem–loop $\Delta G_{37}^\circ$/$T_m$, self-dimer & cross-dimer alignment diagrams with 3'-extension flagging, 3'-end stability, GC clamp, poly-X detection, MW, $\varepsilon_{260}$, nmol/OD, and µg/OD.
- **Interactive Visualizations & Exports:** Template/SNP/primer map, virtual agarose gel simulator (100 bp + 1 kb ladders), order-ready CSV, MIQE lab report & cycling protocol, and reproducible provenance JSON.
- **Open Validation & CI:** Automated unit tests, Python–JS parity verification, reproducible benchmark suite (`benchmarks/benchmark_suite.py`), and GitHub Actions CI.
