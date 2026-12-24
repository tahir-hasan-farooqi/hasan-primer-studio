# Hasan Primer Studio — Primer Design Tools Research

> Dusra GitHub project: precision-based primer designing tool.
> Research date: 2026-12-24. 19 mashhoor tools/websites ka jaiza: features, inputs, outputs,
> Tm/formulas, khamiyan (limitations). Aakhir mein Hasan ke tool ki feature list aur
> khamiyan door karne ka plan hai.
> Note: prices/defaults vendor pages par badalte rehte hain; yahan Dec 2026 ke sources ke mutabiq hain.
> Jahan formula/method vendor ne public nahi kiya, wahan "not disclosed" likha hai — guess nahi kiya.

---

## 1. Primer design ke bunyadi rules (sab tools inhi par chalte hain)

| Parameter | Ideal range | Wajah |
|---|---|---|
| Primer length | 18–25 nt (sweet spot 20–22) | Chhota = kam specific, lamba = slow hybridization + secondary structure |
| Tm (melting temp) | 58–65 °C, F/R farq ≤1–2 °C (max 5) | Dono primers ek hi annealing temp par chipkein |
| GC content | 40–60% | Stability; zyada GC = hairpin/dimer, kam GC = weak binding |
| GC clamp | 3' end par 1–2 G/C (last 5 nt mein) | Polymerase ki pakad mazboot; >3 G/C runs se mispriming |
| Amplicon | qPCR 70–200 bp, standard PCR 200–1000 bp | Efficiency aur gel resolution |
| Hairpin ΔG | > −2 se −5 kcal/mol (tool ke hisab se) | Hairpin primer ko band kar deta hai |
| Self/cross-dimer ΔG | > −5 kcal/mol safe, −9 ya zyada negative = problem (IDT) | Primer-dimer reagents kha jata hai, false band |
| 3' complementarity | 3 bp se zyada na ho | 3' dimer polymerase extend kar deta hai |
| Homopolymer/repeats | 4+ ek jaise bases avoid | Slippage, mispriming |
| Specificity | Genome mein single match (BLAST/in-silico PCR) | Off-target amplification rokna |
| SNP/repeat avoidance | Primer binding site par SNP/repeat na ho | Allele dropout, non-specific bands |

### Tm formulas (precision ka asal masla yahi hai)

1. **Wallace rule:** `Tm = 2(A+T) + 4(G+C)` — sirf <14 nt ke liye theek; 20+ bp par 5–10 °C ghalat ho sakta hai.
2. **Salt-adjusted (Marmur–Schildkraut type):** `Tm = 81.5 + 16.6·log10[Na+] + 0.41(%GC) − 675/N` — darmiyani accuracy.
3. **Nearest-neighbor (NN), SantaLucia 1998 unified parameters — gold standard:**
   `Tm = ΔH / (ΔS + R·ln(Ct/4)) − 273.15`
   ΔH/ΔS har dinucleotide pair (AA/TT, AT, TA, CA/TG, GT/AC, CT/AG, GA/TC, CG, GC, GG/CC)
   ke stacking se jama hote hain, initiation + symmetry corrections ke saath.
   Isi liye ek hi GC% wali do sequences ka Tm 4–6 °C farq kar sakta hai.
4. **Salt/Mg2+ corrections:** Owczarzy 2004 (monovalent Na+/K+), Owczarzy 2008 (Mg2+ + dNTP chelation:
   free Mg2+ ≈ total Mg − total dNTP). Allawi & SantaLucia 1997 parameters IDT use karta hai.
5. **Annealing temp (Ta):** aam rule Ta = kam Tm − 3 to 5 °C; polymerase-specific rules alag hain
   (masalan NEB Q5: Ta = min(Tm_low + 3, 72) jab dono >20 nt hon).

**Sab se bari khami jo har jagah mili:** ek hi primer ka Tm mukhtalif tools mein mukhtalif aata hai,
kyunki default conditions alag hain — IDT default 0.25 µM oligo, 50 mM Na+, 0 Mg2+; Primer3 default
50 nM oligo, 50 mM monovalent, 1.5 mM Mg2+, 0.6 mM dNTP. User ko pata hi nahi chalta ke farq
formula ka nahi, conditions ka hai. Hasan ke tool mein conditions hamesha saaf dikhani hain.

---

## 2. Tools ka jaiza (order se)

### 2.1 Primer3 (engine — sab ki bunyad)
- **Kya hai:** Open-source primer design engine (Rozen & Skaletsky), command-line + web.
  Primer-BLAST, PrimerQuest, OligoPerfect, Benchling, GenScript — sab andar se yahi ya is par mabni hain.
- **Inputs:** Template sequence, target/included/excluded regions, product size range,
  primer size/Tm/GC min-opt-max, mispriming library, sequence quality, salt/Mg/dNTP/oligo conc.
- **Outputs:** Ranked primer pairs penalty score ke saath, har primer ka Tm/GC/length,
  self/cross complementarity, hairpin, 3' stability, product size/Tm.
- **Formula:** NN thermodynamics; purani versions Breslauer 1986 parameters + Schildkraut-Lifson
  salt correction (divalent cations ignore) — ye is ki mashhoor purani khami thi.
  Nayi versions SantaLucia parameters + Owczarzy-type corrections support karti hain.
- **Khamiyan:**
  - Sirf diye gaye template ko dekhta hai — genome-wide specificity bilkul nahi; top pair
    order karne se pehle alag BLAST lazmi hai (sab se aam ghalti).
  - IUPAC degenerate primers model nahi karta.
  - Bisulfite/methylation primers ke rules nahi (MethPrimer chahiye).
  - Long-range PCR (>3–5 kb) ke liye mozoon nahi.
  - Penalty weights user ko khud samajhne parte hain; ghalat weights = ghalat ranking.
  - Interface purana, parameters ki bharmaar, beginner confuse.
- **Source:** https://academic.oup.com/bioinformatics/article/23/10/1289/197299 ,
  https://bioinfo.UT.Ee/primer3-0.4.0/input-help.htm

### 2.2 Primer3Plus (Primer3 ka behtar web interface)
- **Features:** 5 tasks — Detection, Cloning, Sequencing, Primer List, Primer Check.
  FASTA/EMBL upload, settings tabs mein chhupi hui, settings/primers local save, order form integration.
- **Inputs/Outputs:** Primer3 wale hi, magar task-based asaan form; ranked pairs.
- **Formula:** Primer3 engine hi hai.
- **Khamiyan:** Specificity check nahi; design purana UI; batch design kamzor;
  cloning task mein position fixed honay se aksar low-quality primers.
- **Source:** https://pmc.ncbi.nlm.nih.gov:443/articles/PMC1933133/ ,
  https://www.bioinformatics.nl/cgi-bin/primer3plus/primer3plusHelp.cgi

### 2.3 NCBI Primer-BLAST (specificity ka badshah)
- **Features:** Primer3 se design + BLAST + Needleman-Wunsch global alignment se specificity check.
  Forward-reverse ke saath forward-forward aur reverse-reverse pairs bhi check.
  Organism/database select (RefSeq mRNA/genome, nr), Entrez query, XM/XR exclude,
  mismatch stringency (total mismatches + 3' end ke last bp mein mismatches).
- **Inputs:** Accession, FASTA, file upload, ya apne F/R primers sirf check ke liye.
- **Outputs:** Specific pairs, off-target products ki list, Tm/GC, product size.
- **Formula:** Primer3 NN Tm; specificity sequence similarity par hai.
- **Khamiyan:**
  - Specificity sirf similarity hai, thermodynamics nahi — GC match aur AT match BLAST mein
    barabar score, halanke GC zyada stable; kuch stable off-target miss ho sakte hain.
  - Local version nahi; sirf NCBI databases, custom database nahi.
  - Probe design nahi; in-silico PCR/gel simulation nahi.
  - Slow, khaas kar organism specify na karo to; interface purana aur confusing.
  - Primer3 ki khamiyan inherit karta hai.
- **Source:** https://www.ncbi.nlm.nih.gov/tools/primer-blast/index.cgi?CMD=Request ,
  https://pmc.ncbi.nlm.nih.gov/articles/PMC6700205/

### 2.4 IDT OligoAnalyzer (oligo check karne ka standard)
- **Features:** Design nahi, analysis: Tm, GC%, MW, extinction coefficient, µg/OD, nmol/OD,
  complement; hairpin (mfold/Zuker), self-dimer, hetero-dimer ΔG ke saath; Tm mismatch;
  NCBI BLAST link; DNA/RNA/modified bases (150+ modifications, LNA waghera).
- **Inputs:** Ek oligo 5'→3', concentrations (oligo, Na+, K+, Mg2+, dNTP), target type DNA/RNA.
- **Outputs:** Physical properties + secondary structure diagrams ΔG/Tm ke saath.
  IDT guidance: dimer ΔG −9 kcal/mol ya zyada negative = problem; hairpin Tm reaction temp se kam ho.
- **Formula:** Allawi & SantaLucia 1997 NN; Owczarzy 2004 Na+, Owczarzy 2008 Mg2+/dNTP.
  Default 0.25 µM, 50 mM Na+, 0 Mg2+ — is liye IDT Tm aksar Primer3 se kam aata hai.
- **Khamiyan:** Account/sign-in lazmi ho gaya hai; ek waqt mein ek oligo (batch kamzor);
  design nahi karta; default conditions PCR buffer se match nahi karte, user confuse hota hai.
- **Source:** https://www.idtDNA.com/calc/analyzer/ ,
  https://www.idtdna.com/page/support-and-education/decoded-plus/using-the-oligoanalyzer-program/

### 2.5 IDT PrimerQuest (qPCR assay design)
- **Features:** PCR (2 primers), qPCR probe (5' nuclease), qPCR dye, custom; ~45 parameters;
  batch 50 sequences; exon junction/SNP/CNV-aware design; dimer checks; Excel download; order integration.
- **Inputs:** FASTA, GenBank accession, Excel upload; reaction conditions (Mg2+, Na+, primer conc).
- **Outputs:** Top 5 assays graphical amplicon map ke saath, sequences/Tm/GC.
- **Formula:** Primer3-based engine + IDT thermodynamics (exact weights not disclosed).
  Fixed quality rules: polybase ≤3, ΔTm ≤3 °C, probe 5' G avoid.
- **Khamiyan:** Sign-in lazmi; specificity ke liye alag BLAST link-out; design criteria kuch fixed
  (user badal nahi sakta); vendor lock-in ordering ki taraf.
- **Source:** https://www.idtdna.com/Primerquest/home/Index ,
  https://sg.idtdna.com/page/support-and-education/decoded-plus/design-efficient-pcr-and-qpcr-primers-and-probes-using-online-tools/

### 2.6 SnapGene (cloning labs ka pasandeeda, paid)
- **Features:** Plasmid map par primers visual, manual/auto design cloning simulations mein
  (Gibson, restriction, mutagenesis), 5' extensions/tails, PCR simulation,
  multiple binding location warning, order-ready export.
- **Inputs:** Sequence file (annotated), selected region, extensions.
- **Outputs:** Map + primer list, annealed portion ka Tm alag se.
- **Formula:** NN thermodynamic Tm, sirf annealed hisse ka (tails shamil nahi) — ye achhi baat hai.
- **Khamiyan:** Paid — student $149/yr, academic $360/yr, corporate $1,945/yr (Dec 2026 sources);
  desktop app; batch design nahi (ek pair ek waqt); NCBI BLAST specificity nahi;
  SNP/repeat screening nahi; subscription khatam = Viewer mode, aksar functions band.
- **Source:** https://saaspicks.org/blog/best-primer-design-software-for-molecular-cloning/ ,
  http://tekenza.com/blog/best-primer-design-software/

### 2.7 Benchling (team/cloud platform)
- **Features:** Primer Wizard (task-based) + manual design tab; hairpin/dimer ΔG visualization;
  enzyme sites add; primers registered objects history/version ke saath; ELN/registry integration;
  GenBank import/export; design across junctions, partial design, force location.
- **Inputs:** Sequence record, target region, min/opt/max GC/Tm/size, 3' GC clamp, amplicon 200–1000 default.
- **Outputs:** Candidate primers sequence map par, save/share, materials list.
- **Formula:** Primer3-backed (sources ke mutabiq); exact parameters not fully disclosed.
- **Khamiyan:** Academic free, commercial quote-only (mehnga); bare genome/large region par
  Wizard slow/error (khud Benchling help mein tasleem); SNP/repeat screening aur multiplex
  cross-dimer analysis kamzor; structured inputs ad-hoc design ko slow karte hain.
- **Source:** https://help.benchling.com/hc/en-us/articles/39072057302541-Use-primers ,
  https://help.benchling.com/hc/en-us/articles/14383972022925-Why-can-t-I-generate-Primers-using-the-Benchling-Primer-Wizard-for-certain-genes

### 2.8 Eurofins Genomics PCR Primer Design Tool (free, simple)
- **Features:** Prime+ (GCG Wisconsin Package) engine; target segment start/end; 3' clamp choice;
  self/cross-dimer evaluation; har pair ke saath proposed annealing temperature; cart integration.
  Alag qPCR assay + sequencing primer tools bhi. (EU site par Primer3-based version bhi hai.)
- **Inputs:** FASTA paste, primer length/GC/Tm limits, amplicon ≤5,000 bp, salt (default 50 mM), primer conc (default 50 nM).
- **Outputs:** Pairs table: sequence, Ta, position, length, GC%, Tm, order button.
- **Formula:** Primer Tm NN — Borer 1974 model, SantaLucia salt dependence (site par 1986 likha hai,
  asal paper 1998 hai — documentation ki ghalti ki misaal); amplicon Tm Baldino/Rychlik method.
- **Khamiyan:** Genome specificity screen nahi; ambiguous/degenerate sites par primer nahi banata;
  product cap 5,000 bp; deep parameter control Primer3 jaisa nahi; batch/multiplex nahi.
- **Source:** https://eurofinsgenomics.com/en/resources/tools/pcr-primer-design-tool/ ,
  https://eurofinsgenomics.eu/en/ecom/tools/pcr-primer-design.aspx

### 2.9 Thermo Fisher OligoPerfect Designer (free cloud, sign-in)
- **Features:** Primer3-based; 3 applications — Endpoint PCR, CE sequencing (spacing),
  Cloning (restriction/protease sites, Gateway/TOPO tails); 50 templates ek saath (har ≤10 kb);
  visual primer layout; modifications/purification/price + cart; project save.
- **Inputs:** FASTA paste/drag-drop, included/excluded regions, product size, length/Tm/GC, reaction conditions.
- **Outputs:** Candidate list, review page: sequence/length/strand/GC/Tm/price.
- **Formula:** Primer3 algorithm (vendor kehta hai); Tm method ki tafseel not disclosed.
  Thermo ki aam guidance Tm 65–75 °C, farq ≤5 °C — dusre tools se mukhtalif, confusion.
- **Khamiyan:** Thermo Cloud sign-in lazmi; specificity database check nahi;
  cloning region fixed ho to "no primers found" aam; vendor lock-in.
- **Source:** https://www.thermofisher.com/ls/en/home/life-science/oligonucleotides-primers-probes-genes/custom-dna-oligos/oligo-design-tools.html ,
  https://documents.thermofisher.com/TFS-Assets/BID/Reference-Materials/oligoperfect-primer-designer-demo-guide-other.pdf

### 2.10 GenScript Primer Design + TaqMan Tool (free)
- **Features:** Standard PCR advanced designer (Primer3-style pura parameter set: size/Tm/GC
  min-opt-max, max self-comp, poly-X, GC clamp, mispriming, penalty weights) +
  alag Real-time PCR (TaqMan) primer/probe tool: amplicon/Tm customize, exon junction crossing option.
  Oligo calculator (Tm/MW/µg-OD) bhi.
- **Inputs:** Sequence, targets/included/excluded, start codon position, quality scores, salt/oligo conc.
- **Outputs:** Ranked primers/probes Tm/GC/amplicon/hairpin info ke saath.
- **Formula:** NN inside design suite, salt/Mg correction (exact set not disclosed).
- **Khamiyan:** Advanced form Primer3 jaisa hi overwhelming; specificity screen wazeh nahi;
  registration ki taraf dhakelta hai; documentation kamzor.
- **Source:** https://www.genscript.com/tools/pcr-primers-designer/advanced ,
  https://toptipbio.com/free-primer-design-programs/

### 2.11 Geneious Prime (full workbench, paid)
- **Features:** Primer + hybridization probe design target region/poori sequence par,
  basic + degenerate primers, template par extra binding sites test, hairpin/dimer screening,
  alignment/assembly/cloning/CRISPR/NGS ek hi suite mein, searchable primer database, PCR simulation.
- **Inputs:** Sequence documents, design criteria.
- **Outputs:** Primers annotations ke saath, reports.
- **Formula:** NN-based screening (exact set not disclosed in sources).
- **Khamiyan:** Mehnga — student $200/yr, academic $660/yr, corporate $2,350/yr;
  sirf primer ke liye overkill; expiry par restricted mode; genome-wide specificity ke liye
  phir bhi Primer-BLAST chahiye.
- **Source:** https://saaspicks.org/blog/best-qpcr-primer-design-tools/ ,
  https://ainotely.com/blog/best-primer-design-software-comparison/

### 2.12 Beacon Designer (PREMIER Biosoft, qPCR/multiplex specialist, paid)
- **Features:** SYBR Green, TaqMan, LNA probes, molecular beacons, FRET, Scorpions, NASBA,
  HRMA, MethyLight; multiplex up to 5 sequences ek tube; BLAST cross-homology regions avoid;
  template secondary structure (mfold) avoid; SNP allele discrimination; CpG island prediction.
- **Inputs:** Template/accession, assay chemistry, parameters.
- **Outputs:** Ranked primer/probe sets, graphical homology/structure view, export ordering/database ke liye.
- **Formula:** NN Tm SantaLucia values; har mumkin oligo har position par score (statistical optimization).
- **Khamiyan:** Paid institutional ~$2,085 (list $2,885, Dec 2026 source); desktop, purana interface;
  aam PCR/cloning ke liye zyada; seekhna mushkil.
- **Source:** https://www.premierbiosoft.com/molecular_beacons/featuresbd/taqman.html ,
  https://www.premierbiosoft.com/molecular_beacons/whybuybd/multiplex_pcr.html

### 2.13 Primer Premier (PREMIER Biosoft, paid)
- **Features:** PCR, multiplex, SNP genotyping primer design, gehri secondary-structure screening.
- **Khamiyan:** Paid institutional ~$985 (list $1,385); quote/licence model; web version nahi;
  aam user ke liye mehnga aur purana workflow.
- **Source:** http://tekenza.com/blog/best-primer-design-software/

### 2.14 MFEprimer (specificity QC, free/open-source)
- **Features:** Design nahi, quality control: non-specific amplicons, self/cross-dimers, hairpins,
  SNP in binding site check; degenerate + multiple primers; CLI + JSON output pipeline ke liye;
  k-mer index se tez genome search.
- **Inputs:** Primer pair(s) FASTA, genome/transcriptome database (curated ya custom local).
- **Outputs:** Specific/non-specific amplicons sequence/Tm/size ke saath, binding sites, ΔG.
- **Formula:** NN thermodynamics binding stability — BLAST se behtar, kyunki GC/AT match ka
  farq aur mismatch contribution (masalan G-G −2.2 kcal/mol) count hota hai.
- **Khamiyan:** Design step nahi (Primer3 se pehle design, phir ye QC);
  web databases mehdood species; purani versions mein dangling ends/intramolecular folding
  thermodynamics mein shamil nahi tha; bare repeat-rich genomes par k-mer tuning chahiye.
- **Source:** https://academic.oup.com/nar/article/47/W1/W610/5486745 ,
  https://academic.oup.com/nar/article/40/W1/W205/1751577

### 2.15 NEB Tm Calculator (polymerase-specific Tm/Ta)
- **Features:** Sirf Tm/Ta, magar polymerase/buffer ke hisab se: Q5, Phusion, Taq, OneTaq waghera
  (22 products/buffers sources mein); primer conc, salt, Mg2+, dNTP, DMSO adjust;
  GC-rich enhancer/DMSO suggestion ki bunyad.
- **Inputs:** F/R primer sequences, polymerase select.
- **Outputs:** Har primer Tm, recommended annealing temperature.
- **Formula:** SantaLucia 1998 NN + polymerase-specific salt corrections aur Ta rules
  (Q5 rule upar dekho). Cross-tool Tm 10+ °C tak farq kar sakta hai agar conditions match na hon.
- **Khamiyan:** Design nahi, hairpin/dimer/specificity check nahi; sirf NEB buffers;
  asal algorithm public documentation mein mukammal nahi.
- **Source:** https://zitniklab.hms.harvard.edu/ToolUniverse/tools/neb_tm_tools.html ,
  https://proteiniq.io/app/tm-calculator

### 2.16 QuantPrime (high-throughput qPCR, free)
- **Features:** Automated qPCR primer design + specificity testing, 295 species transcriptomes,
  exon-intron border + splice variant aware, genomic DNA amplification avoid (exon-exon junction),
  protocols: SYBR (splice hits allowed/not), endpoint PCR; web + local download; batch.
- **Inputs:** Transcript IDs/project, protocol parameters.
- **Outputs:** Ranked pairs specificity rank (acceptable/good/very good) ke saath.
  Experimental success >96% report hua (Arabidopsis/barley/algae).
- **Formula:** Primer3-style design + BLAST specificity.
- **Khamiyan:** BLAST local alignment — primer ends par alignment loss, specificity kam accurate;
  multiple mismatches walay targets ki sensitivity kam; mismatch number/position control mehdood;
  ek test mein 13.4% primers ke unintended targets (≤5 mismatches) Primer-BLAST ne pakre;
  purana (2008), interface/annotations purane.
- **Source:** https://link.springer.com/article/10.1186/1471-2105-9-465 ,
  https://link.springer.com/article/10.1007/s11756-025-02088-y

### 2.17 OligoArchitect (Sigma-Aldrich/Merck, free)
- **Features:** Beacon Designer engine par qPCR primer/probe design; SYBR + dual-labeled probes;
  homology search, template secondary structure, exon splice site design, MIQE compliance help,
  template ≤10,000 bp, multiplex/alternative designs, Excel export + email ordering.
- **Inputs:** Sequence, assay module, SNP add/delete, primer/probe parameters
  (homopolymer, GC clamp, max ΔTm).
- **Outputs:** Ranked assays quality rating ke saath.
- **Formula:** Beacon Designer NN (SantaLucia).
- **Khamiyan:** Sign-in; vendor ordering ki taraf; aam cloning/endpoint design mehdood;
  engine proprietary, parameters ki transparency kam.
- **Source:** https://www.sigmaaldrich.com/GB/en/technical-documents/technical-article/genomics/pcr/oligoarchitect-online ,
  https://www.selectscience.net/article/sigma-life-science-enhances-oligoarchitect-online-qpcr-tool

### 2.18 MethPrimer (bisulfite/methylation specialist, free)
- **Features:** CpG island prediction (sliding window), BSP primers (CpG-free, zyada CpG span),
  MSP primers (methylated/unmethylated alag pairs), bisulfite conversion simulation.
- **Inputs:** Genomic sequence, island/product/primer parameters.
- **Outputs:** BSP/MSP pairs, island map.
- **Formula:** Primer3 algorithms self/pair complementarity ke liye + bisulfite-specific rules
  (non-CpG C count, primer CpG count, 3' CpG constraint, lambe primers 26–35 nt, product 100–300 bp).
- **Khamiyan:** Sirf methylation; repeat/vector check nahi; purana interface;
  degenerate base (Y/R) handling mehdood; specificity BLAST nahi.
- **Source:** https://www.methprimer.com/faq.html

### 2.19 UCSC In-Silico PCR (isPcr — specificity visual check, free)
- **Features:** F/R pair ko chune hue genome assembly par chalata hai, predicted amplicon(s)
  coordinates + sequence, Genome Browser track link (exons/introns/SNP/repeats context).
- **Inputs:** Forward/reverse primer (≥15 bases), genome/assembly, max product, min perfect/good 3' match.
- **Outputs:** FASTA amplicons, primer match uppercase, mismatches lowercase, Tm (50 mM salt, 50 nM).
- **Formula:** Indexing exact/near match; 100% identical matches ke liye optimized.
- **Khamiyan:** Off-target guarantee nahi — mismatch walay binding sites miss ho sakte hain,
  khud kehta hai Primer-BLAST se additional validation karo; design/Tm optimization nahi;
  sirf UCSC assemblies.
- **Source:** https://genome.bio.fsu.edu/cgi-bin/hgPcr?hgsid=242367_5yScAQIHL2tEyAT6rmo2rvmJyM9H ,
  https://skillmd.com/skills/gptomics/bio-primer-design-primer-specificity

---

## 3. Comparison table (ek nazar)

| Tool | Free? | Design | Specificity | Hairpin/Dimer ΔG | qPCR probe | Batch | Sab se bari khami |
|---|---|---|---|---|---|---|---|
| Primer3 | Haan | Haan | Nahi | Haan | Internal oligo | CLI haan | Genome blind |
| Primer3Plus | Haan | Haan | Nahi | Haan | Internal oligo | Kamzor | Purana UI |
| Primer-BLAST | Haan | Haan | Haan (BLAST) | Mehdood | Nahi | Nahi | Thermodynamics nahi, slow |
| IDT OligoAnalyzer | Account | Nahi | BLAST link | Haan (behtreen) | Nahi | Nahi | Ek oligo, sign-in |
| IDT PrimerQuest | Account | Haan | Link-out | Haan | Haan | 50 | Fixed criteria, sign-in |
| SnapGene | $149+/yr | Haan | Template only | Warning | Nahi | Nahi | Paid, desktop |
| Benchling | Academic free | Haan | Mehdood | Haan | Mehdood | Kuch | Bare genome par slow |
| Eurofins | Haan | Haan | Nahi | Haan | Alag tool | Nahi | Cap 5 kb, simple |
| Thermo OligoPerfect | Account | Haan | Nahi | Hairpin Tm | Nahi | 50 | Sign-in, lock-in |
| GenScript | Haan | Haan | Wazeh nahi | Haan | TaqMan tool | Kuch | Form overwhelming |
| Geneious | $200+/yr | Haan | Template | Haan | Haan | Haan | Mehnga overkill |
| Beacon Designer | ~$2,085 | Haan | BLAST avoid | Haan | Haan (sab) | Multiplex 5 | Mehnga, purana |
| Primer Premier | ~$985 | Haan | Mehdood | Haan | Mehdood | Multiplex | Paid desktop |
| MFEprimer | Haan | Nahi | Haan (thermo) | Haan | Nahi | CLI haan | Design nahi |
| NEB Tm Calc | Haan | Nahi | Nahi | Nahi | Nahi | Kuch | Sirf Tm/Ta |
| QuantPrime | Haan | qPCR | BLAST | Mehdood | Mehdood | Haan | Purana, BLAST limits |
| OligoArchitect | Account | qPCR | Homology | Haan | Haan | Mehdood | Sign-in, proprietary |
| MethPrimer | Haan | Bisulfite | Nahi | Primer3 se | Nahi | Nahi | Sirf methylation |
| UCSC isPcr | Haan | Nahi | Visual | Nahi | Nahi | CLI | Mismatch miss |

---

## 4. Sab tools ki mushtarika khamiyan (Hasan ka mauqa yahi hai)

1. **Tm confusion:** Har tool ka default salt/Mg/conc alag, user ko wajah nahi batayi jati.
   Ek hi primer 50–65 °C tak dikh sakta hai. Koi tool conditions ko result ke saath
   prominent nahi dikhata, na polymerase preset aam hai (NEB ke ilawa).
2. **Design aur specificity alag alag:** Primer3 design karta hai magar genome nahi dekhta;
   Primer-BLAST/MFEprimer check karte hain magar design flow se alag hain. User ko 3-4 websites
   ghoomna parta hai, sequences copy-paste mein ghalti hoti hai.
3. **Specificity thermodynamics-free:** BLAST similarity GC/AT aur mismatch position ka
   asal asar nahi napta; MFEprimer behtar hai magar design se juda hai.
4. **Purane/bure interfaces:** Primer3/Primer-BLAST/GenScript forms 2000s ke hain;
   parameters ki deewar, koi visual map/graph nahi, mobile par bekaar.
5. **Sign-in/paywall:** IDT, Thermo, Sigma free keh kar account mangte hain;
   SnapGene/Geneious/Beacon student ke liye mehnge.
6. **Wajah nahi batate:** Score/penalty milta hai magar "ye pair kyun best hai, kahan risk hai"
   plain language mein koi nahi samjhata. Beginner ke liye black box.
7. **SNP/repeat/template structure:** Aksar tools binding site par SNP, repeat, ya template
   secondary structure check nahi karte (Beacon/QuantPrime kuch karte hain).
8. **Degenerate/bisulfite/multiplex:** Har ek ke liye alag tool; ek jagah sab nahi.
9. **Exports kamzor:** Order sheet, lab report, protocol (cycling conditions) ek saath nahi milta;
   MIQE-style report sirf kuch qPCR tools dete hain.
10. **Validation ki shaffafiyat nahi:** Formula, parameter set, version, conditions result par
    likhe nahi hote — research mein cite/reproduce karna mushkil.

---

## 5. Hasan Primer Studio — feature list aur khamiyan door karne ka plan

### 5.1 Bunyadi usool (Hasan Codon Studio wale hi)
- Ek hi input deck: paste / FASTA / file upload, sample sequences, live counter.
- Precision: har formula established source se, conditions hamesha result ke saath displayed.
- Hasan theme: dark liquid-glass #080613, purple/violet/blue, Rajdhani/Inter/JetBrains Mono,
  round embroidered logo, themed dropdowns above all containers, default cursor, SEO + responsive.
- Humanized code/design, Hasan branding har jagah, comments/console logs nahi.
- Accuracy pehle verify, phir finalize — JS aur Python core exact match tests ke saath.

### 5.2 MVP features (pehla version — 22 features ki tarz par)
1. **Design mode:** Template se F/R pairs ranked (Primer3-style penalty, apna engine):
   length/Tm/GC/product size min-opt-max, target/included/excluded regions.
2. **Check mode:** Apne F/R primers paste karo, poori QC report.
3. **Tm teen methods ek saath:** Wallace, salt-adjusted, SantaLucia 1998 NN —
   taake user dekhe farq kyun hai; NN ko "recommended" mark karo.
4. **Reaction conditions panel:** Na+/K+, Mg2+, dNTP, primer conc, DMSO —
   Owczarzy 2004/2008 corrections, free Mg2+ calculation displayed.
5. **Polymerase presets:** Taq, Phusion, Q5-type buffers (NEB-style Ta rules) + custom.
6. **Annealing temperature** har pair ke saath, formula likha hua.
7. **GC%, GC clamp check, homopolymer/repeat runs, 3' stability ΔG.**
8. **Hairpin ΔG/Tm** har primer ka, structure diagram.
9. **Self-dimer + cross-dimer ΔG**, 3' complementarity highlight, alignment diagram.
10. **Amplicon:** size, GC%, Tm, sequence preview, gel band simulation (size ladder par band).
11. **Visual map:** Template par primer binding positions, target region, product — SnapGene-style
    magar web par free.
12. **Score breakdown:** Har pair ka penalty hissa-ba-hissa (Tm, GC, dimer, hairpin...) —
    black box nahi, "kyun best hai" plain English/Roman Urdu explanation har metric ke saath.
13. **Cloning tails:** 5' extension add karo (restriction sites list EcoRI/BamHI/HindIII/BsaI/BsmBI,
    Gibson overlap), Tm sirf annealed hisse ka alag, full primer ka alag — SnapGene wali achhai.
14. **qPCR mode:** Amplicon 70–200, probe (TaqMan) design option, exon-junction note.
15. **Degenerate primers:** IUPAC codes support, Tm range (min-max) — Primer3 ki khami door.
16. **Batch mode:** Kai templates/primer pairs ek saath, table results.
17. **Specificity guidance:** Template ke andar mispriming check (ectopic sites) +
    one-click Primer-BLAST / UCSC isPcr ke liye ready copy/export (genome database
    browser mein nahi chal sakta — ye limit saaf likho, jhooti specificity claim nahi).
18. **SNP/repeat warning:** User SNP positions de to binding site overlap flag;
    repeat/homopolymer regions template par highlight.
19. **Exports:** CSV, FASTA, order sheet (name/sequence/scale/purification columns),
    lab report txt (conditions + formulas + cycling protocol), copy buttons.
20. **Python core** `hasan_primer_studio.py` — wohi calculations, JS se exact match tests.
21. **Validation page/section:** Known primers par IDT/Primer3/NEB se comparison table,
    parameter sets aur references (SantaLucia 1998, Owczarzy 2004/2008, Allawi & SantaLucia 1997).
22. **Presets:** Standard PCR, qPCR SYBR, qPCR probe, cloning, sequencing, bisulfite note —
    ek click mein sahi parameters, beginner ke liye.

### 5.3 Baad ke versions (V2+)
- Multiplex cross-dimer matrix (Beacon wali taqat, free web par).
- Bisulfite mode (MethPrimer rules: BSP/MSP, CpG island prediction).
- Mismatch Tm calculator (IDT Tm Mismatch jaisa), modified bases (LNA waghera) Tm adjustment.
- Template secondary structure folding warning (ViennaRNA-style ΔG, 5' region).
- In-silico PCR chhote custom database (user FASTA upload) par — MFEprimer tarz thermodynamic check.
- MIQE checklist report qPCR ke liye.

### 5.4 Khamiyan door karne ka plan (tool-by-tool jawab)
| Khami | Hasan Primer Studio ka jawab |
|---|---|
| Tm har tool mein alag, wajah gayab | Conditions panel + teen methods + formula har result ke saath |
| Design/specificity alag websites | Ek deck: design + QC + mispriming + Primer-BLAST ready export |
| BLAST specificity thermodynamics-free | ΔG-based dimer/hairpin/mispriming scoring, 3' end weight zyada |
| Purana interface, mobile bekaar | Hasan theme, visual map/charts, responsive, themed dropdowns |
| Sign-in/paywall | Bilkul free, no account, GitHub Pages live |
| Black-box score | Penalty breakdown + plain-language interpretation har metric |
| SNP/repeat ignore | SNP position flag + repeat highlight |
| Degenerate support nahi | IUPAC + Tm range |
| Export/protocol nahi | Order sheet + lab report + cycling protocol ek click |
| Formula/version gayab | References + parameter set + validation table site par |

### 5.5 Accuracy/validation plan (finalize se pehle lazmi)
- NN Tm ko Biopython `MeltingTemp.Tm_NN` aur primer3-py se cross-check, kai sequences/conditions.
- Hairpin/dimer ΔG ko IDT OligoAnalyzer ke published thresholds (−9 dimer) se compare.
- Known published primer pairs (masalan GAPDH, insulin, lacZ) par design/check test.
- JS vs Python exact match test suite, Hasan Codon Studio ki tarz par.
- Edge cases: GC-rich, AT-rich, homopolymer, degenerate, chhota/lamba template, no-pair-found
  par wajah ke saath message (khali error nahi).

---

## 6. Sources
Upar har tool ke section mein source links diye gaye hain. Aham review/paper sources:
- Primer development open-access platforms review: https://link.springer.com/article/10.1007/s11756-025-02088-y
- In-silico oligonucleotide design challenges: https://pmc.ncbi.nlm.nih.gov/articles/PMC6700205/
- Primer3 enhancements: https://academic.oup.com/bioinformatics/article/23/10/1289/197299
- MFEprimer-3.0: https://academic.oup.com/nar/article/47/W1/W610/5486745
- QuantPrime: https://link.springer.com/article/10.1186/1471-2105-9-465
- IDT SciTools: https://academic.oup.com/nar/article/36/suppl_2/W163/2505801?login=false

---

## 7. Deep inspection update (2026-12-24) — kya asal mein dekha, kya nahi dekha

> Hasan ki hidayat par websites ek ek karke khol kar andar ke options/settings dekhe gaye.
> Iman-dari wala usool: jo page khula aur options nazar aaye, wahi "dekha" likha hai.
> Jo sign-in gated tha ya timeout hua, wo saaf "nahi dekha" hai — us ki maloomat
> sirf public documentation/papers se hai, andar ja kar nahi dekhi gayi.

### 7.1 Status table

| Website | Status | Note |
|---|---|---|
| Primer3Plus | Dekha | Main form + tabs nazar aaye |
| NCBI Primer-BLAST | Dekha | Poora form, saare sections |
| Eurofins PCR Primer Design | Dekha | Instructions + form + results table structure |
| GenScript Advanced Primer Design | Dekha | Poora advanced form, penalty weights tak |
| NEB Tm Calculator | Dekha | Polymerase select + primer inputs + DMSO |
| UCSC In-Silico PCR (hgPcr) | Dekha | Configuration options saare |
| MethPrimer | Dekha | CpG island + BSP/MSP options |
| MFEprimer | Dekha | QC inputs, genome database, dimer/hairpin settings |
| IDT OligoAnalyzer | **Nahi dekha (sign-in gated)** | Account ke baghair andar ke options nahi khule; maloomat IDT public docs/paper se |
| IDT PrimerQuest | **Nahi dekha (sign-in gated)** | Account ke baghair andar nahi dekha; maloomat IDT public docs se |
| Thermo OligoPerfect | **Nahi dekha (sign-in gated)** | Thermo Cloud sign-in lazmi; maloomat public demo guide/docs se |
| QuantPrime | **Nahi dekha (timeout)** | Site load nahi hui/timeout; maloomat sirf paper (Arvidsson et al. 2008) aur review se |

### 7.2 Har site ke asal dekhe gaye options/settings

**Primer3Plus** — Tabs: Main, General Settings, Advanced Settings, Internal Oligo,
Penalty Weights, Sequence Quality. Main par: Sequence Id, mark selected region,
Excluded Regions `< >`, Targets `[ ]`, Included Region `{ }`, pick left primer /
hybridization probe (internal oligo) / right primer (5'->3' opposite strand),
ya apne primers paste karne ke boxes. Note: purani bioinformatics.nl instance
retire ho rahi hai, primer3plus.com par move ka notice page par saaf likha tha,
aur "P3W v0.4.0 Def" server settings load karne ki hidayat bhi.

**NCBI Primer-BLAST** — Sections: PCR Template (accession/gi/FASTA, file upload,
range From–To, forward/reverse primer), Primer Parameters (apna forward primer
5'->3' plus strand, apna reverse primer 5'->3' minus strand, PCR product size
Min–Max, # of primers to return, Tm Min/Opt/Max + Max Tm difference,
"Prefer primers at 3' side" checkbox), Exon/intron selection (exon junction span,
exon junction match Min 5'/Min 3'/Max 3' match, intron inclusion checkbox,
intron length range Min–Max), Primer Pair Specificity Checking (specificity check
enable, search mode, database, accession/FASTA/assembly ya file upload, exclude
XM/XR predicted RefSeq, exclude uncultured/environmental, organism name/taxonomy id,
Entrez query, stringency: total mismatches + last bp 3' end mismatches,
ignore targets with ≥N mismatches, max target amplicon size, allow splice variants),
Show results in new window, Use new graphic view. Default se alag values yellow
highlight hoti hain — ye achhi transparency hai, Hasan tool mein bhi honi chahiye.

**Eurofins** — Target Sequence (FASTA, degenerate bases accept magar un sites par
primer nahi), Design Parameters (complete sequence ya segment start/end, 3' clamp
base choice, max Tm difference), Primer Criteria (length min/max <100 nt, GC,
Tm — Borer 1974 NN + SantaLucia salt; page par saal 1986 likha hai jo asal mein
1998 hai), Amplicon Criteria (product size max 5,000 bp, amplicon GC/Tm range —
Baldino 1989 / Rychlik 1990 methods), Reaction Conditions (salt default 50 mM,
range 0.1–50 mM; primer conc default 50 nM, range 0.1–50 nM), self/cross-dimer
evaluation, results table: No./Name/Sequence/Ta/Start...End/Length/GC%/Tm/Order,
Order Primers cart button.

**GenScript Advanced** — Primer Name, Number To Return, Sequence, Left primer /
Hybridization probe / Right primer inputs, Targets, Included/Excluded Regions,
Start Codon Position, Sequence Quality + Min Sequence Quality + Min End Sequence
Quality + Quality Range Min/Max. Primer Condition Details table (Min/Opt/Max):
Primer Size, Primer Tm, Primer GC%; Max Tm Difference, Max Self Comp, Max #N's,
Max 3' Self Comp, Max Poly-X, GC Clamp, Inside/Outside Target Penalty,
First Base Index, Salt Concentration, Annealing Oligo Concentration,
Max 3' Stability, Max Mispriming, Pair Max Mispriming. Product Details:
Product Size, Product Tm (Min/Opt/Max). Objective Function Penalty Weights
(primers): Tm Lt/Gt, Size Lt/Gt, GC% Lt/Gt, Self Complementarity,
3' Self Complementarity, #N's, Mispriming, Sequence Quality, End Sequence Quality,
Position Penalty, End Stability. Penalty Weights (pairs): Product Size Lt/Gt,
Product Tm Lt/Gt, Tm Difference, Any Complementarity, 3' Complementarity,
Pair Mispriming, Primer Penalty Weight, Hyb Oligo Penalty Weight.
Ye Primer3 ka hi form hai — taqatwar magar beginner ke liye deewar.

**NEB Tm Calculator** — Forward primer (5'->3'), Reverse primer (optional),
polymerase/product select (Q5, Phusion, Taq, OneTaq waghera — buffer salt
polymerase ke hisab se), DMSO % input. Output: har primer Tm + recommended
annealing temperature Ta, polymerase-specific rule se (Q5 Ta Tm se 0–3 °C upar,
Taq Tm −5 °C, DMSO correction −0.6 °C per 1%). Design/hairpin/dimer check nahi.

**UCSC In-Silico PCR** — Configuration: Genome and Assembly select, Target
(genome assembly ya transcribed sequences), Forward Primer (≥15 bases),
Reverse Primer (opposite strand, ≥15 bases), Max Product Size,
Min Perfect Match (3' end exact match bases, minimum 15), Min Good Match
(3' end par 2/3 bases match), Flip Reverse Primer checkbox,
Append to existing PCR result. Output FASTA amplicons, match uppercase /
mismatch lowercase, Genome Browser track link. Page khud kehta hai off-target
guarantee nahi, 100% identical matches ke liye optimized hai.

**MethPrimer** — DNA sequence input (koi bhi format), CpG island search
(adjustable criteria), BSP (bisulfite sequencing PCR) aur MSP
(methylation-specific PCR) primer design modes, primers predicted CpG islands
ke gird ya user-specified regions par. Adjustable defaults (paper/review ke
mutabiq): product length 100–300 bp, primer Tm 50–60 °C, primer size 20–30,
pair Tm difference ≤5 °C, minimum CpG per primer 1, minimum non-CpG cytosines 4,
3' CpG constraint. Results text + graphic view.

**MFEprimer** — Primer sequence mandatory input (multiplex format support),
genome/transcriptome database select (default human GRCh37/hg19), 3' end
mismatch option, QC settings: non-specific amplicon Tm min, amplicon size range,
number of off-targets, dimer ΔG threshold, hairpin score threshold,
minimum nucleotide differences, primer size/GC/Tm min-opt-max, product GC/size,
thermodynamic settings (monovalent cations, dNTPs, annealing oligo concentration).
Result page sections: query, hairpin list, dimer list, amplicon description,
amplicon details, parameters. SNP-in-binding-site check bhi hai. Login nahi chahiye.

**IDT OligoAnalyzer / PrimerQuest — nahi dekha:** dono sign-in gated hain,
account ke baghair andar ke options/settings nahi khule. Section 2.4/2.5 ki
maloomat IDT ki public documentation aur SciTools paper se hai, live inspection se nahi.

**Thermo OligoPerfect — nahi dekha:** Thermo Cloud sign-in lazmi hai, andar ka
designer nahi khula. Section 2.9 ki maloomat public demo guide/product pages se hai.

**QuantPrime — nahi dekha:** site timeout/load fail hui, andar ke options nahi
dekhe gaye. Section 2.16 ki maloomat sirf Arvidsson et al. 2008 paper aur
2025 review se hai. Dobara try karna baqi hai.

### 7.3 Research papers list (primer designing ke hawale se)

1. Rozen & Skaletsky (2000) — Primer3, Methods Mol Biol. Primer3 ki bunyad.
2. Untergasser et al. (2012) — Primer3Plus / Primer3 enhancements,
   Nucleic Acids Res / Bioinformatics. https://academic.oup.com/bioinformatics/article/23/10/1289/197299
3. Ye et al. (2012) — Primer-BLAST, BMC Bioinformatics (NCBI specificity design).
4. SantaLucia (1998) — Unified NN thermodynamic parameters, PNAS 95:1460–1465.
   Tm precision ki bunyad.
5. Allawi & SantaLucia (1997) — NN parameters (IDT OligoAnalyzer use karta hai).
6. Owczarzy et al. (2004) — Monovalent salt correction, Biochemistry.
7. Owczarzy et al. (2008) — Mg2+/dNTP correction.
8. Borer et al. (1974) — NN model (Eurofins Prime+ use karta hai).
9. Baldino et al. (1989) + Rychlik et al. (1990) — Amplicon Tm methods (Eurofins).
10. Arvidsson et al. (2008) — QuantPrime, BMC Bioinformatics.
    https://link.springer.com/article/10.1186/1471-2105-9-465
11. Qu et al. — MFEprimer-2.0, Nucleic Acids Res.
    https://academic.oup.com/nar/article/40/W1/W205/1751577
12. Wang et al. (2019) — MFEprimer-3.0, Nucleic Acids Res 47:W610.
    https://academic.oup.com/nar/article/47/W1/W610/5486745
13. Li & Dahiya (2002) — MethPrimer, Bioinformatics (bisulfite primer design).
14. Owczarzy et al. — IDT SciTools, Nucleic Acids Res.
    https://academic.oup.com/nar/article/36/suppl_2/W163/2505801
15. In-silico oligonucleotide design challenges review (PMC).
    https://pmc.ncbi.nlm.nih.gov/articles/PMC6700205/
16. Primer development open-access platforms review (2025).
    https://link.springer.com/article/10.1007/s11756-025-02088-y

### 7.4 Is inspection se Hasan tool ke liye naye notes
- Primer-BLAST ki "default se alag value yellow highlight" wali transparency copy karo.
- GenScript/Primer3 penalty weights ki taqat rakho magar presets ke peeche chhupao,
  advanced tab mein kholo — beginner deewar na dekhe.
- UCSC ki imandari ("off-target guarantee nahi") apne specificity section mein bhi rakho.
- Sign-in gated tools (IDT/Thermo) aur timeout (QuantPrime) dobara check karna baqi hai;
  jab tak na dekha jaye, un ke andar ke options ka dawa nahi karna.

---

## 8. Novelty Review + Advanced Improvements (2025–2026 deep check, 2026-12-24)

> Ye section web search se 2025–2026 ke naye tools/papers aur journal criteria check
> karke likha gaya hai. Jo preprint hai use preprint likha hai, peer-reviewed nahi.
> Seedhi baat pehle: sirf khoobsurat UI, Hasan theme, free/no-sign-in aur Primer3-jaisi
> design top-tier journal ke liye novelty NAHI hai. Us ke liye naya algorithm, naya
> data/benchmark, ya mojooda tools par naapi hui (measured) bartari chahiye.

### 8.1 2025–2026 mein kya naya aya — aur Hasan plan par is ka asar

**1. Kalendar platform (2025) / DigitalGens — sab se bara khatra duplicate honay ka.**
Kalendar (2025, *Molecular Therapy Nucleic Acids* 36:102716) ek comprehensive
client-side web platform publish kar chuka hai: standard/multiplex tiling/LAMP/
allele-specific genotyping/Gibson/TaqMan-MGB/bisulfite/repeat analysis, bina
registration, sequence browser se bahar nahi jati.
Source: https://pubmed.ncbi.nlm.nih.gov/41069987/ ,
https://www.cell.com/molecular-therapy-family/nucleic-acids/fulltext/S2162-2531(25)00270-7
Is ke baad wala DigitalGens (usi author ka) KASP/AS-PCR, castPCR, SNaPshot,
STR, universal/consensus primers, CRISPR guide + HDR donor + prime/base editing,
SHERLOCK/DETECTR tak jata hai, GPL-3.0, client-side.
Source: https://digitalgens.org/ , https://github.com/rkalendar/PCRtools
**Asar:** "sab kuch ek jagah, free, browser mein" wala dawa ab naya nahi raha.
Hasan Primer Studio ko is se alag wajah chahiye — warna ye usi ka chhota version lagega.

**2. ML/AI primer design (2025) — asal direction, magar data ke baghair jhooti AI nahi.**
- **BioInnovate AI** (2025, *Diagnostics* 15:1445): random forest / LightGBM /
  gradient boosting se primer–probe combination ki amplification success predict
  ki; LightGBM AUC 0.97, sensitivity 0.93, specificity 0.91; assay development
  time ~90% kam report hua. Ye empirical qPCR data + thermodynamic features par
  trained hai — matlab ML tab kaam karta hai jab labelled experimental data ho.
  Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC12191490/
- **AutoPVPrimer** (2025, *PLoS ONE* 20:e0317918): plant virus primers ke liye
  NCBI se sequences, consensus, Primer3 + random-forest parameter tuning,
  dimer visualization, Primer-BLAST validation. Modular pipeline hai, naya
  thermodynamics nahi.
  Source: https://journals.plos.org:443/plosone/article?id=10.1371/journal.pone.0317918
- **Primer C-VAE** (arXiv:2503.01459, Mar 2025, revised Dec 2025 — **preprint,
  peer-reviewed nahi**): convolutional VAE se SARS-CoV-2 variant-specific primers;
  98% variant classification, primers target variant mein >95% aur dusron mein
  <5% frequency, in-silico PCR mein <200 bp amplicons. Dilchasp hai magar ek
  virus par hai, wet-lab validation nahi.
  Source: https://arxiv.org/abs/2503.01459
- General LLM se primer design par bharosa nahi karna: literature mein GPT-4/3.5
  ke GC/Tm ghalat anay ki reports hain. Hasan tool mein "AI" ka label sirf tab
  lagay jab trained model, training data aur external validation teeno hon.

**3. CRISPR se juda primer design — genotyping handoff ab expected hai.**
- **EasyCAPS** (bioRxiv preprint, Apr 2026): dCAPS primer design + CRISPR donor
  mein silent PAM mutation, codon usage ke saath.
  Source: https://storage.staging.researchhub.com/uploads/papers/2026/04/20/2026.04.17.719238v1.full.pdf
- **Auto-SMART** (preprint, Sep 2026): CRISPR HDR repair template, synonymous
  recoding, re-cut avoidance, aur aakhir mein Primer3 genotyping handoff.
  Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC13622078/
**Asar:** CRISPR mode ka matlab sirf guide RNA nahi; cut site ke gird genotyping
primers, WT vs edited band size farq, aur PAM-blocker check ek saath dena hoga —
magar ye bhi ab "first" nahi kaha ja sakta, sirf achhi integration kahi ja sakti hai.

**4. Multiplex — graph optimization hi asal science hai, sirf matrix dikhana nahi.**
- **MP-Ref** (MFEprimer family): reference-genome based multiplex design,
  graph-expanding algorithm, 100+ pre-loaded genomes, target enrichment / STR /
  capillary size-varied amplicons. Source: https://www.mfeprimer.com/mpref/
- **primerJinn** (2023, *BMC Bioinformatics*; v2.0.2 May 2025): multiplex set
  design + in-silico PCR, BLAST+ chahiye. Source: https://pypi.org/project/primerJinn/2.0.2/
- **MPprimer** (2010) pehle hi Primer3 + MFEprimer + graph-expanding se optimal
  primer set combinations aur virtual electropherogram de chuka hai.
  Source: https://pubmed.ncbi.nlm.nih.gov/20298595/
**Asar:** Cross-dimer matrix (Section 5.3) akeli novelty nahi. Novelty tab hogi
jab matrix se aage barh kar pool-splitting/optimization ho: kaun se pairs ek tube
mein ja sakte hain, kaun se alag pool mein, amplicon size/Tm compatibility ke saath,
aur ye optimization benchmark par MP-Ref/primerJinn se compare ho.

**5. Population-variant-aware design — 2026 ka sab se mazboot naya gap.**
Ek Oct 2026 Zenodo report (**preprint/report, peer-reviewed nahi**) ne 38,439
genomic targets (2,499 disease genes) par gnomAD v4.1 check kiya: AF ≥0.0001 par
56.11% baseline primer pairs kisi variant se overlap karte thay, 19.75% mein
overlap primer ke aakhri 5 nt (3' end) mein tha; AF-aware redesign 99.79% targets
par kamyab raha. Matlab masla asal aur bara hai, aur hal mumkin hai.
Source: https://zenodo.org/records/23508979
Purani literature bhi kehti hai: 3' end ke qareeb mismatch allele dropout karta
hai (heterozygote homozygote lagta hai), jabke door ka mismatch aksar bardasht
ho jata hai. Primer-BLAST/Primer3/IDT ye population AF + ancestry + 3'-position
risk ek saath score nahi karte. **Ye Hasan tool ka sab se saaf novelty candidate hai**
— magar "pehla" ka dawa nahi, kyunki commercial AF-aware QC services ana shuru
ho gayi hain; dawa ye hoga: free, open, browser-based, redesign ke saath.

**6. Isothermal (LAMP/RPA) — alag duniya, MVP mein ghusana ghalti hogi.**
NEB LAMP tool aur PrimerExplorer standard hain; 2026 mein browser-based LAMP
designers repeat masking/bisulphite ke saath aye hain.
Source: https://www.neb.com/tools-and-resources/interactive-tools ,
https://pmc.ncbi.nlm.nih.gov/articles/PMC13745653/
LAMP ke 4–6 primers, 6–8 regions aur spacing rules PCR se bilkul alag hain.
Ye V3+ ka module hai, pehle version ka bojh nahi.

### 8.2 Novelty gap vs Primer3 / Primer-BLAST / IDT (seedha hisaab)

| Sawal | Primer3 | Primer-BLAST | IDT (OligoAnalyzer/PrimerQuest) | Gap jo bacha hai |
|---|---|---|---|---|
| Design engine | Mazboot, 25+ saal | Primer3 hi hai | Primer3-based, weights band | Naya engine banana novelty nahi; ranking behtar karna hai |
| Specificity | Genome blind | BLAST similarity, thermodynamics nahi | BLAST link-out | Pair-aware thermodynamic off-target (ΔG + 3' anchor + convergent pair) |
| Tm shaffafiyat | Conditions chhupi | Primer3 defaults | Defaults PCR buffer se alag, sign-in | Condition harmonizer: ek primer, teeno presets, farq ki wajah hisaab se |
| Population variants | Nahi | Nahi | SNP-aware kuch had tak, AF/ancestry nahi | gnomAD/dbSNP AF + ancestry grpmax + 3' position risk + auto-redesign |
| Multiplex | Ek pair | Ek pair | Mehdood | Graph optimization + pool splitting, benchmarked |
| CRISPR genotyping | Nahi | Nahi | Nahi | Cut-site primers + WT/edited size + PAM blocker, ek flow mein |
| Seekhna/explain | Penalty black box | Score black box | Thresholds hain, wajah kam | Har score ki plain-language wajah + "agar ye badlo to kya hoga" |
| Reproducibility | Version/params report mein nahi | Nahi | Nahi | Provenance JSON: formula, parameter set, version, conditions, seed |
| Privacy/offline | CLI haan, web nahi | Server | Server + account | Client-side, sequence bahar nahi — magar Kalendar ke baad ye akela novelty nahi |

**Natija:** Teen daway jo sach mein defend ho sakte hain —
(1) population-variant-aware design + redesign,
(2) pair-aware thermodynamic specificity user ke apne background/pangenome par,
browser ke andar,
(3) open benchmark jis par har dawa naapa gaya ho.
Baaki sab (UI, theme, presets, exports) users ke liye qeemti hai, journal ke
liye sirf supporting hai.


### 8.3 Users — kaun asal mein istemal karega (design inhi ke hisaab se)

1. **MS/PhD students aur teaching labs** (Hasan khud isi mein hai): free, no
   sign-in, wajah samjhane wala, order sheet + protocol ek click. Ye sab se
   bara user group hai aur GitHub stars yahin se ayenge.
2. **qPCR users (gene expression/diagnostics):** MIQE-ready report, exon-junction,
   efficiency/melt-curve validation checklist. In ke liye report hi product hai.
3. **Clinical/genotyping labs:** population-variant risk aur allele dropout
   warning in ke liye sab se qeemti hai; yehi group AF-aware feature ko
   cite karega. (Research-use-only saaf likhna hoga, clinical claim nahi.)
4. **CRISPR labs:** genotyping primers + band size prediction roz ka kaam hai.
5. **Pathogen/plant/animal diagnostics:** degenerate/consensus primers,
   multiplex panels, apna background genome upload karke specificity.
6. **Bioinformaticians/pipeline users:** Python core + JSON output + batch;
   ye log tool ko pipeline mein lagate hain aur paper cite karte hain.

Har feature se pehle sawal: in 6 mein se kis ka kaam asaan hua? Kisi ka nahi,
to feature nahi.

### 8.4 Benchmark design — kis dataset par validate karna hai

Bina benchmark ke novelty ka dawa khali hai. Teen tiers rakho, teeno public:

**Tier 1 — Formula accuracy (Tm/ΔG sahi hai ya nahi)**
- Biopython `MeltingTemp.Tm_NN` aur primer3-py se hazaron random + edge-case
  sequences (GC-rich, AT-rich, homopolymer, degenerate) par Tm compare;
  MAE aur max error report karo, conditions ke har combination par.
- IDT published thresholds se hairpin/dimer ΔG classification compare.
- JS vs Python exact-match test suite (Hasan Codon Studio wali tarz).

**Tier 2 — Design quality (primers asal mein kaam karte hain ya nahi)**
- **PrimerBank:** 497,156 primers, 36,928 human/mouse genes; mouse ke 26,855
  pairs experimentally validated (qPCR + gel + sequencing + BLAST).
  Apne tool se unhi genes par design karke dekho: kya top pair validated pair
  jaisa hai (Tm 60 °C uniform, amplicon size, specificity)?
  Source: https://pubmed.ncbi.nlm.nih.gov/22086960/
- **RTPrimerDB:** user-submitted validated qPCR assays, in-silico evaluation
  ke saath. Source: https://pmc.ncbi.nlm.nih.gov:443/articles/PMC2686610/
- **Andreson et al. (2008):** 1,314 primer pairs, 80,000+ PCR experiments;
  failure rate 17% se 6% tak masking model se. Ye failure-prediction benchmark
  ke liye gold hai: kya Hasan score fail honay walay pairs ko pehle pakarta hai?
  Source: https://academic.oup.com/nar/article/36/11/e66/2410638
- **QuantPrime wala test:** jahan 13.4% primers ke unintended targets
  Primer-BLAST ne pakre thay — wahi tarz ka specificity recall test apne
  thermodynamic check par chalao.

**Tier 3 — Head-to-head vs mojooda tools (yahi journal table banegi)**
- Ek hi 200–500 targets ka set (human genes, mouse genes, ek pathogen, ek plant,
  GC-rich aur repeat-rich mushkil cases jaan boojh kar shamil).
- Har tool: Primer3/Primer3Plus, Primer-BLAST, IDT PrimerQuest (account se),
  MFEprimer (QC), Kalendar/DigitalGens, aur Hasan Primer Studio.
- Metrics: design success rate (pair mila ya nahi), top-1 pair ki specificity
  (off-target amplicons ki tadaad), 3' SNP overlap rate, dimer/hairpin ΔG
  violations, Tm farq, waqt (runtime), aur "order karne layak pair pehli
  koshish mein mila ya nahi" (success@1 / success@5).
- Data leakage se bacho: agar kabhi ML model train karo to train/test split
  gene ya chromosome ke hisaab se ho, random primer ke hisaab se nahi —
  warna accuracy jhooti zyada ayegi.
- Benchmark code + data GitHub par open rakho taake koi bhi dobara chala sake.
  Yahi cheez reviewer ko sab se zyada mutasir karti hai.

**Wet-lab note:** Agar university lab tak rasai ho to 10–20 pairs ka chhota
gel/qPCR validation (single band, melt peak, efficiency 90–110%, slope
−3.6 se −3.1, R² ≥0.98 — MIQE criteria) paper ko ek darja upar le jata hai.
Na ho to saaf likho ke validation in-silico hai; jhoota dawa kabhi nahi.
MIQE source: https://link.springer.com/article/10.1186/1471-2199-11-74 ,
https://rdml.org/miqe.html

### 8.5 Top-tier journal criteria — asal shartein

**Nucleic Acids Research, Web Server Issue** (primer tools ka sab se bara ghar;
MFEprimer wahin chhapa tha):
- Broad scientific audience, simple to use, **novelty ya similar tools par
  wazeh faida** (usability bhi chal sakti hai, magar saabit karna hoga).
- Proposal ke din tool functional ho; pehle one-page summary bhej kar
  pre-approval lena hota hai.
- Sample data ek click mein load ho, help/tutorial English mein ho, results
  interpret karne ki hidayat lazmi.
- Login/registration/email nahi mang sakte (sensitive human data ke ilawa).
- HTTPS, standard licence (non-commercial free) landing page par.
- Rich output: sirf chand numbers ya static spreadsheet reject ho jati hai;
  visualization + hyperlinks chahiye.
- Predictive tool ho to validation naye data par ho, sirf cross-validation
  kaafi nahi.
Source: http://academic.oup.com/nar/pages/submission_webserver

**Bioinformatics (Oxford), Application Note:**
- Novel software/algorithm; trivial utility ya sirf purane tool ka naya
  interface reject hota hai.
- Software non-commercial users ke liye free, publication ke baad 2 saal
  available rakhna lazmi; web service par mandatory registration nahi.
- Public code, test data, documentation submission ke waqt tayyar.
- Benchmarking current state-of-the-art ke khilaf, standard datasets par.

**BMC Bioinformatics, Software article** (zyada realistic pehla target):
- Broad utility + pehle software par significant advance, direct comparison
  se saabit.
- Reviewers ko anonymous testing ke liye available; open-source licence
  recommended; software manuscript ke saath additional file mein dena
  strongly recommended (link tootnay ke khilaf).
Source: https://link.springer.com/journal/12859/submission-guidelines/software-article

**Amli mashwara:** Pehla target BMC Bioinformatics / PLoS ONE tarz ka software
paper rakho (AutoPVPrimer PLoS ONE mein gaya, Kalendar Mol Ther Nucleic Acids
mein). NAR Web Server Issue tab socho jab AF-aware ya thermodynamic specificity
wala hissa benchmark ke saath tayyar ho. Submission se pehle journal ki current
guidelines dobara parhna lazmi hai — shartein badalti rehti hain.

### 8.6 Prioritized improvements (P0 = pehle, P3 = baad mein)

**P0 — Novelty ki bunyad (ye na ho to paper nahi)**
1. **Population-variant-aware scoring + redesign:** user SNP/VCF positions ya
   (human ke liye) dbSNP/gnomAD-style AF table upload kare; har primer par
   variant overlap, 3' se faasla, mismatch type aur AF ke hisaab se risk
   score; phir auto-redesign jo risk kam kare aur Tm/GC barqarar rakhe.
   Ancestry-specific AF (grpmax) ka option rakho. Research-use-only label.
2. **Pair-aware thermodynamic specificity, browser ke andar:** user apna
   background FASTA (genome/transcriptome/pangenome ka hissa) de; k-mer index
   se binding sites, NN ΔG se stability, 3' anchor weight, convergent pair
   se predicted off-target amplicons. BLAST se farq saaf dikhao: GC match vs
   AT match, 3' mismatch vs 5' mismatch.
3. **Open benchmark suite (Tier 1–3 upar):** PrimerBank/RTPrimerDB/Andreson
   par results, Primer3/Primer-BLAST/IDT/MFEprimer/Kalendar se head-to-head
   table, code + data GitHub par. Site par "Validation" page isi se bane.
4. **Condition harmonizer:** ek primer ka Tm IDT-default, Primer3-default aur
   NEB-polymerase presets mein saath saath, aur farq ki wajah (salt/Mg/conc)
   hisaab ke saath. Ye chhota feature hai magar har user ko roz kaam ayega
   aur koi tool ye saaf nahi karta.

**P1 — Users ke liye bara faida (MVP ke saath ya foran baad)**
5. **Multiplex graph optimization:** cross-dimer ΔG matrix se aage —
   compatibility graph, pool splitting (kaun se pairs ek tube mein), amplicon
   size ladder planning gel/capillary ke liye.
6. **CRISPR genotyping mode:** cut site input, flanking primers, WT vs edited
   band sizes, silent PAM-blocker check, dCAPS option jab natural site na ho.
7. **Explainable score + what-if:** har penalty ki plain wajah, aur slider
   badalne par pair ranking live badlay ("Tm 62 karo to ye pair upar ayega").
8. **Provenance + MIQE report:** har result ke saath formula, parameter set,
   tool version, conditions ka JSON; qPCR ke liye MIQE checklist export
   (primer sequences, amplicon, specificity evidence, efficiency ki jagah
   khali template wet-lab bharne ke liye).
9. **Isoform/pseudogene awareness:** transcript variants par primer kahan
   lagta hai, exon-junction span, pseudogene jaisi milti-julti sequence par
   warning (background FASTA se, P0-2 ke upar banta hai).

**P2 — Gehrai (V2)**
10. **Amplicon/template structure:** template secondary structure aur amplicon
    folding ΔG warning; GC-rich amplicon ke liye DMSO/enhancer suggestion
    polymerase preset ke saath.
11. **Degenerate/consensus design alignment se:** multiple sequences do,
    conserved 3' ends walay consensus primers, degeneracy budget ke saath
    (pathogen/plant users ke liye).
12. **Bisulfite mode** (MethPrimer rules, Section 5.3) aur **mismatch Tm
    calculator** (IDT Tm Mismatch tarz) — dono tayyar science hai, sirf
    achhi integration chahiye.
13. **Batch + API tarz JSON:** kai targets ek saath, Python core se wohi
    output, pipeline users ke liye.

**P3 — Sirf tab jab data ho (warna jhooti AI)**
14. **ML success predictor:** Andreson/PrimerBank/BioInnovate tarz ke labelled
    data par trained, calibrated probability ("is pair ke kaam karne ka
    imkaan ~82%") feature attribution ke saath. External validation lazmi;
    data na mile to ye feature bilkul nahi banana.
15. **LAMP/RPA module:** alag rules, alag validation; PCR core mazboot honay
    ke baad hi.
16. **Variant-specific primer generation (C-VAE tarz):** boht research-heavy;
    weekly project ke scope se bahar, mustaqbil ki direction ke tor par note.

### 8.7 Kya dawa NAHI karna (reviewer yahin pakarta hai)
- "Pehla free/client-side/all-in-one primer tool" — Kalendar 2025 ke baad ghalat.
- "AI-powered" bina trained model aur external validation ke.
- "Genome-wide specificity" jab check sirf template ya user FASTA par hai.
- "100% accurate Tm" — Tm conditions par munhasir hai; hamesha conditions likho.
- Clinical/diagnostic istemal ka dawa bina wet-lab aur regulatory validation ke.
- Kisi tool ke andar ke options ka dawa jo sign-in ki wajah se dekhe hi nahi
  (Section 7.1 wali imandari barqarar rakho).

### 8.8 Ek line ka novelty point (paper/GitHub ke liye)
**Hasan Primer Studio = free, open, browser-based primer design jo
population-variant (allele dropout) risk ko design ke andar score karke
auto-redesign karta hai, pair-aware thermodynamic specificity user ke apne
background par chalata hai, aur har dawa ek open benchmark par naapa hua hai —
Primer3 design karta hai, Primer-BLAST similarity dekhta hai, IDT ek oligo
check karta hai; ye teeno ke beech ka khala bharta hai.**

## Gemini Neon novelty review (2026-12-24)

- **Novelty score: 3.5/10** (Gemini Neon) — aam primer design saturated hai.
- Uthne wala point: **quantitative dropout** — population variants ki wajah se
  allele dropout ka risk sirf flag nahi, number mein score karo (kitni
  probability hai ke primer ek allele miss karega), phir auto-redesign se woh
  number neeche lao aur pehle/baad ka score dikhao.
- Bina is measurable novelty ke ye ek aur Primer3 front-end lagega; benchmark
  par dropout score ki accuracy sabit karna lazmi hai.

## ChatGPT novelty review (2026-12-24)

Claude ki free limit (reset 8:30 PM) ki wajah se topics 3–4 ka review
ChatGPT se karwaya gaya — ye section usi ka nateeja hai, Claude review
pending nahi raha.

- **Olivar / varVAMP se muqabla lazmi hai:** variant-aware primer design
  khali maidan nahi — Olivar (population variants ko design mein shamil
  karne wala) aur varVAMP (viral/amplicon tiling, variant-aware) pehle se
  maujood hain. Novelty dawa tabhi chalega jab in dono se seedha
  head-to-head comparison ho aur farq number mein dikhe: browser-based
  free access, population AF scoring, auto-redesign, ya pair-aware
  specificity — jo bhi farq hai, benchmark table mein saaf likho.
- **Haplotype / population angle:** sirf ek SNP flag karna kamzor hai;
  asal qeemat haplotype-level soch mein hai — ek primer binding site par
  kai variants ka majmooi asar, ancestry-specific allele frequencies
  (gnomAD grpmax waghera), aur ye hisaab ke kis population mein dropout
  risk kitna hai. Design ko population chunne ka option do aur har
  population ke liye alag risk score dikhao.
- **Benchmark hi saboot hai:** dropout score ki accuracy, Olivar/varVAMP/
  Primer-BLAST ke muqable mein variant-overlap rate, aur redesign ke baad
  risk mein kami — teeno open data par naap kar dikhao. Bina benchmark ke
  "variant-aware" sirf label hai, novelty nahi.


---

## 9. Verified Thermodynamic Spec & v1.0.0 Implementation Blueprint (Updated 2026-12-24)

### 9.1 Verified Biophysical Parameter Sets (Cross-Checked Against Primary Literature & Biopython `MeltingTemp`)
- **Nearest-Neighbor Baseline (1 M Na⁺):** SantaLucia (1998), *PNAS* 95:1460–1465, Table 2 (all 10 unique Watson-Crick stacks + terminal initiation: G·C `ΔH = +0.1 kcal/mol, ΔS = −2.8 cal/(K·mol)`; A·T `ΔH = +2.3 kcal/mol, ΔS = +4.1 cal/(K·mol)`; self-complementary symmetry `ΔS = −1.4 cal/(K·mol)` with `Ct/1` vs `Ct/4`).
- **Three-Regime Mixed-Ion Salt Correction:** Owczarzy et al. (2004, *Biochemistry* 43:3537–3554) and Owczarzy et al. (2008, *Biochemistry* 47:5336–5353, Eq. 16–20) with `R = sqrt([Mg2+]_free) / [Mon+]`, where `[Mon+] = [Na+] + [K+] + [Tris+]/2` and `[Mg2+]_free = max(0, [Mg2+] − [dNTP])`:
  - `R < 0.22` (or `[Mg2+]_free = 0`): Owczarzy 2004 quadratic monovalent equation (`4.29·fGC − 3.95` × 10⁻⁵ · ln[Mon] + `9.40e-6` · ln²[Mon]).
  - `0.22 ≤ R < 6.0`: Owczarzy 2008 intermediate mixed-ion equation with dynamic `[Mon+]`-coupled `a`, `d`, `g` parameters (`0.843 − 0.352·sqrt(Mon)·ln(Mon)`, etc.).
  - `R ≥ 6.0`: Owczarzy 2008 Eq. 16 divalent-dominated constants (`a = +3.92e-5, b = −9.11e-6, c = +6.26e-5, d = +1.42e-5, e = −4.82e-4, f = +5.25e-4, g = +8.31e-5`).
- **Cosolvent Correction:** DMSO adjustment `−0.6 °C` per 1% DMSO (von Ahsen et al., 2001; NEB buffer guidelines), reported explicitly alongside buffer conditions.
- **Polymerase Annealing Rules:** Standard Taq (`min(Tm_F, Tm_R) − 4 °C`), NEB Q5 (`min(Tm_low + 3, 72) °C` for primers ≥20 nt), NEB Phusion HF (`Tm_low + 3 °C` for primers ≥20 nt).

### 9.2 Positioning vs. Olivar (Treangen Lab) & varVAMP (Fuchs et al.)
| Capability | Olivar | varVAMP | Hasan Primer Studio v1.0 |
|---|---|---|---|
| Primary target | Viral multiplex tiled amplicons | Pan-specific viral MSA degenerate schemes | General PCR / qPCR / Cloning / CRISPR + human/model population variants |
| Variant risk modeling | Site risk index (single value) | 3'-weighted MSA mismatch penalty | Multi-ancestry haplotype allele-dropout probability (`AFR/AMR/EAS/NFE/SAS/grpmax`) + 3'-distance decay + auto-redesign ΔP report |
| Off-target specificity | BLAST / external index | Alignment consensus | Client-side + Python 3'-anchor k-mer + NN ΔG pair-aware convergent amplicon scanner on custom background FASTA |
| Cross-tool Tm harmonizer | No | No | Live IDT vs Primer3 vs Q5 vs Phusion vs Taq side-by-side breakdown |
| Deployment | CLI / hosted server | Python CLI | Zero-login static web app + zero-dependency Python CLI with `< 1e-9` numerical parity |

### 9.3 Publication Readiness Checklist (Shipped in v1.0.0)
- Pure Python 3 engine (`hasan_primer_studio.py`) + exact-parity client-side JS web studio (`index.html`, zero external runtime lock-in).
- Automated unit tests (`tests/test_primer_studio.py`), Python–JS parity tests (`tests/test_parity.py`), and reproducible open benchmark suite (`benchmarks/benchmark_suite.py`).
- GitHub Actions CI (`.github/workflows/ci.yml`), `LICENSE` (MIT), `CITATION.cff`, `CHANGELOG.md`, and transparent Limitations & Research-Use-Only notice.
