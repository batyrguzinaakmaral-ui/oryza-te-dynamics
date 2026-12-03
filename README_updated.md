# Transposable Element Dynamics and Genome Rearrangements in *Oryza* Genomes

## Project Overview

This repository contains the bioinformatic pipeline, data analysis scripts, and visualization tools for investigating Transposable Element (TE) dynamics across the genus *Oryza*, with a specific focus on species harbouring **CC, BBCC, and CCDD genomes**.

The project aims to assess TE abundance, superfamily composition, and evolutionary dynamics (expansions/contractions), test and validate the **RiTE database**, and correlate TE distribution with large-scale structural variations (inversions and genome rearrangements).

---

## Deliverables & Objectives

1. **Standardized TE Annotation:** Genome-wide annotation of representative *Oryza* species using established pipelines (EDTA, RepeatMasker).
2. **RiTE Database Validation:** Evaluation of the RiTE database against newly annotated genomes to identify missing, redundant, or misclassified TE families.
3. **Comparative Analysis (CC-genome Focus):** Comparative profiling of TE content across 9 global species containing CC genome types (3 CC, 3 BBCC, 3 CCDD).
4. **TE Dynamics & Genome Rearrangements:** Correlating TE locations and lineage-specific activity with structural inversions and synteny breakpoints.
5. **Visualization & Reproducible Workflow:** Publication-quality figures, summary tables, and documented computational workflows.
6. **Final Deliverable & Poster:** Written research report and poster presentation summarizing methods, results, and biological insights.

---

## Target Species & Genome Assemblies (CC-Clade Focus)

### Rationale for Focusing on the CC Genome Clade

Species possessing the **CC genome** (and its polyploid combinations **BBCC** and **CCDD**) represent a critical evolutionary lineage in the genus *Oryza* for several key reasons:

1. **Global Geographic & Ecological Diversity:** Unlike the cultivated AA genome species, CC-bearing species are widely distributed across diverse global ecosystems—spanning Asia, Africa, and the Americas. This global distribution provides a unique framework to study how TE dynamics correlate with biogeography, ecology, and environmental adaptation.
2. **Polyploid & Hybridization Dynamics:** Comparing diploid CC species (*O. officinalis*) with allopolyploids (**BBCC**: *O. minuta*, *O. malampuzhaensis*; **CCDD**: *O. alta*, *O. latifolia*, *O. grandiglumis*) allows us to investigate how transposable elements behave during genome merging (polyploidization) and whether TE family expansions/contractions drive structural divergence between subgenomes.
3. **Drivers of Structural Variation & Inversions:** TEs are major catalysts for chromosomal inversions, translocations, and synteny breakpoints. Studying TE activity across these representative genomes helps elucidate the precise mechanisms underlying genome-rearrangement dynamics across the *Oryza* genus.

### Conceptual Overview of Target Genotypes

| Genome Type | Representative Species | Geographic Distribution |
| :--- | :--- | :--- |
| **CC** | *Oryza officinalis*, *Oryza rhizomatis*, *Oryza eichingeri* | Asia / Africa |
| **BBCC** | *Oryza punctata* (allopolyploid), *Oryza minuta*, *Oryza malampuzhaensis* | Africa / Asia |
| **CCDD** | *Oryza latifolia*, *Oryza alta*, *Oryza grandiglumis* | Americas |

### Assembly Selection & Availability

The target set comprises **9 species** across CC, BBCC, and CCDD genome types. The project update indicates that assemblies are now available for all 9 target species.

The repository snapshot used to prepare this README contains accession numbers and analysis records for six species. Accession numbers for the other three species were not present in the supplied repository files, so they are marked below as not recorded in this repository snapshot rather than being guessed.

| Genome Type | Species | Geographic Distribution | Assembly Accession | Availability in project |
| :--- | :--- | :--- | :--- | :--- |
| **CC** | *Oryza officinalis* | Asia / Africa | `GCA_008326285.1` | Available; included in repository analysis data |
| **CC** | *Oryza eichingeri* | Africa | Not recorded in repository snapshot | Available; accession to be added to metadata |
| **CC** | *Oryza rhizomatis* | Asia | Not recorded in repository snapshot | Available; accession to be added to metadata |
| **BBCC** | *Oryza minuta* | Asia | `GCA_048166525.1` | Available; included in repository analysis data |
| **BBCC** | *Oryza malampuzhaensis* | Asia | `GCA_048564985.1` | Available; included in repository analysis data |
| **BBCC** | *Oryza punctata* | Africa | Not recorded in repository snapshot | Available; accession to be added to metadata |
| **CCDD** | *Oryza alta* | Americas | `GCA_047899615.1` | Available; included in repository analysis data |
| **CCDD** | *Oryza latifolia* | Americas | `GCA_048174585.1` | Available; included in repository analysis data |
| **CCDD** | *Oryza grandiglumis* | Americas | `GCA_048188845.1` | Available; included in repository analysis data |

**Analysis-data scope in this repository snapshot:** the file `Oryza-TE-Analysis-Pipeline/results/cc_clade_genome_annot.tsv` contains six species (*O. officinalis*, *O. minuta*, *O. malampuzhaensis*, *O. alta*, *O. latifolia*, and *O. grandiglumis*). The full-genome TE composition report in the same results directory also reports these six species. Therefore, figures and numerical summaries generated from those files should be read as six-species results; assembly availability for all nine target species does not by itself mean that all nine are already represented in the current analysis tables.

---

## TE Composition Analysis

The following figures are included in `docs/poster/`. They are embedded here at a larger size for readability. Figure titles and captions identify the plotted comparison without adding interpretations that are not stated in the figure itself.

### Relative TE Abundance Across CC-Clade Species

<p align="center">
  <img src="docs/poster/1_Relative%20TE%20Abundance%20(row-standardized)%20across%20CC-cIade%20Species.png" alt="Relative TE Abundance (row-standardized) across CC-clade Species" width="95%">
</p>

**Figure 1.** Relative TE abundance (row-standardized) across CC-clade species.

### Genome Size and Intact TE Content

<p align="center">
  <img src="docs/poster/2_Genome%20Size%20vs.%20Intact%20TE%20Content.png" alt="Genome Size vs. Intact TE Content" width="95%">
</p>

**Figure 2.** Genome size versus intact TE content.

### Intact TE Element Length Range

<p align="center">
  <img src="docs/poster/3_Intact%20TE%20Element%20Length%20Range%20with%20Annotated%20Values.png" alt="Intact TE Element Length Range with Annotated Values" width="95%">
</p>

**Figure 3.** Intact TE element length range with annotated values.

### Intact TE Element Length by Class and Species

<p align="center">
  <img src="docs/poster/4_Intact%20TE%20Element%20Length%20Range%20by%20Class%20and%20Species.png" alt="Intact TE Element Length Range by Class and Species" width="95%">
</p>

**Figure 4.** Intact TE element length range by class and species.

### Intact and Decayed TE Fractions

<p align="center">
  <img src="docs/poster/5_Intact%20vs.%20Decayed%20TE%20Fraction%20by%20Class%20and%20Species.png" alt="Intact vs. Decayed TE Fraction by Class and Species" width="95%">
</p>

**Figure 5.** Intact versus decayed TE fraction by class and species.

### Share of TE Content That Remains Structurally Intact

<p align="center">
  <img src="docs/poster/6_Share%20of%20TE%20Content%20Still%20Structurally%20Intact,%20by%20Class.png" alt="Share of TE Content Still Structurally Intact, by Class" width="95%">
</p>

**Figure 6.** Share of TE content still structurally intact, by class.

### Total TE Domain Content Across *Oryza* Genomes

<p align="center">
  <img src="docs/poster/7_Total%20TE%20Domain%20Content%20Across%20Oryza%20Genomes.png" alt="Total TE Domain Content Across Oryza Genomes" width="95%">
</p>

**Figure 7.** Total TE domain content across *Oryza* genomes.

### BUSCO Macro-Synteny

<p align="center">
  <img src="docs/poster/8_BUSCO%20macro-synteny:%20allotetraploids%20vs.%20O.%20officinalis%20(CC).png" alt="BUSCO macro-synteny: allotetraploids vs. O. officinalis (CC)" width="95%">
</p>

**Figure 8.** BUSCO macro-synteny: allotetraploids versus *O. officinalis* (CC).

---

## Structural Variation, Chromosome-Level Figures & Additional Visualizations

Additional chromosome-level visualizations and exploratory figures are retained in the repository. They are listed in the figure gallery after the team and acknowledgments section below.

---

## Repository Structure

| Directory / File | Description |
| :--- | :--- |
| `Oryza-TE-Analysis-Pipeline/R/` | R scripts for TE analysis, breakpoint analysis, subgenome comparisons, and figure generation |
| `Oryza-TE-Analysis-Pipeline/scripts/` | Python and shell scripts for data preparation, genome analysis, synteny, breakpoint analysis, and chromosome visualizations |
| `Oryza-TE-Analysis-Pipeline/results/` | Result tables, reports, trees, and intermediate analysis outputs |
| `docs/poster/` | Main poster figures, exploratory plots, karyotype visualizations, and PDF figure drafts |
| `src/` | Source directory |
| `workflow/` | Workflow directory |
| `LICENSE` | Repository license |
| `README.md` | Project documentation |

---

## Tech Stack & Tools

* **Environments:** CyVerse Discovery Environment / UArizona HPC (Open OnDemand)
* **Languages:** Python (Pandas, NumPy, Biopython, Seaborn), R (ggplot2, GenomicRanges, tidyverse)
* **TE Tools:** EDTA, RepeatMasker, BLAST+, RiTE Database

---

## Project Team & Acknowledgments

* **Investigators:**
  * **Akmaral Batyrguzhina** — [akmaralb@arizona.edu](mailto:akmaralb@arizona.edu)
  * **Daniil Gerassimov** — [daniilgerassimov@arizona.edu](mailto:daniilgerassimov@arizona.edu)
  * **Sofiya Sinitsina** — [sofiyasinitsina@arizona.edu](mailto:sofiyasinitsina@arizona.edu)
* **PIs:**
  * **Andrea Zuccolo** — [azuccolo@arizona.edu](mailto:azuccolo@arizona.edu)
  * **Md Nafis Ul Alam** — [mdalam@arizona.edu](mailto:mdalam@arizona.edu)
  * **Rod A. Wing** — [rwing@arizona.edu](mailto:rwing@arizona.edu)
* **Institution & Facility:**
  * **University of Arizona (UArizona)** — BIO5 Institute (Keating Bioresearch Building) / W.M. Keck Center for Genome Sciences

---

## Figure Gallery

The gallery retains the additional poster figures, karyotype plots, and exploratory exports from `docs/poster/`. The PNG files are displayed as smaller previews. PDF drafts are linked because GitHub Markdown does not render PDF files as inline images.

### Additional comparative and exploratory figures

<p>
  <img src="docs/poster/1_total_domains_per_species_R.png" alt="Total domains per species" width="300">
  <img src="docs/poster/1_exploratory/rplot_09_exploratory_draft.png" alt="Exploratory R plot 09" width="300">
  <img src="docs/poster/2_exploratory/rplot_07_exploratory_draft.png" alt="Exploratory R plot 07" width="300">
  <img src="docs/poster/3_exploratory/1002_fig6_te_burden_bars.png" alt="TE burden bar chart draft" width="300">
  <img src="docs/poster/4_exploratory/1002_fig2_draft_layout_supp.png" alt="Supplementary draft layout" width="300">
  <img src="docs/poster/4_exploratory/fig09_cc_clade_vs_genus_enrichment.png" alt="CC-clade versus genus enrichment" width="300">
  <img src="docs/poster/5_exploratiry/fig08_intact_te_absolute_log.png" alt="Intact TE composition absolute log scale" width="300">
  <img src="docs/poster/fig_total_TE_per_genome.png" alt="Total TE content per genome" width="300">
  <img src="docs/poster/fig_tree_TE.png" alt="TE phylogenetic tree" width="300">
  <img src="docs/poster/plot7b_chromosome_pairing.png" alt="Chromosome pairing plot" width="300">
</p>

### Karyotype and TE-density figures

<p>
  <img src="docs/poster/fig_karyotype_officinalis_recent.png" alt="Oryza officinalis recent karyotype" width="300">
  <img src="docs/poster/fig_karyotype_officinalis_density.png" alt="Oryza officinalis TE density karyotype" width="300">
  <img src="docs/poster/fig_karyotype_minuta_recent.png" alt="Oryza minuta recent karyotype" width="300">
  <img src="docs/poster/fig_karyotype_minuta_density.png" alt="Oryza minuta TE density karyotype" width="300">
  <img src="docs/poster/fig_karyotype_malampuzhaensis_recent.png" alt="Oryza malampuzhaensis recent karyotype" width="300">
  <img src="docs/poster/fig_karyotype_malampuzhaensis_density.png" alt="Oryza malampuzhaensis TE density karyotype" width="300">
  <img src="docs/poster/fig_karyotype_latifolia_recent.png" alt="Oryza latifolia recent karyotype" width="300">
  <img src="docs/poster/fig_karyotype_latifolia_density.png" alt="Oryza latifolia TE density karyotype" width="300">
  <img src="docs/poster/fig_karyotype_alta_recent.png" alt="Oryza alta recent karyotype" width="300">

  <img src="docs/poster/fig_karyotype_grandiglumis_recent.png" alt="Oryza grandiglumis recent karyotype" width="300">
  <img src="docs/poster/alta_density/9_fig_karyotype_alta_density.png" alt="Oryza alta density figure export" width="300">
  <img src="docs/poster/alta_density/10_fig_karyotype_grandiglumis_density.png" alt="Oryza grandiglumis density figure export" width="300">
</p>

### PDF figure drafts

- [`rplot_08_exploratory_draft.pdf`](docs/poster/1_exploratory/rplot_08_exploratory_draft.pdf)
- [`rplot_06_exploratory_draft.pdf`](docs/poster/2_exploratory/rplot_06_exploratory_draft.pdf)
- [`rplot_05_exploratory_draft.pdf`](docs/poster/3_exploratory/rplot_05_exploratory_draft.pdf)
- [`rplot_03_exploratory_draft.pdf`](docs/poster/5_exploratiry/rplot_03_exploratory_draft.pdf)
- [`1002_fig5_intact_te_absolute_log.pdf`](docs/poster/6_exploratory/1002_fig5_intact_te_absolute_log.pdf)
- [`rplot_04_exploratory_draft.pdf`](docs/poster/6_exploratory/rplot_04_exploratory_draft.pdf)

### Figure inventory

For the original figure inventory and notes stored with the poster assets, see [`docs/poster/README.md Poster & Figure Inventory`](docs/poster/README.md%20Poster%20%26%20Figure%20Inventory).
