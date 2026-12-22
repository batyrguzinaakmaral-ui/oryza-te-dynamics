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

## Main Figures

The five figures below are the selected primary visualizations for the main body of this README. They are arranged two per row to keep the page compact while remaining readable.

<table>
  <tr>
 <td width="33%" valign="top"><p align="center"><img src="docs/poster/1_total_domains_per_species_R.png" alt="1 total domains per species R" width="100%"></p><p align="center"><sub>1 total domains per species R</sub></p></td>
    </td>
    <td width="50%" valign="top">
      <p align="center"><strong>TE Density in *Oryza officinalis*</strong></p>
      <p align="center"><img src="docs/poster/fig_karyotype_officinalis_density.png" alt="TE Density in *Oryza officinalis*" width="100%"></p>
      <p align="center"><sub>TE density across *O. officinalis* chromosomes in 1 Mb windows.</sub></p>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <p align="center"><strong>Relative TE Abundance Across CC-Clade Species</strong></p>
      <p align="center"><img src="docs/poster/1_Relative%20TE%20Abundance%20%28row-standardized%29%20across%20CC-cIade%20Species.png" alt="Relative TE Abundance Across CC-Clade Species" width="100%"></p>
      <p align="center"><sub>Relative TE abundance (row-standardized) across CC-clade species.</sub></p>
    </td>
    <td width="50%" valign="top">
      <p align="center"><strong>Intact TE Element Length Range</strong></p>
      <p align="center"><img src="docs/poster/3_Intact%20TE%20Element%20Length%20Range%20with%20Annotated%20Values.png" alt="Intact TE Element Length Range" width="100%"></p>
      <p align="center"><sub>Minimum, median, and maximum intact TE element lengths (bp) for each genome × TE class.</sub></p>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <p align="center"><strong>BUSCO Macro-Synteny</strong></p>
      <p align="center"><img src="docs/poster/8_BUSCO%20macro-synteny:%20allotetraploids%20vs.%20O.%20officinalis%20%28CC%29.png" alt="BUSCO Macro-Synteny" width="100%"></p>
      <p align="center"><sub>BUSCO macro-synteny: allotetraploids versus *O. officinalis* (CC).</sub></p>
    </td>
    <td width="50%"></td>
  </tr>
</table>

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

All remaining figures are kept in this supplementary gallery. The five selected main figures above are intentionally not repeated here. PNG files are displayed as compact previews; PDF drafts are linked because GitHub Markdown does not render PDF files as inline images.

### Additional comparative, exploratory, and chromosome-level figures

## Figure Gallery

All remaining figures are kept in this supplementary gallery. The selected main figures are intentionally not repeated here. PNG files are displayed as compact previews; PDF drafts are linked because GitHub Markdown does not render PDF files as inline images.



<table>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/1_exploratory/rplot_09_exploratory_draft.png" alt="rplot 09 exploratory draft" width="100%"></p><p align="center"><sub>rplot 09 exploratory draft</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/1_total_domains_per_species_R.png" alt="1 total domains per species R" width="100%"></p><p align="center"><sub>1 total domains per species R</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/2_Genome%20Size%20vs.%20Intact%20TE%20Content.png" alt="2 Genome Size vs. Intact TE Content" width="100%"></p><p align="center"><sub>2 Genome Size vs. Intact TE Content</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/2_exploratory/rplot_07_exploratory_draft.png" alt="rplot 07 exploratory draft" width="100%"></p><p align="center"><sub>rplot 07 exploratory draft</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/3_exploratory/1002_fig6_te_burden_bars.png" alt="1002 fig6 te burden bars" width="100%"></p><p align="center"><sub>1002 fig6 te burden bars</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_Intact%20TE%20Element%20Length%20Range%20by%20Class%20and%20Species.png" alt="4 Intact TE Element Length Range by Class and Species" width="100%"></p><p align="center"><sub>4 Intact TE Element Length Range by Class and Species</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_exploratory/1002_fig2_draft_layout_supp.png" alt="1002 fig2 draft layout supp" width="100%"></p><p align="center"><sub>1002 fig2 draft layout supp</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_exploratory/fig09_cc_clade_vs_genus_enrichment.png" alt="fig09 cc clade vs genus enrichment" width="100%"></p><p align="center"><sub>fig09 cc clade vs genus enrichment</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/5_Intact%20vs.%20Decayed%20TE%20Fraction%20by%20Class%20and%20Species.png" alt="5 Intact vs. Decayed TE Fraction by Class and Species" width="100%"></p><p align="center"><sub>5 Intact vs. Decayed TE Fraction by Class and Species</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/5_exploratiry/fig08_intact_te_absolute_log.png" alt="fig08 intact te absolute log" width="100%"></p><p align="center"><sub>fig08 intact te absolute log</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/6_Share%20of%20TE%20Content%20Still%20Structurally%20Intact,%20by%20Class.png" alt="6 Share of TE Content Still Structurally Intact, by Class" width="100%"></p><p align="center"><sub>6 Share of TE Content Still Structurally Intact, by Class</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/alta_density/10_fig_karyotype_grandiglumis_density.png" alt="10 fig karyotype grandiglumis density" width="100%"></p><p align="center"><sub>10 fig karyotype grandiglumis density</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/alta_density/9_fig_karyotype_alta_density.png" alt="9 fig karyotype alta density" width="100%"></p><p align="center"><sub>9 fig karyotype alta density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_alta_recent.png" alt="fig karyotype alta recent" width="100%"></p><p align="center"><sub>fig karyotype alta recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_grandiglumis_recent.png" alt="fig karyotype grandiglumis recent" width="100%"></p><p align="center"><sub>fig karyotype grandiglumis recent</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_latifolia_density.png" alt="fig karyotype latifolia density" width="100%"></p><p align="center"><sub>fig karyotype latifolia density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_latifolia_recent.png" alt="fig karyotype latifolia recent" width="100%"></p><p align="center"><sub>fig karyotype latifolia recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_malampuzhaensis_density.png" alt="fig karyotype malampuzhaensis density" width="100%"></p><p align="center"><sub>fig karyotype malampuzhaensis density</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_malampuzhaensis_recent.png" alt="fig karyotype malampuzhaensis recent" width="100%"></p><p align="center"><sub>fig karyotype malampuzhaensis recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_minuta_density.png" alt="fig karyotype minuta density" width="100%"></p><p align="center"><sub>fig karyotype minuta density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_minuta_recent.png" alt="fig karyotype minuta recent" width="100%"></p><p align="center"><sub>fig karyotype minuta recent</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_officinalis_recent.png" alt="fig karyotype officinalis recent" width="100%"></p><p align="center"><sub>fig karyotype officinalis recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_total_TE_per_genome.png" alt="fig total TE per genome" width="100%"></p><p align="center"><sub>fig total TE per genome</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_tree_TE.png" alt="fig tree TE" width="100%"></p><p align="center"><sub>fig tree TE</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_te_per_subgenome.png" alt="fig te per subgenome" width="100%"></p><p align="center"><sub>fig te per subgenome</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_superfamily_stacked_nc.png" alt="fig superfamily stacked nc" width="100%"></p><p align="center"><sub>fig superfamily stacked nc</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_superfamily_subgenome_diff_nc.png" alt="fig superfamily subgenome diff nc" width="100%"></p><p align="center"><sub>fig superfamily subgenome diff nc</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_gca_vs_nc_comparison.png" alt="fig gca vs nc comparison" width="100%"></p><p align="center"><sub>fig gca vs nc comparison</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_name_vs_label_heatmap.png" alt="fig name vs label heatmap" width="100%"></p><p align="center"><sub>fig name vs label heatmap</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_exchange_breakpoints_obs_vs_null_nc.png" alt="fig exchange breakpoints obs vs null nc" width="100%"></p><p align="center"><sub>fig exchange breakpoints obs vs null nc</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_power_breakpoints_nc.png" alt="fig power breakpoints nc" width="100%"></p><p align="center"><sub>fig power breakpoints nc</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_power_exchange_breakpoints.png" alt="fig power exchange breakpoints" width="100%"></p><p align="center"><sub>fig power exchange breakpoints</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_alta.png" alt="chr1 alta" width="100%"></p><p align="center"><sub>chr1 alta</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_grandiglumis.png" alt="chr1 grandiglumis" width="100%"></p><p align="center"><sub>chr1 grandiglumis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_latifolia.png" alt="chr1 latifolia" width="100%"></p><p align="center"><sub>chr1 latifolia</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_malampuzhaensis.png" alt="chr1 malampuzhaensis" width="100%"></p><p align="center"><sub>chr1 malampuzhaensis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_minuta.png" alt="chr1 minuta" width="100%"></p><p align="center"><sub>chr1 minuta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_malampuzhaensis.png" alt="event1 BBCC chr1 malampuzhaensis" width="100%"></p><p align="center"><sub>event1 BBCC chr1 malampuzhaensis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_minuta.png" alt="event1 BBCC chr1 minuta" width="100%"></p><p align="center"><sub>event1 BBCC chr1 minuta</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_punctata_control.png" alt="event1 BBCC chr1 punctata control" width="100%"></p><p align="center"><sub>event1 BBCC chr1 punctata control</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_alta.png" alt="event2 CCDD chr2 alta" width="100%"></p><p align="center"><sub>event2 CCDD chr2 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_grandiglumis.png" alt="event2 CCDD chr2 grandiglumis" width="100%"></p><p align="center"><sub>event2 CCDD chr2 grandiglumis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_latifolia_control.png" alt="event2 CCDD chr2 latifolia control" width="100%"></p><p align="center"><sub>event2 CCDD chr2 latifolia control</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event3_CCDD_C7_D4_alta.png" alt="event3 CCDD C7 D4 alta" width="100%"></p><p align="center"><sub>event3 CCDD C7 D4 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event3_CCDD_C7_D4_grandiglumis.png" alt="event3 CCDD C7 D4 grandiglumis" width="100%"></p><p align="center"><sub>event3 CCDD C7 D4 grandiglumis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_chr1_chr3_chr6_alta.png" alt="event4 CCDD ring chr1 chr3 chr6 alta" width="100%"></p><p align="center"><sub>event4 CCDD ring chr1 chr3 chr6 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_chr1_chr3_chr6_grandiglumis.png" alt="event4 CCDD ring chr1 chr3 chr6 grandiglumis" width="100%"></p><p align="center"><sub>event4 CCDD ring chr1 chr3 chr6 grandiglumis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_latifolia_control.png" alt="event4 CCDD ring latifolia control" width="100%"></p><p align="center"><sub>event4 CCDD ring latifolia control</sub></p></td>
  </tr>
</table>



### PDF figure drafts

- [`rplot_08_exploratory_draft.pdf`](docs/poster/1_exploratory/rplot_08_exploratory_draft.pdf)
- [`rplot_06_exploratory_draft.pdf`](docs/poster/2_exploratory/rplot_06_exploratory_draft.pdf)
- [`rplot_05_exploratory_draft.pdf`](docs/poster/3_exploratory/rplot_05_exploratory_draft.pdf)
- [`rplot_03_exploratory_draft.pdf`](docs/poster/5_exploratiry/rplot_03_exploratory_draft.pdf)
- [`1002_fig5_intact_te_absolute_log.pdf`](docs/poster/6_exploratory/1002_fig5_intact_te_absolute_log.pdf)
- [`rplot_04_exploratory_draft.pdf`](docs/poster/6_exploratory/rplot_04_exploratory_draft.pdf)
- [`plot1_cc_clade_absolute_log_updated_1002.pdf`](docs/poster/unnamed/plot1_cc_clade_absolute_log%20обноленный%201002%20plot_absolute.pdf)


### Figure inventory

For the original figure inventory and notes stored with the poster assets, see [`docs/poster/README.md Poster & Figure Inventory`](docs/poster/README.md%20Poster%20%26%20Figure%20Inventory).





# Transposable elements in the *Oryza* CC-clade: abundance, subgenomes, rearrangements and gene vicinity

Nine *Oryza* species with CC (3), BBCC (3) and CCDD (3) genomes, annotated with EDTA on phased assemblies and compared against the RiTE v2 database. Project at the Arizona Genomics Institute, University of Arizona (Sep–Dec 2026), supervised by Dr. Md Nafis ul Alam and Prof. Rod A. Wing.

| Final research product | |
|---|---|
| Written report (PDF) | [`docs/final/Oryza_CC-clade_TE_report.pdf`](docs/final/Oryza_CC-clade_TE_report.pdf) |
| Poster (PDF for print / PPTX) | [`docs/final/DA_OTE_final_print.pdf`](docs/final/DA_OTE_final_print.pdf) · [`docs/final/DA_OTE_final.pptx`](docs/final/DA_OTE_final.pptx) |
| Every number in the report, with source file and script | [`docs/final/numbers.tsv`](docs/final/numbers.tsv) |

The poster was presented to the lab (including Dr. Alam and Prof. Wing) on 16 December 2026.

---

## Coverage of the project plan

Each expected deliverable of the project description, what was done, and where to find it.

| # | Expected deliverable | What was delivered | Evidence |
|---|---|---|---|
| 1 | **TE annotation dataset**: standardized annotations for representative genomes, with major classes, superfamilies and families | EDTA annotation of all 9 CC-clade species on phased assemblies (15 subgenome units). TEs classified into LTR, DNA transposons, LINE and others, and into superfamilies (Gypsy, Copia, CACTA, Mutator, hAT, PIF, Tc1/Mariner, Helitron, LINE). Intact versus decayed copies are separated. | Report §2–3.1; `Oryza-TE-Analysis-Pipeline/results/`; figures R1, F2 |
| 2 | **RiTE database validation**: test against genomes, document missing, redundant or misclassified families | Whole-genome comparison of EDTA with RiTE v2 on *O. officinalis*: 62.8% vs 63.5% of the genome, base-pair Jaccard 0.85, 92.5% of EDTA bases also in RiTE. A control run on one chromosome showed that annotating a single chromosome under-detects TEs (56.5% vs 64.8%), so whole-genome runs are used. The curated panEDTA v4.1 library (received 16 Dec) is the input for the family-level check. | Report §3.6; figures R3, F12 |
| 3 | **Comparative analysis** of abundance, composition and distribution among species and genome types (focus: 3 CC, 3 BBCC, 3 CCDD) | TE content 59.8–64.3% of each assembly (LTR 32.9–43.6%, DNA transposons 19.3–28.4%, intact 7.1–11.5%). CC diploids have the most LTR and the least DNA transposons. TEs are clustered along chromosomes (index 2.4–3.5) and strongly anti-correlated with gene density (Spearman −0.88 to −0.82). Subgenome comparison: total TE content does not differ, DNA transposons are higher in C than in D in all three CCDD species (+2.1 to +3.5 percentage points). Genome types follow geography (CCDD in the Americas, CC and BBCC in Asia and Africa). | Report §3.1–3.4; figures R1, F1, F2, F3, F7, F8, F11 |
| 4 | **Evolutionary analysis**: TE patterns related to genome rearrangements | 22 inversions and 9 homoeologous exchanges tested (52 inversions at a looser setting). No evidence of TE enrichment at breakpoints (all-TE ratio 1.03 and 1.00); effects above about 13% and 20% would have been detected. Lineage-specific signals at superfamily level: DNA transposons in C versus D; Tc1/Mariner, PIF and hAT enriched upstream of genes, Helitron in the diploids (exploratory, bootstrap over genes). | Report §3.5, §3.7; figures R2, F5, R4–R7, F14 |
| 5 | **Visualization and reproducible workflow**: publication-quality figures, summary tables, documented workflow usable on more genomes | numbered figures F1–F14 and R figures R1–R7; frozen summary tables; Python steps 1–18 and R scripts; one Slurm runner for the HPC that writes every result to a new folder; rebuild instructions; an independent R re-computation of the gene-vicinity result (0 mismatches in 9,440 values). | `Oryza-TE-Analysis-Pipeline/scripts/`, `.../R/`, `.../README_REBUILD.md` |
| 6 | **Final research product**: short report and poster | Report (PDF) and poster (PPTX and print PDF), presented to the lab on 16 December 2026. | `docs/final/` |

**What goes beyond the plan:** a power analysis for the breakpoint test, a null model for TE clustering, the gene-vicinity analysis (TE next to genes) with a superfamily breakdown, and the comparison between early GCA assemblies and the final ncomms2024 assemblies.

**Open extensions (listed in the report, section "Next steps"):** family-level check of RiTE with the curated panEDTA v4.1 library, family-level expansion and contraction, and a formal geography and ecology test.

---

## Main results

- **Abundance.** TEs make up 59.8–64.3% of the assemblies in all nine species.
- **Subgenomes.** Total TE content is the same in C and D; DNA transposons are higher in C in all CCDD species. The B-versus-C contrast in BBCC species is not stable between assembly sets, so no general B or C dominance is claimed.
- **Rearrangements.** No evidence that TEs are enriched at inversion or exchange breakpoints; the test is powered to detect effects above the stated minimum.
- **Annotation quality.** EDTA and RiTE v2 agree closely on *O. officinalis*.
- **Gene vicinity.** LTR elements are strongly depleted within 2 kb of genes (0.08–0.19 of a random control, ring 10–50 kb: 0.67–0.77). Tc1/Mariner, PIF and hAT are enriched upstream of genes (exploratory).

Wording: "no evidence of enrichment" is not "proof of absence". P-values are permutation p-values, uncorrected unless Holm correction is stated.

<table>
  <tr>
    <td width="50%"><img src="docs/poster/R1_composition.png" alt="TE composition" width="100%"><br><sub>R1. TE composition in nine species</sub></td>
    <td width="50%"><img src="docs/poster/R3_edta_vs_rite.png" alt="EDTA vs RiTE" width="100%"><br><sub>R3. EDTA versus RiTE v2 (<i>O. officinalis</i>)</sub></td>
  </tr>
  <tr>
    <td width="50%"><img src="docs/poster/R2_breakpoint_forest.png" alt="Breakpoint forest" width="100%"><br><sub>R2. TE at rearrangement breakpoints, with power</sub></td>
    <td width="50%"><img src="docs/poster/R4_gene_vicinity_profile.png" alt="Gene vicinity" width="100%"><br><sub>R4. TE next to genes</sub></td>
  </tr>
  <tr>
    <td width="50%"><img src="docs/poster/F3_subgenome_composition.png" alt="Subgenome composition" width="100%"><br><sub>F3. Subgenome composition</sub></td>
    <td width="50%"><img src="docs/poster/F2_superfamily_heatmap.png" alt="Superfamily heatmap" width="100%"><br><sub>F2. Superfamily heatmap</sub></td>
  </tr>
</table>

The full set of final figures is in [`docs/poster/`](docs/poster/) (files `F*.png` and `R*.png`).

---

## Species and assemblies

| Genome type | Species | Region |
|---|---|---|
| CC | *O. officinalis*, *O. rhizomatis*, *O. eichingeri* | Asia / Africa |
| BBCC | *O. minuta*, *O. malampuzhaensis*, *O. punctata* | Asia / Africa |
| CCDD | *O. alta*, *O. latifolia*, *O. grandiglumis* | Americas |

- **Final analyses:** phased ncomms2024 assemblies, all 9 species.
- **Early exploratory work (Oct–Nov):** six GCA assemblies: officinalis `GCA_008326285.1`, minuta `GCA_048166525.1`, malampuzhaensis `GCA_048564985.1`, alta `GCA_047899615.1`, latifolia `GCA_048174585.1`, grandiglumis `GCA_048188845.1`. The tables in `results/cc_clade_*.tsv` and the October figures belong to this set.
- Numbers from the two sets must not be mixed: early class tables summed overlaps within each class (62.9–69.8% TE), the final tables merge overlaps (59.8–64.3%).

## Timeline

| When | Step |
|---|---|
| 17 Sep | Genome inventory and target species check |
| 2–23 Oct | Exploratory TE plots on six GCA assemblies |
| 14 Oct–6 Nov | Pipeline steps 1–8: orthologs, synteny, breakpoints, BUSCO tree |
| 20 Nov–9 Dec | Steps 9–16: subgenomes, density tracks, superfamilies, power analysis; switch to ncomms2024 |
| 11–15 Dec | Final tables, EDTA versus RiTE, TE next to genes, report and poster |
| 16 Dec | Poster presented to the lab |

## Repository structure

| Path | Content |
|---|---|
| `docs/final/` | Report, poster, `numbers.tsv` |
| `docs/poster/` | All figures (final `F*`/`R*`, exploratory, karyotype maps) |
| `Oryza-TE-Analysis-Pipeline/scripts/` | Python and shell steps 1–18, figure scripts, HPC runner |
| `Oryza-TE-Analysis-Pipeline/R/` | R scripts for power analysis, superfamilies, trees |
| `Oryza-TE-Analysis-Pipeline/results/` | Result tables and result bundles |
| `LICENSE` | Licence |

## How to reproduce

1. On the HPC, run `scripts/run_all_hpc.sh`. It writes all results to a new folder and never deletes anything.
2. On a laptop, run `python3 make_all_figures.py results_bundle_<date>.tar.gz figures_out`.
3. For other genomes, add their EDTA output and run the same steps.

Details: `Oryza-TE-Analysis-Pipeline/README_REBUILD.md`.

## Data policy

RiTE v2 data stays on the HPC. The repository contains only our own EDTA-derived tables and aggregated summaries.

## Tools

EDTA, BUSCO, RepeatMasker, RiTE database; Python (pandas, numpy, scipy, matplotlib), R (ggplot2, tidyverse); University of Arizona HPC (Slurm).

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

---

## Figure Gallery: earlier exploratory work (Oct–Nov 2026)

All remaining figures are kept in this supplementary gallery. The selected main figures are intentionally not repeated here. PNG files are displayed as compact previews; PDF drafts are linked because GitHub Markdown does not render PDF files as inline images.



<table>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/1_exploratory/rplot_09_exploratory_draft.png" alt="rplot 09 exploratory draft" width="100%"></p><p align="center"><sub>rplot 09 exploratory draft</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/1_total_domains_per_species_R.png" alt="1 total domains per species R" width="100%"></p><p align="center"><sub>1 total domains per species R</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/2_Genome%20Size%20vs.%20Intact%20TE%20Content.png" alt="2 Genome Size vs. Intact TE Content" width="100%"></p><p align="center"><sub>2 Genome Size vs. Intact TE Content</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/2_exploratory/rplot_07_exploratory_draft.png" alt="rplot 07 exploratory draft" width="100%"></p><p align="center"><sub>rplot 07 exploratory draft</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/3_exploratory/1002_fig6_te_burden_bars.png" alt="1002 fig6 te burden bars" width="100%"></p><p align="center"><sub>1002 fig6 te burden bars</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_Intact%20TE%20Element%20Length%20Range%20by%20Class%20and%20Species.png" alt="4 Intact TE Element Length Range by Class and Species" width="100%"></p><p align="center"><sub>4 Intact TE Element Length Range by Class and Species</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_exploratory/1002_fig2_draft_layout_supp.png" alt="1002 fig2 draft layout supp" width="100%"></p><p align="center"><sub>1002 fig2 draft layout supp</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/4_exploratory/fig09_cc_clade_vs_genus_enrichment.png" alt="fig09 cc clade vs genus enrichment" width="100%"></p><p align="center"><sub>fig09 cc clade vs genus enrichment</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/5_Intact%20vs.%20Decayed%20TE%20Fraction%20by%20Class%20and%20Species.png" alt="5 Intact vs. Decayed TE Fraction by Class and Species" width="100%"></p><p align="center"><sub>5 Intact vs. Decayed TE Fraction by Class and Species</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/5_exploratiry/fig08_intact_te_absolute_log.png" alt="fig08 intact te absolute log" width="100%"></p><p align="center"><sub>fig08 intact te absolute log</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/6_Share%20of%20TE%20Content%20Still%20Structurally%20Intact,%20by%20Class.png" alt="6 Share of TE Content Still Structurally Intact, by Class" width="100%"></p><p align="center"><sub>6 Share of TE Content Still Structurally Intact, by Class</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/alta_density/10_fig_karyotype_grandiglumis_density.png" alt="10 fig karyotype grandiglumis density" width="100%"></p><p align="center"><sub>10 fig karyotype grandiglumis density</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/alta_density/9_fig_karyotype_alta_density.png" alt="9 fig karyotype alta density" width="100%"></p><p align="center"><sub>9 fig karyotype alta density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_alta_recent.png" alt="fig karyotype alta recent" width="100%"></p><p align="center"><sub>fig karyotype alta recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_grandiglumis_recent.png" alt="fig karyotype grandiglumis recent" width="100%"></p><p align="center"><sub>fig karyotype grandiglumis recent</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_latifolia_density.png" alt="fig karyotype latifolia density" width="100%"></p><p align="center"><sub>fig karyotype latifolia density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_latifolia_recent.png" alt="fig karyotype latifolia recent" width="100%"></p><p align="center"><sub>fig karyotype latifolia recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_malampuzhaensis_density.png" alt="fig karyotype malampuzhaensis density" width="100%"></p><p align="center"><sub>fig karyotype malampuzhaensis density</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_malampuzhaensis_recent.png" alt="fig karyotype malampuzhaensis recent" width="100%"></p><p align="center"><sub>fig karyotype malampuzhaensis recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_minuta_density.png" alt="fig karyotype minuta density" width="100%"></p><p align="center"><sub>fig karyotype minuta density</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_minuta_recent.png" alt="fig karyotype minuta recent" width="100%"></p><p align="center"><sub>fig karyotype minuta recent</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_karyotype_officinalis_recent.png" alt="fig karyotype officinalis recent" width="100%"></p><p align="center"><sub>fig karyotype officinalis recent</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_total_TE_per_genome.png" alt="fig total TE per genome" width="100%"></p><p align="center"><sub>fig total TE per genome</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/fig_tree_TE.png" alt="fig tree TE" width="100%"></p><p align="center"><sub>fig tree TE</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_te_per_subgenome.png" alt="fig te per subgenome" width="100%"></p><p align="center"><sub>fig te per subgenome</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_superfamily_stacked_nc.png" alt="fig superfamily stacked nc" width="100%"></p><p align="center"><sub>fig superfamily stacked nc</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_superfamily_subgenome_diff_nc.png" alt="fig superfamily subgenome diff nc" width="100%"></p><p align="center"><sub>fig superfamily subgenome diff nc</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_gca_vs_nc_comparison.png" alt="fig gca vs nc comparison" width="100%"></p><p align="center"><sub>fig gca vs nc comparison</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_name_vs_label_heatmap.png" alt="fig name vs label heatmap" width="100%"></p><p align="center"><sub>fig name vs label heatmap</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_exchange_breakpoints_obs_vs_null_nc.png" alt="fig exchange breakpoints obs vs null nc" width="100%"></p><p align="center"><sub>fig exchange breakpoints obs vs null nc</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_power_breakpoints_nc.png" alt="fig power breakpoints nc" width="100%"></p><p align="center"><sub>fig power breakpoints nc</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/fig_power_exchange_breakpoints.png" alt="fig power exchange breakpoints" width="100%"></p><p align="center"><sub>fig power exchange breakpoints</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_alta.png" alt="chr1 alta" width="100%"></p><p align="center"><sub>chr1 alta</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_grandiglumis.png" alt="chr1 grandiglumis" width="100%"></p><p align="center"><sub>chr1 grandiglumis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_latifolia.png" alt="chr1 latifolia" width="100%"></p><p align="center"><sub>chr1 latifolia</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_malampuzhaensis.png" alt="chr1 malampuzhaensis" width="100%"></p><p align="center"><sub>chr1 malampuzhaensis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/chr1_minuta.png" alt="chr1 minuta" width="100%"></p><p align="center"><sub>chr1 minuta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_malampuzhaensis.png" alt="event1 BBCC chr1 malampuzhaensis" width="100%"></p><p align="center"><sub>event1 BBCC chr1 malampuzhaensis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_minuta.png" alt="event1 BBCC chr1 minuta" width="100%"></p><p align="center"><sub>event1 BBCC chr1 minuta</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event1_BBCC_chr1_punctata_control.png" alt="event1 BBCC chr1 punctata control" width="100%"></p><p align="center"><sub>event1 BBCC chr1 punctata control</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_alta.png" alt="event2 CCDD chr2 alta" width="100%"></p><p align="center"><sub>event2 CCDD chr2 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_grandiglumis.png" alt="event2 CCDD chr2 grandiglumis" width="100%"></p><p align="center"><sub>event2 CCDD chr2 grandiglumis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event2_CCDD_chr2_latifolia_control.png" alt="event2 CCDD chr2 latifolia control" width="100%"></p><p align="center"><sub>event2 CCDD chr2 latifolia control</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event3_CCDD_C7_D4_alta.png" alt="event3 CCDD C7 D4 alta" width="100%"></p><p align="center"><sub>event3 CCDD C7 D4 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event3_CCDD_C7_D4_grandiglumis.png" alt="event3 CCDD C7 D4 grandiglumis" width="100%"></p><p align="center"><sub>event3 CCDD C7 D4 grandiglumis</sub></p></td>
  </tr>
  <tr>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_chr1_chr3_chr6_alta.png" alt="event4 CCDD ring chr1 chr3 chr6 alta" width="100%"></p><p align="center"><sub>event4 CCDD ring chr1 chr3 chr6 alta</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_chr1_chr3_chr6_grandiglumis.png" alt="event4 CCDD ring chr1 chr3 chr6 grandiglumis" width="100%"></p><p align="center"><sub>event4 CCDD ring chr1 chr3 chr6 grandiglumis</sub></p></td>
    <td width="33%" valign="top"><p align="center"><img src="docs/poster/unnamed/event4_CCDD_ring_latifolia_control.png" alt="event4 CCDD ring latifolia control" width="100%"></p><p align="center"><sub>event4 CCDD ring latifolia control</sub></p></td>
  </tr>
</table>



### PDF figure drafts

- [`rplot_08_exploratory_draft.pdf`](docs/poster/1_exploratory/rplot_08_exploratory_draft.pdf)
- [`rplot_06_exploratory_draft.pdf`](docs/poster/2_exploratory/rplot_06_exploratory_draft.pdf)
- [`rplot_05_exploratory_draft.pdf`](docs/poster/3_exploratory/rplot_05_exploratory_draft.pdf)
- [`rplot_03_exploratory_draft.pdf`](docs/poster/5_exploratiry/rplot_03_exploratory_draft.pdf)
- [`1002_fig5_intact_te_absolute_log.pdf`](docs/poster/6_exploratory/1002_fig5_intact_te_absolute_log.pdf)
- [`rplot_04_exploratory_draft.pdf`](docs/poster/6_exploratory/rplot_04_exploratory_draft.pdf)
- [`plot1_cc_clade_absolute_log_updated_1002.pdf`](docs/poster/unnamed/plot1_cc_clade_absolute_log%20обноленный%201002%20plot_absolute.pdf)


### Figure inventory

For the original figure inventory and notes stored with the poster assets, see [`docs/poster/README.md Poster & Figure Inventory`](docs/poster/README.md%20Poster%20%26%20Figure%20Inventory).


