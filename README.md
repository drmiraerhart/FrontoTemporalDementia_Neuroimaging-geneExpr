# Differential gene expression and pathway enrichment analysis of frontotemporal dementia CVR maps

This repository contains the code for a transcriptomic analysis of the cross-validation ratio (CVR) map of frontotemporal dementia published by Koutsouleris et al. (2022). It addresses the following research question:

> Do regions with high vs. low predictive value for frontotemporal dementia show differential gene expression and, if so, to which pathways do these genes map?

Gene expression is taken from the Allen Human Brain Atlas (AHBA). The CVR map is thresholded at |CVR| > 2 and |CVR| > 3, and each thresholded map is compared with a voxel-count-matched control map. `Summary.html` is a rendered report of the original analysis with its figures and results.

## Repository structure

| File | Content |
| --- | --- |
| `01_AHBA_CVR_extraction.ipynb` | Python notebook: downloads the AHBA data, extracts sample-level gene expression for the four masks and exports the sample annotations. |
| `02_exploration_AllenHumanBrain.Rmd` | R Markdown document: sample-to-donor matching, quality control (PCA, outlier removal) and differential gene expression with limma. |
| `03_gene_set_analysis.qmd` | Quarto document: gene set enrichment analysis with MSigDB Hallmark and GO gene sets (clusterProfiler). |
| `limma_volcano_plot.R` | Helper function used by `02_exploration_AllenHumanBrain.Rmd` to create labelled volcano plots. |
| `Summary.html` | Rendered report of the original analysis (results and figures, no code). |

The three analysis files are meant to be run in order: `02` reads the tables written by `01`, and `03` reads the limma results written by `02`.

## Requirements

**Python (step 01)**

- Python 3 with [abagen](https://abagen.readthedocs.io/) (version 0.1 or newer; `pip install abagen`) and Jupyter.

**R (steps 02 and 03)**

- R with the packages `dplyr`, `tidyverse`, `ggh4x`, `RColorBrewer`, `gridExtra`, `ggrepel`, `ggplot2`, `knitr` and `rmarkdown` (CRAN) and `limma`, `clusterProfiler` and `org.Hs.eg.db` (Bioconductor).
- [Quarto](https://quarto.org/) to render `03_gene_set_analysis.qmd` (bundled with recent RStudio versions).

```r
install.packages(c("dplyr", "tidyverse", "ggh4x", "RColorBrewer", "gridExtra", "ggrepel", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "clusterProfiler", "org.Hs.eg.db"))
```

## Data

The data are not part of this repository and have to be obtained by the user. All input files are expected in `./data`:

| File | Content |
| --- | --- |
| `CVR2_marsbar.nii` | Target mask: CVR map thresholded at \|CVR\| > 2 |
| `CVR3_marsbar.nii` | Target mask: CVR map thresholded at \|CVR\| > 3 |
| `Thres_-12_-100.nii` | Control mask matched to the CVR2 mask |
| `Thres_-14_-100.nii` | Control mask matched to the CVR3 mask |
| `h.all.v2024.1.Hs.symbols.gmt.txt` | MSigDB Hallmark gene sets (human gene symbols, release 2024.1) |
| `AHBA/` | AHBA microarray data of the six donors (downloaded in step 01) |

- **CVR maps:** The CVR map is described in Koutsouleris et al. (2022). The thresholded target masks and the voxel-count-matched control masks are binary NIfTI images in MNI space. The code that derives the masks from the CVR map is not part of this repository.
- **AHBA:** The microarray data of all six donors are downloaded from the Allen Brain Atlas by `abagen` when step 01 is run for the first time (several GB, internet connection required). Files that are already present are not downloaded again. If you already have a local copy, place it in `./data/AHBA` or point `ahba_data_dir` in the notebook to it.
- **Hallmark gene sets:** Download the Hallmark collection for human gene symbols (`h.all.v2024.1.Hs.symbols.gmt`) from [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp) (registration required) and save it as `h.all.v2024.1.Hs.symbols.gmt.txt`, the file name used in `03_gene_set_analysis.qmd`.

## Directory layout

```
.
├── 01_AHBA_CVR_extraction.ipynb
├── 02_exploration_AllenHumanBrain.Rmd
├── 03_gene_set_analysis.qmd
├── limma_volcano_plot.R
├── Summary.html
├── data/                         # input, provided by the user
│   ├── CVR2_marsbar.nii
│   ├── CVR3_marsbar.nii
│   ├── Thres_-12_-100.nii
│   ├── Thres_-14_-100.nii
│   ├── h.all.v2024.1.Hs.symbols.gmt.txt
│   └── AHBA/                     # downloaded by abagen in step 01
└── output/                       # created by the scripts
    ├── AHBA/                     # expression and sample tables (step 01)
    ├── limma/                    # limma results (step 02)
    ├── figures/                  # figures (steps 02 and 03)
    └── HALLMARKDESCRIPTIONTABLE.RDS
```

All paths in the code are relative to the repository root, so run every step from there. The scripts create the output folders they need.

## How to run

1. **Extract the expression data.** Place the masks and the Hallmark file in `./data`, then run `01_AHBA_CVR_extraction.ipynb` from top to bottom in Jupyter. This is the slowest step, because the AHBA data are downloaded and preprocessed for six donors.
2. **Run the quality control and the differential expression analysis.** Knit `02_exploration_AllenHumanBrain.Rmd` (the "Knit" button in RStudio or `rmarkdown::render("02_exploration_AllenHumanBrain.Rmd")`).
3. **Run the gene set enrichment analysis.** Render `03_gene_set_analysis.qmd` with Quarto (`quarto render 03_gene_set_analysis.qmd`).

## Analysis steps

### 1. Expression extraction (`01_AHBA_CVR_extraction.ipynb`)

- Downloads the AHBA microarray data of the six donors with `abagen` into `./data/AHBA`.
- Exports the donor information (`donor_info.csv`) and the sample annotation of each donor (`<donor>_samples.csv`), which are used in step 02 to match samples to donors.
- Extracts the sample-level expression of all tissue samples inside the two target masks and the two control masks and saves one table per mask.

Output in `./output/AHBA`: `Expression_CVR2.csv`, `Expression_CVR3.csv`, `Expression_CVR2Control.csv`, `Expression_CVR3Control.csv`, `donor_info.csv` and `9861_samples.csv`, `10021_samples.csv`, `12876_samples.csv`, `14380_samples.csv`, `15496_samples.csv`, `15697_samples.csv`.

### 2. Quality control and differential gene expression (`02_exploration_AllenHumanBrain.Rmd`)

- Matches every sample to its donor and adds the donor metadata (sex, age, ethnicity).
- Computes a PCA of all samples of a data set (target and control) and plots the first two principal components coloured by donor, sex, age and ethnicity.
- Identifies outliers by their Mahalanobis distance from the centroid in the PC1-PC2 plane (chi-square cutoff, alpha = 0.01), removes them and repeats the PCA.
- Plots the expression distribution of 20 randomly selected genes.
- Fits a two-group design (target vs. control) per gene with `limma` for CVR2 and CVR3, applies empirical Bayes moderation and Benjamini-Hochberg correction, and creates volcano plots.

Output in `./output/limma`: `stat_CVR2.RDS` and `stat_CVR3.RDS` (one row per gene with `t`, `geneName`, `pAdjust` and `logFC`).

Output in `./output/figures`: `PCA1_CVR2.jpg`, `PCA1_CVR2_allCategoricals.jpg`, `PCA1_CVR2_outliersRemoved.jpg`, `PCA2_CVR3_allCategoricals.jpg`, `PCA2_CVR3_outliersRemoved.pdf`, `Dist_20RandGenes_CVR2.pdf`, `DiffGeneExp_volcano_CVR2.pdf`, `DiffGeneExp_volcano_CVR3.pdf`.

### 3. Gene set enrichment (`03_gene_set_analysis.qmd`)

- Ranks all genes by their t-statistic and tests the MSigDB Hallmark gene sets with `clusterProfiler::GSEA()`.
- Tests GO Biological Process terms with `clusterProfiler::gseGO()` and plots the ten gene sets with the largest absolute NES.
- Repeats the GO analysis separately for the up- and downregulated genes (CVR2: downregulated genes only; CVR3: both).
- Saves a table of the significant Hallmark pathways with plain-language descriptions (provided for the six pathways reported in `Summary.html`).

Output in `./output/figures`: `GSEA_hallmark_results_CVR2.jpg`, `GSEA_hallmark_results_CVR3.jpg`, `GSEA_GO_results_CVR2.jpg`, `GSEA_GO_results_CVR3.jpg`, `GSEA_GO_results_CVR2_downregulated.jpg`, `GSEA_GO_results_CVR3_upregulated.jpg`, `GSEA_GO_results_CVR3_downregulated.jpg`.

Output in `./output`: `HALLMARKDESCRIPTIONTABLE.RDS`.

## Methods

- **Preprocessing.** The expression data are processed with the default `abagen` workflow, which follows the pipeline proposed by Arnatkeviciute et al. (2019): probes are mapped to genes with the Re-Annotator toolkit, probes that do not exceed background noise in more than 50% of the samples are excluded, the probe with the highest differential stability is selected when the probe-to-gene mapping is ambiguous, and expression values are normalized with a scaled robust sigmoid normalization across genes and across samples within each donor. Tissue samples are assigned to the masks by their MNI coordinates.
- **Quality control.** Outliers are defined by their Mahalanobis distance in the PC1-PC2 plane (chi-square cutoff, alpha = 0.01) and removed before the differential expression analysis. In the original analysis, 42 samples were removed from the CVR2 data set and 25 from the CVR3 data set.
- **Differential gene expression.** `limma` fits a linear model per gene (target vs. control) and moderates the gene-wise variance with empirical Bayes. Genes with an FDR-corrected p-value below 0.01 and a log fold change above |0.2| are considered differentially expressed.
- **Gene set enrichment.** Hallmark gene sets are tested with `GSEA()` (set size 15 to 500, p-value cutoff 0.05, Benjamini-Hochberg correction). GO Biological Process terms are tested with `gseGO()` (set size 10 to 500, p-value cutoff 0.05). The separate analyses of up- and downregulated genes use `scoreType = "pos"` and `scoreType = "neg"`.

## Notes

- **abagen version.** The notebook uses the `abagen` API available from version 0.1 (`fetch_microarray()`, `get_samples_in_mask()`, `fetch_donor_info()` and `abagen.io.read_annotation()`) with default preprocessing parameters. The exact version used for the original analysis is not recorded in this repository.
- **Reproducibility.** The Hallmark analysis is run with a fixed seed (`seed = TRUE`). The GO analyses are permutation-based and are run without a seed, so their results can differ slightly between runs.
- **Gene symbols.** The expression tables are read with `read.csv()`, which converts symbols such as `HLA-A` to `HLA.A`. These few genes are therefore not matched to the gene sets in step 03.
- **Original results.** In the original analysis, the Hallmark analysis revealed six significantly suppressed pathways, and the GO analysis 115 (CVR2) and 84 (CVR3) significant gene sets, mostly suppressed in the target regions. Details are shown in `Summary.html`.

## References

- Arnatkeviciute A, Fulcher BD, Fornito A (2019). A practical guide to linking brain-wide gene expression and neuroimaging data. *NeuroImage* 189:353-367.
- Hawrylycz MJ et al. (2012). An anatomically comprehensive atlas of the adult human brain transcriptome. *Nature* 489:741-744.
- Koutsouleris N et al. (2022). Exploring links between psychosis and frontotemporal dementia using multimodal machine learning: dementia praecox revisited. *JAMA Psychiatry* 79(9):907-919.
- Liberzon A et al. (2015). The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Systems* 1(6):417-425.
- Markello RD et al. (2021). Standardizing workflows in imaging transcriptomics with the abagen toolbox. *eLife* 10:e72129.
- Ritchie ME et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray experiments. *Nucleic Acids Research* 43(7):e47.
- Subramanian A et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 102(43):15545-15550.
- Wu T et al. (2021). clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2(3):100141.
