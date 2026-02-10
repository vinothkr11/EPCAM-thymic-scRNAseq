# EpCAM+ Thymic Epithelial Cell scRNAseq Analysis

Single-cell RNA sequencing analysis of EpCAM+ sorted mouse thymic epithelial cells (TECs), comparing wild-type (WT) and knockout (KO) genotypes (3 biological replicates each).

## Experiment Design

- **Cell type**: EpCAM+ sorted mouse thymic epithelial cells
- **Samples**: 6 total (3 WT, 3 KO), hash-tagged with TotalSeq-A HashTag antibodies
- **Sequencing**: Combined into a single 10x Chromium run (cell multiplex experiment)
- **Preprocessing**:
  - GEX data: cellranger 8.0
  - CiteSeq/HTO data: Cite-Seq-Count

## Analysis Workflow

The full analysis is in `Thymus-EPCAM-analysis.Rmd` and follows these steps:

1. **Data Loading** - Import 10x filtered matrices (GEX) and HTO count data; harmonize barcodes
2. **Quality Control** - Filter cells by nFeature_RNA > 200, nCount_RNA > 5000, and mitochondrial % < 15
3. **Normalization** - SCTransform (glmGamPoi) for gene expression; CLR normalization for HTO
4. **Demultiplexing** - HTODemux to assign sample identity and remove doublets
5. **Dimensionality Reduction** - PCA followed by UMAP (10 PCs)
6. **Clustering** - Shared nearest neighbor clustering (resolution 0.5), yielding 11 clusters
7. **Cell Annotation** - Marker gene analysis and gene signature scoring (Campinoti et al., 2020) to assign TEC identities
8. **Differential Expression** - Pseudo-bulk edgeR GLM (FDR < 0.01, |logFC| > 1.2) comparing WT vs KO per cell type
9. **Statistical Testing** - Odds ratio analysis and GLMM for cluster membership differences between genotypes
10. **Pathway Analysis** - ReactomeGSA pathway enrichment with t-test comparison of WT vs KO pathway scores

## Identified Cell Types

| Cluster | Identity |
|---------|----------|
| 0 | mTEC3 |
| 1 | mTEC2 |
| 2 | Mature cTEC |
| 3 | mTEC1 |
| 4 | Postnatal Progenitor (PNP) |
| 5 | Immature cTEC |
| 6 | Early Progenitors |
| 7 | Transient Amplifying Progenitors (TAP) |
| 8 | PNP |
| 9 | Residual |
| 10 | Proliferating cTEC |

## Gene Signatures

Gene signature scores are computed for the following programs (based on Campinoti et al., 2020):

- Early progenitor
- Postnatal progenitor
- Cortical TEC (cTEC)
- Medullary TEC (mTEC)
- Type I / II / III interferon response

## Data Availability

Raw and processed data are available at GEO: [GSE315892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315892)

## Input Data

The analysis expects these directories in the project root:

```
filtered_feature_bc_matrix/   # cellranger output (barcodes, features, matrix)
umi_count/                    # Cite-Seq-Count HTO output
```

These data files are not included in the repository.

## Dependencies

### R Packages

**Core analysis**: Seurat (v5), sctransform, scCustomize, SCpubr

**Statistical & gene analysis**: edgeR, presto, lme4, glmGamPoi, decoupleR, ReactomeGSA

**Data manipulation**: dplyr, tibble, magrittr, tidyr

**Visualization**: ggplot2, patchwork, ggrepel

**Utilities**: HGNChelper, openxlsx, matrixStats, knitr

## Usage

Open `Thymus-EPCAM-analysis.Rmd` in RStudio and run the chunks sequentially, or knit to HTML:

```r
rmarkdown::render("Thymus-EPCAM-analysis.Rmd")
```

## Author

Vinothkumar Rajan
