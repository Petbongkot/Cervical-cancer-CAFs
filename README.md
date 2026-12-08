# Cancer-Associated Fibroblast Gene Signatures as Novel Prognostic Indicators in Cervical Cancer

This repository contains R scripts and data used to construct and validate a prognostic model based on cancer-associated fibroblast (CAF)-related genes in cervical cancer patients.

## Data
- TCGA cervical cancer dataset >> https://portal.gdc.cancer.gov/projects/TCGA-CESC
- GEO datasets: GSE63514 >> https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63514
                GSE7803 >> https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7803
- ScRNAseq: GSE236738 >> https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236738

## Methods
- Differential gene expression analysis (DEGs)
- XCell algorithm (https://comphealth.ucsf.edu/app/xcell) for fibroblast enrichment score
- ESTIMATE algorithm for stromal cell enrichment score
- WGCNA analysis
- ScRNA-seq analysis
- Validation using Ridge Cox regression model and Time-dependent ROC analysis

## Files Description
- `GSE63514 WGCNA.R` – WGCNA analysis for GSE63514
- `GSE7803 WGCNA.R` – WGCNA analysis for GSE7803
- `ESTIMATES63514.R` – ESTIMATE score calculation for GSE63514
- `ESTIMATES7803.R` – ESTIMATE score calculation for GSE7803
- `GSE63514 DEGs analysis.R` – DEG analysis for GSE63514
- `GSE7803 DEGs analysis.R` – DEG analysis for GSE7803
- `Validate_ridge 2026.R` – Model validation
- `ScRNA-seq GSE236738.R` - ScRNA-seq

## Contact
For questions, please contact: Khaohom2802@gmail.com
