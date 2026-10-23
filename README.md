# Proteomic analysis of CN_σ70 and CN_σ90 in *Cupriavidus necator* H16

This package contains seven R Markdown notebooks for preparing protein-group intensity matrices, analyzing differential protein abundance, and testing KEGG pathway enrichment. The comparison notebooks use the `DAP_analysis_*` filenames. Some output filenames retain the historical `DEG` prefix; these outputs describe differential protein abundance.

Growth-phase proteomic samples were collected at an OD600 of approximately 1.0. The `22h` strings in filenames and group labels are legacy sample identifiers. Wild-type `H16_72h` samples represent the 72-h sampling condition.

## Contents and execution order

All notebooks are in `pipeline/`. Run every chunk from top to bottom in a fresh R session for each notebook. The three DAP notebooks use the supplied main intensity matrix in `pipeline/data/`; preprocessing is optional when using that matrix. The OA component provides the intensity matrix for the plasmid-bearing strains.

| Notebook | Purpose and comparison | Prerequisite |
| --- | --- | --- |
| `protein_intensity_matrix.Rmd` | Prepare the main protein-group intensity table. | Main DIA-NN input |
| `DAP_analysis_del70_22h.Rmd` | CN_σ70 deletion strain minus wild-type H16. | Supplied or regenerated main intensity table |
| `DAP_analysis_del90_22h.Rmd` | CN_σ90 deletion strain minus wild-type H16. | Supplied or regenerated main intensity table |
| `DAP_analysis_H16_22h_vs_H16_72h.Rmd` | Wild-type H16 at 72 h minus growth-phase H16. | Supplied or regenerated main intensity table |
| `KEGG_Analysis_del70_vs_H16.Rmd` | Enrichment of proteins altered in the CN_σ70 deletion strain. | Corresponding deletion analysis and locus-tag mapping |
| `KEGG_Analysis_del90_vs_H16.Rmd` | Enrichment of proteins altered in the CN_σ90 deletion strain. | Corresponding deletion analysis and locus-tag mapping |
| `protein_intensity_matrix_σ90_OA.Rmd` | Prepare the intensity table for the plasmid-bearing strains. | OA DIA-NN input |

## Requirements

Use R and an R Markdown-capable environment such as RStudio. The notebooks load `tidyverse`, `dplyr`, `readxl`, `ggrepel`, `ggplot2`, `scales`, `imputeLCMD`, and `limma`. `dplyr` and `ggplot2` are included in the tidyverse. Rendering also requires `rmarkdown`, `knitr`, and Pandoc; RStudio normally supplies Pandoc.

For a new R installation:

```r
install.packages(c(
  "tidyverse", "readxl", "ggrepel", "scales",
  "rmarkdown", "knitr", "BiocManager"
))
BiocManager::install(c("limma", "impute", "pcaMethods"))
install.packages("imputeLCMD")
```

The original analysis used **imputeLCMD 2.1**. The installation commands above use the versions available from the configured repositories; use version 2.1 when reproducing that analysis. No complete package-version lockfile is included. Record `sessionInfo()` with each analysis run. KEGG enrichment requires internet access to obtain the KEGG pathway annotation used by `limma::kegga`. The del70 KEGG notebook also requests Cairo graphics support when exporting PNG files.

## Input data and column requirements

The supplied `raw_data/` directory contains the two DIA-NN input tables and a reference mapping. The two prepared protein-group intensity matrices are in `pipeline/data/`:

```text
project/
├── README.md
├── LICENSE
├── raw_data/
│   ├── DIA_output.tsv
│   ├── sigma90_OA_DIA_output.tsv
│   └── df_ref.csv
└── pipeline/
    ├── [seven Rmd notebooks]
    └── data/
        ├── protein_data_mean.rds
        └── protein_data_mean_sig90_OA.rds
```

- `DIA_output.tsv`: main DIA-NN precursor-intensity table containing sample columns associated with the 22h, 48h, 72h, and 96h labels. The DAP comparisons use only the 22h-labeled samples from the three strains and the wild-type 72h samples. Other time-point columns are retained in the input and processed intensity table.
- `sigma90_OA_DIA_output.tsv`: DIA-NN precursor-intensity table for the plasmid-bearing strains.
- `df_ref.csv`: CSV reference mapping containing `Protein.Group`, `gene_name`, `length`, `locus_tag`, `gene_ontology_IDs`, and `Pathway`. The KEGG notebooks use `Protein.Group` to map individual accessions to `locus_tag`. No RDS-to-CSV conversion is needed.
- `pipeline/data/protein_data_mean.rds`: prepared main protein-group intensity table on the log2 scale.
- `pipeline/data/protein_data_mean_sig90_OA.rds`: prepared protein-group intensity table for the plasmid-bearing strains, also on the log2 scale.

Both intensity inputs must contain `Protein.Group`, `Genes`, and `First.Protein.Description`. The preparation notebooks select sample-intensity columns whose names contain `Abekawa`. Preserve the original sample-column names and order, including columns not used in the DAP comparisons, because sample selection in the DAP notebooks is positional.

The following positions refer to columns in the **generated protein-group intensity table**, including column 1 (`Protein.Group`):

| Table | Columns | Sample group |
| --- | --- | --- |
| Main | 2–4 | `H16_22h` |
| Main | 5–7 | `H16_delsig70_22h` |
| Main | 8–10 | `H16_delsig90_22h` |
| Main | 20–22 | `H16_72h` |
| OA | 2–4 | `H16_Ptrc` |
| OA | 5–7 | `H16_Ptrc_sig90` |
| OA | 8–10 | `del90_Ptrc` |
| OA | 11–13 | `del90_Ptrc_sig90` |

Each listed group contains three samples. The main-table positions are used by the DAP notebooks; the OA rows document the sample grouping in the supplied OA matrix. Check these positions against the experimental sample sheet before analysis.

## Running the notebooks

### 1. Use the supplied main intensity matrix

Open each notebook in RStudio and set the notebook working directory to its **document directory** (`pipeline/`). Run the three main differential-abundance notebooks, then each deletion strain's corresponding KEGG notebook:

1. `DAP_analysis_del70_22h.Rmd`
2. `DAP_analysis_del90_22h.Rmd`
3. `DAP_analysis_H16_22h_vs_H16_72h.Rmd`
4. `KEGG_Analysis_del70_vs_H16.Rmd`
5. `KEGG_Analysis_del90_vs_H16.Rmd`

The DAP notebooks read `data/protein_data_mean.rds`, and the KEGG notebooks read `../raw_data/df_ref.csv`, relative to `pipeline/`. These files are supplied in the package, so no input-file copying or preprocessing is needed for this route. Each KEGG notebook uses the RDS result files generated by the corresponding DAP notebook.

### 2. Optional: regenerate intensity matrices from DIA-NN inputs

Run the relevant preparation notebook with `pipeline/` as the working directory. Both read the supplied TSV files directly from `../raw_data/` and write their outputs to `data/`, relative to `pipeline/`:

| Notebook | Input relative to `pipeline/` | Outputs relative to `pipeline/` |
| --- | --- | --- |
| `protein_intensity_matrix.Rmd` | `../raw_data/DIA_output.tsv` | `data/protein_data_mean.rds` and `data/protein_data_mean.csv` |
| `protein_intensity_matrix_σ90_OA.Rmd` | `../raw_data/sigma90_OA_DIA_output.tsv` | `data/protein_data_mean_sig90_OA.rds` and `data/protein_data_mean_sig90_OA.csv` |

Preparation overwrites the corresponding supplied RDS in `pipeline/data/`. Retain a separate copy beforehand if you need to preserve the supplied matrix. No file-copying step is required: after main preprocessing, the DAP notebooks read the regenerated main matrix from the same path. Rerun the DAP notebooks and then the KEGG notebooks to update their outputs.

The OA outputs are the prepared intensity table for subsequent use. The main DAP analyses use only the main intensity matrix. If using the supplied matrices, skip this optional preparation step.


## Analysis details

- **Intensity preparation:** zeros are treated as missing, intensities are log2-transformed, and QRILC imputation is performed separately for each sample with `tune.sigma = 1`. The arithmetic mean of imputed log2 precursor intensities is calculated for each protein group within each sample. Exported values remain on the **log2 scale**.
- **Randomness:** the OA preparation notebook calls `set.seed(123)`. The main preparation notebook does not set a seed, so repeated imputations may differ. Preserve the generated matrix and the run environment when retaining an analysis result.
- **Differential protein abundance:** limma models use the supplied group assignments and contrasts, with empirical Bayes moderation. Selection requires Benjamini–Hochberg-adjusted `P <= 0.05` and `abs(log2 fold change) >= 1`. Positive fold changes correspond to the first group in each contrast.
- **Protein exclusions:** the del70 analysis excludes the exact `Protein.Group` value `Q0KB63`; del90 excludes `Q0K867`. The wild-type 72-h comparison does not apply these protein-group exclusions.
- **KEGG enrichment:** accession groups are split at semicolons and mapped to locus tags. The background consists of unique mapped locus tags in the complete upstream results. `kegga` uses organism code `reh` and tests all, increased, and decreased sets separately. The plotting subset uses pathway background size `N = 5–100`, **unadjusted** `P.DE < 0.05`, and up to ten pathways per direction. The variable `qscore` is `-log10(P.DE)`, not an adjusted q value.

## Output locations

Paths below are relative to the project root when all notebooks execute in `pipeline/`:

- Regenerated intensity tables: `pipeline/data/protein_data_mean.rds`, `pipeline/data/protein_data_mean.csv`, `pipeline/data/protein_data_mean_sig90_OA.rds`, and `pipeline/data/protein_data_mean_sig90_OA.csv`. The RDS files replace the supplied matrices at the same locations.
- Main differential-abundance RDS files: `pipeline/data/del70vsH16/`, `pipeline/data/del90vsH16/`, and `pipeline/data/H16_72h_vs_H16_22h/`. The last directory uses the filename `DEG_results_.rds` for the complete results.
- Main comparison annotation CSV files and volcano PNG files: `pipeline/`.
- del70 KEGG plots and `DEG_results_annotation.csv`: `pipeline/`.
- del90 KEGG tables, enrichment inputs, plotting data, and PNG figures: `pipeline/output/del90vsH16/`.

The paths and input-file formats described above have been checked against the supplied notebooks and files. The complete analysis has not been rerun as part of preparing this README.

## License

See [LICENSE](LICENSE).
