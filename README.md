# LCM-Spatial-MR: Oregon Marine Reserves

This repository contains the code, analysis data, spatial files, and manuscript associated with research on preference segmentation and spatial heterogeneity in Oregon residents’ preferences for Marine Reserve System policies.

The analysis combines:

- Factor analysis of attitudinal and worldview variables
- A latent class choice model estimated in Latent GOLD
- Global Moran’s I spatial-autocorrelation tests
- Two-dimensional spatial generalized additive models (GAMs)
- Spatial mapping of latent-class probabilities and individual utility coefficients

## Repository structure

```text
LCM-Spatial-MR/
├── code and data/
│   ├── Factor Analysis/
│   │   ├── Factor analysis2.R
│   │   └── factor.csv
│   │
│   ├── LCM_Covariates/
│   │   ├── Best cov.lgf
│   │   ├── Best cov_syntax.txt
│   │   └── CE_rec2_factorsc_exclall3_tt.csv
│   │
│   └── Spatial Analysis/
│       ├── spatial_Moran_GAM_bi_fin.R
│       ├── spatial_Moran_GAM_classmemb_fin3.R
│       ├── ols_travel2.csv
│       ├── beta_i2.csv
│       ├── ols_b1_2.csv
│       ├── ols_travel2_covlcm.csv
│       └── OR_zipCodes_m/
│           ├── OR_zipCodes_m.shp
│           ├── OR_zipCodes_m.shx
│           ├── OR_zipCodes_m.dbf
│           ├── OR_zipCodes_m.prj
│           └── additional shapefile components
│
├── paper/
│   └── Chap_3_24_paper.pdf
│
├── .gitignore
├── .gitattributes
└── README.md
```

## Data and code relationships

### 1. Factor analysis

#### Code

```text
code and data/Factor Analysis/Factor analysis2.R
```

#### Input data

```text
code and data/Factor Analysis/factor.csv
```

The `factor.csv` dataset contains the respondent-level attitudinal and worldview variables used in the factor analysis.

The `Factor analysis2.R` script uses this dataset to:

1. Examine missing responses;
2. Impute missing ordinal responses;
3. Calculate polychoric correlations;
4. Conduct principal-component and parallel analyses;
5. Estimate exploratory and confirmatory factor models;
6. Evaluate factor reliability and model fit;
7. Calculate respondent-level factor scores.

The resulting factor scores are used as covariates in the latent class model.

### 2. Latent class model

#### Latent GOLD code

```text
code and data/LCM_Covariates/Best cov.lgf
```

A text version of the model syntax is also provided:

```text
code and data/LCM_Covariates/Best cov_syntax.txt
```

#### Input data

```text
code and data/LCM_Covariates/CE_rec2_factorsc_exclall3_tt.csv
```

The `CE_rec2_factorsc_exclall3_tt.csv` dataset is the input data used to estimate the latent class choice model in Latent GOLD.

The model includes the following choice attributes:

- Status-quo alternative
- Marine Reserve System size
- Ocean-related jobs
- Blue carbon management
- Policy cost

The class-membership model includes the attitudinal factor scores and total travel time to the Oregon coast as covariates.

### 3. Spatial analysis of individual utility coefficients

#### Code

```text
code and data/Spatial Analysis/spatial_Moran_GAM_bi_fin.R
```

#### Input data

```text
code and data/Spatial Analysis/ols_travel2.csv
code and data/Spatial Analysis/beta_i2.csv
code and data/Spatial Analysis/ols_b1_2.csv
code and data/Spatial Analysis/OR_zipCodes_m/OR_zipCodes_m.shp
```

The complete Oregon ZIP-code shapefile directory must be retained because the `.shp` file depends on companion files such as `.shx`, `.dbf`, and `.prj`.

The spatial coefficient analysis:

1. Merges respondent location and travel information with individual utility coefficients;
2. Assigns respondents to ZIP-code spatial locations;
3. Constructs spatial-neighbor relationships;
4. Calculates analytical and permutation-based Global Moran’s I statistics;
5. Estimates two-dimensional spatial GAMs;
6. Produces spatial surfaces for individual utility coefficients.

The mapped utility coefficients correspond to:

- Status quo
- Marine Reserve System size
- Jobs
- Blue carbon
- Cost

### 4. Spatial analysis of latent-class membership

#### Code

```text
code and data/Spatial Analysis/spatial_Moran_GAM_classmemb_fin3.R
```

#### Input data

```text
code and data/Spatial Analysis/ols_travel2_covlcm.csv
code and data/Spatial Analysis/OR_zipCodes_m/OR_zipCodes_m.shp
```

The `ols_travel2_covlcm.csv` dataset contains respondent location information and posterior probabilities of belonging to each of the five latent classes.

The class-membership spatial analysis:

1. Assigns respondents to ZIP-code spatial locations;
2. Constructs spatial-neighbor relationships;
3. Calculates Global Moran’s I for each class-membership probability;
4. Estimates two-dimensional spatial GAMs;
5. Maps the spatial distribution of class-membership probabilities;
6. Identifies the dominant latent class across geographic areas.

## Analysis workflow

The general sequence of the analysis is:

1. Run `Factor analysis2.R` using `factor.csv`.
2. Use the resulting factor scores in the choice-experiment dataset.
3. Estimate `Best cov.lgf` in Latent GOLD using `CE_rec2_factorsc_exclall3_tt.csv`.
4. Export the individual utility coefficients and posterior class-membership probabilities from Latent GOLD.
5. Run `spatial_Moran_GAM_bi_fin.R` for the individual utility coefficients.
6. Run `spatial_Moran_GAM_classmemb_fin3.R` for the class-membership probabilities.

## Software requirements

### R

The R analyses use packages including:

```text
psych
mice
missMDA
lavaan
semTools
dplyr
sf
spdep
mgcv
ggplot2
tidyr
purrr
scales
stringr
janitor
gstat
automap
```

### Latent GOLD

Latent GOLD is required to run:

```text
Best cov.lgf
```

## File paths

Some scripts currently contain absolute Windows file paths from the original analysis environment.

For example:

```r
read.csv("C:/Users/.../factor.csv")
```

Users reproducing the analysis should replace these paths with paths corresponding to their local repository. Relative paths are recommended, for example:

```r
read.csv("code and data/Factor Analysis/factor.csv")
```

The Latent GOLD data-file path in `Best cov.lgf` may also need to be updated before running the model on another computer.

## Reproducibility notes

Some procedures use random operations, including multiple imputation, Monte Carlo permutation tests, and small spatial jittering of coincident ZIP-code locations. Reproducibility requires setting random seeds before these procedures.

The two groups of `cluc` variables have different interpretations:

- In the individual-coefficient data, they represent utility coefficients for the five choice attributes.
- In the class-membership data, they represent posterior probabilities of belonging to Classes 1–5.

These variables should not be interpreted interchangeably.

## Data privacy

The analysis data should not contain names, email addresses, street addresses, or other direct personal identifiers.

Because some files contain geographic and survey information, any public use or redistribution should comply with the study’s informed-consent, ethics-approval, and data-sharing requirements.

## Paper

The current manuscript is available at:

```text
paper/Chap_3_24_paper.pdf
```

## Authors

Marcelo Pignatari  
Claudia Bazzani

## Citation

If you use this repository, please cite:

Pignatari, M., and Bazzani, C. (2026). *LCM-Spatial-MR: Oregon Marine Reserves*. GitHub repository.  
https://github.com/mpignatari/LCM-Spatial-MR
