# Care recorded in Nigeria’s post-harvest time diaries

This repository contains R code for study F15 using the Nigeria General Household Survey–Panel, Wave 5. The comparison asks how counting care in a second activity field changes the female–male gap in recorded care. The unit is an hourly slot containing a report of care. A shared hour establishes neither care duration nor exact overlap.

## Run the synthetic test

Use R with the packages `haven` and `survey`. The built-in fixtures use fictional records. No survey download is required for this check.

```sh
Rscript F15.R --self-test
```

## Reproduce the analysis

Obtain authorised access to [Nigeria GHS-Panel Wave 5, release 03](https://doi.org/10.48529/2v28-f876) through the World Bank Microdata Library. Keep the four SPSS inputs in a private directory outside the repository. The files are `secta_plantingw5.sav`, `secta_harvestw5.sav`, `sect1_harvestw5.sav` and `sect3c_harvestw5.sav`. The original implementation used R 4.6.1 and haven 2.6.0.

Run these commands from the repository directory. Replace the input path with the folder containing the four files and use a new output directory. No optional individual diary date file was used.

```sh
Rscript F15.R --run /path/to/authorised/release ../private_run
Rscript F15_Prepare_display_R2.R ../private_run/survey_estimates.csv F15_Aggregate_estimates_R2.csv
Rscript F15_Figure_1_R2.R F15_Aggregate_estimates_R2.csv Figure_1.pdf
```

## Interpret the files

- `F15.R` implements analysis plan v0.4. It constructs person-day counts, uses original planting PSUs and cross-sectional weights, and computes the paired contrast, confidence intervals, missing-day bounds and deletion diagnostic.
- `F15_Prepare_display_R2.R` applies the reviewed complementary masks, adds local hour labels, groups event support into bands and computes confidence interval widths in percentage points. A new dataset or changed reporting pattern requires a new disclosure review.
- `F15_Figure_1_R2.R` redraws Figure 1 from the protected display CSV using base R. It checks the input and derives limited-support markers from the bands. With the accompanying aggregate supplement, only this last script is needed.

## Confidentiality

The repository contains code and documentation only. Keep the survey data and the entire internal output directory private. The original analysis produces internal counts and an unrestricted diagnostic plot. Use the separate display script for the revised figure. Suppressed cells never denote zero. Follow the [Microdata Library terms](https://microdata.worldbank.org/terms-of-use) and the study-specific conditions of access.
