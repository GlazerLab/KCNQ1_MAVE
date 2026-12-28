# KCNQ1 MAVE

Harvey et al., *Mapping the Functional Landscape of KCNQ1 to Define Ion Channel
Mechanisms and Arrhythmia Risk.*

The master table [KCNQ1Scores2_6.1.26.csv](Analysis/KCNQ1Scores2_6.1.26.csv)
contains scores and annotations for 13,403 variants. The public workflow
rebuilds the two score tables, computes likelihood ratios, and generates figures
from the supplied assay results and annotations. It starts from processed data,
including classifier predictions and clustering results.

## Reproduce the public analysis

Start in a fresh checkout at the repository root. Run each command in order.
The analysis takes a few minutes and prints progress, summaries and plot warnings.

```sh
Rscript --vanilla environment/install.R
Rscript --vanilla environment/setup-layout.R
Rscript --vanilla "Analysis/Validation of KCNQ1 scores 5.20.26.R"
Rscript --vanilla environment/check-results.R
```

The installer adds missing R packages, including the GitHub version of
`maveLLR` at commit `6389a5f`. For version-specific reproduction, Ethan
Bradley’s [session information](environment/sessionInfo.txt) and
[renv lockfile](renv.lock) record an R 4.5.3 environment. To use those
versions, run `renv::restore()` in an isolated R 4.5.3 project and run the
scripts there with that library active. The public workflow above was also
tested on macOS with R 4.4.2.

The setup script copies 19 inputs into `Analysis/Current scores/` and
`Analysis/Validation/`. It leaves existing copies in place. Use a fresh
checkout if switching versions. For a separate workspace, set
`KCNQ1_ANALYSIS_DIR` to an absolute path containing the flat public inputs
before running setup, analysis and checks.

## Results and checks

- Steps 3 and 4 write new tables to `Analysis/generated/`. The published
  tables and their working copies are preserved. Step 4 checks the rebuilt
  Step 3 table against the reference before using it.
- The check script compares all 56 and 64 columns, including the five SpliceAI
  annotations, 12,013 nonmissing LLRs and their evidence categories. Numeric
  comparisons use R's `all.equal` with tolerance `1e-12`.
- The public run produces 41 named PDFs, including two charge sensitivity
  figures in `Analysis/` and the others in `Analysis/Validation/`. R may also
  produce `Rplots.pdf` for exploratory plots. Missing values, axis limits and
  tied ranks can cause warnings.
- Each Step 26 predictor PDF contains seven pages, including panels for
  `other_missense`, `VSD_helix`, `Pore_helix` and `Cyto_helix`. The check
  script verifies page counts when Poppler's `pdfinfo` is available.
- Step 30 writes four MaveDB tables to `Analysis/Current scores/MaveDB/`.

## Annotation inputs

The default run reuses the published gnomAD frequency columns in
`KCNQ1Scores_6.1.26.csv` and the 6,084 annotated SNVs in
`KCNQ1_Hom_function_3.13.25_allPossibleSNVs2.csv`. These annotations are
inputs to the public run. The older v4.1.0 frequency extract in the repository
does not match the published scores and is retained for provenance only.

To recompute these annotations, set either or both environment variables to
absolute paths before running the analysis.

| Variable | Input |
|---|---|
| `KCNQ1_GNOMAD_FILE` | Original v4.1.1 extract with mutation, AlleleFrequency and GroupMaxFAFfrequency. The highest allele frequency per mutation is retained. |
| `KCNQ1_SPLICEAI_FILE` | Original headerless 1,212,354-row SpliceAI output. The script also recognizes `Validation/kcnq1_spliceai_output3.csv` in the analysis directory. |

Both the default run and a rebuild with the original v4.1.1 and SpliceAI
inputs reproduced the two published score tables byte for byte on the test Mac.

## Restricted analyses

Steps 28 and 32 require controlled data and are skipped in the public run.
Only the analysis functions are provided. No participant files are required
or read. Keep restricted data and any outputs derived from them outside the
repository. The ignore rules are a precaution and cannot prevent every upload.

## Contributions

Ethan Bradley (@Gooseboy2234) contributed the portable paths, regional
plot fix, environment setup, dependency snapshot, and reproducibility
documentation. These changes were adapted for the public workflow.

## Analysis steps

| Step | Analysis |
|---:|---|
| 1 | Packages and working directory |
| 2 | Function definitions |
| 3 | Merging scores and datasets → `tf4` |
| 4 | Merged scores and LLR calculation, `tf4` → `tf5` |
| 5 | Variant counts |
| 6 | Loss-of-function and gain-of-function counts |
| 7 | Manual trafficking data table |
| 8 | ClinVar count circle plot |
| 9 | ClinVar variants with available MAVE scores |
| 10 | MAVE scores vs ClinVar violin plots |
| 11 | Strong dominant-negative vs ClinVar |
| 12 | JLNS and neonatal violin plots |
| 13 | Brnich evidence-strength counts by ClinVar class |
| 14 | LOF/GOF proportion barplots by position |
| 15 | Charge sensitivity |
| 16 | Precision–recall and ROC curves |
| 17 | The four DMS scores plotted against each other |
| 18 | Gating mutants |
| 19 | Patch clamp vs DMS function |
| 20 | Manual trafficking vs DMS trafficking |
| 21 | SyncroPatch validation barplot |
| 22 | Average scores for structure heatmaps |
| 23 | Pore distance |
| 24 | Average missense score, HC/HD coiled-coil domains |
| 25 | Nonsense score vs position in protein |
| 26 | DMS vs computational predictors |
| 27 | Clusters by class and location |
| 28 | Cohort summaries (skipped) |
| 29 | Walsh VUS |
| 30 | MaveDB submission files |
| 31 | SpliceAI variant counts |
| 32 | Comparison with PE-ACMG criteria (skipped) |
