# A Histologic Readout of Tumor-Cell Differentiation Predicts Early Relapse in Clear Cell Renal Cell Carcinoma

Code, frozen slide-model weights, local calibration tools, and processed source data accompanying *A Histologic Readout of Tumor-Cell Differentiation Predicts Early Relapse in Clear Cell Renal Cell Carcinoma*.

The TD score measures dedifferentiated (D) relative to proximal-tubule-like (T) program activity. This repository contains the two molecular scoring rules, a frozen H&E reader and the analysis inputs for Figures 1–7, Figures S1–S17 and Tables S1–S4.

For research use. The joint groups describe recurrence risk in the study populations. They do not estimate treatment benefit or assign an individual probability of relapse.

## Environment

Run commands from the checkout root. The tested Python version is 3.11.16 on Linux.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

RNA scoring and survival analyses used R 4.5.1, Bioconductor 3.21, GSVA 2.2.0, BiocParallel 1.42.1 and survival 3.8-3. The full R dependency snapshot is in [r-lock.tsv](r-lock.tsv). Install these packages with the corresponding Bioconductor and CRAN releases. Protein scoring uses base R. The H&E reader requires Python only.

## One public slide

The [CPTAC-CCRCC collection](https://www.cancerimagingarchive.net/collection/cptac-ccrcc/) contains slide **C3L-00004-21**. Request access to the [official UNI2-h features](https://huggingface.co/datasets/MahmoodLab/UNI2-h-features) with your own institutional account. In the CPTAC-CCRCC archive `cptac_ccrcc.tar.gz`, extract the member `C3L-00004-21.h5` into `example/`. Its SHA-256 is `0077366ad25bfd9ad9d395e64ee6a45fa9f10adda85dff3feb326f84b656ce9a`. One file contains 2,793 tiles. The H5 file stays with the licensed user.

```sh
python -IB scoring/slides.py score example/input.tsv results-example.tsv
python -IB example/check.py results-example.tsv
```

The [expected scores](example/expected.tsv) are −1.23585118 for H&E TD and 0.47047528 for H&E Angio26. The check verifies both values within 0.000001. A single uncalibrated slide returns continuous scores. A reference set is required for joint classification.

## H&E scoring at a new center

Use one UTF-8 tab-separated manifest per input set. The header is `patient_id`, `slide_id`, `features` as in [the example](example/input.tsv). Each row identifies one slide. Paths are relative to the manifest. Repeat the patient identifier for multiple slides. Keep the original unique slide identifier and tile order because the identifier seeds quantile sampling. The HDF5 dataset `features` must contain finite N × 1,536 or 1 × N × 1,536 UNI2-h vectors. Use tumor sections and one feature extraction protocol throughout the center.

1. Select 50 distinct local reference patients. Calibration uses no outcome, grade or stage labels.
2. Fit the alignment once. Keep the resulting parameters fixed for subsequent patients from the same center. Use a separate target manifest with no reference patients when evaluating transfer.
3. Score held-out patients. Only TD uses aligned features. Angio26 uses native features and the local reference median.

```sh
python -IB scoring/slides.py fit reference.tsv center.npz
python -IB scoring/slides.py score heldout.tsv scores.tsv --calibration center.npz
```

The default gives each patient equal weight, divides that weight equally among the patient's tiles and applies unweighted CORAL. H&E TD is high above 0.1600802241730675. H&E Angio26 is high above the local median. Values equal to either threshold are low. The output names both components of each group.

For the simpler local quantile rule, run `fit reference.tsv center-quantile.npz --method quantile`. It uses native TD above the linearly interpolated reference quantile at 1 − 129/393. Use `--n 20` or `--n 30` to specify the corresponding reference size. The command checks the number of distinct patients and uses the complete supplied reference set. Choose a new output path for each run.

The deployment simulation and the original retrospective cohort rules answer different questions. The latter are documented in [Table S2B](reproduce/TableS2/source/b_scoring.tsv). Figure 6F compares each held-out classification with whole-cohort unweighted alignment at the same center.

## Molecular scores

Input is a tab-separated matrix with gene symbols in the first column and one patient per subsequent column. Use a single harmonized cohort for each run. Do not pool platforms. The [60 RNA genes](resources/genes.tsv) and [12 proteins](resources/proteins.tsv) are listed by program.

```sh
Rscript --vanilla scoring/molecular.R rna cohort expression.tsv RNA.tsv
Rscript --vanilla scoring/molecular.R rna tcga expression.tsv reference-scored.tsv
Rscript --vanilla scoring/molecular.R protein tmt proteins.tsv protein.tsv
```

- **RNA.** Provide the full expression matrix with unique symbols, finite values and consistent gene order. GSVA scores each program by ssGSEA with α = 0.25. The common positive range normalization cancels in the z scores. The default study calculation uses the mean and sample SD of each program over the entire expression cohort before clinical subsetting. TD = z(D) − z(T). The `tcga` option uses the exact [TCGA ranking universe](resources/tcga_genes.txt) and [518-tumor reference](resources/rna_reference.tsv) for the H&E training target. Gene coverage is reported.
- **Protein.** Use `tmt` for the prepared TMT matrix, `dia` or `fuscc` for raw positive abundances and `tj` for variance-stabilized abundances. DIA and FUSCC use log₂ on positive measurements. FUSCC averages mapped features after transformation. TJ treats zeros as missing. Standardize each protein on observed values within its platform and subtract the T mean from the D mean. Both sides need a measured protein with finite standardized abundance. The output reports coverage.

## Reproduction

```sh
bash reproduce/run.sh
```

The public-data run uses local, processed inputs. It writes results under `results/`. No external model download or slide access is needed for this run. To check Table S4 alone, run the following commands.

```sh
Rscript --vanilla reproduce/TableS4/analysis.R results
python -IB reproduce/TableS4/check.py
```

See [analysis guide](reproduce/README.md) for the starting point of each analysis, resampling, source tables and graphical scope. See [data and model access](ACCESS.md) for the licensed resources.
