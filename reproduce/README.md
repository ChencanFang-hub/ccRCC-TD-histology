# Reproducing the numerical results

Run `bash reproduce/run.sh` from the repository root in the [documented environment](../README.md#environment). It writes tables, diagnostic statistics and PDF plots into `results/`. To regenerate one numerical figure, for example Figure 7, run `python -IB reproduce/Figure7/panels.py results`. Figure 6F has an additional layout script, `python -IB reproduce/Figure6/plot_transfer.py results`, which reads the transfer output from Table S4.

## Figures 1–7 and S1–S17

Each figure directory contains a plotting script and a `source/` directory. File prefixes identify panels. Source tables use tab-separated fields, with gzip compression for large tables. `PANELS` in each script records the table, operation, columns and grouping. Shared tables are indicated with an equals sign. For example, Figure S11D uses the paired platform table in Figure 6C. Common numerical and plotting functions are in [plot.py](plot.py).

The public run begins at the last shareable numerical input for each panel. Some panels use cell coordinates, paired observations, time-specific risk sets or split-level predictions. Others use published estimates and confidence limits. The scripts recompute statistics where observations are included and plot estimates directly where only summaries are available. Diagnostic statistics describe the supplied inputs. Interpret prespecified adjusted effects using their model tables.

The PDFs separate measurements into legible plots for checking. They do not reproduce the assembled artwork. Figures 1A, 3N and S6C are schematics. Figure 6A includes classifier summaries. Figure 6B reconstructs local TD maps from tile coordinates and scores with display smoothing. For image panels such as 7A, 7D, 7H, S6A, S15A, S16B and S16E, the release supplies measurements or locations in place of histology pixels. The protein analysis in Figure 4G uses aggregate results. Recreating original images or fitting upstream models requires the [source resources](../ACCESS.md).

The source for S1B, S1D and S1E starts with 620,245 post-QC cells. Removing unassigned categories leaves 593,372 cells, of which 589,322 have known tissue. Figure S3D starts with 209,607 T and natural killer cells. The original plot omitted 27 cells without subcluster assignments, leaving 209,580 plotted coordinates.

The complete transcription factor and ligand screens are in `Figure3/source/3B_screens_full_1.tsv`, `Figure3/source/3E_screens_full_2.tsv` and `FigureS8/source/S8C_screens_full_3.tsv`. The two `FigureS16/source/S16C_staining_full_*.tsv` tables retain all 71 registration records, including the excluded pair, and the complementary results. Pair numbers are local to this release.

## Tables

| Table | Starting point and checks |
| --- | --- |
| S1 | Six inventory tables, 104 entries. Count atlas cells by cohort and compare with the single-cell inventory. Study uses may overlap. |
| S2 | Clinical summaries, scoring definitions, endpoint definitions and minimal follow-up indicators. Recount patients, events and both high groups across the five slide cohorts. Demographic summaries come from the source table. |
| S3 | Refit the two program contrasts for each of 61 perturbation comparisons. Use a block term where specified. Check coefficients, residual degrees of freedom and estimable two-sided probabilities. |
| S4A | Refit the stratified Cox models for high versus low TD and per SD in 799 independent patients. The 24-month event indicator and within-cohort time ranks preserve ties. Time ranks are not months. |
| S4B | Compare concordance with the eligibility model using 1,000 paired bootstrap resamples within strata, R seed 20261221. The fixed combination uses TCGA relative weights from `resources/combined.tsv`. A Cox coefficient for that combined predictor is estimated in the evaluation data. The separately fitted two-score model is reported alongside it. |
| S4C | Recalculate cohort-standardized Kaplan–Meier risks and Greenwood intervals for eligible patients with Angio26 (579) or vessel area (578). The two blocks in `eligible.tsv` overlap. |
| S4D | Compare four-group agreement and standardized relapse risk differences in the transfer simulation described below. |

The input row order matters for the paired bootstrap and saved split indices. In `TableS4/independent.tsv`, `TD_high` is the primary retrospective group, `TD_z` is the standardized primary score, `TD_native` is the unaligned score and `frozen_order` restores the ordering for the fixed combination. The study's cohort-specific retrospective rules are in [Table S2B](TableS2/source/b_scoring.tsv). The [checker](TableS4/check.py) compares counts and numerical results with all four sections of Table S4.

## Transfer across centers

- [Figure 6F](Figure6/transfer.R) uses 50 permutations per center, each providing nested reference sets of 20, 30 and 50 patients. In `Figure6/heldout.tsv`, `row` indexes the 799-patient table starting at 1. Each draw's complement is the local reference. `plain` and `weighted` are held-out TD scores. The corresponding `_full_high` fields use the same method with all patients at the center.
- The joint comparison uses unweighted CORAL for TD and the local reference median for native Angio26. Compare each held-out patient with whole-cohort alignment and the whole-cohort Angio26 median. The low-Angio26 contrast is high minus low TD risk among eligible patients, weighted by eligible cohort size. The dashed reference uses the original retrospective groups of 403 eligible patients. The diamonds use whole-cohort alignment in the same held-out patients.
- [Figure S13G](FigureS13/summarize.R) refits the single-score 24-month Cox models from held-out scores with SORCE arm strata. Mean shifting uses a frozen offset for each draw. The script checks all 1,350 comparisons against the split-level source, including one non-estimable hazard ratio, before taking medians and percentiles. Its TD comparator is the full-center pathology-weighted alignment. [Split checks](Figure6/check_splits.py) also reconstruct reference medians and a local quantile alternative. The manuscript's two comparisons use different references.
- To recompute the feature-dependent cache separately, run `python -IB reproduce/FigureS13/simulate.py Scotland local.tsv tcga.tsv new-cache.tsv`. Use the [slide manifest](../README.md#he-scoring-at-a-new-center) plus integer `pT` and `grade` strata (blank if missing). The TCGA manifest requires 495 patients and an additional `OOF_TD` column. This weighted comparison uses pathology information. The default scoring tool uses unlabeled reference slides. Raw identifiers, patient-level feature files and the linked training manifest must be obtained separately. The new cache contains local identifiers and stays private. Public reproduction begins with the frozen held-out predictions.
- Patient keys are sorted before shuffling with NumPy's default generator. The seed is the repetition number (1–50) plus 20261216 for Scotland, 20262216 for SORCE or 20263216 for Korea. Repetition 0 uses the complete center. Reproducing the exact draws requires the original ordering.

## Slide preparation

For the Zeiss series, [tiles.py](../scoring/tiles.py) accepts an RGB scene thumbnail (long edge up to 1,800 pixels), its full-resolution bounds and tile dimensions in native pixels corresponding to 128 × 128 μm. It filters a nonoverlapping grid at four interior points using a median-filtered saturation mask and morphological closing. Read the returned locations in order and bilinearly resize each RGB tile to 256 × 256 pixels before running the licensed UNI2-h encoder. Use the developer's preprocessing and store the 1,536 features per tile in HDF5. Scene decoding and the external encoder are supplied by the user. For official feature archives, use their native tile order.

Slide pooling uses the integer value of the first eight hexadecimal digits of the SHA-256 of the UTF-8 slide identifier plus 20261105 as the random seed. The classifier and all 15 regression models are fixed. Their fold and seed labels are in [the model registry](../resources/array_registry.json).
