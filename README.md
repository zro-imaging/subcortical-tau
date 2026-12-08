# Subcortical tau PET with [18F]MK-6240 and [18F]flortaucipir

MATLAB code for the analyses and figures in:

> In vivo detection of basal ganglia tau pathology in Alzheimer's disease with [18F]MK-6240.
> *Citation and DOI to be added on publication.*

The code measures tau PET signal in the putamen, caudate, pallidum and
thalamus, assigns PET-based Braak stages, measures subcortical volumes, and
reproduces the main figures and their partial-volume-corrected supplementary
versions. No participant data are included (see [Data](#data)).

This repository is licensed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/).

> [!IMPORTANT]
> Please note that this repository is licensed for non-commercial use only. If you are interested in using it for commercial purposes, please contact us at resources@zroimaging.com.

## Requirements

- MATLAB with the Statistics and Machine Learning Toolbox and the Parallel
  Computing Toolbox (`parfor`)
- [SPM12](https://www.fil.ion.ucl.ac.uk/spm/software/spm12/) with the
  [CAT12](https://neuro-jena.github.io/cat/) toolbox
- [FastSurfer](https://github.com/Deep-MI/FastSurfer), run beforehand on each T1
  scan (its `aparc.DKTatlas+aseg.deep` segmentation is read by the scripts)
- Third-party MATLAB functions, to be placed on the MATLAB path:
  - [`boundedline`](https://github.com/kakearney/boundedline-pkg) with its
    dependencies `catuneven`, `inpaint_nans` and `singlepatch`
    (Figures 1 and 4)
  - `resize_img` (Ged Ridgway) and `center`, used by
    `quantification/step1_pet_quantification_cat12.m`

## Layout

```
config.m           paths and settings; the only file you need to edit
quantification/    per-participant image processing and regional measures
  step1_pet_quantification_cat12.m   T1 segmentation, PET coregistration, ROI SUVR
  step2_regional_suvr.m              subcortical and CenTauR SUVR
  step3_braak_roi_suvr.m             SUVR in the PET-based Braak ROIs
  step4_braak_staging.m              PET-based Braak stage
  step5_regional_volumes.m           subcortical volumes, TIV, MRI field strength
  atlases/                           atlas label tables
figures/           one or more scripts per figure (see below)
functions/         helper functions (restricted cubic splines)
```

## Running the code

1. Edit `config.m`: set `cfg.root` to the folder holding your processed scans
   and tables, and `cfg.spm_dir` to your SPM12 installation.
2. Run `step1_pet_quantification_cat12` once per participant, then
   `step2_regional_suvr` to `step5_regional_volumes` in order. Together they
   write the analysis tables `table_FTP.mat` and `table_MK.mat` to
   `cfg.tables_dir`.
3. Run the figure scripts. Scripts sharing a figure number run in the order
   of their suffix (`fig3_1`, `fig3_2`, ...).
4. For the partial-volume-corrected (RBV) analyses, set `cfg.use_pvc = true`
   in `config.m` and rerun steps 2-5 and the figure scripts that have a PVC
   version below.

Expected folder layout under `cfg.root`:

```
cohort_tables/<COHORT>/            participant lists per cohort and tracer
scans/<TRACER>/<COHORT>/<ID>/      FastSurfer and CAT12 output, SUVR images
scans_pvc/<TRACER>/<COHORT>/<ID>/  RBV-corrected SUVR images (PVC only)
tables/   tables_pvc/              analysis tables written by steps 2-5
maps/                              group-average and effect-size images
outputs/                           tables written by figure scripts
```

`TRACER` is `FTP` or `MK6240`. Cohorts are ADNI, NACC (SCAN), OASIS
(OASIS-3) and TANGO. Preparing the cohort participant lists from each
study's own data files is study-specific and not included.

## Figures

| Paper figure | Script(s) | PVC version |
|---|---|---|
| Figure 1 | `fig1_centaur_vs_subcortical_splines.m` | Supplementary Figure 5 |
| Figure 3 | `fig3_1` ... `fig3_4` | Supplementary Figure 6 (box plots) |
| Figure 4 | `fig4a_baseline_vs_change.m`, `fig4b_longitudinal_lme.m` | Supplementary Figure 9 |
| Figure 5 | `fig5_suvr_vs_volume.m` | Supplementary Figure 13 |
| Figure 6 | `fig6_1` ... `fig6_5` | Supplementary Figure 14 (box plots) |
| Figure 7 | `fig7_positivity.m` | Supplementary Figure 15 |
| Supplementary Figure 1 | `suppfig1_age_dependency.m` | none |

Each script's header lists the tables it reads and anything it writes.

## Not included

The following steps are described in the Methods but are not part of this
code: preparing the cohort participant lists; scanner-specific smoothing to
a common resolution; creating the voxel-wise SUVR images (`SUVR_cereb.nii`
and its MNI-space copy) and warping the CenTauR mask to native space
(`wCenTauR.nii`); RBV partial volume correction; Figure 2 (example cases);
and the AIBL validation analyses, which used CapAIBL.

## Analysis tables

The cross-sectional tables (`table_FTP.mat`, `table_MK.mat`, variable `tbl`)
have one row per participant, with columns including `ID`, `age`, `sex`,
`dx`, `amyloid_status`, `suvr_<region>_cereb` and `<region>_vol` for
`region` = putamen, caudate, pallidum and thalamus, `suvr_CenTauR`,
`braak_stage`, `TIV` and `MRI_field_strength`. The longitudinal tables
(`longitudinal_data_FTP.mat`, `longitudinal_data_MK.mat`, variable `tab`)
have one row per scan, with the participant ID, visit time `t`, baseline
SUVR (`bl_suvr_*`) and change from baseline (`cfb_*`).

## Data

No participant-level data are shared here. ADNI, OASIS-3 and SCAN data are
available through each study's data access procedures. Individual participant
data from the TANGO clinical trial may be shared after anonymization and
approval of a research proposal under Biogen's Clinical Trial Transparency
and Data Sharing Policy.
