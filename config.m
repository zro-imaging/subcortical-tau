function cfg = config()
% CONFIG  Paths and settings shared by every script in this repository.
%
%   cfg = config();
%
% Edit the paths in the "EDIT HERE" block to match your machine. Every
% script calls config() at the top, so this is the only file you need to
% change. See README.md for the folder layout each path should point to.

%% ---------------------------- EDIT HERE ---------------------------------

% Set to true to reproduce the partial-volume-corrected (RBV) analyses
% shown in the Supplementary Figures. false reproduces the main figures.
cfg.use_pvc = false;

% Root folder holding the processed scans and analysis tables.
cfg.root = fullfile('path', 'to', 'project');

% SPM12 installation (CAT12 must be installed in spm12/toolbox/cat12).
cfg.spm_dir = fullfile('path', 'to', 'spm12');

%% ------------------- Derived paths (no need to edit) --------------------

% Per-participant processed scans, organised as
%   <mri_dir>/<TRACER>/<COHORT>/<participant>/...
% with TRACER = 'FTP' or 'MK6240' and COHORT = 'ADNI', 'NACC' or 'OASIS'.
% mri_dir holds the MRI-derived files (FastSurfer, CAT12, CenTauR mask)
% and the uncorrected SUVR images. scans_dir is where the SUVR image is read
% from: the same folder, or a parallel folder with the RBV-corrected images.
cfg.mri_dir = fullfile(cfg.root, 'scans');
if cfg.use_pvc
    cfg.scans_dir   = fullfile(cfg.root, 'scans_pvc');
    cfg.suvr_image  = 'SUVR_cereb_rbv.nii';   % RBV-corrected SUVR image
else
    cfg.scans_dir   = fullfile(cfg.root, 'scans');
    cfg.suvr_image  = 'SUVR_cereb.nii';       % SUVR image, inferior cerebellar reference
end

% Cohort-level participant lists (one row per participant), produced by
% the cohort preparation step described in README.md.
cfg.cohort_dir = fullfile(cfg.root, 'cohort_tables');

% Analysis tables written by quantification/ and read by figures/.
%   table_FTP.mat, table_MK.mat                 cross-sectional
%   longitudinal_data_FTP.mat, longitudinal_data_MK.mat   longitudinal
if cfg.use_pvc
    cfg.tables_dir = fullfile(cfg.root, 'tables_pvc');
else
    cfg.tables_dir = fullfile(cfg.root, 'tables');
end

% Group-average and effect-size images for the voxel-wise figures
% (Figures 3 and 6; these have no partial-volume-corrected version).
cfg.maps_dir = fullfile(cfg.root, 'maps');

% Tables of results some scripts write (e.g. p values, plotting data).
cfg.output_dir = fullfile(cfg.root, 'outputs');

% Atlas label tables shipped with this repository.
cfg.atlas_dir = fullfile(fileparts(mfilename('fullpath')), 'quantification', 'atlases');

% Make the helper functions in functions/ available to every script.
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

end
