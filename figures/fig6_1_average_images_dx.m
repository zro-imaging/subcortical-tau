% FIG6_1_AVERAGE_IMAGES_DX  Group-average tau PET images by clinical diagnosis.
%
% Paper:    Figure 6, Panel A (group averages behind the voxelwise display)
% Reads:    <cfg.cohort_dir>/<COHORT>/<COHORT>_FTP_cross_sec.mat and
%           <COHORT>_MK_cross_sec.mat (each holds a table named tab)
%           <cfg.scans_dir>/FTP|MK6240/<COHORT>/<participant>/w<cfg.suvr_image>
%           with COHORT = ADNI, NACC, OASIS for flortaucipir and
%           ADNI, NACC, TANGO for MK-6240 (TANGO scan folders are named
%           <ID>_SCREENING)
% Writes:   <cfg.maps_dir>/FTP_A_neg_CU.nii, FTP_A_pos_CU.nii,
%           FTP_A_pos_MCI.nii, FTP_A_pos_AD.nii, FTP_A_neg_CI.nii and the
%           matching MK_*.nii
% Requires: SPM12 (on the MATLAB path); Parallel Computing Toolbox (parfor)
%
% Voxelwise mean of the MNI-space ("w" prefix) SUVR images within each
% clinical group: Aß-negative CU (the reference), Aß-positive CU, MCI and
% AD dementia, and Aß-negative cognitively impaired (MCI + AD pooled).
%
% Run first; fig6_2_effect_size_maps.m is independent of these images.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

%% FTP scans

load(fullfile(cfg.cohort_dir, 'ADNI', 'ADNI_FTP_cross_sec.mat'))
tab.cohort = repmat("ADNI",height(tab),1);

tbl = tab;

load(fullfile(cfg.cohort_dir, 'NACC', 'NACC_FTP_cross_sec.mat'))
tab.cohort = repmat("NACC",height(tab),1);

tbl = [tbl;tab];

load(fullfile(cfg.cohort_dir, 'OASIS', 'OASIS_FTP_cross_sec.mat'))
% NOTE: the OASIS rows carry the cohort label "NACC"; kept as in the
% original, and the cohort column is not used further down this script.
tab.cohort = repmat("NACC",height(tab),1);

tbl = [tbl;tab];



path_adni = fullfile(cfg.scans_dir, 'FTP', 'ADNI');
path_nacc = fullfile(cfg.scans_dir, 'FTP', 'NACC');
path_oasis = fullfile(cfg.scans_dir, 'FTP', 'OASIS');


% ADNI scan folders are named <ID>_<extra>, so map folder name -> participant ID
aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end


parfor i = 1:height(tbl)

    path = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),['w' cfg.suvr_image]);

    if ~isfile(path)

        path = fullfile(path_nacc,char(tbl.ID(i)),['w' cfg.suvr_image]);

        if ~isfile(path)

            path = fullfile(path_oasis,char(tbl.ID(i)),['w' cfg.suvr_image]);

        end


    end

    v = spm_vol(path);

    m(:,:,:,i) = spm_read_vols(v);

    disp(i)

end

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
A_neg_CU = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "CU" & tbl.amyloid_status == 1;
A_pos_CU = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "MCI" & tbl.amyloid_status == 1;
A_pos_MCI = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "AD" & tbl.amyloid_status == 1;
A_pos_AD = mean(m(:,:,:,cond),4,"omitnan");

% Aß-negative cognitively impaired: MCI and AD dementia pooled
cond = (tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0;
A_neg_CI = mean(m(:,:,:,cond),4,"omitnan");

% Reuse one participant's volume header for the group averages
path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'FTP_A_neg_CU.nii');
spm_write_vol(v,A_neg_CU)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_CU.nii');
spm_write_vol(v,A_pos_CU)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_MCI.nii');
spm_write_vol(v,A_pos_MCI)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_AD.nii');
spm_write_vol(v,A_pos_AD)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_neg_CI.nii');
spm_write_vol(v,A_neg_CI)


clear


%% MK-6240 scans

cfg = config();   % the clear above empties the workspace

load(fullfile(cfg.cohort_dir, 'ADNI', 'ADNI_MK_cross_sec.mat'))
tab.cohort = repmat("ADNI",height(tab),1);

tbl = tab;

load(fullfile(cfg.cohort_dir, 'NACC', 'NACC_MK_cross_sec.mat'))
tab.cohort = repmat("NACC",height(tab),1);

tbl = [tbl;tab];

load(fullfile(cfg.cohort_dir, 'TANGO', 'TANGO_MK_cross_sec.mat'))
tab.cohort = repmat("TANGO",height(tab),1);

tbl = [tbl;tab];


path_adni = fullfile(cfg.scans_dir, 'MK6240', 'ADNI');
path_nacc = fullfile(cfg.scans_dir, 'MK6240', 'NACC');
path_tango = fullfile(cfg.scans_dir, 'MK6240', 'TANGO');


aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end


parfor i = 1:height(tbl)

    path = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),['w' cfg.suvr_image]);

    if ~isfile(path)

        path = fullfile(path_nacc,char(tbl.ID(i)),['w' cfg.suvr_image]);

        if ~isfile(path)

            iid = strcat(string(tbl.ID(i)),"_SCREENING");
            path = fullfile(path_tango,char(iid),['w' cfg.suvr_image]);
        end

    end

    v = spm_vol(path);

    m(:,:,:,i) = spm_read_vols(v);

    disp(i)

end

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
A_neg_CU = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "CU" & tbl.amyloid_status == 1;
A_pos_CU = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "MCI" & tbl.amyloid_status == 1;
A_pos_MCI = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.dx == "AD" & tbl.amyloid_status == 1;
A_pos_AD = mean(m(:,:,:,cond),4,"omitnan");

cond = (tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0;
A_neg_CI = mean(m(:,:,:,cond),4,"omitnan");

path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'MK_A_neg_CU.nii');
spm_write_vol(v,A_neg_CU)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_CU.nii');
spm_write_vol(v,A_pos_CU)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_MCI.nii');
spm_write_vol(v,A_pos_MCI)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_AD.nii');
spm_write_vol(v,A_pos_AD)

v.fname = fullfile(cfg.maps_dir, 'MK_A_neg_CI.nii');
spm_write_vol(v,A_neg_CI)
