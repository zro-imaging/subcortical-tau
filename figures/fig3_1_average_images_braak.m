% FIG3_1_AVERAGE_IMAGES_BRAAK  Group-average tau PET images by PET-based Braak stage.
%
% Paper:    Figure 3 (the surface maps of average cortical SUVR per Braak stage)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
%           <cfg.scans_dir>/FTP|MK6240/<COHORT>/<participant>/w<cfg.suvr_image>
%           with COHORT = ADNI, NACC, OASIS for flortaucipir and
%           ADNI, NACC, TANGO for MK-6240 (TANGO scan folders are named
%           <ID>_SCREENING)
% Writes:   <cfg.maps_dir>/FTP_A_neg_Braak_0.nii, FTP_A_pos_Braak_0.nii,
%           FTP_A_pos_Braak_I_II.nii, FTP_A_pos_Braak_III_IV.nii,
%           FTP_A_pos_Braak_V_VI.nii and the matching MK_*.nii
% Requires: SPM12 (on the MATLAB path); Parallel Computing Toolbox (parfor)
%
% Voxelwise mean of the MNI-space ("w" prefix) SUVR images within each
% PET-based Braak stage group. Aß-negative participants are kept only at
% Braak stage 0, so the reference group is "Aß-negative Braak 0".
%
% Run first; fig3_2_effect_size_maps.m is independent of these images.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

%% FTP scans

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

tbl(tbl.braak_stage == "",:) = [];
tbl(tbl.braak_stage ~= "Braak 0" & tbl.amyloid_status == 0,:) = [];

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

cond = tbl.braak_stage == "Braak 0" & tbl.amyloid_status == 0;
A_neg_Braak_0 = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak 0" & tbl.amyloid_status == 1;
A_pos_Braak_0 = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak I-II" & tbl.amyloid_status == 1;
A_pos_Braak_I_II = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak III-IV" & tbl.amyloid_status == 1;
A_pos_Braak_III_IV = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak V-VI" & tbl.amyloid_status == 1;
A_pos_Braak_V_VI = mean(m(:,:,:,cond),4,"omitnan");


% Reuse one participant's volume header for the group averages
path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'FTP_A_neg_Braak_0.nii');
spm_write_vol(v,A_neg_Braak_0)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_Braak_0.nii');
spm_write_vol(v,A_pos_Braak_0)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_Braak_I_II.nii');
spm_write_vol(v,A_pos_Braak_I_II )

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_Braak_III_IV.nii');
spm_write_vol(v,A_pos_Braak_III_IV)

v.fname = fullfile(cfg.maps_dir, 'FTP_A_pos_Braak_V_VI.nii');
spm_write_vol(v,A_pos_Braak_V_VI)


clear


%% MK-6240 scans

cfg = config();   % the clear above empties the workspace

load(fullfile(cfg.tables_dir, 'table_MK.mat'))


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

cond = tbl.braak_stage == "Braak 0" & tbl.amyloid_status == 0;
A_neg_Braak_0 = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak 0" & tbl.amyloid_status == 1;
A_pos_Braak_0 = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak I-II" & tbl.amyloid_status == 1;
A_pos_Braak_I_II = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak III-IV" & tbl.amyloid_status == 1;
A_pos_Braak_III_IV = mean(m(:,:,:,cond),4,"omitnan");

cond = tbl.braak_stage == "Braak V-VI" & tbl.amyloid_status == 1;
A_pos_Braak_V_VI = mean(m(:,:,:,cond),4,"omitnan");


path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'MK_A_neg_Braak_0.nii');
spm_write_vol(v,A_neg_Braak_0)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_Braak_0.nii');
spm_write_vol(v,A_pos_Braak_0)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_Braak_I_II.nii');
spm_write_vol(v,A_pos_Braak_I_II )

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_Braak_III_IV.nii');
spm_write_vol(v,A_pos_Braak_III_IV)

v.fname = fullfile(cfg.maps_dir, 'MK_A_pos_Braak_V_VI.nii');
spm_write_vol(v,A_pos_Braak_V_VI)
