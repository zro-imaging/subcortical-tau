% FIG3_3_MASKED_EFFECT_SIZE  Basal ganglia and thalamus masks on the Braak-stage effect-size maps.
%
% Paper:    Figure 3 (the zoomed basal ganglia insets)
% Reads:    <cfg.maps_dir>/rd_FTP_A_pos_0.nii, rd_FTP_A_pos_I_II.nii,
%           rd_FTP_A_pos_III_IV.nii, rd_FTP_A_pos_V_VI.nii and the
%           matching rd_MK_*.nii (written by fig3_2_effect_size_maps.m)
%           <cfg.spm_dir>/toolbox/cat12/templates_MNI152NLin2009cAsym/
%               rneuromorphometrics.nii
% Writes:   <cfg.maps_dir>/masked_rd_*.nii, one per input map
% Requires: SPM12 with CAT12
%
% Keeps only the voxels of the structures shown in the insets and zeroes
% everything else. Neuromorphometrics labels: 36/37 thalamus, 57/58
% putamen, 55/56 pallidum, 59/60 caudate (left/right).
%
% Run after fig3_2_effect_size_maps.m.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

path_neuromorph = fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','rneuromorphometrics.nii');

v = spm_vol(path_neuromorph);
atlas = spm_read_vols(v);

idx = [36 37 57 58 55 56 59 60];

Lia = ismember(atlas,idx);


%% Flortaucipir

path = 'rd_FTP_A_pos_0.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)


%%%%%%%%%%

path = 'rd_FTP_A_pos_I_II.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)


%%%%%%%%%%

path = 'rd_FTP_A_pos_III_IV.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)


%%%%%%%%%%

path = 'rd_FTP_A_pos_V_VI.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)



%% MK-6240

path = 'rd_MK_A_pos_0.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)


%%%%%%%%%%

path = 'rd_MK_A_pos_I_II.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)


%%%%%%%%%%

path = 'rd_MK_A_pos_III_IV.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)



%%%%%%%%%%

path = 'rd_MK_A_pos_V_VI.nii';
v = spm_vol(fullfile(cfg.maps_dir, path));
d = spm_read_vols(v);
d(~Lia) = 0;
path = char(strcat('masked_',path));
v.fname = fullfile(cfg.maps_dir, path);
spm_write_vol(v,d)
