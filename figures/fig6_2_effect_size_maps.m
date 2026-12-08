% FIG6_2_EFFECT_SIZE_MAPS  Voxelwise Cohen's D maps by clinical diagnosis.
%
% Paper:    Figure 6, Panel A (the voxelwise maps and the axial views)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
%           <cfg.scans_dir>/FTP|MK6240/<COHORT>/<participant>/w<cfg.suvr_image>
%           with COHORT = ADNI, NACC, OASIS for flortaucipir and
%           ADNI, NACC, TANGO for MK-6240 (TANGO scan folders are named
%           <ID>_SCREENING)
%           <cfg.spm_dir>/toolbox/cat12/templates_MNI152NLin2009cAsym/
%               rbrainmask.nii, Template_T1_masked.nii
% Writes:   <cfg.maps_dir>/d_FTP_A_pos_CU.nii, d_FTP_A_pos_MCI.nii,
%           d_FTP_A_pos_AD.nii, d_FTP_A_neg_CI.nii, the matching
%           d_MK_*.nii, and the resliced rd_*.nii copies of each
% Requires: SPM12 with CAT12; Statistics and Machine Learning Toolbox;
%           Parallel Computing Toolbox (parfor)
%
% At every brain voxel a linear model of SUVR on age, sex and group is
% fitted; Cohen's D for each group against the Aß-negative cognitively
% unimpaired reference is the group coefficient divided by the residual
% standard deviation. Each map is then resliced to the CAT12 MNI template
% ("r" prefix) for display.
%
% Run before fig6_3_masked_effect_size.m, which reads the rd_*.nii maps.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

%% FTP scans

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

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


[d_pos_CU,d_pos_MCI,d_pos_AD,d_neg_CI] = compute_cohen_d(m,tbl);


% Reuse one participant's volume header for the effect-size maps
path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'd_FTP_A_pos_CU.nii');
spm_write_vol(v,d_pos_CU)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_FTP_A_pos_MCI.nii');
spm_write_vol(v,d_pos_MCI)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_FTP_A_pos_AD.nii');
spm_write_vol(v,d_pos_AD)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_FTP_A_neg_CI.nii');
spm_write_vol(v,d_neg_CI)
run_reslice_pet(v.fname)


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



[d_pos_CU,d_pos_MCI,d_pos_AD,d_neg_CI] = compute_cohen_d(m,tbl);


path = fullfile(path_adni,char(code_tau(id == tbl.ID(1))),['w' cfg.suvr_image]);
v = spm_vol(path);


v.fname = fullfile(cfg.maps_dir, 'd_MK_A_pos_CU.nii');
spm_write_vol(v,d_pos_CU)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_MK_A_pos_MCI.nii');
spm_write_vol(v,d_pos_MCI)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_MK_A_pos_AD.nii');
spm_write_vol(v,d_pos_AD)
run_reslice_pet(v.fname)

v.fname = fullfile(cfg.maps_dir, 'd_MK_A_neg_CI.nii');
spm_write_vol(v,d_neg_CI)
run_reslice_pet(v.fname)




function [d_pos_CU,d_pos_MCI,d_pos_AD,d_neg_CI] = compute_cohen_d(X,tbl)

cfg = config();

class = repmat("A- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "A+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "A+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "A+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "A- CI";

% Aß-negative CU is listed first, so it is the reference level
class = categorical(class);
class = reordercats(class,{'A- CU','A+ CU','A+ MCI', 'A+ AD', 'A- CI'});

tbl.class = class;

path_brain_mask = fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','rbrainmask.nii');

v = spm_vol(path_brain_mask);
brain_mask = spm_read_vols(v);

brain_mask = double(brain_mask > 0.2);


s = size(X);

for i = 1:s(4)

    q = X(:,:,:,i);

    q(brain_mask ~= 1) = NaN;

    X_rsp(:,i) = q(:);

end


s_rsp = size(X_rsp);


formula = 'SUVR ~ age + sex + class';

parfor i = 1:s_rsp(1)

    if ~(sum(isnan(X_rsp(i,:))) == s_rsp(2))

        xi = X_rsp(i,:);

         tbl_i = table(xi(:), tbl.age(:), tbl.sex(:), tbl.class(:), ...
                      'VariableNames', {'SUVR','age','sex','class'});

        mdl = fitlm(tbl_i,formula);

        sigma_resid = mdl.RMSE;



        beta_group = mdl.Coefficients.Estimate(4);
        d_pos_CU(i,1) = beta_group/sigma_resid;

        beta_group = mdl.Coefficients.Estimate(5);
        d_pos_MCI(i,1) = beta_group/sigma_resid;

        beta_group = mdl.Coefficients.Estimate(6);
        d_pos_AD(i,1) = beta_group/sigma_resid;

        beta_group = mdl.Coefficients.Estimate(7);
        d_neg_CI(i,1) = beta_group/sigma_resid;

    else

        d_pos_CU(i,1) = NaN;
        d_pos_MCI(i,1) = NaN;
        d_pos_AD(i,1) = NaN;
        d_neg_CI(i,1) = NaN;


    end

end

d_pos_CU = reshape(d_pos_CU,size(X(:,:,:,1)));
d_pos_MCI = reshape(d_pos_MCI,size(X(:,:,:,1)));
d_pos_AD = reshape(d_pos_AD,size(X(:,:,:,1)));
d_neg_CI = reshape(d_neg_CI,size(X(:,:,:,1)));

end




function run_reslice_pet(path_pet)

cfg = config();

spm('defaults','fmri');
spm_jobman('initcfg');

path_template = fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','Template_T1_masked.nii');

matlabbatch{1}.spm.spatial.coreg.write.ref = {[path_template ',1']};
matlabbatch{1}.spm.spatial.coreg.write.source = {path_pet};
matlabbatch{1}.spm.spatial.coreg.write.roptions.interp = 1;
matlabbatch{1}.spm.spatial.coreg.write.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.write.roptions.mask = 0;
matlabbatch{1}.spm.spatial.coreg.write.roptions.prefix = 'r';

spm_jobman('run',matlabbatch);

end
