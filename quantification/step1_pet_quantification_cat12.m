% STEP1_PET_QUANTIFICATION_CAT12  Per-participant T1/tau PET processing and ROI SUVR.
%
% Paper:    Methods, "Structural MRI" and "Tau PET imaging"
% Reads:    one T1 scan, one static tau PET scan (paths given as arguments)
%           <cfg.atlas_dir>/neuromorphometrics.csv, Tian_Subcortex_S4_7T.csv
%           <cfg.spm_dir>/inferior_cereb.nii and the CAT12 templates
% Writes:   <path_output>/SUVR_neuromorphometrics.csv, SUVR_Tian.csv
%           plus the CAT12 segmentation and coregistration output in path_output
% Requires: SPM12 with CAT12 (cfg.spm_dir); center and resize_img (both
%           third-party, not shipped here)
%
% Run once per participant:
%   step1_pet_quantification_cat12(path_t1, path_pet, path_output, reorient_t1, coregister_pet_2_t1)
% then run steps 2-5 (step2_regional_suvr ... step5_regional_volumes) in order.
%
% Centres and reorients the T1, resamples it to 1 mm isotropic, runs the
% CAT12 "Segment" job, warps the atlases and the inferior cerebellar
% reference ROI into native space, coregisters the tau PET to the T1 and
% writes regional SUVR normalised to the inferior cerebellar cortex.
%
% Note: this file writes the regional SUVR tables. The voxel-wise SUVR
% image read by steps 02 and 03 (cfg.suvr_image) is not produced here.

function step1_pet_quantification_cat12(path_t1,path_pet,path_output,reorient_t1,coregister_pet_2_t1)

% path_t1: path of the structural T1 scan
%
% path_pet: path of the tau PET scan (static/averaged)
%
% path_output: path in which the output will be stored
%
% reorient_t1: option for automatic reorientation of T1 scan to MNI
% template. Use reorient_t1 = "no" if you want to skip this step. Use any
% other string (e.g. reorient_t1 = "yes") if you want to perform this step.
%
% coregister_pet_2_t1: option for automatic coregistration of tau PET scan
% to T1. coregister_pet_2_t1 = "no" if you want to skip this step. Use any
% other string (e.g. reorient_t1 = "yes") if you want to perform this step.
%
%

cfg = config();

addpath(cfg.spm_dir)

% Copy files to output folder

mkdir(path_output)

aa = dir(path_t1);
path_t1_copy = fullfile(path_output,aa.name);
copyfile(path_t1,path_t1_copy)
path_t1 = path_t1_copy;

aa = dir(path_pet);
path_pet_copy = fullfile(path_output,aa.name);
copyfile(path_pet,path_pet_copy)
path_pet = path_pet_copy;




% Center and reorient T1 scan (if reorient_t1 is ~= "no")

if string(reorient_t1) ~= "no"

    center(path_t1)
    run_reor_t1_cat12_temp(path_t1)

end


% Resample T1 scan into 1mm isotropic

resize_img(path_t1,[1 1 1],nan(2,3))


% Run cat12 'Segment' on resampled T1 (copied to output folder)

aa = dir(path_t1);
name_r = strcat("r",string(aa.name));

path_rt1_output = fullfile(path_output,char(name_r));

run_cat_12_proc_t1(path_rt1_output)



% Bring atlases to patient space (Tian subcortical, Hammers - Inferior Cerebellar)

name_def_field = strcat("y_",name_r);
path_def_field = fullfile(path_output,'mri',char(name_def_field));


bring_atlases_patient_space(path_def_field,path_rt1_output,path_output)


% Coregister PET to MRI (estimate and reslice)

if string(coregister_pet_2_t1) ~= "no"

    center(path_pet)

    coreg_pet_2_t1(path_rt1_output,path_pet)

else

    reslice_pet_2_t1(path_rt1_output,path_pet)

end


% Perform quantification

name = strcat("p1",name_r);
path_p1 = fullfile(path_output,'mri',char(name));
v = spm_vol(path_p1);
p1 = spm_read_vols(v);

name = strcat("p2",name_r);
path_p2 = fullfile(path_output,'mri',char(name));
v = spm_vol(path_p2);
p2 = spm_read_vols(v);

name = strcat("p3",name_r);
path_p3 = fullfile(path_output,'mri',char(name));
v = spm_vol(path_p3);
p3 = spm_read_vols(v);

aa = dir(path_pet);
name_r = strcat("r",string(aa.name));
path_rpet = fullfile(aa.folder,char(name_r));
v = spm_vol(path_rpet);
rpet = spm_read_vols(v);

% Reference region: inferior cerebellar cortex, warped to native space above
path_reference = fullfile(path_output,'winferior_cereb.nii');
v = spm_vol(path_reference);
reference = spm_read_vols(v);


% Quantify using the morphometrics atlas

tbl = readtable(fullfile(cfg.atlas_dir,'neuromorphometrics.csv'));

path_atlas = fullfile(path_output,'wneuromorphometrics.nii');
v = spm_vol(path_atlas);
atlas = spm_read_vols(v);

tbl_suvr = table();
tbl_suvr.ROIname = tbl.ROIname;

for i = 1:height(tbl)

    if tbl.Vgm(i) == 1 || tbl.Vwm(i) == 1 % For PET quantification I found it useful to not make distinction between gray and white (similar to CenTauR pipeline)

        suvr(i,1) = mean(rpet(atlas == tbl.ROIid(i) & (p1+p2) >= 0.5),"omitnan")/mean(rpet(reference > 0 & (p1) >= 0.5),"omitnan");

        q = atlas == tbl.ROIid(i) & (p1+p2) >= 0.5;
        n_voxels(i,1) = sum(q(:));

    else % For CSF regions

        suvr(i,1) = mean(rpet(atlas == tbl.ROIid(i) & p3 >= 0.5),"omitnan")/mean(rpet(reference > 0 & (p1) >= 0.5),"omitnan");
        q = atlas == tbl.ROIid(i) & p3 >= 0.5;
        n_voxels(i,1) = sum(q(:));

    end

end

tbl_suvr.SUVR = suvr;
tbl_suvr.n_voxels = n_voxels;

clear suvr
clear n_voxels

path_results = fullfile(path_output,'SUVR_neuromorphometrics.csv');
writetable(tbl_suvr,path_results)




% Quantify using the Tian atlas

tbl = readtable(fullfile(cfg.atlas_dir,'Tian_Subcortex_S4_7T.csv'));

path_atlas = fullfile(path_output,'wTian_Subcortex_S4_7T.nii');
v = spm_vol(path_atlas);
atlas = spm_read_vols(v);

tbl_suvr = table();
tbl_suvr.ROIname = tbl.ROIname;

for i = 1:height(tbl)

        suvr(i,1) = mean(rpet(atlas == tbl.ROIid(i) & (p1+p2) >= 0.5),"omitnan")/mean(rpet(reference > 0 & (p1) >= 0.5),"omitnan");
        q = atlas == tbl.ROIid(i) & (p1+p2) >= 0.5;
        n_voxels(i,1) = sum(q(:));

end

tbl_suvr.SUVR = suvr;
tbl_suvr.n_voxels = n_voxels;

clear suvr
clear n_voxels

path_results = fullfile(path_output,'SUVR_Tian.csv');
writetable(tbl_suvr,path_results)


end









function run_reor_t1_cat12_temp(path_t1)

cfg = config();

spm('defaults','fmri');
spm_jobman('initcfg');

matlabbatch{1}.spm.spatial.coreg.estimate.ref = {fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','Template_T1.nii')};
matlabbatch{1}.spm.spatial.coreg.estimate.source = {path_t1};
matlabbatch{1}.spm.spatial.coreg.estimate.other = {''};
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.sep = [4 2];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.tol = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];

spm_jobman('run',matlabbatch);

end


function run_cat_12_proc_t1(path_t1)

cfg = config();

spm('defaults','fmri');
spm_jobman('initcfg');

matlabbatch{1}.spm.tools.cat.estwrite.data = {path_t1};
matlabbatch{1}.spm.tools.cat.estwrite.data_wmh = {''};
matlabbatch{1}.spm.tools.cat.estwrite.nproc = 0;
matlabbatch{1}.spm.tools.cat.estwrite.useprior = '';
matlabbatch{1}.spm.tools.cat.estwrite.opts.tpm = {fullfile(cfg.spm_dir,'tpm','TPM.nii')};
matlabbatch{1}.spm.tools.cat.estwrite.opts.affreg = 'mni';
matlabbatch{1}.spm.tools.cat.estwrite.opts.biasstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.opts.accstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.restypes.optimal = [1 0.3];
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.setCOM = 1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.APP = 1070;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.affmod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.NCstr = 2;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.LASstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.LASmyostr = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.gcutstr = 2;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.cleanupstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.BVCstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.WMHC = 2;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.SLC = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.mrf = 1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.WMHtpm = {fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','cat_wmh_miccai2017.nii')};
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.BVtpm = {fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','cat_bloodvessels.nii')};
matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.SLtpm = {fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','cat_strokelesions_ATLAS303.nii')};
matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.regmethod.shooting.shootingtpm = {fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','Template_0_GS.nii')};
matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.regmethod.shooting.regstr = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.vox = 1.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.bb = 12;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.pbtres = 0.5;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.pbtmethod = 'pbtsimple';
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.SRP = 22;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.reduce_mesh = 1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.vdist = 2;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.scale_cortex = 0.7;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.add_parahipp = 0.1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.close_parahipp = 1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.experimental = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.new_release = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.lazy = 0;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.ignoreErrors = 1;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.verb = 2;
matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.print = 2;
matlabbatch{1}.spm.tools.cat.estwrite.output.BIDS.BIDSno = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.surface = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.surf_measures = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.noROI = struct([]);
matlabbatch{1}.spm.tools.cat.estwrite.output.GM.native = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.GM.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.GM.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.GM.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WM.native = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.WM.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WM.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WM.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.native = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.ct.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.ct.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.ct.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.pp.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.pp.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.pp.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.SL.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.SL.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.SL.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.SL.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.mod = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.atlas.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.label.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.label.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.label.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.labelnative = 1;
matlabbatch{1}.spm.tools.cat.estwrite.output.bias.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.bias.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.bias.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.las.native = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.las.warped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.las.dartel = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.jacobianwarped = 0;
matlabbatch{1}.spm.tools.cat.estwrite.output.warps = [1 1];
matlabbatch{1}.spm.tools.cat.estwrite.output.rmat = 0;

spm_jobman('run',matlabbatch);

end


function bring_atlases_patient_space(path_def_field,path_rt1,path_output)

cfg = config();

spm('defaults','fmri');
spm_jobman('initcfg');

% inferior_cereb.nii (reference region) and Tian_Subcortex_S4_7T.nii are not
% shipped with SPM12/CAT12; they have to be placed in the folders below.
matlabbatch{1}.spm.util.defs.comp{1}.def = {path_def_field};
matlabbatch{1}.spm.util.defs.out{1}.push.fnames = {
                                                   fullfile(cfg.spm_dir,'inferior_cereb.nii')
                                                   fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','Tian_Subcortex_S4_7T.nii')
                                                   fullfile(cfg.spm_dir,'toolbox','cat12','templates_MNI152NLin2009cAsym','neuromorphometrics.nii')
                                                   };
matlabbatch{1}.spm.util.defs.out{1}.push.weight = {''};
matlabbatch{1}.spm.util.defs.out{1}.push.savedir.saveusr = {path_output};
matlabbatch{1}.spm.util.defs.out{1}.push.fov.file = {path_rt1};
matlabbatch{1}.spm.util.defs.out{1}.push.preserve = 2;
matlabbatch{1}.spm.util.defs.out{1}.push.fwhm = [0 0 0];
matlabbatch{1}.spm.util.defs.out{1}.push.prefix = '';

spm_jobman('run',matlabbatch);

end



function coreg_pet_2_t1(path_t1,path_pet)

spm('defaults','fmri');
spm_jobman('initcfg');

matlabbatch{1}.spm.spatial.coreg.estwrite.ref = {path_t1};
matlabbatch{1}.spm.spatial.coreg.estwrite.source = {path_pet};
matlabbatch{1}.spm.spatial.coreg.estwrite.other = {''};
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep = [4 2];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm = [7 7];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp = 1;
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask = 0;
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix = 'r';

spm_jobman('run',matlabbatch);

end



function reslice_pet_2_t1(path_t1,path_pet)

spm('defaults','fmri');
spm_jobman('initcfg');

matlabbatch{1}.spm.spatial.coreg.write.ref = {path_t1};
matlabbatch{1}.spm.spatial.coreg.write.source = {path_pet};
matlabbatch{1}.spm.spatial.coreg.write.roptions.interp = 1;
matlabbatch{1}.spm.spatial.coreg.write.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.write.roptions.mask = 0;
matlabbatch{1}.spm.spatial.coreg.write.roptions.prefix = 'r';

spm_jobman('run',matlabbatch);

end
