% STEP2_REGIONAL_SUVR  Subcortical and global (CenTauR) tau PET SUVR per participant.
%
% Paper:    Methods, "Tau PET imaging" (cfg.use_pvc = true: the RBV
%           partial-volume-corrected version of the same analyses)
% Reads:    <cfg.cohort_dir>/<COHORT>/<COHORT>_FTP_cross_sec.mat and
%           <COHORT>_MK_cross_sec.mat (variable tab)
%           <cfg.scans_dir>/<TRACER>/<COHORT>/<participant>/<cfg.suvr_image>
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/Output_FaS/aparc.DKTatlas+aseg.deep.nii
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/mri/wCenTauR.nii, p1rT1.nii, p2rT1.nii, p3rT1.nii
% Writes:   <cfg.tables_dir>/table_FTP.mat, <cfg.tables_dir>/table_MK.mat (variable tbl)
% Requires: SPM12 (spm_vol, spm_read_vols); Parallel Computing Toolbox
%           (optional; parfor runs serially without it)
%
% Mean SUVR in the bilateral FastSurfer putamen, pallidum, caudate and
% thalamus, and in the CenTauR ROI (warped to native space, intersected
% with the cortical/subcortical grey matter labels of the parcellation).
%
% Participants are looked up in one cohort folder after another: ADNI first
% (whose folder names carry the participant number before the underscore),
% then NACC, then OASIS for flortaucipir and TANGO for MK-6240 (TANGO scan
% folders are named <ID>_SCREENING, the trial's baseline visit).
%
% The cohort preparation that writes the per-cohort participant lists under
% cfg.cohort_dir, including TANGO's, is not included in this repository.

cfg = config();

%% Flortaucipir (FTP) scans

load(fullfile(cfg.cohort_dir,'ADNI','ADNI_FTP_cross_sec.mat'))
tab.cohort = repmat("ADNI",height(tab),1);

tbl = tab;

load(fullfile(cfg.cohort_dir,'NACC','NACC_FTP_cross_sec.mat'))
tab.cohort = repmat("NACC",height(tab),1);

tbl = [tbl;tab];

load(fullfile(cfg.cohort_dir,'OASIS','OASIS_FTP_cross_sec.mat'))
tab.cohort = repmat("OASIS",height(tab),1);

tbl = [tbl;tab];


% FastSurfer and CAT12 output. These are never partial-volume corrected:
% the PVC step only produces a new SUVR image.
path_adni = fullfile(cfg.mri_dir,'FTP','ADNI');
path_nacc = fullfile(cfg.mri_dir,'FTP','NACC');
path_oasis = fullfile(cfg.mri_dir,'FTP','OASIS');

% SUVR images (RBV-corrected ones when cfg.use_pvc is true)
path_suvr_adni = fullfile(cfg.scans_dir,'FTP','ADNI');
path_suvr_nacc = fullfile(cfg.scans_dir,'FTP','NACC');
path_suvr_oasis = fullfile(cfg.scans_dir,'FTP','OASIS');


aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end



parfor i = 1:height(tbl)

    path_suvr_cereb = fullfile(path_suvr_adni,char(code_tau(id == tbl.ID(i))),cfg.suvr_image);
    path_tian = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
    path_CenTauR = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','wCenTauR.nii');

    path_c1 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p1rT1.nii');
    path_c2 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p2rT1.nii');
    path_c3 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p3rT1.nii');


    if ~isfile(path_suvr_cereb)

        path_suvr_cereb = fullfile(path_suvr_nacc,char(tbl.ID(i)),cfg.suvr_image);
        path_tian = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
        path_CenTauR = fullfile(path_nacc,char(tbl.ID(i)),'mri','wCenTauR.nii');

        path_c1 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p1rT1.nii');
        path_c2 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p2rT1.nii');
        path_c3 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p3rT1.nii');


        if ~isfile(path_suvr_cereb)

            path_suvr_cereb = fullfile(path_suvr_oasis,char(tbl.ID(i)),cfg.suvr_image);
            path_tian = fullfile(path_oasis,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
            path_CenTauR = fullfile(path_oasis,char(tbl.ID(i)),'mri','wCenTauR.nii');

            path_c1 = fullfile(path_oasis,char(tbl.ID(i)),'mri','p1rT1.nii');
            path_c2 = fullfile(path_oasis,char(tbl.ID(i)),'mri','p2rT1.nii');
            path_c3 = fullfile(path_oasis,char(tbl.ID(i)),'mri','p3rT1.nii');

        end


    end


    if isfile(path_suvr_cereb)

        v = spm_vol(path_suvr_cereb);
        suvr_cereb = spm_read_vols(v);

        v = spm_vol(path_tian);
        tian = spm_read_vols(v);

        v = spm_vol(path_CenTauR);
        centaur = spm_read_vols(v);

        v = spm_vol(path_c1);
        c1 = spm_read_vols(v);

        v = spm_vol(path_c2);
        c2 = spm_read_vols(v);

        v = spm_vol(path_c3);
        c3 = spm_read_vols(v);

        % Bilateral FastSurfer (aseg) labels
        putamen = ismember(tian,[12 51]);
        globus = ismember(tian,[13 52]);
        caudate = ismember(tian,[11 50]);
        thalamus = ismember(tian,[10 49]);

        sharp = (c1+c2) >= 0.5;


        suvr_putamen_cereb(i,1) = mean(suvr_cereb(putamen),"omitnan");
        suvr_globus_cereb(i,1) = mean(suvr_cereb(globus),"omitnan");
        suvr_caudate_cereb(i,1) = mean(suvr_cereb(caudate),"omitnan");
        suvr_thalamus_cereb(i,1) = mean(suvr_cereb(thalamus),"omitnan");

        % CenTauR ROI restricted to cortex (labels >= 1000) and cerebral white matter (2, 41)
        suvr_global(i,1) = mean(suvr_cereb(centaur & ( tian >= 1000 | tian == 2 | tian == 41 ) ),"omitnan");


    else

        suvr_putamen_cereb(i,1) = NaN;
        suvr_globus_cereb(i,1) = NaN;
        suvr_caudate_cereb(i,1) = NaN;
        suvr_thalamus_cereb(i,1) = NaN;

        suvr_global(i,1) = NaN;


    end

    disp(i)

end



tbl.suvr_putamen_cereb = suvr_putamen_cereb;
tbl.suvr_pallidum_cereb = suvr_globus_cereb;
tbl.suvr_caudate_cereb = suvr_caudate_cereb;
tbl.suvr_thalamus_cereb = suvr_thalamus_cereb;


tbl.suvr_CenTauR = suvr_global;



save(fullfile(cfg.tables_dir,'table_FTP.mat'),'tbl')




% Drop the flortaucipir results before the same variable names are reused
clear

cfg = config();




%% MK-6240 scans

load(fullfile(cfg.cohort_dir,'ADNI','ADNI_MK_cross_sec.mat'))
tab.cohort = repmat("ADNI",height(tab),1);

tbl = tab;

load(fullfile(cfg.cohort_dir,'NACC','NACC_MK_cross_sec.mat'))
tab.cohort = repmat("NACC",height(tab),1);

tbl = [tbl;tab];

load(fullfile(cfg.cohort_dir,'TANGO','TANGO_MK_cross_sec.mat'))
tab.cohort = repmat("TANGO",height(tab),1);

tbl = [tbl;tab];


path_adni = fullfile(cfg.mri_dir,'MK6240','ADNI');
path_nacc = fullfile(cfg.mri_dir,'MK6240','NACC');
path_tango = fullfile(cfg.mri_dir,'MK6240','TANGO');

path_suvr_adni = fullfile(cfg.scans_dir,'MK6240','ADNI');
path_suvr_nacc = fullfile(cfg.scans_dir,'MK6240','NACC');
path_suvr_tango = fullfile(cfg.scans_dir,'MK6240','TANGO');


aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end



parfor i = 1:height(tbl)

    path_suvr_cereb = fullfile(path_suvr_adni,char(code_tau(id == tbl.ID(i))),cfg.suvr_image);
    path_tian = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
    path_CenTauR = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','wCenTauR.nii');

    path_c1 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p1rT1.nii');
    path_c2 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p2rT1.nii');
    path_c3 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p3rT1.nii');


    if ~isfile(path_suvr_cereb)

        path_suvr_cereb = fullfile(path_suvr_nacc,char(tbl.ID(i)),cfg.suvr_image);
        path_tian = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
        path_CenTauR = fullfile(path_nacc,char(tbl.ID(i)),'mri','wCenTauR.nii');

        path_c1 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p1rT1.nii');
        path_c2 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p2rT1.nii');
        path_c3 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p3rT1.nii');

        if ~isfile(path_suvr_cereb)

            % TANGO scan folders are named <ID>_SCREENING (baseline visit)
            iid = strcat(string(tbl.ID(i)),"_SCREENING");
            path_suvr_cereb = fullfile(path_suvr_tango,char(iid),cfg.suvr_image);
            path_tian = fullfile(path_tango,char(iid),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
            path_CenTauR = fullfile(path_tango,char(iid),'mri','wCenTauR.nii');

            path_c1 = fullfile(path_tango,char(iid),'mri','p1rT1.nii');
            path_c2 = fullfile(path_tango,char(iid),'mri','p2rT1.nii');
            path_c3 = fullfile(path_tango,char(iid),'mri','p3rT1.nii');


        end

    end


    if isfile(path_suvr_cereb)

        v = spm_vol(path_suvr_cereb);
        suvr_cereb = spm_read_vols(v);

        v = spm_vol(path_tian);
        tian = spm_read_vols(v);

        v = spm_vol(path_CenTauR);
        centaur = spm_read_vols(v);

        v = spm_vol(path_c1);
        c1 = spm_read_vols(v);

        v = spm_vol(path_c2);
        c2 = spm_read_vols(v);

        v = spm_vol(path_c3);
        c3 = spm_read_vols(v);

        putamen = ismember(tian,[12 51]);
        globus = ismember(tian,[13 52]);
        caudate = ismember(tian,[11 50]);
        thalamus = ismember(tian,[10 49]);


        sharp = (c1+c2) >= 0.5;


        suvr_putamen_cereb(i,1) = mean(suvr_cereb(putamen),"omitnan");
        suvr_globus_cereb(i,1) = mean(suvr_cereb(globus),"omitnan");
        suvr_caudate_cereb(i,1) = mean(suvr_cereb(caudate),"omitnan");
        suvr_thalamus_cereb(i,1) = mean(suvr_cereb(thalamus),"omitnan");

        suvr_global(i,1) = mean(suvr_cereb(centaur & (tian >= 1000 | tian == 2 | tian == 41 )),"omitnan");

    else

        suvr_putamen_cereb(i,1) = NaN;
        suvr_globus_cereb(i,1) = NaN;
        suvr_caudate_cereb(i,1) = NaN;
        suvr_thalamus_cereb(i,1) = NaN;

        suvr_global(i,1) = NaN;

    end

    disp(i)

end



tbl.suvr_putamen_cereb = suvr_putamen_cereb;
tbl.suvr_pallidum_cereb = suvr_globus_cereb;
tbl.suvr_caudate_cereb = suvr_caudate_cereb;
tbl.suvr_thalamus_cereb = suvr_thalamus_cereb;

tbl.suvr_CenTauR = suvr_global;

save(fullfile(cfg.tables_dir,'table_MK.mat'),'tbl')
