% STEP5_REGIONAL_VOLUMES  Subcortical volumes, TIV and MRI field strength.
%
% Paper:    Methods, "Structural MRI" (volumetric measures)
% Reads:    <cfg.cohort_dir>/<COHORT>/<COHORT>_FTP_cross_sec.mat and
%           <COHORT>_MK_cross_sec.mat (variable tab)
%           <cfg.cohort_dir>/<COHORT>/eligible_subjects_MRI_FTP.mat and
%           eligible_subjects_MRI_MK.mat (variables ID, fs)
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/Output_FaS/aparc.DKTatlas+aseg.deep.nii
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/report/cat_rT1.mat (variable S)
%           <cfg.tables_dir>/table_FTP.mat, table_MK.mat (variable tbl, written by 04)
% Writes:   <cfg.tables_dir>/table_FTP.mat, table_MK.mat (volume, TIV and
%           field-strength columns added)
% Requires: SPM12 (spm_vol, spm_read_vols)
%
% Volumes (mL) are voxel counts in the bilateral FastSurfer labels times the
% voxel volume; TIV comes from the CAT12 report. Volumes, TIV and field
% strength are set to missing for participants without an eligible MRI (the
% T1 has to be from the same visit as the tau PET or within 6 months).
%
% Volumes always come from the uncorrected FastSurfer/CAT12 output, so this
% step is identical for cfg.use_pvc = true and false apart from the table
% folder it writes to. Cohorts are ADNI, NACC and OASIS for flortaucipir and
% ADNI, NACC and TANGO for MK-6240 (TANGO scan folders are named
% <ID>_SCREENING, the trial's baseline visit).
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


path_adni = fullfile(cfg.mri_dir,'FTP','ADNI');
path_nacc = fullfile(cfg.mri_dir,'FTP','NACC');
path_oasis = fullfile(cfg.mri_dir,'FTP','OASIS');


aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end



for i = 1:height(tbl)

    path_atlas = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
    path_tiv = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'report','cat_rT1.mat');

    if ~isfile(path_atlas)

        path_atlas = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
        path_tiv = fullfile(path_nacc,char(tbl.ID(i)),'report','cat_rT1.mat');


        if ~isfile(path_atlas)

            path_atlas = fullfile(path_oasis,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
            path_tiv = fullfile(path_oasis,char(tbl.ID(i)),'report','cat_rT1.mat');


        end


    end


    if isfile(path_atlas)

        v = spm_vol(path_atlas);
        atlas = spm_read_vols(v);


        % Bilateral FastSurfer (aseg) labels
        putamen = ismember(atlas,[12 51]);
        caudate = ismember(atlas,[11 50]);
        pallidum = ismember(atlas,[13 52]);
        thalamus = ismember(atlas,[10 49]);   % left and right thalamus (FastSurfer labels)

        A = v.mat;
        voxel_size = sqrt(sum(A(1:3,1:3).^2,1));

        q = double(putamen);
        putamen_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(caudate);
        caudate_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(pallidum);
        pallidum_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(thalamus);
        thalamus_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        load(path_tiv)

        TIV(i,1) = S.subjectmeasures.vol_TIV/1000;

    else

        putamen_vol(i,1) = NaN;
        caudate_vol(i,1) = NaN;
        pallidum_vol(i,1) = NaN;
        thalamus_vol(i,1) = NaN;

        TIV(i,1) = NaN;


    end

    disp(i)

end

load(fullfile(cfg.tables_dir,'table_FTP.mat'))

tbl.putamen_vol = putamen_vol;
tbl.caudate_vol = caudate_vol;
tbl.pallidum_vol = pallidum_vol;
tbl.thalamus_vol = thalamus_vol;


% clean those without proper MRI

id = [];
FS = [];

load(fullfile(cfg.cohort_dir,'ADNI','eligible_subjects_MRI_FTP.mat'))
ID = string(str2double(ID));
id = [id;ID];
FS = [fs;FS];

load(fullfile(cfg.cohort_dir,'NACC','eligible_subjects_MRI_FTP.mat'))
id = [id;ID];
FS = [fs;FS];

load(fullfile(cfg.cohort_dir,'OASIS','eligible_subjects_MRI_FTP.mat'))
id = [id;ID];
FS = [fs;FS];

Lia = ismember(tbl.ID,id);



for i = 1:height(tbl)

    q = FS(id == tbl.ID(i));

    if ~isempty(q)

        ffs(i,1) = FS(id == tbl.ID(i));

    else

        ffs(i,1) = "";

    end

end

ffs(ffs == "3") = "Field Strength=3.0";

tbl.MRI_field_strength = ffs;
tbl.TIV = TIV;

tbl.putamen_vol(~Lia) = NaN;
tbl.caudate_vol(~Lia) = NaN;
tbl.pallidum_vol(~Lia) = NaN;
tbl.thalamus_vol(~Lia) = NaN;

tbl.TIV(~Lia) = NaN;

tbl.MRI_field_strength(~Lia) = "";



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


aa = dir(path_adni);

for i = 1:length(aa)-2

    code_tau(i,1) = string(aa(i+2).name);

    id(i,1) = string(str2double(extractBefore(code_tau(i,1),"_")));

end



for i = 1:height(tbl)

    path_atlas = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
    path_tiv = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'report','cat_rT1.mat');

    if ~isfile(path_atlas)

        path_atlas = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
        path_tiv = fullfile(path_nacc,char(tbl.ID(i)),'report','cat_rT1.mat');

        if ~isfile(path_atlas)

            % TANGO scan folders are named <ID>_SCREENING (baseline visit)
            iid = strcat(string(tbl.ID(i)),"_SCREENING");

            path_atlas = fullfile(path_tango,char(iid),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');
            path_tiv = fullfile(path_tango,char(iid),'report','cat_rT1.mat');

        end

    end


    if isfile(path_atlas)

     v = spm_vol(path_atlas);
        atlas = spm_read_vols(v);


        putamen = ismember(atlas,[12 51]);
        caudate = ismember(atlas,[11 50]);
        pallidum = ismember(atlas,[13 52]);
        thalamus = ismember(atlas,[10 49]);   % left and right thalamus (FastSurfer labels)

        A = v.mat;
        voxel_size = sqrt(sum(A(1:3,1:3).^2,1));

        q = double(putamen);
        putamen_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(caudate);
        caudate_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(pallidum);
        pallidum_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        q = double(thalamus);
        thalamus_vol(i,1) = prod(voxel_size)*sum(q(:))/1000;

        load(path_tiv)

        TIV(i,1) = S.subjectmeasures.vol_TIV/1000;

    else

         putamen_vol(i,1) = NaN;
        caudate_vol(i,1) = NaN;
        pallidum_vol(i,1) = NaN;
        thalamus_vol(i,1) = NaN;

         TIV(i,1) = NaN;

    end

    disp(i)

end

load(fullfile(cfg.tables_dir,'table_MK.mat'))

tbl.putamen_vol = putamen_vol;
tbl.caudate_vol = caudate_vol;
tbl.pallidum_vol = pallidum_vol;
tbl.thalamus_vol = thalamus_vol;



% clean those without proper MRI

id = [];
FS = [];

load(fullfile(cfg.cohort_dir,'ADNI','eligible_subjects_MRI_MK.mat'))
ID = string(str2double(ID));
id = [id;ID];
FS = [fs;FS];

load(fullfile(cfg.cohort_dir,'NACC','eligible_subjects_MRI_MK.mat'))
id = [id;ID];
FS = [fs;FS];

load(fullfile(cfg.cohort_dir,'TANGO','eligible_subjects_MRI_MK.mat'))
id = [id;ID];
FS = [fs;FS];

Lia = ismember(tbl.ID,id);



for i = 1:height(tbl)

    q = FS(id == tbl.ID(i));

    if ~isempty(q)

        ffs(i,1) = FS(id == tbl.ID(i));

    else

        ffs(i,1) = "";

    end

end

ffs(ffs == "3") = "Field Strength=3.0";
ffs(ffs == "1.5") = "Field Strength=1.5";

tbl.MRI_field_strength = ffs;
tbl.TIV = TIV;

tbl.putamen_vol(~Lia) = NaN;
tbl.caudate_vol(~Lia) = NaN;
tbl.pallidum_vol(~Lia) = NaN;
tbl.thalamus_vol(~Lia) = NaN;

tbl.TIV(~Lia) = NaN;

tbl.MRI_field_strength(~Lia) = "";


save(fullfile(cfg.tables_dir,'table_MK.mat'),'tbl')
