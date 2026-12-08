% STEP3_BRAAK_ROI_SUVR  Tau PET SUVR in the PET-based Braak I-II, III-IV and V-VI ROIs.
%
% Paper:    Methods, "Tau PET imaging" (PET-based Braak staging;
%           cfg.use_pvc = true: the RBV partial-volume-corrected version)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat (variable tbl, written by 02)
%           <cfg.scans_dir>/<TRACER>/<COHORT>/<participant>/<cfg.suvr_image>
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/Output_FaS/aparc.DKTatlas+aseg.deep.nii
%           <cfg.mri_dir>/<TRACER>/<COHORT>/<participant>/mri/p1rT1.nii, p2rT1.nii
% Writes:   <cfg.tables_dir>/table_FTP.mat, table_MK.mat (same tables, three columns added)
% Requires: SPM12 (spm_vol, spm_read_vols); Parallel Computing Toolbox
%           (optional; parfor runs serially without it)
%
% Braak ROIs are built from the FastSurfer Desikan-Killiany labels of the
% previously proposed PET-based parcellation. The participant lookup is the
% same as in step2: ADNI first (folder names carry the participant number
% before the underscore), then NACC, then OASIS for flortaucipir and TANGO
% for MK-6240 (TANGO scan folders are named <ID>_SCREENING).
%
% The cohort preparation that writes the per-cohort participant lists under
% cfg.cohort_dir, including TANGO's, is not included in this repository.

cfg = config();

%% Flortaucipir (FTP) scans

load(fullfile(cfg.tables_dir,'table_FTP.mat'))


% FastSurfer and CAT12 output (never partial-volume corrected)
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
    path_atlas = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

    path_c1 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p1rT1.nii');
    path_c2 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p2rT1.nii');


    if ~isfile(path_suvr_cereb)

        path_suvr_cereb = fullfile(path_suvr_nacc,char(tbl.ID(i)),cfg.suvr_image);
        path_atlas = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

        path_c1 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p1rT1.nii');
        path_c2 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p2rT1.nii');


        if ~isfile(path_suvr_cereb)

            path_suvr_cereb = fullfile(path_suvr_oasis,char(tbl.ID(i)),cfg.suvr_image);
            path_atlas = fullfile(path_oasis,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

            path_c1 = fullfile(path_oasis,char(tbl.ID(i)),'mri','p1rT1.nii');
            path_c2 = fullfile(path_oasis,char(tbl.ID(i)),'mri','p2rT1.nii');

        end


    end


    if isfile(path_suvr_cereb)

        v = spm_vol(path_suvr_cereb);
        suvr_cereb = spm_read_vols(v);

        v = spm_vol(path_atlas);
        atlas = spm_read_vols(v);

        v = spm_vol(path_c1);
        c1 = spm_read_vols(v);

        v = spm_vol(path_c2);
        c2 = spm_read_vols(v);



        braak_I_II = ismember(atlas,[1006 2006]);
        braak_III_IV = ismember(atlas,[1016 1007 1013 18 2016 2007 2013 54 1015 1002 1026 1023 1010 1035 1009 1033 2015 2002 2026 2023 2010 2035 2009 2033]);
        braak_V_VI = ismember(atlas,[1028 1012 1014 1032 1003 1027 1018 1019 1020 1011 1031 1008 1030 1029 1025 1001 1034 2028 2012 2014 2032 2003 2027 2018 2019 2020 2011 2031 2008 2030 2029 2025 2001 2034 1021 1022 1005 1024 1017 2021 2022 2005 2024 2017]);




        suvr_braak_I_II(i,1) = mean(suvr_cereb(braak_I_II),"omitnan");
        suvr_braak_III_IV(i,1) = mean(suvr_cereb(braak_III_IV),"omitnan");
        suvr_braak_V_VI(i,1) = mean(suvr_cereb(braak_V_VI),"omitnan");

    else

        suvr_braak_I_II(i,1) = NaN;
        suvr_braak_III_IV(i,1) = NaN;
        suvr_braak_V_VI(i,1) = NaN;

    end

    disp(i)

end



tbl.suvr_braak_I_II = suvr_braak_I_II;
tbl.suvr_braak_III_IV = suvr_braak_III_IV;
tbl.suvr_braak_V_VI = suvr_braak_V_VI;



save(fullfile(cfg.tables_dir,'table_FTP.mat'),'tbl')




% Drop the flortaucipir results before the same variable names are reused
clear

cfg = config();




%% MK-6240 scans

load(fullfile(cfg.tables_dir,'table_MK.mat'))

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
    path_atlas = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

    path_c1 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p1rT1.nii');
    path_c2 = fullfile(path_adni,char(code_tau(id == tbl.ID(i))),'mri','p2rT1.nii');


    if ~isfile(path_suvr_cereb)

        path_suvr_cereb = fullfile(path_suvr_nacc,char(tbl.ID(i)),cfg.suvr_image);
        path_atlas = fullfile(path_nacc,char(tbl.ID(i)),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

        path_c1 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p1rT1.nii');
        path_c2 = fullfile(path_nacc,char(tbl.ID(i)),'mri','p2rT1.nii');

        if ~isfile(path_suvr_cereb)

            % TANGO scan folders are named <ID>_SCREENING (baseline visit)
            iid = strcat(string(tbl.ID(i)),"_SCREENING");
            path_suvr_cereb = fullfile(path_suvr_tango,char(iid),cfg.suvr_image);
            path_atlas = fullfile(path_tango,char(iid),'Output_FaS','aparc.DKTatlas+aseg.deep.nii');

            path_c1 = fullfile(path_tango,char(iid),'mri','p1rT1.nii');
            path_c2 = fullfile(path_tango,char(iid),'mri','p2rT1.nii');


        end

    end


    if isfile(path_suvr_cereb)

        v = spm_vol(path_suvr_cereb);
        suvr_cereb = spm_read_vols(v);

        v = spm_vol(path_atlas);
        atlas = spm_read_vols(v);

        v = spm_vol(path_c1);
        c1 = spm_read_vols(v);

        v = spm_vol(path_c2);
        c2 = spm_read_vols(v);



        braak_I_II = ismember(atlas,[1006 2006]);
        braak_III_IV = ismember(atlas,[1016 1007 1013 18 2016 2007 2013 54 1015 1002 1026 1023 1010 1035 1009 1033 2015 2002 2026 2023 2010 2035 2009 2033]);
        braak_V_VI = ismember(atlas,[1028 1012 1014 1032 1003 1027 1018 1019 1020 1011 1031 1008 1030 1029 1025 1001 1034 2028 2012 2014 2032 2003 2027 2018 2019 2020 2011 2031 2008 2030 2029 2025 2001 2034 1021 1022 1005 1024 1017 2021 2022 2005 2024 2017]);




        suvr_braak_I_II(i,1) = mean(suvr_cereb(braak_I_II),"omitnan");
        suvr_braak_III_IV(i,1) = mean(suvr_cereb(braak_III_IV),"omitnan");
        suvr_braak_V_VI(i,1) = mean(suvr_cereb(braak_V_VI),"omitnan");

    else

        suvr_braak_I_II(i,1) = NaN;
        suvr_braak_III_IV(i,1) = NaN;
        suvr_braak_V_VI(i,1) = NaN;

    end

    disp(i)

end



tbl.suvr_braak_I_II = suvr_braak_I_II;
tbl.suvr_braak_III_IV = suvr_braak_III_IV;
tbl.suvr_braak_V_VI = suvr_braak_V_VI;

save(fullfile(cfg.tables_dir,'table_MK.mat'),'tbl')
