% STEP4_BRAAK_STAGING  PET-based Braak stage from the Braak ROI SUVRs.
%
% Paper:    Methods, "Tau PET imaging" (PET-based Braak staging;
%           cfg.use_pvc = true: the RBV partial-volume-corrected version)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat (variable tbl, written by 03)
% Writes:   <cfg.tables_dir>/table_FTP.mat, table_MK.mat (column braak_stage added)
% Requires: nothing beyond base MATLAB
%
% Region-specific abnormality cut-points are the mean + 2 SD of the Braak
% ROI SUVR in the Ab-negative cognitively unimpaired participants of the
% same tracer. A participant is staged by the most advanced Braak ROI that
% is abnormal, provided every earlier ROI is abnormal as well; participants
% with no abnormal ROI are Braak 0, and non-hierarchical combinations keep
% the empty string.

cfg = config();

%% Flortaucipir (FTP) scans

load(fullfile(cfg.tables_dir,'table_FTP.mat'))

% Ab-negative cognitively unimpaired reference group
cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
cut_point_braak_I_II = mean(tbl.suvr_braak_I_II(cond))+2*std(tbl.suvr_braak_I_II(cond));
cut_point_braak_III_IV = mean(tbl.suvr_braak_III_IV(cond))+2*std(tbl.suvr_braak_III_IV(cond));
cut_point_braak_V_VI = mean(tbl.suvr_braak_V_VI(cond))+2*std(tbl.suvr_braak_V_VI(cond));

braak_stage(1:length(cond),1) = "";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV < cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak I-II";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV >= cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak III-IV";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV >= cut_point_braak_III_IV & tbl.suvr_braak_V_VI >= cut_point_braak_V_VI;
braak_stage(cond) = "Braak V-VI";

cond = tbl.suvr_braak_I_II < cut_point_braak_I_II & tbl.suvr_braak_III_IV < cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak 0";

tbl.braak_stage = braak_stage;

save(fullfile(cfg.tables_dir,'table_FTP.mat'),'tbl')


% Drop the flortaucipir results before the same variable names are reused
clear

cfg = config();



%% MK-6240 scans

load(fullfile(cfg.tables_dir,'table_MK.mat'))

% Ab-negative cognitively unimpaired reference group
cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
cut_point_braak_I_II = mean(tbl.suvr_braak_I_II(cond))+2*std(tbl.suvr_braak_I_II(cond));
cut_point_braak_III_IV = mean(tbl.suvr_braak_III_IV(cond))+2*std(tbl.suvr_braak_III_IV(cond));
cut_point_braak_V_VI = mean(tbl.suvr_braak_V_VI(cond))+2*std(tbl.suvr_braak_V_VI(cond));

braak_stage(1:length(cond),1) = "";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV < cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak I-II";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV >= cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak III-IV";

cond = tbl.suvr_braak_I_II >= cut_point_braak_I_II & tbl.suvr_braak_III_IV >= cut_point_braak_III_IV & tbl.suvr_braak_V_VI >= cut_point_braak_V_VI;
braak_stage(cond) = "Braak V-VI";

cond = tbl.suvr_braak_I_II < cut_point_braak_I_II & tbl.suvr_braak_III_IV < cut_point_braak_III_IV & tbl.suvr_braak_V_VI < cut_point_braak_V_VI;
braak_stage(cond) = "Braak 0";

tbl.braak_stage = braak_stage;


save(fullfile(cfg.tables_dir,'table_MK.mat'),'tbl')
