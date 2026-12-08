% FIG6_4_BASAL_GANGLIA_EFFECT_SIZES  Regional Cohen's D by clinical diagnosis, as a table.
%
% Paper:    Figure 6, Panel A (values behind the basal ganglia rendering)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
% Writes:   <cfg.output_dir>/FTP_data_for_gg.csv, MK_data_for_gg.csv
% Requires: Statistics and Machine Learning Toolbox
%
% Same model as the voxelwise maps, but on the four regional SUVR values:
% SUVR on age, sex and group, with the coefficients divided by the model
% RMSE to give Cohen's D against the Aß-negative cognitively unimpaired
% reference. One row per region, one column per group. The two CSV files
% are read by the external plotting script that renders the structures.
%
% Independent of the other Figure 6 scripts; needs only the analysis tables.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

%% Flortaucipir

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

tbl_new = table();
tbl_new.roi = ["Putamen";"Caudate";"Pallidum";"Thalamus"];

 % ---- Build class (reference first) ----
    class = repmat("Aβ- CU", height(tbl), 1);
    class(tbl.dx == "CU"  & tbl.amyloid_status == 1) = "Aβ+ CU";
    class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
    class(tbl.dx == "AD"  & tbl.amyloid_status == 1) = "Aβ+ AD";
    class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

    catsDesired = ["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x = categorical(class, catsDesired);   % A- CU is baseline by order

    tbl.class = x;


    formula = 'suvr_putamen_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(1,1) = coefs.Estimate(4);
    q(1,2) = coefs.Estimate(5);
    q(1,3) = coefs.Estimate(6);
    q(1,4) = coefs.Estimate(7);


    formula = 'suvr_caudate_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(2,1) = coefs.Estimate(4);
    q(2,2) = coefs.Estimate(5);
    q(2,3) = coefs.Estimate(6);
    q(2,4) = coefs.Estimate(7);



    formula = 'suvr_pallidum_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(3,1) = coefs.Estimate(4);
    q(3,2) = coefs.Estimate(5);
    q(3,3) = coefs.Estimate(6);
    q(3,4) = coefs.Estimate(7);




    formula = 'suvr_thalamus_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(4,1) = coefs.Estimate(4);
    q(4,2) = coefs.Estimate(5);
    q(4,3) = coefs.Estimate(6);
    q(4,4) = coefs.Estimate(7);



    tbl_new.A_pos_CU = q(:,1);
    tbl_new.A_pos_MCI = q(:,2);
    tbl_new.A_pos_AD = q(:,3);
    tbl_new.A_neg_CI = q(:,4);



    writetable(tbl_new,fullfile(cfg.output_dir, 'FTP_data_for_gg.csv'))



clear


%% MK-6240

cfg = config();   % the clear above empties the workspace

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

tbl_new = table();
tbl_new.roi = ["Putamen";"Caudate";"Pallidum";"Thalamus"];

 % ---- Build class (reference first) ----
    class = repmat("Aβ- CU", height(tbl), 1);
    class(tbl.dx == "CU"  & tbl.amyloid_status == 1) = "Aβ+ CU";
    class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
    class(tbl.dx == "AD"  & tbl.amyloid_status == 1) = "Aβ+ AD";
    class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

    catsDesired = ["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x = categorical(class, catsDesired);   % A- CU is baseline by order

    tbl.class = x;


    formula = 'suvr_putamen_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(1,1) = coefs.Estimate(4);
    q(1,2) = coefs.Estimate(5);
    q(1,3) = coefs.Estimate(6);
    q(1,4) = coefs.Estimate(7);


    formula = 'suvr_caudate_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(2,1) = coefs.Estimate(4);
    q(2,2) = coefs.Estimate(5);
    q(2,3) = coefs.Estimate(6);
    q(2,4) = coefs.Estimate(7);



    formula = 'suvr_pallidum_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(3,1) = coefs.Estimate(4);
    q(3,2) = coefs.Estimate(5);
    q(3,3) = coefs.Estimate(6);
    q(3,4) = coefs.Estimate(7);




    formula = 'suvr_thalamus_cereb ~ age + sex + class';
    mdl = fitlm(tbl, formula);
    coefs = mdl.Coefficients./mdl.RMSE;

    q(4,1) = coefs.Estimate(4);
    q(4,2) = coefs.Estimate(5);
    q(4,3) = coefs.Estimate(6);
    q(4,4) = coefs.Estimate(7);



    tbl_new.A_pos_CU = q(:,1);
    tbl_new.A_pos_MCI = q(:,2);
    tbl_new.A_pos_AD = q(:,3);
    tbl_new.A_neg_CI = q(:,4);



    writetable(tbl_new,fullfile(cfg.output_dir, 'MK_data_for_gg.csv'))
