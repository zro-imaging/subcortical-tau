% FIG4B_LONGITUDINAL_LME  Change from baseline in subcortical SUVR by PET-based Braak stage.
%
% Paper:    Figure 4, panel B (cfg.use_pvc = true: Supplementary Figure 9B)
% Reads:    <cfg.tables_dir>/longitudinal_data_FTP.mat,
%           <cfg.tables_dir>/longitudinal_data_MK.mat   (both load a table named tab)
%           The MK-6240 longitudinal table holds the TANGO trial data (Cohort 2);
%           the flortaucipir table is Cohort 1.
% Writes:   putamen_p_values.csv, caudate_p_values.csv, pallidum_p_values.csv,
%           thalamus_p_values.csv in cfg.output_dir; draws the whole
%           4x4 Figure 4 grid (it calls fig4a_baseline_vs_change at the end)
% Requires: Statistics and Machine Learning Toolbox; boundedline (File Exchange)
%
% Linear mixed-effects models of change from baseline in regional SUVR on
% PET-based Braak stage, adjusted for baseline regional SUVR. The two cohorts
% differ in design, so time is continuous for the flortaucipir cohort and
% categorical (two post-baseline visits) for the MK-6240 cohort. For the
% MK-6240 cohort the stage contrasts against Braak 0 are tested with coefTest
% and written to the *_p_values.csv files, and significant ones are starred.

cfg = config();


%% Cohort 1 ([18F]flortaucipir) - putamen
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

mm_age = mean(tbl.age(tbl.t == 0));
mm_bl = mean(tbl.bl_suvr_putamen_cereb(tbl.t == 0));

tbl(tbl.t == 0,:) = [];

formula = 'cfb_putamen_cereb ~ -1 + t:(braak_stage + bl_suvr_putamen_cereb)+t+(t-1|ID)';

mdl = fitlme(tbl,formula)

% Compute prediction 

idd = tbl.ID(1);

tbl = table();

time_aux = (0:0.1:5)';

tbl.ID = repmat(idd,size(time_aux));
tbl.t = time_aux;
tbl.age = repmat(mm_age,size(time_aux));
tbl.sex = repmat("M",size(time_aux));
tbl.dx = repmat("MCI",size(time_aux));
tbl.bl_suvr_putamen_cereb = repmat(mm_bl,size(time_aux));

tbl.braak_stage = repmat("Braak 0",size(time_aux));
tbl.cfb_putamen_suvr =  repmat(0,size(time_aux));

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak I-II",size(time_aux));
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak III-IV",size(time_aux));
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak V-VI",size(time_aux));
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,3)

h = boundedline(time_aux,y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

hold on

h = boundedline(time_aux,y(:,2),[y(:,2)-yCI(:,2,2) yCI(:,1,2)-y(:,2)],'alpha','cmap', [0.85 0.33 0.10]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,3),[y(:,3)-yCI(:,2,3) yCI(:,1,3)-y(:,3)],'alpha','cmap', [0.47 0.67 0.19]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,4),[y(:,4)-yCI(:,2,4) yCI(:,1,4)-y(:,4)],'alpha','cmap', [0.77 0.31 0.78]);
h.LineWidth=1;

g = gca;
objs = g.Children;

objs(2).HandleVisibility="off";
objs(4).HandleVisibility="off";
objs(6).HandleVisibility="off";
objs(8).HandleVisibility="off";

legend("PET-based Braak 0","PET-based Braak I-II","PET-based Braak III-IV","PET-based Braak V-VI","Location","northwest",'NumColumns', 2)

ylabel("Change from baseline in Putamen SUVR",'FontSize', 10)

xlabel('Time from baseline, y','FontSize', 10)

title('Cohort 1: [^{18}F]flortaucipir','FontSize',12)

box on

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 2 ([18F]MK-6240) - putamen
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% Time is a categorical predictor here; the label order sets the factor
% levels that the contrast vectors C further down index.
mm_age = mean(tbl.age(tbl.t == "SCREENING"));
mm_bl = mean(tbl.bl_suvr_putamen_cereb(tbl.t == "SCREENING"));

tbl(tbl.t == "SCREENING",:) = [];

formula = 'cfb_putamen_cereb ~ t*(braak_stage + bl_suvr_putamen_cereb)+(1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

tbl(3:end,:) = [];

tbl.ID = [tbl.ID(1);tbl.ID(1)];
tbl.t = ["WEEK_052"; "WEEK_078"];
tbl.age = [mean(tbl.age);mean(tbl.age)];
tbl.sex = ["M";"M"];
tbl.dx = ["MCI";"MCI"];
tbl.bl_suvr_putamen_cereb = repmat(mm_bl,size(tbl.ID));

tbl.braak_stage = ["Braak 0";"Braak 0"];
tbl.cfb_putamen_cereb = [0;0];

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak I-II";"Braak I-II"];
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak III-IV";"Braak III-IV"];
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak V-VI";"Braak V-VI"];
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,4)

vv = [56/255 87/255 98/255; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.77 0.31 0.78];

dodgeOffsets = [-3 -1 1 3];  % Wider horizontal offsets to reduce overlap among Braak-stage points

for i = 1:size(y,2)

    v = [52 78]' + dodgeOffsets(i);

    err = yCI(:,:,i);

    yy = y(:,i);

    h=errorbar(v,yy,yy(:,1)-err(:,1),err(:,2)-yy(:,1),'o')

    h.MarkerFaceColor = 'auto';

    h.HandleVisibility = 'off';

    h.Color = vv(i,:);

    lineColor = h.Color;

    hold on

    v = [0; [52 78]' + dodgeOffsets(i)];

    yy = [0;yy];

    plot(v, yy, '-', 'Color', lineColor)

end

xlim([-5 86])

xticks([0 52 78])
xticklabels(["Baseline" "Week 52" "Week 78"])

ylabel("Change from baseline in Putamen SUVR",'FontSize', 10)

title('Cohort 2: [^{18}F]MK-6240','FontSize',12)

% Run stats testing
tbl = tab;
tbl(tbl.braak_stage == "",:) = [];
tbl.braak_stage = categorical(tbl.braak_stage, ["Braak 0","Braak I-II","Braak III-IV","Braak V-VI"],'Ordinal', true);
tbl(tbl.t == "SCREENING",:) = [];
formula = 'cfb_putamen_cereb ~ t*(braak_stage + bl_suvr_putamen_cereb)+(1|ID) ';
mdl = fitlme(tbl,formula)

beta = fixedEffects(mdl);            % fixed-effect estimates
V    = mdl.CoefficientCovariance;    % covariance of fixed effects

% Braak I-II, week 52

C = [0 1 0 0 0 0 0 0 0 0];   
[p(1,1),F,df1,df2] = coefTest(mdl, C);

    % Estimate (magnitude)
    theta(1,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(1,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak I-II, week 78

C = [0 1 0 0 0 0 1 0 0 0];   
[p(2,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(2,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(2,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 52

C = [0 0 1 0 0 0 0 0 0 0];   % group difference at time_2
[p(3,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(3,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(3,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 78

C = [0 0 1 0 0 0 0 1 0 0];   % group difference at time_2
[p(4,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(4,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(4,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 52

C = [0 0 0 1 0 0 0 0 0 0];   
[p(5,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(5,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(5,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 78

C = [0 0 0 1 0 0 0 0 1 0];   
[p(6,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(6,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(6,:)  = [q - tcrit*SE, q + tcrit*SE];

names(1,1) = "Braak I-II week 52";
names(2,1) = "Braak I-II week 78";
names(3,1) = "Braak III-IV week 52";
names(4,1) = "Braak III-IV week 78";
names(5,1) = "Braak V-VI week 52";
names(6,1) = "Braak V-VI week 78";

tbl = table();
tbl.name = names;
tbl.p_value = p;
tbl.magnitude = theta;
tbl.CI_95_low = CI95(:,1);
tbl.CI_95_up = CI95(:,2);

writetable(tbl, fullfile(cfg.output_dir, 'putamen_p_values.csv'))

% Add asterisks for Braak-stage comparisons vs Braak 0 with p < 0.05
% p order: I-II wk52, I-II wk78, III-IV wk52, III-IV wk78, V-VI wk52, V-VI wk78
pMat = nan(2,4);
pMat(1,2:4) = [p(1) p(3) p(5)];
pMat(2,2:4) = [p(2) p(4) p(6)];
add_sig_asterisks(y,yCI,pMat,dodgeOffsets);

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 1 ([18F]flortaucipir) - caudate
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

mm_age = mean(tbl.age(tbl.t == 0));
mm_bl = mean(tbl.bl_suvr_caudate_cereb(tbl.t == 0));

tbl(tbl.t == 0,:) = [];

formula = 'cfb_caudate_cereb ~ -1 + t:(braak_stage + bl_suvr_caudate_cereb)+t+(t-1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

idd = tbl.ID(1);

tbl = table();

time_aux = (0:0.1:5)';

tbl.ID = repmat(idd,size(time_aux));
tbl.t = time_aux;
tbl.age = repmat(mm_age,size(time_aux));
tbl.sex = repmat("M",size(time_aux));
tbl.dx = repmat("MCI",size(time_aux));
tbl.bl_suvr_caudate_cereb = repmat(mm_bl,size(time_aux));

tbl.braak_stage = repmat("Braak 0",size(time_aux));
tbl.cfb_caudate_suvr =  repmat(0,size(time_aux));

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak I-II",size(time_aux));
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak III-IV",size(time_aux));
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak V-VI",size(time_aux));
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,7)

h = boundedline(time_aux,y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

hold on

h = boundedline(time_aux,y(:,2),[y(:,2)-yCI(:,2,2) yCI(:,1,2)-y(:,2)],'alpha','cmap', [0.85 0.33 0.10]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,3),[y(:,3)-yCI(:,2,3) yCI(:,1,3)-y(:,3)],'alpha','cmap', [0.47 0.67 0.19]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,4),[y(:,4)-yCI(:,2,4) yCI(:,1,4)-y(:,4)],'alpha','cmap', [0.77 0.31 0.78]);
h.LineWidth=1;

g = gca;
objs = g.Children;

objs(2).HandleVisibility="off";
objs(4).HandleVisibility="off";
objs(6).HandleVisibility="off";
objs(8).HandleVisibility="off";

ylabel("Change from baseline in Caudate SUVR",'FontSize', 10)

xlabel('Time from baseline, y','FontSize', 10)

box on

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 2 ([18F]MK-6240) - caudate
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% Time is a categorical predictor here; the label order sets the factor
% levels that the contrast vectors C further down index.
mm_age = mean(tbl.age(tbl.t == "SCREENING"));
mm_bl = mean(tbl.bl_suvr_caudate_cereb(tbl.t == "SCREENING"));

tbl(tbl.t == "SCREENING",:) = [];

formula = 'cfb_caudate_cereb ~ t*(braak_stage + bl_suvr_caudate_cereb)+(1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

tbl(3:end,:) = [];

tbl.ID = [tbl.ID(1);tbl.ID(1)];
tbl.t = ["WEEK_052"; "WEEK_078"];
tbl.age = [mean(tbl.age);mean(tbl.age)];
tbl.sex = ["M";"M"];
tbl.dx = ["MCI";"MCI"];
tbl.bl_suvr_caudate_cereb = repmat(mm_bl,size(tbl.ID));

tbl.braak_stage = ["Braak 0";"Braak 0"];
tbl.cfb_caudate_cereb = [0;0];

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak I-II";"Braak I-II"];
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak III-IV";"Braak III-IV"];
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak V-VI";"Braak V-VI"];
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,8)

vv = [56/255 87/255 98/255; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.77 0.31 0.78];

dodgeOffsets = [-3 -1 1 3];  % Wider horizontal offsets to reduce overlap among Braak-stage points

for i = 1:size(y,2)

    v = [52 78]' + dodgeOffsets(i);

    err = yCI(:,:,i);

    yy = y(:,i);

    h=errorbar(v,yy,yy(:,1)-err(:,1),err(:,2)-yy(:,1),'o')

    h.MarkerFaceColor = 'auto';

    h.HandleVisibility = 'off';

     h.Color = vv(i,:);

    lineColor = h.Color;

    hold on

    v = [0; [52 78]' + dodgeOffsets(i)];

    yy = [0;yy];

    plot(v, yy, '-', 'Color', lineColor)

end

xlim([-5 86])

xticks([0 52 78])
xticklabels(["Baseline" "Week 52" "Week 78"])

ylabel("Change from baseline in Caudate SUVR",'FontSize', 10)

% Run stats testing
tbl = tab;
tbl(tbl.braak_stage == "",:) = [];
tbl.braak_stage = categorical(tbl.braak_stage, ["Braak 0","Braak I-II","Braak III-IV","Braak V-VI"],'Ordinal', true);
tbl(tbl.t == "SCREENING",:) = [];
formula = 'cfb_caudate_cereb ~ t*(braak_stage + bl_suvr_caudate_cereb)+(1|ID) ';
mdl = fitlme(tbl,formula)

beta = fixedEffects(mdl);            % fixed-effect estimates
V    = mdl.CoefficientCovariance;    % covariance of fixed effects

% Braak I-II, week 52

C = [0 1 0 0 0 0 0 0 0 0];   
[p(1,1),F,df1,df2] = coefTest(mdl, C);

    % Estimate (magnitude)
    theta(1,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(1,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak I-II, week 78

C = [0 1 0 0 0 0 1 0 0 0];   
[p(2,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(2,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(2,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 52

C = [0 0 1 0 0 0 0 0 0 0];   % group difference at time_2
[p(3,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(3,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(3,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 78

C = [0 0 1 0 0 0 0 1 0 0];   % group difference at time_2
[p(4,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(4,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(4,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 52

C = [0 0 0 1 0 0 0 0 0 0];   
[p(5,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(5,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(5,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 78

C = [0 0 0 1 0 0 0 0 1 0];   
[p(6,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(6,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(6,:)  = [q - tcrit*SE, q + tcrit*SE];

names(1,1) = "Braak I-II week 52";
names(2,1) = "Braak I-II week 78";
names(3,1) = "Braak III-IV week 52";
names(4,1) = "Braak III-IV week 78";
names(5,1) = "Braak V-VI week 52";
names(6,1) = "Braak V-VI week 78";

tbl = table();
tbl.name = names;
tbl.p_value = p;
tbl.magnitude = theta;
tbl.CI_95_low = CI95(:,1);
tbl.CI_95_up = CI95(:,2);

writetable(tbl, fullfile(cfg.output_dir, 'caudate_p_values.csv'))

% Add asterisks for Braak-stage comparisons vs Braak 0 with p < 0.05
% p order: I-II wk52, I-II wk78, III-IV wk52, III-IV wk78, V-VI wk52, V-VI wk78
pMat = nan(2,4);
pMat(1,2:4) = [p(1) p(3) p(5)];
pMat(2,2:4) = [p(2) p(4) p(6)];
add_sig_asterisks(y,yCI,pMat,dodgeOffsets);

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 1 ([18F]flortaucipir) - pallidum
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

mm_age = mean(tbl.age(tbl.t == 0));
mm_bl = mean(tbl.bl_suvr_pallidum_cereb(tbl.t == 0));

tbl(tbl.t == 0,:) = [];

formula = 'cfb_pallidum_cereb ~ -1 + t:(braak_stage + bl_suvr_pallidum_cereb)+t+(t-1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

idd = tbl.ID(1);

tbl = table();

time_aux = (0:0.1:5)';

tbl.ID = repmat(idd,size(time_aux));
tbl.t = time_aux;
tbl.age = repmat(mm_age,size(time_aux));
tbl.sex = repmat("M",size(time_aux));
tbl.dx = repmat("MCI",size(time_aux));
tbl.bl_suvr_pallidum_cereb = repmat(mm_bl,size(time_aux));

tbl.braak_stage = repmat("Braak 0",size(time_aux));
tbl.cfb_pallidum_suvr =  repmat(0,size(time_aux));

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak I-II",size(time_aux));
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak III-IV",size(time_aux));
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak V-VI",size(time_aux));
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,11)

h = boundedline(time_aux,y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

hold on

h = boundedline(time_aux,y(:,2),[y(:,2)-yCI(:,2,2) yCI(:,1,2)-y(:,2)],'alpha','cmap', [0.85 0.33 0.10]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,3),[y(:,3)-yCI(:,2,3) yCI(:,1,3)-y(:,3)],'alpha','cmap', [0.47 0.67 0.19]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,4),[y(:,4)-yCI(:,2,4) yCI(:,1,4)-y(:,4)],'alpha','cmap', [0.77 0.31 0.78]);
h.LineWidth=1;

g = gca;
objs = g.Children;

objs(2).HandleVisibility="off";
objs(4).HandleVisibility="off";
objs(6).HandleVisibility="off";
objs(8).HandleVisibility="off";

ylabel("Change from baseline in Pallidum SUVR",'FontSize', 10)

xlabel('Time from baseline, y','FontSize', 10)

box on

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 2 ([18F]MK-6240) - pallidum
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% Time is a categorical predictor here; the label order sets the factor
% levels that the contrast vectors C further down index.
mm_age = mean(tbl.age(tbl.t == "SCREENING"));
mm_bl = mean(tbl.bl_suvr_pallidum_cereb(tbl.t == "SCREENING"));

tbl(tbl.t == "SCREENING",:) = [];

formula = 'cfb_pallidum_cereb ~ t*(braak_stage + bl_suvr_pallidum_cereb)+(1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

tbl(3:end,:) = [];

tbl.ID = [tbl.ID(1);tbl.ID(1)];
tbl.t = ["WEEK_052"; "WEEK_078"];
tbl.age = [mean(tbl.age);mean(tbl.age)];
tbl.sex = ["M";"M"];
tbl.dx = ["MCI";"MCI"];
tbl.bl_suvr_pallidum_cereb = repmat(mm_bl,size(tbl.ID));

tbl.braak_stage = ["Braak 0";"Braak 0"];
tbl.cfb_pallidum_cereb = [0;0];

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak I-II";"Braak I-II"];
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak III-IV";"Braak III-IV"];
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak V-VI";"Braak V-VI"];
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,12)

vv = [56/255 87/255 98/255; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.77 0.31 0.78];

dodgeOffsets = [-3 -1 1 3];  % Wider horizontal offsets to reduce overlap among Braak-stage points

for i = 1:size(y,2)

    v = [52 78]' + dodgeOffsets(i);

    err = yCI(:,:,i);

    yy = y(:,i);

    h=errorbar(v,yy,yy(:,1)-err(:,1),err(:,2)-yy(:,1),'o')

    h.MarkerFaceColor = 'auto';

    h.HandleVisibility = 'off';

     h.Color = vv(i,:);

    lineColor = h.Color;

    hold on

    v = [0; [52 78]' + dodgeOffsets(i)];

    yy = [0;yy];

    plot(v, yy, '-', 'Color', lineColor)

end

xlim([-5 86])

xticks([0 52 78])
xticklabels(["Baseline" "Week 52" "Week 78"])

ylabel("Change from baseline in Pallidum SUVR",'FontSize', 10)

% Run stats testing
tbl = tab;
tbl(tbl.braak_stage == "",:) = [];
tbl.braak_stage = categorical(tbl.braak_stage, ["Braak 0","Braak I-II","Braak III-IV","Braak V-VI"],'Ordinal', true);
tbl(tbl.t == "SCREENING",:) = [];
formula = 'cfb_pallidum_cereb ~ t*(braak_stage + bl_suvr_pallidum_cereb)+(1|ID) ';
mdl = fitlme(tbl,formula)

beta = fixedEffects(mdl);            % fixed-effect estimates
V    = mdl.CoefficientCovariance;    % covariance of fixed effects

% Braak I-II, week 52

C = [0 1 0 0 0 0 0 0 0 0];   
[p(1,1),F,df1,df2] = coefTest(mdl, C);

    % Estimate (magnitude)
    theta(1,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(1,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak I-II, week 78

C = [0 1 0 0 0 0 1 0 0 0];   
[p(2,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(2,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(2,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 52

C = [0 0 1 0 0 0 0 0 0 0];   % group difference at time_2
[p(3,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(3,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(3,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 78

C = [0 0 1 0 0 0 0 1 0 0];   % group difference at time_2
[p(4,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(4,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(4,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 52

C = [0 0 0 1 0 0 0 0 0 0];   
[p(5,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(5,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(5,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 78

C = [0 0 0 1 0 0 0 0 1 0];   
[p(6,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(6,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(6,:)  = [q - tcrit*SE, q + tcrit*SE];

names(1,1) = "Braak I-II week 52";
names(2,1) = "Braak I-II week 78";
names(3,1) = "Braak III-IV week 52";
names(4,1) = "Braak III-IV week 78";
names(5,1) = "Braak V-VI week 52";
names(6,1) = "Braak V-VI week 78";

tbl = table();
tbl.name = names;
tbl.p_value = p;
tbl.magnitude = theta;
tbl.CI_95_low = CI95(:,1);
tbl.CI_95_up = CI95(:,2);

writetable(tbl, fullfile(cfg.output_dir, 'pallidum_p_values.csv'))

% Add asterisks for Braak-stage comparisons vs Braak 0 with p < 0.05
% p order: I-II wk52, I-II wk78, III-IV wk52, III-IV wk78, V-VI wk52, V-VI wk78
pMat = nan(2,4);
pMat(1,2:4) = [p(1) p(3) p(5)];
pMat(2,2:4) = [p(2) p(4) p(6)];
add_sig_asterisks(y,yCI,pMat,dodgeOffsets);

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 1 ([18F]flortaucipir) - thalamus
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

mm_age = mean(tbl.age(tbl.t == 0));
mm_bl = mean(tbl.bl_suvr_thalamus_cereb(tbl.t == 0));

tbl(tbl.t == 0,:) = [];

formula = 'cfb_thalamus_cereb ~ -1 + t:(braak_stage + bl_suvr_thalamus_cereb)+t+(t-1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

idd = tbl.ID(1);

tbl = table();

time_aux = (0:0.1:5)';

tbl.ID = repmat(idd,size(time_aux));
tbl.t = time_aux;
tbl.age = repmat(mm_age,size(time_aux));
tbl.sex = repmat("M",size(time_aux));
tbl.dx = repmat("MCI",size(time_aux));
tbl.bl_suvr_thalamus_cereb = repmat(mm_bl,size(time_aux));

tbl.braak_stage = repmat("Braak 0",size(time_aux));
tbl.cfb_thalamus_suvr =  repmat(0,size(time_aux));

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak I-II",size(time_aux));
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak III-IV",size(time_aux));
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = repmat("Braak V-VI",size(time_aux));
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,15)

h = boundedline(time_aux,y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

hold on

h = boundedline(time_aux,y(:,2),[y(:,2)-yCI(:,2,2) yCI(:,1,2)-y(:,2)],'alpha','cmap', [0.85 0.33 0.10]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,3),[y(:,3)-yCI(:,2,3) yCI(:,1,3)-y(:,3)],'alpha','cmap', [0.47 0.67 0.19]);
h.LineWidth=1;

h = boundedline(time_aux,y(:,4),[y(:,4)-yCI(:,2,4) yCI(:,1,4)-y(:,4)],'alpha','cmap', [0.77 0.31 0.78]);
h.LineWidth=1;

g = gca;
objs = g.Children;

objs(2).HandleVisibility="off";
objs(4).HandleVisibility="off";
objs(6).HandleVisibility="off";
objs(8).HandleVisibility="off";

ylabel("Change from baseline in Thalamus SUVR",'FontSize', 10)

xlabel('Time from baseline, y','FontSize', 10)

box on

set(gca,'LineWidth',1)

clearvars -except mdl tbl cfg

%% Cohort 2 ([18F]MK-6240) - thalamus
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;

tbl(tbl.braak_stage == "",:) = [];

% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% Time is a categorical predictor here; the label order sets the factor
% levels that the contrast vectors C further down index.
mm_age = mean(tbl.age(tbl.t == "SCREENING"));
mm_bl = mean(tbl.bl_suvr_thalamus_cereb(tbl.t == "SCREENING"));

tbl(tbl.t == "SCREENING",:) = [];

formula = 'cfb_thalamus_cereb ~ t*(braak_stage + bl_suvr_thalamus_cereb)+(1|ID) ';

mdl = fitlme(tbl,formula)

% Compute prediction 

tbl(3:end,:) = [];

tbl.ID = [tbl.ID(1);tbl.ID(1)];
tbl.t = ["WEEK_052"; "WEEK_078"];
tbl.age = [mean(tbl.age);mean(tbl.age)];
tbl.sex = ["M";"M"];
tbl.dx = ["MCI";"MCI"];
tbl.bl_suvr_thalamus_cereb = repmat(mm_bl,size(tbl.ID));

tbl.braak_stage = ["Braak 0";"Braak 0"];
tbl.cfb_thalamus_cereb = [0;0];

[y(:,1),yCI(:,:,1)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak I-II";"Braak I-II"];
[y(:,2),yCI(:,:,2)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak III-IV";"Braak III-IV"];
[y(:,3),yCI(:,:,3)] = predict(mdl,tbl,'Conditional', false);

tbl.braak_stage = ["Braak V-VI";"Braak V-VI"];
[y(:,4),yCI(:,:,4)] = predict(mdl,tbl,'Conditional', false);

subplot(4,4,16)

vv = [56/255 87/255 98/255; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.77 0.31 0.78];

dodgeOffsets = [-3 -1 1 3];  % Wider horizontal offsets to reduce overlap among Braak-stage points

for i = 1:size(y,2)

    v = [52 78]' + dodgeOffsets(i);

    err = yCI(:,:,i);

    yy = y(:,i);

    h=errorbar(v,yy,yy(:,1)-err(:,1),err(:,2)-yy(:,1),'o')

    h.MarkerFaceColor = 'auto';

    h.HandleVisibility = 'off';

     h.Color = vv(i,:);

    lineColor = h.Color;

    hold on

    v = [0; [52 78]' + dodgeOffsets(i)];

    yy = [0;yy];

    plot(v, yy, '-', 'Color', lineColor)

end

xlim([-5 86])

xticks([0 52 78])
xticklabels(["Baseline" "Week 52" "Week 78"])

ylabel("Change from baseline in Thalamus SUVR",'FontSize', 10)

% Run stats testing
tbl = tab;
tbl(tbl.braak_stage == "",:) = [];
tbl.braak_stage = categorical(tbl.braak_stage, ["Braak 0","Braak I-II","Braak III-IV","Braak V-VI"],'Ordinal', true);
tbl(tbl.t == "SCREENING",:) = [];
formula = 'cfb_thalamus_cereb ~ t*(braak_stage + bl_suvr_thalamus_cereb)+(1|ID) ';
mdl = fitlme(tbl,formula)

beta = fixedEffects(mdl);            % fixed-effect estimates
V    = mdl.CoefficientCovariance;    % covariance of fixed effects

% Braak I-II, week 52

C = [0 1 0 0 0 0 0 0 0 0];   
[p(1,1),F,df1,df2] = coefTest(mdl, C);

    % Estimate (magnitude)
    theta(1,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(1,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak I-II, week 78

C = [0 1 0 0 0 0 1 0 0 0];   
[p(2,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(2,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(2,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 52

C = [0 0 1 0 0 0 0 0 0 0];   % group difference at time_2
[p(3,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(3,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(3,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak III-IV, week 78

C = [0 0 1 0 0 0 0 1 0 0];   % group difference at time_2
[p(4,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(4,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(4,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 52

C = [0 0 0 1 0 0 0 0 0 0];   
[p(5,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(5,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(5,:)  = [q - tcrit*SE, q + tcrit*SE];

% Braak V-VI, week 78

C = [0 0 0 1 0 0 0 0 1 0];   
[p(6,1),F,df1,df2] = coefTest(mdl, C);

 % Estimate (magnitude)
    theta(6,1) = C * beta;

    q = C * beta;
    
    % Standard error
    SE = sqrt(C * V * C');
    
    % 95% CI
    tcrit = tinv(0.975, df2);
    CI95(6,:)  = [q - tcrit*SE, q + tcrit*SE];

names(1,1) = "Braak I-II week 52";
names(2,1) = "Braak I-II week 78";
names(3,1) = "Braak III-IV week 52";
names(4,1) = "Braak III-IV week 78";
names(5,1) = "Braak V-VI week 52";
names(6,1) = "Braak V-VI week 78";

tbl = table();
tbl.name = names;
tbl.p_value = p;
tbl.magnitude = theta;
tbl.CI_95_low = CI95(:,1);
tbl.CI_95_up = CI95(:,2);

writetable(tbl, fullfile(cfg.output_dir, 'thalamus_p_values.csv'))

% Add asterisks for Braak-stage comparisons vs Braak 0 with p < 0.05
% p order: I-II wk52, I-II wk78, III-IV wk52, III-IV wk78, V-VI wk52, V-VI wk78
pMat = nan(2,4);
pMat(1,2:4) = [p(1) p(3) p(5)];
pMat(2,2:4) = [p(2) p(4) p(6)];
add_sig_asterisks(y,yCI,pMat,dodgeOffsets);

%% Panel A (columns 1-2 of the same 4x4 grid)
fig4a_baseline_vs_change

function add_sig_asterisks(y,yCI,pMat,dodgeOffsets)
%ADD_SIG_ASTERISKS Adds one asterisk above points with p < 0.05.
%   pMat is 2 x 4: rows = Week 52 and Week 78; columns = Braak stages
%   [0, I-II, III-IV, V-VI]. Braak 0 entries should be NaN.

    ax = gca;
    xBase = [52 78];

    yl = ylim(ax);
    yRange = diff(yl);
    if yRange == 0
        yRange = 1;
    end

    maxStarY = yl(2);

    for tt = 1:2
        for bb = 1:4
            if ~isnan(pMat(tt,bb)) && pMat(tt,bb) < 0.05
                xStar = xBase(tt) + dodgeOffsets(bb);
                yTop = max([y(tt,bb), yCI(tt,1,bb), yCI(tt,2,bb)]);
                yStar = yTop + 0.06*yRange;

                text(ax,xStar,yStar,'*', ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','bottom', ...
                    'FontSize',14, ...
                    'FontWeight','bold', ...
                    'Color','k');

                maxStarY = max(maxStarY,yStar);
            end
        end
    end

    if maxStarY >= yl(2)
        ylim(ax,[yl(1), maxStarY + 0.06*yRange]);
    end
end
