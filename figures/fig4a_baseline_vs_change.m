% FIG4A_BASELINE_VS_CHANGE  Baseline cortical tau versus annualised subcortical change.
%
% Paper:    Figure 4, panel A (cfg.use_pvc = true: Supplementary Figure 9A)
% Reads:    <cfg.tables_dir>/longitudinal_data_FTP.mat,
%           <cfg.tables_dir>/longitudinal_data_MK.mat   (both load a table named tab)
%           The MK-6240 longitudinal table holds the TANGO trial data (Cohort 2);
%           the flortaucipir table is Cohort 1.
% Writes:   nothing (draws columns 1-2 of the 4x4 Figure 4 grid)
% Requires: Statistics and Machine Learning Toolbox; boundedline (File Exchange)
%
% For each subcortical ROI and each cohort, a linear mixed model with a random
% intercept and slope per participant (biomk ~ t + (t|ID)) gives a
% participant-specific annualised rate of change. That rate is then regressed
% on baseline CenTauR SUVR with a restricted cubic spline (4 knots at the 20th,
% 40th, 60th and 80th percentiles), and summarised with a Spearman correlation.
%
% Run fig4b_longitudinal_lme to draw the complete figure; it calls this script.

cfg = config();


%% Cohort 1 ([18F]flortaucipir) - putamen
subplot(4,4,1)
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_putamen_cereb;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Putamen SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

title('Cohort 1: [^{18}F]flortaucipir','FontSize',12)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir) - caudate
subplot(4,4,5)
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_caudate_cereb;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Caudate SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir) - pallidum
subplot(4,4,9)
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_pallidum_cereb;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Pallidum SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\it p} = %.3f',pval);
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir) - thalamus
subplot(4,4,13)
load(fullfile(cfg.tables_dir, 'longitudinal_data_FTP.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_thalamus_cereb;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Thalamus SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240) - putamen
subplot(4,4,2)
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_putamen_cereb;
% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% They are recoded here as time in years since baseline.
t = zeros(height(tbl),1);

t(tbl.t == "WEEK_052") = 1;
t(tbl.t == "WEEK_078") = 1.5;

tbl.t = t;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Putamen SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

title('Cohort 2: [^{18}F]MK-6240','FontSize',12)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240) - caudate
subplot(4,4,6)
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_caudate_cereb;
% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% They are recoded here as time in years since baseline.
t = zeros(height(tbl),1);

t(tbl.t == "WEEK_052") = 1;
t(tbl.t == "WEEK_078") = 1.5;

tbl.t = t;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Caudate SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240) - pallidum
subplot(4,4,10)
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_pallidum_cereb;
% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% They are recoded here as time in years since baseline.
t = zeros(height(tbl),1);

t(tbl.t == "WEEK_052") = 1;
t(tbl.t == "WEEK_078") = 1.5;

tbl.t = t;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Pallidum SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240) - thalamus
subplot(4,4,14)
load(fullfile(cfg.tables_dir, 'longitudinal_data_MK.mat'))   % loads tab
tbl = tab;
tbl.biomk = tbl.suvr_thalamus_cereb;
% Visit labels as stored in the MK-6240 longitudinal table (Cohort 2, TANGO):
% SCREENING = baseline, WEEK_052/WEEK_078 = follow-ups.
% They are recoded here as time in years since baseline.
t = zeros(height(tbl),1);

t(tbl.t == "WEEK_052") = 1;
t(tbl.t == "WEEK_078") = 1.5;

tbl.t = t;

% Run mixed model to estimate slopes

% Fit model
lme = fitlme(tbl, 'biomk ~ t + (t|ID)');

% Fixed slope
beta = fixedEffects(lme);
fixed_slope = beta(strcmp(lme.CoefficientNames, 't'));

% Random effects
[re, ~, stats] = randomEffects(lme);

% Find which random effects correspond to the slope for t
isSlope = strcmp(stats.Name, 't');

% Subject IDs
subjects = stats.Level(isSlope);

% Random slope deviations
rand_slope = re(isSlope);

% Subject-specific slopes
subject_slope = fixed_slope + rand_slope;

% Store in table
slopeTbl = table(subjects, rand_slope, subject_slope, ...
    'VariableNames', {'ID','RandomSlopeDeviation','SubjectSpecificSlope'});

disp(slopeTbl)

tbl = tbl(tbl.t == 0,:);

for i = 1:height(tbl)

    outcome(i,1) = slopeTbl.SubjectSpecificSlope(slopeTbl.ID == tbl.ID(i));

end

tbl.outcome = outcome;

scatter(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.8 0.8 0.8], ...
    'MarkerEdgeColor',[0.5 0.5 0.5], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.bl_suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.bl_suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.bl_suvr_CenTauR), max(tbl.bl_suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap', [56/255 87/255 98/255]);
h.LineWidth=1;

ylabel("Annual change in Thalamus SUVR",'FontSize', 10)

xlabel('Baseline SUVR in CenTauR ROI','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.bl_suvr_CenTauR, tbl.outcome, ...
    'Type','Spearman', ...
    'Rows','complete');

% Format p-value
if pval < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = strcat("{\it p} = ",string(round(pval,3)));
end

txt = sprintf('\\rho = %.2f, %s', rho, pstr);

% Add text box in southeast corner
text(0.95, 0.05, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','bottom', ...
    'HorizontalAlignment','right', ...
    'FontSize',9, ...
    'BackgroundColor','w', ...
    'EdgeColor',[0 0 0], ...
    'Margin',5);

set(gca,'LineWidth',1)

clearvars -except cfg
