% FIG5_SUVR_VS_VOLUME  Regional tau PET SUVR versus regional volume.
%
% Paper:    Figure 5 (cfg.use_pvc = true: Supplementary Figure 13)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox
%
% A 4x2 panel grid: Cohort 1 ([18F]flortaucipir) in the left column and
% Cohort 2 ([18F]MK-6240) in the right column, with putamen, caudate,
% pallidum and thalamus in the rows. Each panel regresses regional volume on
% the regional SUVR, adjusted for age and total intracranial volume, plus MRI
% field strength in Cohort 2, and draws the fitted line with its 95%
% confidence band at the mean age and TIV (and 3.0 T for Cohort 2). Points
% are coloured by PET-based Braak stage; insets report the SUVR coefficient
% and its p value.
%
% Cohort 1 panels are drawn first (left column), then Cohort 2 (right column).

cfg = config();

%% Cohort 1 ([18F]flortaucipir): putamen
subplot(4,2,1)

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

hold on
box on

formula = 'putamen_vol ~ suvr_putamen_cereb + age + TIV';
biomk = tbl.suvr_putamen_cereb;
outcome = tbl.putamen_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_putamen_cereb), max(tbl.suvr_putamen_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
    'VariableNames', {'suvr_putamen_cereb','age','braak_stage','TIV'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

legend([h1 h2 h3 h4], ...
    "PET-based Braak stage 0", ...
    "PET-based Braak stage I-II", ...
    "PET-based Braak stage III-IV", ...
    "PET-based Braak stage V-VI", ...
    "Location","northwest", ...
    "NumColumns",2)

xlabel("Putamen SUVR")
ylabel("Putamen volume, cm^3")
title('Cohort 1: [^{18}F]flortaucipir','FontSize',12)

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_putamen_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    ylim([3 14])
    xlim([0.7 2.5])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): caudate
subplot(4,2,3)

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

hold on
box on

formula = 'caudate_vol ~ suvr_caudate_cereb + age + TIV';
biomk = tbl.suvr_caudate_cereb;
outcome = tbl.caudate_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_caudate_cereb), max(tbl.suvr_caudate_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
    'VariableNames', {'suvr_caudate_cereb','age','braak_stage','TIV'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Caudate SUVR")
ylabel("Caudate volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_caudate_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    ylim([2.5 11])
    xlim([0.5 1.7])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): pallidum
subplot(4,2,5)

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

hold on
box on

formula = 'pallidum_vol ~ suvr_pallidum_cereb + age + TIV';
biomk = tbl.suvr_pallidum_cereb;
outcome = tbl.pallidum_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_pallidum_cereb), max(tbl.suvr_pallidum_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
    'VariableNames', {'suvr_pallidum_cereb','age','braak_stage','TIV'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Pallidum SUVR")
ylabel("Pallidum volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_pallidum_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    ylim([1.5 6])
    xlim([0.7 2.5])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): thalamus
subplot(4,2,7)

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

hold on
box on

formula = 'thalamus_vol ~ suvr_thalamus_cereb + age + TIV';
biomk = tbl.suvr_thalamus_cereb;
outcome = tbl.thalamus_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_thalamus_cereb), max(tbl.suvr_thalamus_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
    'VariableNames', {'suvr_thalamus_cereb','age','braak_stage','TIV'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Thalamus SUVR")
ylabel("Thalamus volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_thalamus_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    ylim([5 15])
    xlim([0.6 2.1])
end

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): putamen
subplot(4,2,2)

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

hold on
box on

formula = 'putamen_vol ~ suvr_putamen_cereb + age + TIV + MRI_field_strength';
biomk = tbl.suvr_putamen_cereb;
outcome = tbl.putamen_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_putamen_cereb), max(tbl.suvr_putamen_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
              repmat("Field Strength=3.0",numel(xfit),1),...
    'VariableNames', {'suvr_putamen_cereb','age','braak_stage','TIV','MRI_field_strength'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Putamen SUVR")
ylabel("Putamen volume, cm^3")
title('Cohort 2: [^{18}F]MK-6240','FontSize',12)

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_putamen_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.35 3.15])
    ylim([3 14])
end

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): caudate
subplot(4,2,4)

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

hold on
box on

formula = 'caudate_vol ~ suvr_caudate_cereb + age + TIV + MRI_field_strength';
biomk = tbl.suvr_caudate_cereb;
outcome = tbl.caudate_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_caudate_cereb), max(tbl.suvr_caudate_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
              repmat("Field Strength=3.0",numel(xfit),1),...
    'VariableNames', {'suvr_caudate_cereb','age','braak_stage','TIV','MRI_field_strength'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Caudate SUVR")
ylabel("Caudate volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_caudate_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.25 2.1])
    ylim([3 12])
end

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): pallidum
subplot(4,2,6)

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

hold on
box on

formula = 'pallidum_vol ~ suvr_pallidum_cereb + age + TIV + MRI_field_strength';
biomk = tbl.suvr_pallidum_cereb;
outcome = tbl.pallidum_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_pallidum_cereb), max(tbl.suvr_pallidum_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
              repmat("Field Strength=3.0",numel(xfit),1),...
    'VariableNames', {'suvr_pallidum_cereb','age','braak_stage','TIV','MRI_field_strength'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Pallidum SUVR")
ylabel("Pallidum volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_pallidum_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.3 2])
    ylim([2 6])
end

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): thalamus
subplot(4,2,8)

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

hold on
box on

formula = 'thalamus_vol ~ suvr_thalamus_cereb + age + TIV + MRI_field_strength';
biomk = tbl.suvr_thalamus_cereb;
outcome = tbl.thalamus_vol;

% Grid for SUVR
xfit = linspace(min(tbl.suvr_thalamus_cereb), max(tbl.suvr_thalamus_cereb), 200)';

% Reference covariate values
age0 = mean(tbl.age, 'omitnan');
icv0 = mean(tbl.TIV, 'omitnan');

% Choose reference sex level = first category
braak = repmat("Braak V-VI", numel(xfit), 1);

% Prediction table
Tpred = table(xfit, ...
              repmat(age0,numel(xfit),1), ...
              braak, ...
              repmat(icv0,numel(xfit),1), ...
              repmat("Field Strength=3.0",numel(xfit),1),...
    'VariableNames', {'suvr_thalamus_cereb','age','braak_stage','TIV','MRI_field_strength'});

mdl = fitglm(tbl,formula)

% Softer colors for points
c0 = [0.20 0.45 0.85];
c1 = [0.20 0.70 0.65];
c2 = [0.95 0.65 0.20];
c3 = [0.85 0.20 0.20];

% Braak 0
cond = tbl.braak_stage == "Braak 0";
h1 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c0,...
    'MarkerEdgeColor',c0*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak I-II
cond = tbl.braak_stage == "Braak I-II";
h2 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c1,...
    'MarkerEdgeColor',c1*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak III-IV
cond = tbl.braak_stage == "Braak III-IV";
h3 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c2,...
    'MarkerEdgeColor',c2*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Braak V-VI
cond = tbl.braak_stage == "Braak V-VI";
h4 = scatter(biomk(cond),outcome(cond),18,...
    'MarkerFaceColor',c3,...
    'MarkerEdgeColor',c3*0.6,...
    'MarkerFaceAlpha',0.45,...
    'MarkerEdgeAlpha',0.75,...
    'LineWidth',0.6);

% Predicted values + 95% CI
[yfit,yCI] = predict(mdl,Tpred);

lineColor = [0.15 0.15 0.15];   % dark gray
ciColor   = [0.55 0.55 0.55];   % lighter gray

% Confidence interval band
hCI = fill([xfit; flipud(xfit)], ...
           [yCI(:,1); flipud(yCI(:,2))], ...
           ciColor, ...
           'FaceAlpha',0.18, ...
           'EdgeColor','none');

% Regression line
hLine = plot(xfit,yfit,'-','Color',lineColor,'LineWidth',2);

% Send CI behind points
uistack(hCI,'bottom')

xlabel("Thalamus SUVR")
ylabel("Thalamus volume, cm^3")

% Extract coefficient and p-value
coefIdx = strcmp(mdl.CoefficientNames,'suvr_thalamus_cereb');

b = mdl.Coefficients.Estimate(coefIdx);
p = mdl.Coefficients.pValue(coefIdx);

% Format p-value
if p < 0.001
    pstr = '{\it p} < 0.001';
else
    pstr = sprintf('{\\it p} = %.3f',p);
end

% Format text with units
txt = sprintf('\\beta = %.3f cm^{3}/SUVR, %s', b, pstr);

% Add textbox in southwest corner
text(0.05,0.08,txt,...
    'Units','normalized',...
    'FontSize',8,...
    'BackgroundColor','white',...
    'EdgeColor',[0 0 0],...
    'Margin',3);

set(gca,'LineWidth',1)

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.3 1.4])
    ylim([5 14])
end

clearvars -except cfg
