% FIG1_CENTAUR_VS_SUBCORTICAL_SPLINES  Cortical tau burden versus subcortical SUVR.
%
% Paper:    Figure 1 (cfg.use_pvc = true: Supplementary Figure 5)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox; boundedline (File Exchange)
%
% A 4x2 panel grid: Cohort 1 ([18F]flortaucipir) in the left column and
% Cohort 2 ([18F]MK-6240) in the right column, with putamen, caudate,
% pallidum and thalamus in the rows. Each panel regresses regional SUVR on
% the CenTauR ROI SUVR using a restricted cubic spline with four knots
% (20th, 40th, 60th and 80th percentiles of the CenTauR SUVR) and draws the
% fitted line with its 95% confidence band. Insets report Spearman
% correlations between the CenTauR ROI SUVR and the regional SUVR.

cfg = config();

%% Cohort 1 ([18F]flortaucipir): putamen
subplot(4,2,1)
load(fullfile(cfg.tables_dir, 'table_FTP.mat'))
tbl.outcome = tbl.suvr_putamen_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Putamen SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

title('Cohort 1: [^{18}F]flortaucipir','FontSize',12)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.5 4.5])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): caudate
subplot(4,2,3)
load(fullfile(cfg.tables_dir, 'table_FTP.mat'))
tbl.outcome = tbl.suvr_caudate_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Caudate SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.5 4.5])
    ylim([0.25 2])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): pallidum
subplot(4,2,5)
load(fullfile(cfg.tables_dir, 'table_FTP.mat'))
tbl.outcome = tbl.suvr_pallidum_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Pallidum SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.5 4.5])
end

clearvars -except cfg

%% Cohort 1 ([18F]flortaucipir): thalamus
subplot(4,2,7)
load(fullfile(cfg.tables_dir, 'table_FTP.mat'))
tbl.outcome = tbl.suvr_thalamus_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Thalamus SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

% Axis limits chosen for the uncorrected data
if ~cfg.use_pvc
    xlim([0.5 4.5])
end

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): putamen
subplot(4,2,2)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))
tbl.outcome = tbl.suvr_putamen_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Putamen SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

title('Cohort 2: [^{18}F]MK-6240','FontSize',12)

clearvars -except cfg

%% Cohort 2 ([18F]MK-6240): caudate
subplot(4,2,4)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))
tbl.outcome = tbl.suvr_caudate_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Caudate SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

%% Cohort 2 ([18F]MK-6240): pallidum
subplot(4,2,6)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))
tbl.outcome = tbl.suvr_pallidum_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Pallidum SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

%% Cohort 2 ([18F]MK-6240): thalamus
subplot(4,2,8)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))
tbl.outcome = tbl.suvr_thalamus_cereb;

scatter(tbl.suvr_CenTauR, tbl.outcome, ...
    10, ...                          % small markers
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

knots = prctile(tbl.suvr_CenTauR,[20 40 60 80]);
X = create_rcs_variable(tbl.suvr_CenTauR,knots);

tbl.suvr_CenTauR_1 = X(:,1);
tbl.suvr_CenTauR_2 = X(:,2);
tbl.suvr_CenTauR_3 = X(:,3);

formula = 'outcome ~ suvr_CenTauR_1 + suvr_CenTauR_2 + suvr_CenTauR_3';

mdl = fitlm(tbl,formula)

xfit = linspace(min(tbl.suvr_CenTauR), max(tbl.suvr_CenTauR), 200)';
xfit = create_rcs_variable(xfit,knots);

% Prediction table
Tpred = table(xfit(:,1),xfit(:,2),xfit(:,3),repmat(tbl.ID(1),length(xfit),1),'VariableNames', {'suvr_CenTauR_1','suvr_CenTauR_2','suvr_CenTauR_3','ID'});

[y,yCI] = predict(mdl,Tpred);

h = boundedline(xfit(:,1),y(:,1),[y(:,1)-yCI(:,2,1) yCI(:,1,1)-y(:,1)],'alpha','cmap',[0.1 0.1 0.1]);
h.LineWidth=1;

ylabel("Thalamus SUVR",'FontSize', 10)

xlabel('CenTauR ROI SUVR','FontSize', 10)

box on

% Spearman correlation
[rho,pval] = corr(tbl.suvr_CenTauR, tbl.outcome, ...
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

% Format x-axis tick labels with one decimal place in all subplots
allAxes = findall(gcf,'Type','axes');
for ax = reshape(allAxes,1,[])
    xtickformat(ax,'%.1f');
end
