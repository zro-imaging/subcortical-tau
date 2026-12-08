% SUPPFIG1_AGE_DEPENDENCY  Age effects on subcortical tau PET signal.
%
% Paper:    Supplementary Figure 1
% Reads:    <cfg.tables_dir>/table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox
%
% A 2x2 panel grid (putamen, caudate, pallidum, thalamus) of regional
% [18F]MK-6240 SUVR against age in the Ab-negative cognitively unimpaired
% reference group of Cohort 2, with a least-squares line. Insets report
% Spearman correlations. These are the age-adjusted SUVR distributions the
% 95th-percentile positivity thresholds are derived from.

cfg = config();
if cfg.use_pvc
    error('This figure has no partial-volume-corrected version; set cfg.use_pvc = false in config.m.');
end

%% Putamen
subplot(2,2,1)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
tbl.outcome = tbl.suvr_putamen_cereb;

x = tbl.age(cond);
y = tbl.outcome(cond);

% Remove missing values
valid = ~isnan(x) & ~isnan(y);
x = x(valid);
y = y(valid);

scatter(x, y, ...
    10, ...
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

% Linear regression line
pfit = polyfit(x, y, 1);
xfit = linspace(min(x), max(x), 100);
yfit = polyval(pfit, xfit);

plot(xfit, yfit, 'k-', 'LineWidth', 1.5)

% Spearman correlation
[rho, pval] = corr(x, y, 'Type', 'Spearman', 'Rows', 'complete');

if pval < 0.001
    ptxt = 'p < 0.001';
else
    ptxt = sprintf('p = %.3f', pval);
end

% Inset text box
text(0.05, 0.95, sprintf('\\rho = %.2f\n%s', rho, ptxt), ...
    'Units', 'normalized', ...
    'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 9, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'Margin', 4)

xlabel('Age')
ylabel('Putamen SUVR')
box on
hold off

%% Caudate
subplot(2,2,2)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
tbl.outcome = tbl.suvr_caudate_cereb;

x = tbl.age(cond);
y = tbl.outcome(cond);

% Remove missing values
valid = ~isnan(x) & ~isnan(y);
x = x(valid);
y = y(valid);

scatter(x, y, ...
    10, ...
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

% Linear regression line
pfit = polyfit(x, y, 1);
xfit = linspace(min(x), max(x), 100);
yfit = polyval(pfit, xfit);

plot(xfit, yfit, 'k-', 'LineWidth', 1.5)

% Spearman correlation
[rho, pval] = corr(x, y, 'Type', 'Spearman', 'Rows', 'complete');

if pval < 0.001
    ptxt = 'p < 0.001';
else
    ptxt = sprintf('p = %.3f', pval);
end

% Inset text box
text(0.05, 0.95, sprintf('\\rho = %.2f\n%s', rho, ptxt), ...
    'Units', 'normalized', ...
    'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 9, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'Margin', 4)

xlabel('Age')
ylabel('Caudate SUVR')
box on
hold off

%% Pallidum
subplot(2,2,3)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
tbl.outcome = tbl.suvr_pallidum_cereb;

x = tbl.age(cond);
y = tbl.outcome(cond);

% Remove missing values
valid = ~isnan(x) & ~isnan(y);
x = x(valid);
y = y(valid);

scatter(x, y, ...
    10, ...
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

% Linear regression line
pfit = polyfit(x, y, 1);
xfit = linspace(min(x), max(x), 100);
yfit = polyval(pfit, xfit);

plot(xfit, yfit, 'k-', 'LineWidth', 1.5)

% Spearman correlation
[rho, pval] = corr(x, y, 'Type', 'Spearman', 'Rows', 'complete');

if pval < 0.001
    ptxt = 'p < 0.001';
else
    ptxt = sprintf('p = %.3f', pval);
end

% Inset text box
text(0.05, 0.95, sprintf('\\rho = %.2f\n%s', rho, ptxt), ...
    'Units', 'normalized', ...
    'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 9, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'Margin', 4)

xlabel('Age')
ylabel('Pallidum SUVR')
box on
hold off

%% Thalamus
subplot(2,2,4)
load(fullfile(cfg.tables_dir, 'table_MK.mat'))

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;
tbl.outcome = tbl.suvr_thalamus_cereb;

x = tbl.age(cond);
y = tbl.outcome(cond);

% Remove missing values
valid = ~isnan(x) & ~isnan(y);
x = x(valid);
y = y(valid);

scatter(x, y, ...
    10, ...
    'filled', ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.35, ...
    'MarkerEdgeAlpha',0.35)

hold on

% Linear regression line
pfit = polyfit(x, y, 1);
xfit = linspace(min(x), max(x), 100);
yfit = polyval(pfit, xfit);

plot(xfit, yfit, 'k-', 'LineWidth', 1.5)

% Spearman correlation
[rho, pval] = corr(x, y, 'Type', 'Spearman', 'Rows', 'complete');

if pval < 0.001
    ptxt = 'p < 0.001';
else
    ptxt = sprintf('p = %.3f', pval);
end

% Inset text box
text(0.05, 0.95, sprintf('\\rho = %.2f\n%s', rho, ptxt), ...
    'Units', 'normalized', ...
    'VerticalAlignment', 'top', ...
    'HorizontalAlignment', 'left', ...
    'FontSize', 9, ...
    'BackgroundColor', 'w', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'Margin', 4)

xlabel('Age')
ylabel('Thalamus SUVR')
box on
hold off
