% FIG7_POSITIVITY  Frequency of abnormal subcortical tau PET signal by group.
%
% Paper:    Figure 7 (cfg.use_pvc = true: Supplementary Figure 15)
% Reads:    <cfg.tables_dir>/table_FTP.mat, <cfg.tables_dir>/table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox (fitlm, prctile, binofit)
%
% Eight panels: four subcortical regions (putamen, caudate, pallidum,
% thalamus) by two tracers, Cohort 1 ([18F]flortaucipir, left column) and
% Cohort 2 ([18F]MK-6240, right column). Each bar is the percentage of
% participants in a clinical group whose age-corrected SUVR lies above the
% regional positivity threshold, with 95% binomial confidence intervals.
%
% Positivity threshold. It is derived from the data here rather than read
% from a table, and is recomputed from scratch in every panel, separately
% per region and per tracer:
%   1. fit a linear model of regional SUVR on age in the amyloid-negative
%      cognitively unimpaired (Abeta- CU) group only;
%   2. age-correct every participant's SUVR by subtracting that model's
%      fitted value (intercept + slope * age);
%   3. take the 95th percentile of the age-corrected SUVR within the
%      Abeta- CU group as the cut-off. A participant counts as positive
%      when their age-corrected SUVR exceeds it.
%
% Every panel reloads its analysis table and clears the workspace
% afterwards, so the panels are independent and can be run one at a time.

cfg = config();

%% Cohort 1, [18F]flortaucipir — putamen

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

subplot(4,2,1)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_putamen_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_putamen_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Putamen SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

title('Cohort 1: [^{18}F]flortaucipir','FontSize',12)

clearvars -except cfg

%% Cohort 1, [18F]flortaucipir — caudate

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

subplot(4,2,3)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_caudate_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_caudate_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Caudate SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg

%% Cohort 1, [18F]flortaucipir — pallidum

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

subplot(4,2,5)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_pallidum_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_pallidum_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Pallidum SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg

%% Cohort 1, [18F]flortaucipir — thalamus

load(fullfile(cfg.tables_dir, 'table_FTP.mat'))

subplot(4,2,7)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_thalamus_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_thalamus_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Thalamus SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg

%% Cohort 2, [18F]MK-6240 — putamen

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

subplot(4,2,2)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_putamen_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_putamen_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Putamen SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

title('Cohort 2: [^{18}F]MK-6240','FontSize',12)

clearvars -except cfg

%% Cohort 2, [18F]MK-6240 — caudate

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

subplot(4,2,4)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_caudate_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_caudate_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Caudate SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg

%% Cohort 2, [18F]MK-6240 — pallidum

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

subplot(4,2,6)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_pallidum_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_pallidum_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Pallidum SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg

%% Cohort 2, [18F]MK-6240 — thalamus

load(fullfile(cfg.tables_dir, 'table_MK.mat'))

subplot(4,2,8)

colors = [
    0.85 0.85 0.85;   % A- CU   light grey
    0.65 0.80 0.90;   % A- CI   light blue
    0.45 0.70 0.75;   % A+ CU   teal
    0.95 0.65 0.35;   % A+ MCI  orange
    0.75 0.20 0.20    % A+ AD   dark red
];

class = repmat("Aβ- CU",height(tbl),1);
class(tbl.dx == "CU" & tbl.amyloid_status == 1) = "Aβ+ CU";
class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
class(tbl.dx == "AD" & tbl.amyloid_status == 1) = "Aβ+ AD";
class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

tbl.class = class;

classes = ["Aβ- CU" "Aβ- CI" "Aβ+ CU" "Aβ+ MCI" "Aβ+ AD" ];

tbl.class = categorical(tbl.class,classes);

formula = 'suvr_thalamus_cereb ~ age';
mdl = fitlm(tbl(class == "Aβ- CU",:),formula);   % age model, Ab- CU only

age_corr_putamen_SUVR = tbl.suvr_thalamus_cereb-mdl.Coefficients.Estimate(2)*tbl.age-mdl.Coefficients.Estimate(1);

cond = tbl.dx == "CU" & tbl.amyloid_status == 0;   % Abeta-negative CU reference group

% Positivity cut-off: 95th percentile within the Abeta- CU group
cut_off = prctile(age_corr_putamen_SUVR(cond),95);

% (proportions above threshold; recomputed identically in the
%  counts/proportions block below)
for i = 1:length(classes)

    y(i) = sum(age_corr_putamen_SUVR(tbl.class == classes(i) ) > cut_off)/sum(tbl.class == classes(i));

end

% Compute per-class counts and proportions
k = zeros(1, numel(classes));  % # above cut_off
n = zeros(1, numel(classes));  % total per class
y = zeros(1, numel(classes));  % proportion above

for i = 1:numel(classes)
    gi = (tbl.class == classes(i));
    n(i) = sum(gi);
    if n(i) > 0
        k(i) = sum(age_corr_putamen_SUVR(gi) > cut_off);
        y(i) = k(i) / n(i);
    else
        k(i) = 0;
        y(i) = NaN;
    end
end

% Error bars: prefer binomial exact/Wilson via binofit, else normal approx
errLow = zeros(size(y));
errHigh = zeros(size(y));

if exist('binofit','file') == 2
    % 95% CI using binofit (Wilson by default in recent MATLAB)
    for i = 1:numel(classes)
        if n(i) > 0
            [~, pci] = binofit(k(i), n(i), 0.05);
            errLow(i)  = y(i) - pci(1);
            errHigh(i) = pci(2) - y(i);
        else
            errLow(i) = NaN; errHigh(i) = NaN;
        end
    end
else
    % Normal approximation CI (use with caution for very small n or extreme p)
    z = 1.96;
    se = sqrt(y .* (1 - y) ./ max(n,1));
    errLow  = z * se;
    errHigh = z * se;
    % clip to [0,1]
    errLow  = min(errLow,  y);
    errHigh = min(errHigh, 1 - y);
end

% Lock x-axis category order to the 'classes' sequence above
xcats = categorical(classes, classes, 'Ordinal', true);

b = bar(xcats,100*y,'FaceColor','flat','EdgeColor',[0 0 0]);              % preserves the class order
b.CData = colors;

ylim([0 115]); 
ylabel('Proportion with high Thalamus SUVR (%)');
 box on

% Error bars
hold on
x = b.XEndPoints;                % correct positions for categorical bars
errorbar(x, 100*y, 100*errLow, 100*errHigh, 'k', 'linestyle','none', ...
         'LineWidth', 1, 'CapSize', 8);

% Add percentage labels above each bar/error bar
labelY = 100*y + 100*errHigh + 3;
for ii = 1:numel(x)
    if ~isnan(y(ii))
        text(x(ii), labelY(ii), sprintf('%.1f%%',100*y(ii)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

hold off

set(gca,'LineWidth',1,'Fontsize',9)

clearvars -except cfg
