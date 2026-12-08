% FIG3_4_BOXPLOTS  Subcortical SUVR by PET-based Braak stage.
%
% Paper:    Figure 3, boxplots (cfg.use_pvc = true: Supplementary Figure 6)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox
%
% Putamen, caudate, pallidum and thalamus SUVR across the Aß-negative
% Braak stage 0 reference group and the Aß-positive PET-based Braak stage
% groups, one row per tracer. Significance bars come from age- and
% sex-adjusted linear models of SUVR on group.

cfg = config();

%% =========================
%  FTP (row 1) and MK (row 2) PANELS — 2×4 layout
%  =========================

figure('Color','w'); clf;

% Layout (2 rows × 4 columns):
% [1 2 3 4
%  5 6 7 8]

% ------------ Row 1: FTP panels ------------

% Putamen FTP
subplot(2,4,1);
plot_putamen_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    'Putamen');

% Caudate FTP
subplot(2,4,2);
plot_caudate_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    'Caudate');

% Pallidum FTP
subplot(2,4,3);
plot_pallidum_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    'Pallidum');

% Thalamus FTP
subplot(2,4,4);
plot_thalamus_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    'Thalamus');


% ------------ Row 2: MK panels ------------

% Putamen MK
subplot(2,4,5);
plot_putamen_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    'Putamen');

% Caudate MK
subplot(2,4,6);
plot_caudate_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    'Caudate');

% Pallidum MK
subplot(2,4,7);
plot_pallidum_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    'Pallidum');

% Thalamus MK
subplot(2,4,8);
plot_thalamus_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    'Thalamus');

%% ==========================================================
%  LOCAL FUNCTIONS
%% ==========================================================

function plot_putamen_panel(matPath, panelTitle)
    S = load(matPath);
    tbl = S.tbl;

    % Aß-negative participants are kept only at Braak stage 0
    tbl(tbl.braak_stage == "",:) = [];
    tbl(tbl.braak_stage ~= "Braak 0" & tbl.amyloid_status == 0,:) = [];

    class = repmat("Aβ- Braak 0", height(tbl), 1);
    class(tbl.braak_stage == "Braak 0"  & tbl.amyloid_status == 1) = "Aβ+ Braak 0";
    class(tbl.braak_stage == "Braak I-II"  & tbl.amyloid_status == 1) = "Aβ+ Braak I-II";
    class(tbl.braak_stage == "Braak III-IV"  & tbl.amyloid_status == 1) = "Aβ+ Braak III-IV";
    class(tbl.braak_stage == "Braak V-VI"  & tbl.amyloid_status == 1) = "Aβ+ Braak V-VI";

    catsDesired = ["Aβ- Braak 0","Aβ+ Braak 0","Aβ+ Braak I-II","Aβ+ Braak III-IV","Aβ+ Braak V-VI"];
    x = categorical(class, catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex = categorical(tbl.sex);
    end

    ax = gca; hold(ax,'on');
    greyColor = [0.70 0.80 0.95];

    % box + jitter
    boxchart(x, tbl.suvr_putamen_cereb, 'MarkerStyle','none', ...
        'BoxFaceColor', greyColor, 'BoxEdgeColor','black');

    g = double(x);
    xx = g + (rand(size(g))-0.5)*0.5;
    scatter(xx, tbl.suvr_putamen_cereb, 30, 'filled', ...
        'MarkerFaceAlpha', 0.30, 'MarkerFaceColor', greyColor);

    boxchart(x, tbl.suvr_putamen_cereb, 'MarkerStyle','none', ...
        'BoxFaceColor', greyColor, 'BoxEdgeColor','black');

    ylabel("Putamen SUVR");
    title(panelTitle, 'FontSize', 26);

    % compute whiskers
    cats = categories(x);
    nCats = numel(cats);
    uw = nan(nCats,1);
    for k = 1:nCats
        vals = tbl.suvr_putamen_cereb(x==cats{k});
        uw(k) = upper_whisker(vals);
    end

    basePos = 1;
    Y = tbl.suvr_putamen_cereb;
    ymin = min(Y,[],'omitnan');
    ymax_whisk = max(uw,[],'omitnan');
    yr = max(ymax_whisk - ymin, eps);
    pad = 0.05*yr;

    set(ax,'YLim',[ymin - 0.05*yr, ymax_whisk + 8*pad]); % more room for stacking

    % GLM
    tbl.class = x;
    mdl = fitglm(tbl,'suvr_putamen_cereb ~ age + sex + class');
    coefs = mdl.Coefficients;
    rows = coefs.Properties.RowNames;

    % ----- stacked significance bars -----
    sigIdx = 0;
    for k = 2:nCats
        cname = sprintf('class_%s', cats{k});
        if any(strcmp(rows,cname))
            p = coefs{cname,'pValue'};
            if p < 0.05
                sigIdx = sigIdx + 1;
                y_bar = max(uw(basePos), uw(k)) + pad*(1 + sigIdx);
                add_sig_bar(ax, basePos, k, y_bar, p);
            end
        end
    end

    hold(ax,'off');
end


function plot_caudate_panel(matPath, panelTitle)
    S = load(matPath); tbl = S.tbl;

    tbl(tbl.braak_stage == "",:) = [];
    tbl(tbl.braak_stage ~= "Braak 0" & tbl.amyloid_status == 0,:) = [];

    class = repmat("Aβ- Braak 0", height(tbl), 1);
    class(tbl.braak_stage == "Braak 0"  & tbl.amyloid_status == 1) = "Aβ+ Braak 0";
    class(tbl.braak_stage == "Braak I-II"  & tbl.amyloid_status == 1) = "Aβ+ Braak I-II";
    class(tbl.braak_stage == "Braak III-IV"  & tbl.amyloid_status == 1) = "Aβ+ Braak III-IV";
    class(tbl.braak_stage == "Braak V-VI"  & tbl.amyloid_status == 1) = "Aβ+ Braak V-VI";

    catsDesired = ["Aβ- Braak 0","Aβ+ Braak 0","Aβ+ Braak I-II","Aβ+ Braak III-IV","Aβ+ Braak V-VI"];
    x = categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex = categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.70 0.80 0.95];

    boxchart(x,tbl.suvr_caudate_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx = g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_caudate_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_caudate_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Caudate SUVR"); title(panelTitle, 'FontSize', 26);

    cats=categories(x); nCats=numel(cats);
    uw=nan(nCats,1);
    for k=1:nCats
        vals=tbl.suvr_caudate_cereb(x==cats{k});
        uw(k)=upper_whisker(vals);
    end

    basePos=1;
    Y=tbl.suvr_caudate_cereb;
    ymin=min(Y,[],'omitnan');
    ymax_whisk=max(uw,[],'omitnan');
    yr=max(ymax_whisk-ymin,eps);
    pad=0.05*yr;

    set(ax,'YLim',[ymin - 0.05*yr, ymax_whisk + 8*pad]);

    tbl.class=x;
    mdl=fitglm(tbl,'suvr_caudate_cereb ~ age + sex + class');
    coefs=mdl.Coefficients; rows=coefs.Properties.RowNames;

    sigIdx=0;
    for k=2:nCats
        cname=sprintf('class_%s',cats{k});
        if any(strcmp(rows,cname))
            p=coefs{cname,'pValue'};
            if p<0.05
                sigIdx=sigIdx+1;
                y_bar=max(uw(basePos),uw(k)) + pad*(1+sigIdx);
                add_sig_bar(ax,basePos,k,y_bar,p);
            end
        end
    end

    hold(ax,'off');
end


function plot_pallidum_panel(matPath, panelTitle)
    S=load(matPath); tbl=S.tbl;

     tbl(tbl.braak_stage == "",:) = [];
    tbl(tbl.braak_stage ~= "Braak 0" & tbl.amyloid_status == 0,:) = [];

    class = repmat("Aβ- Braak 0", height(tbl), 1);
    class(tbl.braak_stage == "Braak 0"  & tbl.amyloid_status == 1) = "Aβ+ Braak 0";
    class(tbl.braak_stage == "Braak I-II"  & tbl.amyloid_status == 1) = "Aβ+ Braak I-II";
    class(tbl.braak_stage == "Braak III-IV"  & tbl.amyloid_status == 1) = "Aβ+ Braak III-IV";
    class(tbl.braak_stage == "Braak V-VI"  & tbl.amyloid_status == 1) = "Aβ+ Braak V-VI";

    catsDesired = ["Aβ- Braak 0","Aβ+ Braak 0","Aβ+ Braak I-II","Aβ+ Braak III-IV","Aβ+ Braak V-VI"];
    x=categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex=categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.70 0.80 0.95];

    boxchart(x,tbl.suvr_pallidum_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx=g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_pallidum_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_pallidum_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Pallidum SUVR"); title(panelTitle, 'FontSize', 26);

    cats=categories(x); nCats=numel(cats);
    uw=nan(nCats,1);
    for k=1:nCats
        vals=tbl.suvr_pallidum_cereb(x==cats{k});
        uw(k)=upper_whisker(vals);
    end

    basePos=1;
    Y=tbl.suvr_pallidum_cereb;
    ymin=min(Y,[],'omitnan');
    ymax_whisk=max(uw,[],'omitnan');
    yr=max(ymax_whisk-ymin,eps);
    pad=0.05*yr;

    set(ax,'YLim',[ymin - 0.05*yr, ymax_whisk + 8*pad]);

    tbl.class=x;
    mdl=fitglm(tbl,'suvr_pallidum_cereb ~ age + sex + class');
    coefs=mdl.Coefficients; rows=coefs.Properties.RowNames;

    sigIdx=0;
    for k=2:nCats
        cname=sprintf('class_%s',cats{k});
        if any(strcmp(rows,cname))
            p=coefs{cname,'pValue'};
            if p<0.05
                sigIdx=sigIdx+1;
                y_bar=max(uw(basePos),uw(k)) + pad*(1+sigIdx);
                add_sig_bar(ax,basePos,k,y_bar,p);
            end
        end
    end

    hold(ax,'off');
end


function plot_thalamus_panel(matPath, panelTitle)
    S=load(matPath); tbl=S.tbl;

     tbl(tbl.braak_stage == "",:) = [];
    tbl(tbl.braak_stage ~= "Braak 0" & tbl.amyloid_status == 0,:) = [];

    class = repmat("Aβ- Braak 0", height(tbl), 1);
    class(tbl.braak_stage == "Braak 0"  & tbl.amyloid_status == 1) = "Aβ+ Braak 0";
    class(tbl.braak_stage == "Braak I-II"  & tbl.amyloid_status == 1) = "Aβ+ Braak I-II";
    class(tbl.braak_stage == "Braak III-IV"  & tbl.amyloid_status == 1) = "Aβ+ Braak III-IV";
    class(tbl.braak_stage == "Braak V-VI"  & tbl.amyloid_status == 1) = "Aβ+ Braak V-VI";

    catsDesired = ["Aβ- Braak 0","Aβ+ Braak 0","Aβ+ Braak I-II","Aβ+ Braak III-IV","Aβ+ Braak V-VI"];
    x=categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex=categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.70 0.80 0.95];

    boxchart(x,tbl.suvr_thalamus_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx=g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_thalamus_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_thalamus_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Thalamus SUVR"); title(panelTitle, 'FontSize', 26);

    cats=categories(x); nCats=numel(cats);
    uw=nan(nCats,1);
    for k=1:nCats
        vals=tbl.suvr_thalamus_cereb(x==cats{k});
        uw(k)=upper_whisker(vals);
    end

    basePos=1;
    Y=tbl.suvr_thalamus_cereb;
    ymin=min(Y,[],'omitnan');
    ymax_whisk=max(uw,[],'omitnan');
    yr=max(ymax_whisk-ymin,eps);
    pad=0.05*yr;

    set(ax,'YLim',[ymin - 0.05*yr, ymax_whisk + 8*pad]);

    tbl.class=x;
    mdl=fitglm(tbl,'suvr_thalamus_cereb ~ age + sex + class');
    coefs=mdl.Coefficients; rows=coefs.Properties.RowNames;

    sigIdx=0;
    for k=2:nCats
        cname=sprintf('class_%s',cats{k});
        if any(strcmp(rows,cname))
            p=coefs{cname,'pValue'};
            if p<0.05
                sigIdx=sigIdx+1;
                y_bar=max(uw(basePos),uw(k)) + pad*(1+sigIdx);
                add_sig_bar(ax,basePos,k,y_bar,p);
            end
        end
    end

    hold(ax,'off');
end


%% ===== Helper functions =====

function w = upper_whisker(vals)
    vals = vals(~isnan(vals));
    if isempty(vals)
        w = NaN; return;
    end
    q1 = quantile(vals,0.25);
    q3 = quantile(vals,0.75);
    IQRv = q3 - q1;
    thresh = q3 + 1.5*IQRv;
    below = vals(vals <= thresh);
    if isempty(below)
        w = q3;
    else
        w = max(below);
    end
end


function add_sig_bar(ax, x1, x2, y, p)
    plot(ax,[x1 x1 x2 x2], [y y y y], 'k-', 'LineWidth',1.25);
    text(mean([x1 x2]), y, pstars(p), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontWeight','bold','Parent',ax);
end

function s = pstars(p)
    if isnan(p)
        s = 'n.s.';
    elseif p < 1e-3
        s = '***';
    elseif p < 1e-2
        s = '**';
    elseif p < 5e-2
        s = '*';
    else
        s = 'n.s.';
    end
end
