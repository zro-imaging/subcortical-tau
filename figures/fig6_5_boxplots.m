% FIG6_5_BOXPLOTS  Subcortical SUVR by clinical diagnosis.
%
% Paper:    Figure 6, Panel B (cfg.use_pvc = true: Supplementary Figure 14)
% Reads:    <cfg.tables_dir>/table_FTP.mat, table_MK.mat
% Writes:   nothing (draws the figure)
% Requires: Statistics and Machine Learning Toolbox
%
% Putamen, caudate, pallidum and thalamus SUVR across Aß-negative CU,
% Aß-positive CU, MCI and AD dementia, and Aß-negative cognitively
% impaired (MCI + AD pooled), one column per tracer. Significance bars
% come from age- and sex-adjusted linear models of SUVR on group.

cfg = config();

%% =========================
%  PUTAMEN: FTP & MK PANELS (4x2 layout)
%  =========================

figure('Color','w'); clf;

% ------------ Left column: Flortaucipir ------------
subplot(4,2,1);
plot_putamen_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    '[^{18}F]flortaucipir');

subplot(4,2,3);
plot_caudate_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    '[^{18}F]flortaucipir');

subplot(4,2,5);
plot_pallidum_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    '[^{18}F]flortaucipir');

subplot(4,2,7);
plot_thalamus_panel( ...
    fullfile(cfg.tables_dir, 'table_FTP.mat'), ...
    '[^{18}F]flortaucipir');


% ------------ Right column: MK-6240 ------------
subplot(4,2,2);
plot_putamen_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    '[^{18}F]MK-6240');

subplot(4,2,4);
plot_caudate_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    '[^{18}F]MK-6240');

subplot(4,2,6);
plot_pallidum_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    '[^{18}F]MK-6240');

subplot(4,2,8);
plot_thalamus_panel( ...
    fullfile(cfg.tables_dir, 'table_MK.mat'), ...
    '[^{18}F]MK-6240');


%% ==========================================================
%  LOCAL FUNCTIONS
%% ==========================================================

function plot_putamen_panel(matPath, panelTitle)
    S = load(matPath);
    tbl = S.tbl;

    class = repmat("Aβ- CU", height(tbl), 1);
    class(tbl.dx == "CU"  & tbl.amyloid_status == 1) = "Aβ+ CU";
    class(tbl.dx == "MCI" & tbl.amyloid_status == 1) = "Aβ+ MCI";
    class(tbl.dx == "AD"  & tbl.amyloid_status == 1) = "Aβ+ AD";
    class((tbl.dx == "MCI" | tbl.dx == "AD") & tbl.amyloid_status == 0) = "Aβ- CI";

    catsDesired = ["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x = categorical(class, catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex = categorical(tbl.sex);
    end

    ax = gca; hold(ax,'on');
    greyColor = [0.85 0.85 0.85];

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
    title(panelTitle);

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

    class = repmat("Aβ- CU", height(tbl), 1);
    class(tbl.dx=="CU" & tbl.amyloid_status==1)="Aβ+ CU";
    class(tbl.dx=="MCI" & tbl.amyloid_status==1)="Aβ+ MCI";
    class(tbl.dx=="AD" & tbl.amyloid_status==1)="Aβ+ AD";
    class((tbl.dx=="MCI"|tbl.dx=="AD") & tbl.amyloid_status==0)="Aβ- CI";

    catsDesired = ["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x = categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex = categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.85 0.85 0.85];

    boxchart(x,tbl.suvr_caudate_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx = g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_caudate_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_caudate_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Caudate SUVR"); title(panelTitle);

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

    class=repmat("Aβ- CU",height(tbl),1);
    class(tbl.dx=="CU"&tbl.amyloid_status==1)="Aβ+ CU";
    class(tbl.dx=="MCI"&tbl.amyloid_status==1)="Aβ+ MCI";
    class(tbl.dx=="AD"&tbl.amyloid_status==1)="Aβ+ AD";
    class((tbl.dx=="MCI"|tbl.dx=="AD")&tbl.amyloid_status==0)="Aβ- CI";

    catsDesired=["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x=categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex=categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.85 0.85 0.85];

    boxchart(x,tbl.suvr_pallidum_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx=g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_pallidum_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_pallidum_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Pallidum SUVR"); title(panelTitle);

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

    class=repmat("Aβ- CU",height(tbl),1);
    class(tbl.dx=="CU"&tbl.amyloid_status==1)="Aβ+ CU";
    class(tbl.dx=="MCI"&tbl.amyloid_status==1)="Aβ+ MCI";
    class(tbl.dx=="AD"&tbl.amyloid_status==1)="Aβ+ AD";
    class((tbl.dx=="MCI"|tbl.dx=="AD")&tbl.amyloid_status==0)="Aβ- CI";

    catsDesired=["Aβ- CU","Aβ+ CU","Aβ+ MCI","Aβ+ AD","Aβ- CI"];
    x=categorical(class,catsDesired);

    if ~iscategorical(tbl.sex)
        tbl.sex=categorical(tbl.sex);
    end

    ax=gca; hold(ax,'on');
    greyColor=[0.85 0.85 0.85];

    boxchart(x,tbl.suvr_thalamus_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    g=double(x);
    xx=g+(rand(size(g))-0.5)*0.5;
    scatter(xx,tbl.suvr_thalamus_cereb,30,'filled',...
        'MarkerFaceAlpha',0.30,'MarkerFaceColor',greyColor);

    boxchart(x,tbl.suvr_thalamus_cereb,'MarkerStyle','none',...
        'BoxFaceColor',greyColor,'BoxEdgeColor','black');

    ylabel("Thalamus SUVR"); title(panelTitle);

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
