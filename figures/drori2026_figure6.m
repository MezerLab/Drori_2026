function drori2026_figure6(Export, force_reanalysis)

Export = exist("Export", "var") && ~isempty(Export) && Export;

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

cfg = drori2026_config();

ANALYSIS5 = basal_ganglia_asym_prediction(force_reanalysis);

cv_models = ANALYSIS5.cv_models;
model_names = ANALYSIS5.model_names;
responseVar = ANALYSIS5.responseVar;
% -------------------------------------------------------------------------
% FIGURE: (A) MRI (B) MRI PC1 (C) DATSCAN (D) DATSCAN + MRI
% -------------------------------------------------------------------------
fignum = 6;
fig=figure(WindowState="maximized");
tld = tiledlayout(fig,2,3,TileSpacing="loose",Padding="tight");

tile_nums = [1,2,4,5];
nModels = numel(model_names);

for m = 1:nModels

    cv = cv_models.(model_names(m));
    ax1 = nexttile(tile_nums(m));
    DataColor = [80, 114, 123]/255;
    MarkerSize = 20;
    h1 = scatter(cv.yPred_avg, cv.yTrue,[],DataColor,'filled','MarkerFaceAlpha', 0.7);
    h1.SizeData = MarkerSize;

    axis square
    grid on
    box on
    ax1.YLim = [-25 25];
    ax1.XLim = ax1.YLim;
    ax1.FontSize = 16;
    h=refline(1,0); % 45° line
    xline(0);
    yline(0);
    h.Color='k';
    xlabel("Predicted "+ responseVar);
    ylabel("True "+ responseVar);

    % Annotate with R^2 and p
    r_str = sprintf('\\itR^2\\rm = %.2f',cv.rsquared.global);
    rmse_str = sprintf('RMSE = %.1f',cv.rmse.global);

    txt = string({r_str; rmse_str});
    
    htxt = text(ax1,0,0,txt,...
        FontName='Courier 10 Pitch',...
        FontSize=22,...
        Color = [1 1 1]* 0.3,...
        HorizontalAlignment='left',VerticalAlignment='cap');
    htxt.Units = 'normalized';
    htxt.Position = [.05 .97 0];

    disp_name = regexprep(model_names(m), ["MRI_PCA", "DaTSCAN_MRI"], ["MRI PCA", "DaTSCAN + MRI"]);
    title(disp_name);

    % add panel letter
    subplot_letter(ax1,m,[],[],FontSize=20);

    ax1.YTickLabel(1:2:end) = {''};


    % add permutation p-value to figure    
    pval = cv.permtest.p_R2_mean;
    p_str = pval_str(pval);
    
    p_str = strrep(p_str,'p','\itp\rm');

    htxt.String = [htxt.String; p_str];
end

ax = findall(tld,'type','axes');
arrayfun(@(x) set(x.YLabel, 'String', regexprep(x.YLabel.String, "UPDRS3_Asym", "MDS-UPDRS-III Asym")),ax);
arrayfun(@(x) set(x.XLabel, 'String', regexprep(x.XLabel.String, "UPDRS3_Asym", "MDS-UPDRS-III Asym")),ax);


if Export
    % Save figure
    fig_dir = fullfile(cfg.outdir,"display_items/Figures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end

    file_name = fullfile(fig_dir,[sprintf('Figure%d',fignum) ...
        '_prediction.png']);
    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    fprintf("Figure %d saved in: %s\n", fignum, file_name);
end

