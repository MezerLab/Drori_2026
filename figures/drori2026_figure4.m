function drori2026_figure4(Export, force_reanalysis)

% FIGURE 4. Additive MRI-Contrast Information: Multiple regression and PCA

Export = exist("Export", "var") && ~isempty(Export) && Export;

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

fignum = 4;

cfg = drori2026_config();
reg_names = ["massp_SN", "PP", "PGPe"];
reg_names_disp = ["SN", "PP", "PGPe"];

ANALYSIS2 = basal_ganglia_asym_multi_mri(force_reanalysis);

% -------------------------------------------------------------------------
% Design tile grid
% -------------------------------------------------------------------------
tilesGrid = [2, numel(reg_names)];
rows = tilesGrid(1);
cols = tilesGrid(2);

% add pseudo tiles for keeping all figures the same text sizes (grid 2x4)
add_tiles = 4 - cols;
ncols = cols + add_tiles;


tile_numbers = reshape(1:rows*ncols, ncols, rows)';
data_tiles = tile_numbers(:,1:end-1);

data_tiles = data_tiles';
data_tiles = data_tiles(:)';

fig = figure(WindowState="maximized");
tld = tiledlayout(fig, rows, ncols, "TileSpacing","loose","Padding","loose");
pause(.5);


models = [ANALYSIS2.multireg.models(:); ANALYSIS2.pca.models(:)];
n_models = numel(models);
for jj = 1:n_models

    % MODEL (Previously Fitted)
    mdl = models{jj};

    % PLOT MODEL
    tile_num = data_tiles(jj);
    ax = nexttile(tld, tile_num);
    plot_mdl(mdl,add_text=false, FontSize=11);
    xline(0);
    yline(0);

    h.panels(jj) = ax;

    % STAT SUMMARY
    h.stat_summary(jj) = regressfig_inset_summary(ax, mdl);
    title('');

    pause(.5);
    % PANEL LETTER
    h.panel_labels(jj) = subplot_letter(ax,jj,[],[],FontSize=14);

    models{jj} = mdl;
end

% -------------------------------------------------------------------------
% EDIT FIGURE
% -------------------------------------------------------------------------

FontSize = struct;
FontSize.axes = 14;
FontSize.panel_letter = 20;
FontSize.stats = 14;

fig.Color = 'w';

multireg_idx = 1:cols;
pca_idx = (1:cols) + cols;


% modify scatter style
scatterplots = findall(fig,type='scatter');
arrayfun(@(x) set(x,'SizeData', 10), scatterplots);

% modify stats of multiple regression (p value nested F)
txt_r_sq = string(arrayfun(@(x) x.String(1), ...
    h.stat_summary(multireg_idx)'));

Nested = ANALYSIS2.multireg.nested_f_test;
txt_delta_r = compose("\\it\\DeltaR^2_{(multi–single)}\\rm = %.2f",Nested.delta_R2);

txt_p = regexprep(Nested.p_FDR_str, "^p", "\\itp\\rm");
% text_modified = [txt_r_sq, txt_delta_r+", "+txt_p];
text_modified = [txt_r_sq, txt_delta_r, txt_p];
arrayfun(@(x, ind) set(x,'String', text_modified(ind,:)), h.stat_summary(multireg_idx), 1:nnz(multireg_idx));

% PCA: remove p values since the ROI-preselection made them too optomistic
% (I already know associations exist)
arrayfun(@(x) set(x,'String', x.String(1)), h.stat_summary(pca_idx));


% modify style of stats
% arrayfun(@(x) set(x,'String', strjoin(x.String([1,3]),", ")), h.stat_summary(~multireg_idx));
arrayfun(@(x) set(x,'FontSize', FontSize.stats), h.stat_summary);
arrayfun(@(x) set(x,'Position', x.Position-[0,0.02,0]), h.stat_summary);
% arrayfun(@(x) set(x,'BackgroundColor', [1,1,1]), h.stat_summary);


% show proportion of PC
r2 = cellfun(@(x) x.Rsquared.Ordinary,models);
r2_pca = r2(pca_idx);
r2_multi = r2(multireg_idx);

pca_prop = r2_pca./r2_multi;
pca_prop_str = compose("R^2_{PC1}/R^2_{multi} = %.2f", pca_prop);
arrayfun(@(x,y) set(x,'String', [x.String; y]), h.stat_summary(pca_idx)', pca_prop_str);

% Remove ROI name from x-label (put in title)
for jj = 1:length(h.panels)
    r = [reg_names, reg_names];
    r_disp = [reg_names_disp, reg_names_disp];
    h.panels(jj).Title.String = r_disp(jj);
    h.panels(jj).XLabel.String = strrep(h.panels(jj).XLabel.String,r(jj)+"_","");
    if ~ismember(jj,[1,4])
        h.panels(jj).YLabel.String = [];
    end

    % Edit multiple regression x-label
    if ismember(jj,multireg_idx)
        h.panels(jj).XLabel.String = strrep(h.panels(jj).XLabel.String, 'x', strjoin(ANALYSIS2.multireg.measurements{jj},", "));
    else
        % Edit PC1 x-label
%         h.panels(jj).XLabel.String = regexprep(h.panels(jj).XLabel.String, ...
%             "PC1", sprintf("PC1_{(%s Asym)}", strjoin(meas_selected{jj-numel(reg_names)},",")));

        h.panels(jj).XLabel.String = regexprep(h.panels(jj).XLabel.String, ...
            "PC1", sprintf("%s Asym (PC1)", r(jj)));
        
        h.panels(jj).XLabel.Interpreter = 'tex';
        
    end
end

arrayfun(@(x) set(x.YLabel,"String",regexprep(x.YLabel.String, "UPDRS3_Asym", "MDS-UPDRS-III Asym")),h.panels);
arrayfun(@(x) set(x.XLabel,"String",regexprep(x.XLabel.String, reg_names, reg_names_disp)),h.panels);
arrayfun(@(x) set(x,"Fontsize",FontSize.axes),h.panels);


% -------------------------------------------------------------------------
% VERTICAL ROW TITLES
% -------------------------------------------------------------------------
for jj = 1:rows
    k = (jj-1)*ncols + 1;
    ax = nexttile(tld, k);

    % Vertical ROI title line
    ttl_clr = [1, 1 ,1] *0.5;
    axPos = ax.Position;
    xLine = 0.01;
    yLine = [axPos(2) axPos(2)+axPos(4)]; % axis height
    annotation(fig,'line', ...
        [xLine xLine], yLine, ...
        'LineWidth',1.5, 'Color',ttl_clr);

    % Vertical ROI title
    xMid = xLine;
    yMid = mean(yLine);
    ttl = ["multi-contrast" + newline + "multiple regression", ...
        "multi-contrast" + newline + "PCA"];
    ttl = ttl(jj);
    hTxt=annotation(fig,'textbox', ...
        [xLine, yMid, 0.1 0.1], ...
        'String',ttl, ...
        'Rotation',90, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'LineStyle','none', ...
        'BackgroundColor','w', ...
        'FontWeight','bold', ...
        'FontSize',FontSize.axes, ...
        'Color',ttl_clr, ...
        'FitBoxToText', 'on');
    % Center textbox EXACTLY on line midpoint
    pause(.5);
    hTxt.Position(1) = xMid + hTxt.Position(4)/3;
    hTxt.Position(2) = yMid - hTxt.Position(3)/1.2;
end


if Export
    % Save figure
    fig_dir = fullfile(cfg.outdir,"display_items/Figures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end

    file_name = fullfile(fig_dir,[sprintf('Figure%d',fignum) ...
        '_multi_contrast.png']);

    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    fprintf("Figure %d saved in: %s\n", fignum, file_name);
end
