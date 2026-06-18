function drori2026_figure3(Export, force_reanalysis, BrainVisualization)

% FIGURE 3: baseline simple regressions - version 2 (with volume)
% ASYMMETRY FIGURE 1: PP, GPe, SN - Basic Contrasts (t1, t2, pd) and Volume

Export = exist("Export", "var") && ~isempty(Export) && Export;

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;


if ~exist("BrainVisualization", "var") || isempty(BrainVisualization)
    BrainVisualization = true;
end

fignum = 3;

cfg = drori2026_config();
reg_names = ["massp_SN", "PP", "PGPe"];
reg_names_disp = ["SN", "PP", "PGPe"];
img_names = ["T1w", "T2w", "PDw"];
img_names_short = ["t1", "t2", "pd"];
meas_names = [img_names, "Volume"];
responseVar = "UPDRS3_Asym";

ALPHA = 0.05;
ANALYSIS1 = basal_ganglia_asym(force_reanalysis);

% % rename massp_SN --> SN
% t0.Properties.VariableNames = regexprep(t0.Properties.VariableNames,...
%     sprintf("%s_SN",cfg.sn.segmentation), "SN");

% -------------------------------------------------------------------------
% Design tile grid
% -------------------------------------------------------------------------

tilesGrid = [numel(meas_names), numel(reg_names)];
tilesGrid(2) = tilesGrid(2) + 1;
rows = tilesGrid(1);
cols = tilesGrid(2);

add_tiles = 4 - cols;
ncols = cols + add_tiles;

tile_numbers = reshape(1:rows*cols, cols, rows)';
img_tiles = tile_numbers(:,1)';
data_tiles = tile_numbers(:,2:end);
data_first_col = data_tiles(:,1)';
data_tiles = sort(data_tiles(:))';

% -------------------------------------------------------------------------
% Model data, variables and formulas

varnames = compose("%s_%s_Asym", reg_names',meas_names); % rows: contrast, cols: rois
varnames = [varnames; repmat(responseVar,add_tiles,width(varnames))];
varnames = varnames(:)';
formula = compose("%s ~ %s", responseVar, varnames);

n_models = numel(formula);

% -------------------------------------------------------------------------
% Figure

fig = figure(WindowState="maximized");
tld = tiledlayout(fig, rows, ncols, "TileSpacing","loose","Padding","loose");
pause(.5);

models = cell(1,n_models);
h = struct;
h.figure = fig;
h.tiledlayout = tld;

for jj = 1:n_models

    % MODEL (Previously Fitted)
    mdl_index = ANALYSIS1.formula == formula(jj);
    mdl = ANALYSIS1.models{mdl_index};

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

    models{jj} = mdl;
end
% COHORT COMMENT (N =...)
% h.fig_footer = ppmi_fig_cohort_comment(t0,unique(t0.Visit));

% -------------------------------------------------------------------------
% Figure Adjustments

% -------------------------------------------------------------------------
% Delete pseudo tiles
R = tld.GridSize(1);
C = tld.GridSize(2);
% tile indices are row-major: (r-1)*C + c
colsToDelete = (C-add_tiles+1):C;                 % last n columns
tilesToDelete = reshape((0:R-1)'*C + colsToDelete, 1, []);  % e.g., [3 4 7 8] for R=2,C=4,n=2
ax = findall(tld,'Type','axes');
axTiles = arrayfun(@(h) h.Layout.Tile, ax);
delete(ax(ismember(axTiles, tilesToDelete)));

% also remove their data
h.panels(tilesToDelete) = [];
h.stat_summary(tilesToDelete) = [];
models(tilesToDelete) = [];
formula(tilesToDelete) = [];
varnames(tilesToDelete) = [];
% -------------------------------------------------------------------------

fig_pos = [558 1 1363 1081];
fig.Position= fig_pos;

% Font Size
FontSize = struct;
FontSize.axes = 11;
FontSize.labels = 14;

arrayfun(@(x) set(x,"Fontsize",FontSize.axes),h.panels);

% Design scatter plots
scatterplots = findall(fig,type='scatter');
arrayfun(@(x) set(x,'SizeData', 10), scatterplots);
arrayfun(@(x) set(x,'MarkerEdgeColor', 'none'), scatterplots);

arrayfun(@(x) set(x,'String', x.String(1)), h.stat_summary);
arrayfun(@(x) set(x,'FontSize', FontSize.labels), h.stat_summary);
arrayfun(@(x) set(x,'Position', x.Position-[0,0.01,0]), h.stat_summary);
% arrayfun(@(x) set(x,'BackgroundColor', [1,1,1]), h.stat_summary);

% drori2025_rename_vars(fig);
for k = 1:numel(ax)
    ax(k).XLabel.String = regexprep(ax(k).XLabel.String, reg_names, reg_names_disp);
    ax(k).XLabel.String = strrep(ax(k).XLabel.String, '_', ' ');

    ax(k).YLabel.String = regexprep(ax(k).YLabel.String, "UPDRS3_Asym", "MDS-UPDRS-III Asym");
end

% Corrected p values across all family (hypothesis ROIs)
pvalues_corr = ANALYSIS1.results;
pvalues_corr.Properties.RowNames = pvalues_corr.Variable;
pvalues_corr = pvalues_corr(varnames,"p_value_corr");
pvalues_corr = pvalues_corr.p_value_corr;
sig = pvalues_corr < ALPHA;

% Gray insignificant results after correction
if any(~sig)
    arrayfun(@(x) set(x,'String', [x.String{:}, ' \itn.s.\rm']), h.stat_summary(~sig));
    arrayfun(@(x) set(x,'Color', [.3 .3 .3]), h.stat_summary(~sig));
end

% % add p value legend to image footer
% max_sig_p = max(pvalues_corr(sig));
% 
% exp10 = ceil(log10(max_sig_p)); % exponent for the ceiling power of 10
% p_upper = 10^exp10; % compute 10^exp10
% 
% if max_sig_p< 0.5*p_upper
%     p_upper = 0.5*p_upper;
% end

% % Update Footer Note
% h.fig_footer.String = h.fig_footer.String + ...
%     sprintf("; All p_{FDR} < %.1g unless noted n.s. (p_{FDR} > 0.05)", p_upper);
% h.fig_footer.FontSize = FontSize.axes;
% disp(h.fig_footer.String);
% h.fig_footer.Position(1) = 0.3;
% % delete(h.fig_footer);


% Remove unnecessary y labels
tld_specs.GridSize = h.tiledlayout.GridSize;
tld_specs.TileSpacing = h.tiledlayout.TileSpacing;
tld_specs.Padding = h.tiledlayout.Padding;

axs = findobj(h.tiledlayout, 'Type', 'axes')';          % axes inside tiledlayout (in creation order)
for ax = axs
    idx = ax.Layout.Tile;
    isFirstInRow = ismember(idx, data_first_col);

    if ~isFirstInRow
        ax.YLabel.String = [];     % remove ylabel
    end
end

if BrainVisualization
% -------------------------------------------------------------------------
% mark small figure borders (preserve image size)
line_mrks = {[.5 .51], [0 0];...
    [.5 .51], [1 1]};

annotation(fig,'line',line_mrks{1,1}, line_mrks{1,2});
annotation(fig,'line',line_mrks{2,1}, line_mrks{2,2});

line_mrks = flip(line_mrks,2);
annotation(fig,'line',line_mrks{1,1}, line_mrks{1,2});
annotation(fig,'line',line_mrks{2,1}, line_mrks{2,2});

% -------------------------------------------------------------------------
% ADD CONTRAST x ROI INSETS
% -------------------------------------------------------------------------

    % -------------------------------------------------------------------------
    % T1w, T2w, PDw slice insets
    % -------------------------------------------------------------------------
    % from /ems/elsc-labs/mezer-a/code/elior/Projects/PPMI_2024/modules/data_summary/data_summary.m
    
    ex_sub = "example2";
    files = arrayfun(@(x) cfg.(ex_sub).image.(x), img_names_short(:));
    mask = cfg.(ex_sub).segmentation.synthstrip;
    
    im = arrayfun(@niftiread, files,'un',0);
    mask = niftiread(mask);
    
    slice = 140;
    im2d = cellfun(@(i) i(:,:,slice), im,'un',0);
    mask2d = mask(:,:,slice);
    
    x_ind_rm = ~any(mask2d,2);
    y_ind_rm = ~any(mask2d,1);
    
    range = [0, 2; 0, 4; 0 2; 0 5; 0 5];
            
    for jj = 1:length(img_tiles) - 1

        tile_num  = img_tiles(jj);

        img = im2d{jj};
        img(~mask2d) = range(jj,2)*2;
    
        % remove empty rows/cols
        img(x_ind_rm,:) = [];
        img(:,y_ind_rm) = [];
    
        img = imrotate(img,90);
        imwrite(img, sprintf('/tmp/%d.png',jj))
        nexttile(tld, tile_num);
        imshow(img,range(jj,:));
        title(img_names(jj), FontSize=FontSize.labels)
    end

    % ADD VOLUME
    freesurfer_aseg_path = fullfile(cfg.(ex_sub).segmentation.freesurfer_dir ,'aparc+aseg.nii.gz');
    freesurfer_wm_path = fullfile(cfg.(ex_sub).segmentation.freesurfer_dir,'wm.nii.gz');
    fsl_path = cfg.(ex_sub).segmentation.fsl;

    fs_aseg = niftiread(freesurfer_aseg_path);
    fs_aseg2d = fs_aseg(:,:,slice);
    img = labelOutlines3D(fs_aseg2d);

    % remove subcortical
    wm = niftiread(freesurfer_wm_path);
    wm2d = wm(:,:,slice);
    wm2d(wm2d>0) = 1;
    img(wm2d>0) = 0;

    % add fsl subcortical
    seg = niftiread(fsl_path);
    seg2d = seg(:,:,slice);
    seg2d = labelOutlines3D(seg2d);
    
    mask_outline = labelOutlines3D(mask2d);

    img = single(img) + single(seg2d) + single(mask_outline);
    img(img>0) = 1;
    
    % invert
    img(img > 0) = 99;
    img(~img) = 1;
    img(img==99) = 0;

    % remove empty rows/cols
    img(x_ind_rm,:) = [];
    img(:,y_ind_rm) = [];

    img = imrotate(img,90);

    nexttile(tld, img_tiles(end));
    imshow(img,[0, 1]);
    title("Volume", FontSize=FontSize.labels)


    % ---------------------------------------------------------------------
    % Export Regression Image with MRI Contrast inserts
    % ---------------------------------------------------------------------
    file_name1 = "/tmp/fig_baseline_regression.png";
    exportgraphics(fig,file_name1,Resolution=cfg.dpi,BackgroundColor="w");
    close(fig);

    % -------------------------------------------------------------------------
    % Brain slices
    % -------------------------------------------------------------------------
    n_sbplts = length(reg_names);
    clr = [1 1 1].* 0.5;
    fig0 = figure(WindowState="maximized");
    tld = tiledlayout(fig0,tld_specs.GridSize(1), tld_specs.GridSize(2),...
        "TileSpacing",tld_specs.TileSpacing,"Padding",tld_specs.Padding);
    SPECS.color = [1 1 0];
    for jj = 1:n_sbplts
        ax = nexttile(tld, jj + 1);
        im = ppmi_image_slice('pd', reg_names_disp(jj),1,SPECS);
        imshow(im);
        title(strrep(reg_names_disp(jj),"massp_",""), FontSize=FontSize.labels)
    end
    annotation(fig0,'line',line_mrks{1,1}, line_mrks{1,2});
    annotation(fig0,'line',line_mrks{2,1}, line_mrks{2,2});

    line_mrks = flip(line_mrks,2);
    annotation(fig0,'line',line_mrks{1,1}, line_mrks{1,2});
    annotation(fig0,'line',line_mrks{2,1}, line_mrks{2,2});
    pause(.2)
    fig0.Position = fig_pos;
    pause(.2)
    file_name2 = '/tmp/fig_slices.png';
    exportgraphics(fig0,file_name2,Resolution=cfg.dpi,BackgroundColor="w");
    close(fig0);
    
    im2 = imread(file_name1);
    im1 = imread(file_name2);

    % Remove row padding from main image
    im2([1:10,end-50:end],:,:) = []; % remove frames
    im2 = removeWhitePadding(im2, 0, []); % unpad rows
    
    % Remove row padding from ROI image
    im1([1:10,end-2000:end],:,:) = []; % remove frames
    rowpadding = 20;
    im1 = removeWhitePadding(im1, rowpadding, []); % unpad rows and add 100 padding rows
    im1(1:rowpadding,:,:) = []; % remove upper padding
        
    % merge images
    im = [im1;im2];

    % Remove all padding from final image
    im(:,[1:10, end-10:end],:) = []; % remove frames
    im = removeWhitePadding(im, [], 10);   
end

% Save figure
if Export
    fig_dir = fullfile(cfg.outdir,"display_items/Figures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end

    file_name = fullfile(fig_dir,[sprintf('Figure%d',fignum) ...
        '_baseline_regression.png']);

    if BrainVisualization
        imwrite(im,file_name);
    else
        file_name = regexprep(file_name,".png$", "_noViz.png");
        exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    end

    fprintf("Figure %d saved in: %s\n", fignum, file_name);
end

