function drori2026_supplementary_figure1(EXPORT, force_reanalysis)

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

cfg = drori2026_config();
ANALYSIS_S1 = exploratory_regions_asym(force_reanalysis);

roi_names = ANALYSIS_S1.roi_names;
img_names = ANALYSIS_S1.img_names;

r2crit = ANALYSIS_S1.R2_critical_uncorrected;
Alpha = ANALYSIS_S1.Alpha;

% FIGURE: Forest plot of R^2
FontSize = struct;
FontSize.axes = 14;

fig = figure(WindowState="maximized");
tld = tiledlayout(fig,1,numel(img_names));

roi_disp_names = regexprep(roi_names, ["freesurfer", "dbsegment", "massp", "^_", "_^"], "");
roi_disp_names = regexprep(roi_disp_names, "_", " ");

for jj = 1:length(img_names)
    varnames0 = compose("%s_%s_Asym", roi_names, img_names(jj));
    varIdx = arrayfun(@(x) ismember(x, varnames0), ANALYSIS_S1.results_raw.ROI);

    results0 = ANALYSIS_S1.results_raw(varIdx,:);
    R2 = results0.R_squared;

    ax = nexttile(tld,jj);
    hold on
    y = 1:length(roi_names);
    % horizontal “CI-style” stems from 0 to R²
    for i = 1:length(roi_names)
        plot([0 R2(i)], [i i], 'k-', 'LineWidth', 1.5);
    end
    % point markers
    scatter(R2, y, 40, 'filled');
    hold off;

    set(ax, 'YDir', 'reverse');
    yticks(1:length(roi_names));
    ax.YGrid = 'on';
    ax.YLim = [0, length(roi_names)+1];
    ax.XLim = [0, 0.062];
    ax.FontSize = FontSize.axes;

    % Uncorrected critical R^2
    h=xline(r2crit, '--r',...
        LineWidth=1,...
        FontSize=FontSize.axes, LabelVerticalAlignment='top');

    % add markers for cutting image
    if jj<length(img_names)
        x = 0.045;
        text(x, ax.YLim(2)+5, '|', FontSize=1);
    end
    if jj > 1
        text(-0.005, ax.YLim(2)+5, '|', FontSize=1);
    end

    if jj==1
        yticklabels(roi_disp_names)
        h.Label = sprintf('uncorrected alpha = %.2f',Alpha);
        xlabel('R^2');
    else
        yticklabels('');
    end
    title(img_names(jj));

    % add a white box to create some separation between axes
    if jj > 1
        pause(1)
        pos = ax.Position;
        f = 0.005;
        ant = annotation(fig, "textbox", [pos(1)-4*f, pos(2)-f, 4*f, 2*f],...
            BackgroundColor="w",EdgeColor="none");
    end
end

pause(1);
% ADD PSEUDO AXES IN THE BACKGROUND
ax = findall(tld, 'Type', 'axes');
ax = flipud(ax);   % ensures tile order: 1,2,3,...

nRows = tld.GridSize(1);
nCols = tld.GridSize(2);
bgAx = gobjects(nRows,1);

for r = 1:nRows
    % Indices of tiles in this row
    idx = 1:nCols;

    axFirst = ax(idx(1));
    axLast  = ax(idx(end));

    % Compute bounding box spanning full row
    pos1 = axFirst.Position;
    posN = axLast.Position;

    bgPos = [
        pos1(1), ...
        pos1(2), ...
        posN(1) + posN(3) - pos1(1), ...
        pos1(4)
    ];

    % Create background axes
    bgAx(r) = axes(fig, ...
        'Position', bgPos, ...
        'XTick', [], ...
        'YTick', axFirst.YTick, ...
        'YTickLabel', {}, ...
        'YLim', axFirst.YLim,...
        'YDir', axFirst.YDir,...
        'FontSize',FontSize.axes);
    grid on
    % Push to background
    uistack(bgAx(r), 'bottom');

    arrayfun(@(a) set(a,'Box','off'),ax(idx));
%         arrayfun(@(a) set(a.YAxis,'Visible','off'),ax(idx(2:end)));
    arrayfun(@(a) set(a,'YTickLabel',''),ax(idx(2:end)));
end

% save figure
if EXPORT

    % Save figure
    fig_dir = fullfile(cfg.outdir,"display_items/SupplementaryFigures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end
    fignum = 1;
    file_name = fullfile(fig_dir,[sprintf('Supplementary_Figure%d',fignum) ...
        '_exploratory_rois.png']);

    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    
    % remove excessive intervals between plots
    im = imread(file_name);

    mask = rgb2gray(im) < 250;
    idx = find(mask(end-5, :)); % find markers for cutting

    ind = arrayfun(@(i) idx(i):idx(i+1), 1:2:length(idx)-1, 'un',0); % remove intervals between markers
    ind = cat(2, ind{:});
    im(:,ind,:) = [];

    % remove all outer padding
    mask = rgb2gray(im) < 250;
    [row, col] = find(mask);
    im = im(min(row):max(row), min(col):max(col), :);
    imwrite(im, file_name);
 
    fprintf("Figure %d saved in: %s\n", fignum, file_name);
end