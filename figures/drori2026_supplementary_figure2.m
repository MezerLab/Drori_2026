function drori2026_supplementary_figure2(Export, force_reanalysis)

Export = exist("Export", "var") && ~isempty(Export) && Export;

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

cfg = drori2026_config;

ANALYSIS5_b = basal_ganglia_asym_group_diff(force_reanalysis);

y = ANALYSIS5_b.variable;
g = ANALYSIS5_b.grouping;
g_num = (g=="HC") + 1;

FontSize = struct;
FontSize.axes = 12;
FontSize.stats = 14;

c = [2,56,88]/255;

fig=figure;

% SCATTER OBSERVATIONS WITH JITTER
f=4;
hold on
for x0 = unique(g_num)'
    scatter(x0*ones(size(y(g_num==x0)))+((rand(size(y(g_num==x0)))-0.5)/f), y(g_num==x0),'s','MarkerEdgeColor',[.1 .1 .1]*8)
end

% BOXPLOT
boxplot(y, g, 'Color', c, 'notch', 'on');

axis square
ax = gca;
ax.YGrid = 'on';

% LINE WIDTH
ax = gca;
line_width = 1;
bplot_ax = ax.Children(1);
for jj = 1:length(bplot_ax.Children)
    bplot_ax.Children(jj).LineWidth = line_width;
end
ax.FontSize = FontSize.axes;

% P VALUE
p = ANALYSIS5_b.ttest2.p;
pval_str = sprintf('p < 10^{-%.0f}', ceil(-log10(p)) - 1);

tx = mean(ax.XLim);
ty = ax.YLim(2) - diff(ax.YLim)/5;
text(tx,ty,pval_str,'HorizontalAlignment','center','VerticalAlignment','bottom',...
    'FontName','Courier 10 Pitch','FontSize',FontSize.stats,'Color','k');

% MEAN
ax = findall(fig,'type','axes');
x = ax.XTick;
y_means = arrayfun(@(lbl) mean(y(g==lbl)), ["PD", "HC"]);
scatter(x(1), y_means(1), 'o', MarkerFaceColor=c, MarkerEdgeColor='none');
scatter(x(2), y_means(2), 'o', MarkerFaceColor=c, MarkerEdgeColor='none');

ylabel('Absolute PC1 score');

if Export
    % Save figure
    fig_dir = fullfile(cfg.outdir,"display_items/SupplementaryFigures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end
    fignum = 2;
    file_name = fullfile(fig_dir,[sprintf('Supplementary_Figure%d',fignum) ...
        '_GroupDifference.png']);

    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    fprintf("Supplementary Figure %d saved in: %s\n", fignum, file_name);
end

