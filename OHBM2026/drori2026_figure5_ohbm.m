function drori2026_figure5_ohbm(EXPORT)

fignum = 5;

cfg = drori2026_config();

ANALYSIS3 = basal_ganglia_asym_multi_region(0);
visit_names = ANALYSIS3.visit_names;
Nested = ANALYSIS3.baseline_nested_f_test;


FontSize = struct;
FontSize.axes = 14;
FontSize.panel_letter = 20;
FontSize.stats = 20;
close all
cols = numel(ANALYSIS3.models);
rows = 1;
fig=figure(WindowState="maximized"); pause(.5)
tld = tiledlayout(fig, rows, cols, TileSpacing="loose", Padding="loose");

for jj = 1:numel(ANALYSIS3.models)

    mdl = ANALYSIS3.models{jj};

    ax = nexttile(tld, jj);
    [~, h_scatter,h_text]=plot_mdl(mdl);
    delete(h_text);

    xline(0);
    yline(0);
    ylim([-20,20]);
    txt = regressfig_inset_summary(gca, mdl);

    txt.String(3:end) = [];
    txt.String = char(strjoin(string(txt.String), ", "));
    txt.FontSize = FontSize.stats;

    % ---------------------------------------------------------------------
    % Nested F-test
    if visit_names(jj)=="Baseline"
        txt_delta_r = sprintf("\\it\\DeltaR^2\\rm = %.2f",Nested{visit_names(jj), "delta_R2"});
        txt_p = regexprep(Nested{visit_names(jj), "p_str"}, "^p", "\\itp\\rm");

        tbh = text(-20,12,[txt_delta_r; txt_p], FontSize=14);

    end
    % ---------------------------------------------------------------------
    
    ttl = visit_names(jj) + sprintf(" (n = %d)",ANALYSIS3.n(jj));
    title(ttl);

    % add panel letter
    subplot_letter(ax,jj,[],[],FontSize=FontSize.panel_letter);

    if jj>2
        ylabel("");
        yticklabels('')
    else
        ax.YTickLabel([1,end]) = {''};
    end

    ax.FontSize = FontSize.axes;    
    str = strjoin(strrep(ANALYSIS3.varnames,"PC1","{PC1}"),", ");
    ax.XLabel.String = strrep(ax.XLabel.String, 'x', str);
    ax.XLabel.String = regexprep(ax.XLabel.String, "massp_SN", "SN");
    ax.YLabel.String = regexprep(ax.YLabel.String, "UPDRS3_Asym", "MDS-UPDRS-III Asym");
    
end

scatterplots = findall(fig,type='scatter');
arrayfun(@(x) set(x,'SizeData', 10), scatterplots);

if EXPORT
    % Save figure
    fig_dir = fullfile(cfg.outdir,"OHBM2026/Figures");
    if ~exist(fig_dir,'dir')
        mkdir(fig_dir);
    end

    file_name = fullfile(fig_dir,[sprintf('Figure%d',fignum) ...
        '_multi_roi_longitudinal.png']);

    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    fprintf("Figure %d saved in: %s\n", fignum, file_name);
end


