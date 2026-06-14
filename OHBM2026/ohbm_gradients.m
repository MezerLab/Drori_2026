% drori2026_gradients -- OHBM POSTER
%  Putamen gradients, GPe gradients, Group effect

close all
cfg = drori2026_config();
meta = readtable(cfg.dataset.meta);

force_reanalysis = 0;

% HYPER PARAMETERS
EXPORT = 1;
MAS = 1;
SINGLE_VISIT = 1;
PostHocPositions = 1; % highlight post-hoc positions per contrast
INSET = 0; % visualize localization post-hoc summary on roi rendering
smooth_data = 0;

outdir = fullfile(cfg.outdir,'OHBM2026');
dpi = cfg.dpi;
parameters = ["t1","t2","pd"];
p_display_name = ["T1w","T2w","PDw"];

all_rois = {'Putamen', 'GPe'};
% -------------------------------------------------------------------------

idx_study = drori2026_study_filter();
idx_baseline = meta.Visit == "Baseline";
if SINGLE_VISIT
    idx_study = idx_study & idx_baseline;
end
idx_pd = idx_study & meta.ResearchGroup == "PD";
idx_hc = idx_study & meta.ResearchGroup == "Control";

% -------------------------------------------------------------------------
% GRADIENT ANALYSIS PER ROI (Drori 2026)
% Gradient visualization, mixed-effect modeling and post-hoc analysis
% -------------------------------------------------------------------------
GANALYSES = cell(size(all_rois));
ph_flag = 0;
for roi_num = 1:length(all_rois)
    roiname = all_rois{roi_num};
    roi_output = analyze_mrgrad_gradients(roiname, ph_flag, force_reanalysis);
    GANALYSES{roi_num} = roi_output;
end

% ---------------------------------------------------------------------
% PREPARE MODELS TABLE
% ---------------------------------------------------------------------
% LMM Results Table
lmm_results = cellfun(@(x) x.lmm_results, GANALYSES, 'un',0);
lmm_results = cat(1, lmm_results{:});

% ---------------------------------------------------------------------
% Multiple comparisons correction correction - across ROIs, contrasts
% Per effect (hypothesis)
% ---------------------------------------------------------------------
ALPHA = 0.05;
effect_names = string(GANALYSES{1}.models{1}.Coefficients.Name(2:end));
for jj = 1:length(effect_names)
    idx = lmm_results.(" ")==effect_names(jj);
    lmm_results.("P_num FDR")(idx) = ...
        mafdr(lmm_results.P_num(idx), 'BHFDR', true);

    lmm_results.("P FDR")(idx) = compose("%.2g",lmm_results.("P_num FDR")(idx));
end
lmm_results.significant = single(lmm_results.("P_num") < ALPHA);

lmm_results_minimal = removevars(lmm_results, ["ROI","Response","P_num","β_num","P_num FDR"]);
disp(lmm_results_minimal);

% -------------------------------------------------------------------------
% Post Hoc analysis (using corrected comparisons)
% -------------------------------------------------------------------------
FontSize = struct;
FontSize.axes = 20;
FontSize.panel_letter = 20;
FontSize.stats = 20;


for roi_num = 1:length(GANALYSES)
    roi_output = GANALYSES{roi_num};

    roiname = roi_output.roi_name;
    roi_results = lmm_results(lmm_results.ROI==roiname,:);
    signif = roi_results.significant;
    InteractionExist = signif(roi_results.(' ')=="Position:ResearchGroup_PD")';


    Ax = findall(roi_output.figure, 'type', 'axes');
    Ax = flip(Ax);

    % Enlrage gray text
    yline_texts = findall(roi_output.figure, 'type', 'ConstantLine');

    arrayfun(@(x) set(x, 'FontSize', 16), yline_texts);
    arrayfun(@(x) set(x, 'FontWeight', 'normal'), yline_texts);
    

    models = roi_output.models;
    parameters = roi_output.parameters;

    roi_output.posthoc_results = cell(size(models));
    roi_output.interaction = InteractionExist;
    roi_output.posthoc_summary = table;

    if any(InteractionExist)
        for jj = 1:length(models)
            if ~InteractionExist(jj)
                continue
            end
            
            warning("off")
            [~,~, ph] = lme_posthoc(models{jj},ALPHA,'ResearchGroup');
            warning("on")
            ph.Properties.RowNames = ph.Name;
            ph.CI = ph.Upper-ph.Estimate;
        
            roi_output.posthoc_results{jj} = ph;
    
            % Highlight post hoc positions
            signif = ph.H1;
            mrgrad_fig_mark_gradient_positions(Ax(jj),signif);
        end

    
        % -------------------------------------------------------------------------
        % Subregional Analysis: Localization summary across significant contrasts
        % -------------------------------------------------------------------------
        ph = roi_output.posthoc_results;
        idx = InteractionExist>0;
        Beta = cellfun(@(t, p) renamevars(t(:,'Estimate'),'Estimate',p), ...
            ph(idx), cellstr(parameters(idx)), 'un', 0);
        Beta = cat(2,Beta{:});


        b = Beta{:,:};
        
        mean_abs_beta = mean(abs(b),2); % mean coefficient
        
        % ANALYSIS: choose "high" mean beta values, based on Robust z-score using MAD
        a = mean_abs_beta';
        med = median(a); % median
        mad_val = mad(a,1); % median absolute deviation (mad)
        z = (a - med) / (1.4826*mad_val); % The value 1.4826 is a scaling constant that makes the median absolute deviation (MAD) comparable to the standard deviation for normally distributed data

%         z = zscore(a);
        highValsIdx = z > 0.5;
        real_positions = ph{find(idx,1)}.TruePosition';
    
        PostHocSummary = table;
        PostHocSummary.("Node") = (1:length(mean_abs_beta))';
        PostHocSummary.("Position") = real_positions(:);
        PostHocSummary.("Mean Abs. β") = mean_abs_beta;
        PostHocSummary.("z(β) > 0.5") = single(highValsIdx(:));
    
        highVal_nodes = PostHocSummary.("Node")(PostHocSummary.("z(β) > 0.5")>0);
        fprintf(2,"ROI %s high posthoc mean-abs-beta (> 0.5 sd(z)): %s\n",roiname, strjoin(string(highVal_nodes),","));

        roi_output.posthoc_summary = PostHocSummary;
    else
        fprintf(2, 'No significant Position*PD interactions\n');
    end

    GANALYSES{roi_num} = roi_output;  


    % ---------------------------------------------------------------------
    % Visualize corrected statistics and post hoc subregional analysis
    % ---------------------------------------------------------------------

    for jj = 1:length(parameters)
        roiname = roi_output.roi_name;
        param = p_display_name(jj);
    
        % -------------------------------------------------------------
        % Display Statistics (beta coefficients)
        % -------------------------------------------------------------
        ALPHA = .05;
        levels = [ALPHA, .0001, 10e-8];
        EffectNames = {'Position:ResearchGroup_PD'}; % relevant effects
    
        idx = lmm_results.Response==param & ...
            lmm_results.ROI==roiname & ...
            ismember(lmm_results.(" "),EffectNames) & ...
            lmm_results.("P_num FDR") < ALPHA;
    
        Beta_Coeff = lmm_results(idx,:);
        Beta_Coeff = renamevars(Beta_Coeff, " ", "Name");
        Beta_Coeff.Estimate_str = arrayfun(@(x) num2str(x,2),Beta_Coeff.("β_num"),'un',0);
    

        Beta_Coeff.pValue_str = arrayfun(@(p) string(pval_str(p)), Beta_Coeff.("P_num FDR"));
        txt = [string(Beta_Coeff.Name); string(Beta_Coeff.pValue_str)];

    
        txt = strrep(txt,'Position','Gradient');
        txt = strrep(txt,'Gradient:ResearchGroup_PD','Gradient x Group');
    
        if ~isempty(txt)
            ax = Ax(jj);
            tx = ax.XLim(1) + diff(ax.XLim)/3;
            ty = ax.YLim(2) - diff(ax.YLim)/10;
            Hor = 'left';
            text(ax,tx,ty,txt,Hor=Hor,Vert='top',Color=[29, 53, 87]/255,...
                FontSize=FontSize.stats, FontWeight="bold");
        end
    end
end

% -------------------------------------------------------------------------
% MAIN FIGURE
% -------------------------------------------------------------------------

legend_loc = 'southeast';
rows = numel(all_rois);
cols = numel(parameters) + INSET;
fig0 = figure(WindowState="maximized", Color='w');
tld = tiledlayout(fig0, rows, cols, TileSpacing="loose", Padding="loose");

for roi_num = 1:rows
    roiname = all_rois{roi_num};

    roi_output = GANALYSES{roi_num};
    
    % ---------------------------------------------------------------------
    % Reparent axes of ROI gradients to main figure
    % ---------------------------------------------------------------------
    srcAx = flip(findall(roi_output.figure,'type','axes'));
    lgd = findall(roi_output.figure,'type','legend');
    for k = 1:cols - INSET
        src = srcAx(k);
        if k==1
            src = [src, lgd]; % A legend must be copied with its associated axes. Use a vector input with COPYOBJ in order to copy the legend and axes together.
        end
    
        % Reparent axis to tile k
        newAx = copyobj(src, tld); % Copy axis graphics
        ax = findall(newAx,'Type','axes');
        tile_num = k + (roi_num-1)*cols;
        ax.Layout.Tile = tile_num;
    
        % Add ROI Name on the left panel 
        if k==1
            % Vertical ROI title line
            ttl_clr = [1, 1 ,1] *0.5;
            axPos = ax.Position;
            xLine = 0.01;   % left of column 2
            yLine = [axPos(2) axPos(2)+axPos(4)]; % axis height
            annotation(fig0,'line', ...
                [xLine xLine], yLine, ...
                'LineWidth',1.5, 'Color',ttl_clr);
            % Vertical ROI title
            xMid = xLine;
            yMid = mean(yLine);
            ttl = roiname;
            hTxt=annotation(fig0,'textbox', [xLine, yMid, 0.1 0.1], ...
                'String',ttl, 'Rotation',90, 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', 'LineStyle','none', ...
                'BackgroundColor','w', 'FontWeight','bold', 'FontSize',FontSize.axes, ...
                'Color',ttl_clr, 'FitBoxToText', 'on');
            % Center textbox EXACTLY on line midpoint
            pause(.5);
            hTxt.Position(1) = xMid + hTxt.Position(4)/3;
            hTxt.Position(2) = yMid - hTxt.Position(3)/1.2;
        end
    
        % add panel letter
        ann=subplot_letter(ax,tile_num,[],[],FontSize=FontSize.panel_letter);

        ax.FontSize = FontSize.axes;
        ax.XLabel.String = regexprep(ax.XLabel.String, "     ", "  ");
    end
    close(roi_output.figure);

    % ---------------------------------------------------------------------
    % Add ROI visualization inset
    % ---------------------------------------------------------------------
    if INSET %&& any(roi_output.interaction)

        interaction = any(roi_output.interaction);

        if interaction
            mean_abs_beta = roi_output.posthoc_summary.("Mean Abs. β");
        else
            mean_abs_beta = zeros(nsegments,1);
        end
        gradient = mean_abs_beta';
        crange = minmax(abs(gradient));
    
        ColorBarTitle = "Mean Abs. \beta";        
        ColorMap = matplotlib_colormaps().warmcool;
        ColorMap(1:45,:) = [];
%         ColorMap = [0 0 0; ColorMap];

        ROI = struct;

        nsegments = cfg.(lower(roiname)).nsegments;
        segname = cfg.(lower(roiname)).segmentation;
        ROI_roiname = "Left_"+roiname;
        ROI.(ROI_roiname).segname = segname;
        ROI.(ROI_roiname).label = cfg.(lower(roiname)).labels(1);
        
        ROI.(ROI_roiname).mrgrad.path = cfg.(lower(roiname)).mrgrad;
        ROI.(ROI_roiname).mrgrad.gradient = gradient;
        ROI.(ROI_roiname).display_name = roiname;

        tile_num = tile_num + 1;
        ax=nexttile(tld, tile_num);    

        [render_h] = ...
            ppmi_roi_rendering(ROI,ColorMap=ColorMap,...
            ColorBarTitle=ColorBarTitle,ParentAxis=ax,crange=crange, View=[-90, 0]);

        render_h.colorbar.FontSize = FontSize.axes;
        render_h.colorbar.Ruler.TickLabelRotation=0;
    
        render_h.AP_text.A{1}.FontSize = FontSize.axes;
        render_h.AP_text.P{1}.FontSize = FontSize.axes;
    
        render_h.line_plot{1}.Color = [0 0 0];

        if ~interaction
            delete(render_h.colorbar);
        end


        axis tight

        subplot_letter(ax,tile_num,[],ann.Position(2),FontSize=FontSize.panel_letter);   
    end
end

lgd = findall(fig0, 'type', 'legend');
arrayfun(@(x) set(x, 'Location', 'southeast'), lgd);


% ---------------------------------------------------------------------
% Subregional definitions
% ---------------------------------------------------------------------
ROIdef = table;
for jj = 1:length(GANALYSES)
    g = GANALYSES{jj};
    if any(g.interaction)
        nodes = g.posthoc_summary.("Node")(g.posthoc_summary.("z(β) > 0.5") > 0)';
        pos = g.posthoc_summary.("Position")(g.posthoc_summary.("z(β) > 0.5") > 0)';
        ROIdef{g.roi_name, 'z(β) > 0.5 nodes'} = ...
            string(array_to_range(nodes)) + " / "+height(g.posthoc_summary);
        ROIdef{g.roi_name, 'z(β) > 0.5 Position'} = strjoin(string(pos([1, end])), '-')  ...
            + " / 1";
    end
end
fprintf("-----------------------------------------------------\n");
fprintf("Subregional 'hotspots':\n");
fprintf("-----------------------------------------------------\n");
disp(ROIdef);

% -------------------------------------------------------------------------
% POST ADJUSTMENTS
% -------------------------------------------------------------------------
% LEGEND: Remove redundant legends, update location
lgd = findall(fig0,'type','legend');
all_same = all(arrayfun(@(x) isequal(x.String, lgd(1).String), lgd));
if numel(lgd)>1 && all_same
    delete(lgd(1:end-1));
    lgd = lgd(end);
end
for kk = 1:length(lgd)
    lgd(kk).Position(2) = lgd(kk).Position(2) + 0.01;
end

% Prepare final table
TableS3 = lmm_results_minimal;
TableS4 = ROIdef;
% -------------------------------------------------------------------------
% SAVE FIGURE
% -------------------------------------------------------------------------
if EXPORT
    file_name = "Figure2_gradients.png";
    if MAS
        file_name = regexprep(file_name,'.png$','_MAS.png');
    end
    if SINGLE_VISIT
        file_name = regexprep(file_name,'.png$','_Baseline.png');
    end
    
    file_name = fullfile(outdir,'Figures',file_name);
    exportgraphics(fig0,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    close(fig0);
    fprintf("Figure 2 saved in: %s\n",file_name);
end
