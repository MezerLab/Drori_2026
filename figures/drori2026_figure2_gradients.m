function drori2026_figure2_gradients(Export, force_reanalysis, CortexRender)

% drori2026_gradients
%  Putamen gradients, GPe gradients, Group effect

Export = exist("Export", "var") && ~isempty(Export) && Export;

force_reanalysis = exist("force_reanalysis", "var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

% HYPER PARAMETERS
MAS = 1;
SINGLE_VISIT = 1;
INSET = CortexRender; % visualize localization post-hoc summary on roi rendering

parameters = ["t1","t2","pd"];
p_display_name = ["T1w","T2w","PDw"];

all_rois = {'Putamen', 'GPe'};

cfg = drori2026_config();
outdir = fullfile(cfg.outdir,'display_items');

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
FontSize.axes = 14;
FontSize.panel_letter = 20;
FontSize.stats = 12;


for roi_num = 1:length(GANALYSES)
    roi_output = GANALYSES{roi_num};

    roiname = roi_output.roi_name;
    roi_results = lmm_results(lmm_results.ROI==roiname,:);
    signif = roi_results.significant;
    InteractionExist = signif(roi_results.(' ')=="Position:ResearchGroup_PD")';


    Ax = findall(roi_output.figure, 'type', 'axes');
    Ax = flip(Ax);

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

%         BetaSign = sign(cellfun(@(x) x.Coefficients.Estimate(x.Coefficients.Name=="Position:ResearchGroup_PD"), ...
%             models(idx)));        
%         b(Beta{:,:}.*BetaSign < 0) = 0;
        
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
        EffectNames = {'Position','Position:ResearchGroup_PD'}; % relevant effects
    
        idx = lmm_results.Response==param & ...
            lmm_results.ROI==roiname & ...
            ismember(lmm_results.(" "),EffectNames) & ...
            lmm_results.("P_num FDR") < ALPHA;
    
        Beta_Coeff = lmm_results(idx,:);
        Beta_Coeff = renamevars(Beta_Coeff, " ", "Name");
        Beta_Coeff.Estimate_str = arrayfun(@(x) num2str(x,2),Beta_Coeff.("β_num"),'un',0);
    
        show_asterisks = 1;
        if show_asterisks
            Beta_Coeff.pValue_str = pVal2asterisks(Beta_Coeff.("P_num FDR"),levels);
            txt = cellfun(@(a,b,c) sprintf('%s %s \\beta = %s',a,b,c),...
                Beta_Coeff.pValue_str,Beta_Coeff.Name,Beta_Coeff.Estimate_str,...
                'un',0);
        else
            Beta_Coeff.pValue_str = Beta_Coeff.P;   

            % shorter description (no beta, only p value)
            txt = cellfun(@(a,c) sprintf('%s %s',a,c),...
                Beta_Coeff.Name,Beta_Coeff.pValue_str,...
                'un',0);
        end
    
        txt = strrep(txt,'Position','Gradient');
        txt = strrep(txt,'Gradient:ResearchGroup_PD','Gradient x Group');
    
        if ~isempty(txt)
            ax = Ax(jj);
            tx = mean(ax.XLim);
            ty = ax.YLim(2) - diff(ax.YLim)/10;
            Hor = 'center';
            text(ax,tx,ty,txt,Hor=Hor,Vert='top',Color=[29, 53, 87]/255,FontSize=FontSize.stats);
        end
    end
end

% -------------------------------------------------------------------------
% MAIN FIGURE
% -------------------------------------------------------------------------
pause(.5);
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
            pause(.5);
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
    end
    close(roi_output.figure);

    % ---------------------------------------------------------------------
    % Add ROI visualization inset
    % ---------------------------------------------------------------------
    pause(.5);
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
        
%         mrgrad_dir_name = sprintf("mrgrad-%s-%s-%dseg",lower(roiname),segname,nsegments);
%         if lower(roiname)=="sn" && segname == "massp"
%             mrgrad_dir_name = mrgrad_dir_name + "_alternativeAxes";
%         end
%         rg_dir = fullfile(config.group_analysis.mrgrad_dir,mrgrad_dir_name);

        ROI.(ROI_roiname).mrgrad.path = cfg.(lower(roiname)).mrgrad;
        ROI.(ROI_roiname).mrgrad.gradient = gradient;
        ROI.(ROI_roiname).display_name = roiname;

        tile_num = tile_num + 1;
        ax=nexttile(tld, tile_num);    

        [render_h] = ...
            ppmi_roi_rendering(ROI,ColorMap=ColorMap,...
            ColorBarTitle=ColorBarTitle,ParentAxes=ax,crange=crange, View=[-90, 0]);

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
TableS4 = lmm_results_minimal;
TableS5 = ROIdef;
% -------------------------------------------------------------------------
% SAVE FIGURE
% -------------------------------------------------------------------------
if Export
    file_name = "Figure2_gradients.png";
    if MAS
        file_name = regexprep(file_name,'.png$','_MAS.png');
    end
    if SINGLE_VISIT
        file_name = regexprep(file_name,'.png$','_Baseline.png');
    end
    
    file_name = fullfile(outdir,'Figures',file_name);
    if ~exist(fileparts(file_name),'dir')
        mkdir(fileparts(file_name));
    end
    exportgraphics(fig0,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    close(fig0);
    fprintf("Figure 2 saved in: %s\n",file_name);

    tbl_outdir = fullfile(outdir,'SupplementaryTables');
    if ~exist(tbl_outdir, "dir")
        mkdir(tbl_outdir);
    end

    tbl_num = 4;
    file_name = fullfile(tbl_outdir,sprintf("Supplementary_Table%d_LMM.xlsx",tbl_num));
    writetable(TableS4,file_name,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, file_name);

    tbl_num = 5;
    file_name = fullfile(tbl_outdir,sprintf("Supplementary_Table%d_SubregionalROIdefinition.xlsx",tbl_num));
    writetable(TableS5,file_name,WriteVariableNames=true, WriteRowNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, file_name);

end

% -------------------------------------------------------------------------
function ax = mrgrad_fig_mark_gradient_positions(ax,positions,Color,Sign,ty,varargin)
% For post-hoc marking of specified positions
% positions is a logical index of positions

if ~any(positions)
    return
end

if ~exist('Color','var') || ~isnumeric(Color) || length(Color)~=3
    Color = [245, 230, 99]/255;
    sign_color = [0 0 0];
else
    sign_color = Color;
end

if ~exist('Sign','var')
    Sign = [];
end

w = diff(ax.XLim)/(length(positions)*2); % specify the half-width of each pach
if isempty(Sign)

    % convert position indices to ranges
    [~,ranges] = array_to_range(find(positions));
    
    % convert ranges to original values
    position_vals = linspace(ax.XLim(1),ax.XLim(2),length(positions));
    ranges = cellfun(@(y) arrayfun(@(x) position_vals(ismember(1:length(positions),x)),y),ranges,'un',0);
    
    if ~isempty(ax.Legend)
        lgd_autoupdate = ax.Legend.AutoUpdate;
        ax.Legend.AutoUpdate = "off";
    end
    xlm = ax.XLim;
    ylm = ax.YLim;
    cellfun(@(x) patch(ax, [x(1)-w,x(end)+w,x(end)+w,x(1)-w],[ylm(1),ylm(1),ylm(2),ylm(2)],...
        Color,'EdgeColor','none','FaceAlpha',0.3), ranges);
    ax.XLim = xlm;
    ax.YLim = ylm;

    if ~isempty(ax.Legend)
        ax.Legend.AutoUpdate = lgd_autoupdate;
    end
    % move patches to the background
    h=get(gca,'Children');
    uistack(h(1:length(ranges)),'down',length(h)-1);
else
    position_vals = linspace(ax.XLim(1),ax.XLim(2),length(positions));
    position_vals = position_vals(positions);
    if ~exist('ty','var') || isempty(ty)
        ty = ax.YLim(2) - (ax.YLim(2)-ax.YLim(1))/15;
    end
    for tx = position_vals
        text(ax, tx,ty,Sign,varargin{:},HorizontalAlignment='center',Color=sign_color);
    end
end


% -------------------------------------------------------------------------
function symbols = pVal2asterisks(pVals,levels)

% example: levels = [.05, .0001, .000001];

if ~isequal(levels,sort(levels,"descend"))
    error('Provide pval levels in descending order');
end

idx_all = zeros(size(pVals));


idx_signif = arrayfun(@(x) find(x < levels,1,'last'),pVals(pVals<levels(1)));
idx_all(pVals<levels(1)) = idx_signif;

Sym = '*';
symbols = arrayfun(@(x) repmat(Sym,1,x),idx_all,'un',0);

symbols(cellfun(@isempty, symbols)) = {'n.s.'};