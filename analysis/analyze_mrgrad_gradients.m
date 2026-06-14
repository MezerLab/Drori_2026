function [GradAnalysis] = analyze_mrgrad_gradients(roiname, visualize_posthoc, force_reanalysis)
% Computing gradient analysis based on mrGrad outputs for Drori 2026

if ~exist("visualize_posthoc", 'var') || isempty(visualize_posthoc)
    visualize_posthoc = true;
end

force_reanalysis = exist("force_reanalysis","var") && force_reanalysis;


cfg = drori2026_config();
analysis_output = fullfile(cfg.outdir, "analysis_output", sprintf("gradient_analysis_%s.mat", lower(roiname)));
if ~force_reanalysis && exist(analysis_output, 'file')
    GradAnalysis = load(analysis_output).GradAnalysis;
    return
end

diarypath = '/tmp/output.txt';
diary(diarypath)   % Start recording
fprintf(2, '=====================================================\n');
fprintf(2, 'Computing Drori 2026 gradient analysis for %s\n', upper(roiname));
fprintf(2, '=====================================================\n');


meta = readtable(cfg.dataset.meta, ReadRowNames=true);


MAS = 1;
SINGLE_VISIT = 1;
smooth_data = 0;
show_individuals = 0;

parameters = ["t1","t2","pd"];
p_display_name = ["T1w","T2w","PDw"];

% -------------------------------------------------------------------------
% Load UPDRS asymmetry
t = meta;
updrs = readtable(cfg.cohort.calc_motor, ReadRowNames=true);
updrs.UPDRS3_Asym = updrs.UPDRS3_Asymm;
t = join(t, updrs(:,"UPDRS3_Asym"), Keys='RowNames');

idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";
if SINGLE_VISIT
    idx_study = idx_study & idx_baseline;
end

idx_pd = idx_study & t.ResearchGroup == "PD";
idx_hc = idx_study & t.ResearchGroup == "Control";
% -------------------------------------------------------------------------

segname = cfg.(lower(roiname)).segmentation;
% nsegments = cfg.(lower(roiname)).nsegments;

% -------------------------------------------------------------------------
% MRGRAD: LOAD AND ADJUST (MAS/LAS/AVG, SMOOTH)
% -------------------------------------------------------------------------
% load mrgrad
rg_path = fullfile(cfg.(lower(roiname)).mrgrad,sprintf("mrGrad_%s.mat",lower(roiname)));

if exist(rg_path, 'file')
    RG = load(rg_path).RG;
else
    force_mrgrad = 0;
    generate_mrgrad_gradients(force_mrgrad);
end

% ---------------------------------------------------------------------
% Examine mrGrad segmentation (Matlab figure)
% ---------------------------------------------------------------------
if false
    fnames = fieldnames(RG);
    axis_name = 'axis1'; % region axis to display
    subIdx = false(size(RG.(fnames{1}).subject_ids));   % subjects indices to show (up to 30)
    subIdx(randperm(length(subIdx), 9)) = true; % 9 random subjects
    fig=mrgrad_axis_visualize(RG, axis_name, subIdx,...
        'pc_lines',1,'planes',0,'alpha',0.2,'ax_view',[-45, 45],'cmap','autumn');
end
% ---------------------------------------------------------------------
% Examine mrGrad segmentation using mrView (MRtrix3)
% ---------------------------------------------------------------------
if false
    fnames = fieldnames(RG);
    axis_name = 'axis1'; % region axis to display
    subIdx = false(size(RG.(fnames{1}).subject_ids));   % subjects indices to show (up to 30)
    subIdx = randperm(length(subIdx), 9); % 9 random subjects

    sub_ids = RG.(fnames{1}).subject_ids(subIdx);
    for ii = 1:length(subIdx)
        seg = dir(fullfile(rg_dir, "mrGradSeg", sub_ids{ii},"*.nii.gz"));
        seg = fullfile({seg.folder}', {seg.name}');
        im = RG.(fnames{1}).user_input_fields.map_list{subIdx(ii),1};
        cmd = sprintf('mrview -load %s -intensity_range 0,3 -interpolation 0 -overlay.load %s -overlay.threshold_min 1 -overlay.interpolation 0 -overlay.load %s -overlay.threshold_min 1 -overlay.interpolation 0 -plane 2',...
            im,seg{1},seg{2});
        system(cmd);
    end
end
% ---------------------------------------------------------------------
% Quantify segment sizes
% ---------------------------------------------------------------------
fnames = fieldnames(RG);
axis_num = 1; % region axis to display
SZ = cell(size(fnames));
fprintf('Control analysis: mrGrad segment size quantification\n');
fprintf('-----------------------------------------------------\n');
for jj = 1:length(fnames)
    data = RG.(fnames{jj}).individual_data;
    idx = cellfun(@isempty, data);
    data(idx) = [];

    sz = cellfun(@(x) cellfun(@length, x(axis_num).segment_inds_linear), data, 'un', 0);
    sz = cat(2, sz{:});

    sz_tbl = table;
    sz_tbl.Min = min(sz,[],2);
    sz_tbl.Max = max(sz,[],2);
    sz_tbl.Mean = round(mean(sz,2));
    sz_tbl.SD = round(std(sz,[],2));
    sz_tbl.Properties.RowNames = string(1:height(sz_tbl));
    fprintf(2, "\n    %s segment sizes:\n", fnames{jj});

    % SZ_MIN is the min across left, right ROIs, per subject per segment.
    % We may remove from analysis points that are too small (outliers)
    if jj==1
        sz_min = sz;
    else
        sz_min = min(sz, sz_min);
    end

    % warn about consistently small segments
    roi_sz_mean = sum(sz_tbl.Mean);
    seg_sz_expected = roi_sz_mean/height(sz_tbl);
    sz_thresh = 0.3 * seg_sz_expected;
    sz_tbl.small = single(sz_tbl.Mean < sz_thresh);

    disp(sz_tbl);
    fprintf("%s mean size: %.1f\n  expected segment size: %.1f\n  Size threshold: %d\n", ...
        fnames{jj}, roi_sz_mean, seg_sz_expected, ceil(sz_thresh));
    if any(sz_tbl.small)
        warning("%s small segments: #%s", fnames{jj}, strjoin(string(find(sz_tbl.small)),", "));
    end

    SZ{jj} = sz_tbl;
end

% ---------------------------------------------------------------------
fprintf('-----------------------------------------------------\n');
fprintf('Modifying mrGrad output: LR avg, LAS/MAS, study subset\n');
fprintf('-----------------------------------------------------\n');

% Generate an average L, R
rg_avg = mrGrad_average_LR(RG);

% Replace AVG data with MAS data where available
if MAS
    warning("off");
    idx_rightmas = idx_pd & t.UPDRS3_Asym < 0; % right-body, left-putamen
    idx_leftmas = idx_pd & t.UPDRS3_Asym > 0; % left-body, right-putamen
%     idx_nomas =  idx_pd & t.UPDRS3_Asym == 0; % no asym, avg_putamen
    rg_RightMAS = mrGrad_subset(RG,idx_rightmas);
    rg_LeftMAS = mrGrad_subset(RG,idx_leftmas);

    % HC and no MAS: L,R average
    RG = rg_avg;

    % PD MAS: replace average with MAS
    for jj = 1:length(parameters)
        RG.(roiname).Results.("axis1_"+parameters(jj)).y{idx_rightmas,:} = ...
            rg_RightMAS.("Left_"+roiname).Results.("axis1_"+parameters(jj)).y{:,:};

        RG.(roiname).Results.("axis1_"+parameters(jj)).y{idx_leftmas,:} = ...
            rg_LeftMAS.("Right_"+roiname).Results.("axis1_"+parameters(jj)).y{:,:};
    end
    warning("on");
else
    RG = rg_avg;
end

% Smooth gradients
if smooth_data
    smoothing_window = smooth_data;
    rg_smooth = mrGrad_smooth(RG,smoothing_window);
    warning('Gradients are smoothed using gaussian-weighted moving average with window of %d',smoothing_window);
    RG = rg_smooth;
end

if ~isequal(RG.(roiname).user_input_fields.meta_row_id,t.Properties.RowNames)
    error('mrgrad rows differ from metadata rows. Update code');
end

% Apply study filter
RG = mrGrad_subset(RG, idx_study);
ResearchGroup = t.ResearchGroup(idx_study);

% -------------------------------------------------------------------------
% Assess reliability of gradient in HC subjects: per point
% -------------------------------------------------------------------------
fprintf('-----------------------------------------------------\n');
fprintf('Assessing reliability of gradients  (HC subjects)\n');
fprintf('-----------------------------------------------------\n');
% y: N x T
for jj = 1:length(parameters)
    y = RG.(roiname).Results.(sprintf("axis1_%s", parameters(jj))).y;
    y = y{ResearchGroup=="Control", :};
    N = size(y,1);
    z = zscore(y,0,2);

    noise_t = std(z,0,1,'omitnan');
    rel_t = 1 ./ (1 + noise_t);   % in (0,1], higher = more reliable
    stability = abs(rel_t);

    if any(stability < 0.6)
        warning('%s, %s GRADIENT STABILITY ANALYSIS: segments #%s unreliable.', ...
            roiname, parameters(jj), strjoin(string(find(stability < 0.6)), ", "));
    else
        fprintf("%s, %s: All segments stability > 0.6\n", roiname, parameters(jj));
    end
end

% -------------------------------------------------------------------------
% MIXED-EFFECTS LINEAR MODELING
% -------------------------------------------------------------------------
fprintf('-----------------------------------------------------\n');
fprintf('Computing Mixed-Effects Models\n');
fprintf('-----------------------------------------------------\n');
tbls_lme = mrGrad_for_lme_modeling(RG,1,ResearchGroup);
Models = cell(size(parameters));
lmm_results = [];
for jj = 1:length(parameters)
    param = parameters(jj);

    % LMM input table
    tbl = tbls_lme.(param);
    tbl.ResearchGroup = tbl.GroupName;
    tbl.SubjectID = extractBefore(tbl.subject_id, "_");
    tbl.SubjectID = categorical(grp2idx(tbl.SubjectID));
    tbl(isnan(tbl.Response),:) = [];
    tbl.Response = zscore(tbl.Response);

    % LMM
    formula = "Response ~ Position * ResearchGroup + (1|SubjectID)";
    Models{jj} = fitlme(tbl,formula);

    % Model Table
    ResponseName = p_display_name(jj);
    coeff = Models{jj}.Coefficients(2:end,:);
    N = length(Models{jj}.VariableInfo{"SubjectID","Range"}{1});

    tmptbl = table;
    tmptbl.(' ') = [strjoin([roiname,ResponseName],' '); string(coeff.Name)];
    tmptbl.('ROI') = repmat(string(roiname), height(tmptbl), 1);
    tmptbl.('Response') = repmat(ResponseName, height(tmptbl), 1);
    tmptbl.("β (95% CI)") = ["β (95% CI)"; compose("%.2g (%.2f, %.2f)",coeff.Estimate, coeff.Lower, coeff.Upper)];
    tmptbl.("t") = ["t"; compose("%.2f",coeff.tStat)];

    tmptbl.("N") = ["N"; compose("%d",repmat(N,height(tmptbl)-1,1))];
    tmptbl.("DF") = ["DF"; compose("%d",coeff.DF)];
    tmptbl.("P") = ["P"; compose("%.2g",coeff.pValue)];
    tmptbl.("P FDR") = ["P FDR"; nan(height(tmptbl)-1, 1)];
    tmptbl.("P_num") = [nan; coeff.pValue]; % temporarily save p values for correction across all contrasts
    tmptbl.("β_num") = [nan; coeff.Estimate];

    lmm_results = [lmm_results; tmptbl];
end

% P correction across MRI contrasts (within ROI)
% Actually, correction should be made only across models for each effect
% separately, and NOT across different effects

lmm_results.("P_num FDR") = nan(height(lmm_results), 1);
effect_names = string(coeff.Name);
for jj = 1:length(effect_names)
    idx = lmm_results.(" ")==effect_names(jj);
    lmm_results.("P_num FDR")(idx) = ...
        mafdr(lmm_results.P_num(idx), 'BHFDR', true);

    lmm_results.("P FDR")(idx) = compose("%.2g",lmm_results.("P_num FDR")(idx));
end

% idx_num = ~isnan(lmm_results.P_num);
% lmm_results.("P_num FDR") = nan(height(lmm_results), 1);
% lmm_results.("P_num FDR")(idx_num) = ...
%     mafdr(lmm_results.P_num(idx_num), 'BHFDR', true);

lmm_results_minimal = removevars(lmm_results, ["ROI","Response","P_num","β_num","P_num FDR"]);
disp(lmm_results_minimal);

% -------------------------------------------------------------------------
% POSTHOC LOCALIZATION ANALYSIS
% -------------------------------------------------------------------------
% In models where [position x group] interaction is significant, localize
% the source of interaction (positions that differ from minimal difference
% between groups)
fprintf('-----------------------------------------------------\n');
fprintf('Position x Group interaction Localization Post Hoc Analysis\n');
fprintf('-----------------------------------------------------\n');

ALPHA = 0.05;
signif = lmm_results.("P_num FDR") < ALPHA;
InteractionExist = signif(lmm_results.(' ')=="Position:ResearchGroup_PD");
PostHocResults = cell(size(Models));
PostHocSummary = table;
if any(InteractionExist)
    for jj = 1:length(Models)
        if ~InteractionExist(jj)
            continue
        end
        
        fprintf("%s ",p_display_name(jj));
        warning("off")
        [~,~, ph] = lme_posthoc(Models{jj},ALPHA,'ResearchGroup');
        warning("on")
        ph.Properties.RowNames = ph.Name;
        ph.CI = ph.Upper-ph.Estimate;
    
        PostHocResults{jj} = ph;
    end
    
    % -------------------------------------------------------------------------
    % Subregional Analysis: Localization summary across significant contrasts
    % -------------------------------------------------------------------------
    ph = PostHocResults;
    idx = InteractionExist;
    Beta = cellfun(@(t, p) renamevars(t(:,'Estimate'),'Estimate',p), ...
        ph(idx), cellstr(parameters(idx)), 'un', 0);
    Beta = cat(2,Beta{:});
    
    mean_abs_beta = mean(abs(Beta{:,:}),2); % mean coefficient

    disp(mean_abs_beta);
    
    % ANALYSIS: choose "high" mean beta values, based on Robust z-score using MAD
    a = mean_abs_beta';
    med = median(a); % median
    mad_val = mad(a,1); % median absolute deviation (mad)
    z = (a - med) / (1.4826*mad_val); % The value 1.4826 is a scaling constant that makes the median absolute deviation (MAD) comparable to the standard deviation for normally distributed data
    
    highValsIdx = z > 0.5;
    real_positions = ph{find(idx,1)}.TruePosition';

    PostHocSummary.("Node") = (1:length(mean_abs_beta))';
    PostHocSummary.("Position") = real_positions(:);
    PostHocSummary.("Mean Abs. β") = mean_abs_beta;
    PostHocSummary.("z(β) > 0.5") = single(highValsIdx(:));

    highVal_nodes = PostHocSummary.("Node")(PostHocSummary.("z(β) > 0.5")>0);
    fprintf(2,"ROI %s high posthoc mean-abs-beta (> 0.5 sd(z)): %s\n",roiname, strjoin(string(highVal_nodes),","));
else
    fprintf(2, 'No significant Position*PD interactions\n');
end

% -------------------------------------------------------------------------
% FIGURE: 1 ROI x 3 CONTRASTS
% -------------------------------------------------------------------------
fprintf('-----------------------------------------------------\n');
fprintf('Generating ROI figure\n');
fprintf('-----------------------------------------------------\n');

FontSize = struct;
FontSize.axes = 14;
FontSize.panel_letter = 20;
FontSize.stats = 12;

[F] = mrgrad_show_gradients(RG,...
    'error_name','SEM','group_labels',ResearchGroup,...
    'parameter_names', parameters, 'show_individuals', show_individuals);

fig = F.figure;
fig.Name = roiname;

% Update Axes properties: x-label, y-label, x tick labels, box on, font size
Ax = findall(fig,'type','axes');
Ax = flip(Ax);

arrayfun(@(ax) xlabel(ax, "anterior        \rightarrow        posterior"), Ax)
arrayfun(@(ax) set(ax, 'FontSize', FontSize.axes), Ax);
arrayfun(@(ax) set(ax, 'Box', 'on'), Ax);
arrayfun(@(ax) set(ax, 'XTickLabel', {}), Ax);
arrayfun(@(ax) ylabel(ax, p_display_name(parameters==ax.YLabel.String)), Ax)

% LEGEND: Remove redundant legends, update location, remove ROI name
lgd = findall(fig,'type','legend');
all_same = all(arrayfun(@(x) isequal(x.String, lgd(1).String), lgd));
if numel(lgd)>1 && all_same
    delete(lgd(1:end-1));
    lgd = lgd(end);
end
lgd.Location = 'northeast';
lgd.String = strrep(lgd.String, roiname+": ","");
lgd.AutoUpdate = 'off';

% -------------------------------------------------------------------------
% SET Y-LIMS according to data's range: roi mean + brain std
% -------------------------------------------------------------------------
for jj = 1:length(parameters)

    % ROI parameter mean (across all baseline subjects)

    if segname=="synthseg"
        segname0 = "freesurfer";
    else
        segname0 = segname;
    end
    tbl_roi = sprintf("%s_%s_mean.csv", parameters(jj), strrep(segname0,'fsl','fslfirst'));
    tbl_roi = fullfile(cfg.dataset.roi_stats, tbl_roi);

    if ~exist(tbl_roi, 'file')
        warning('NO STATS TABLE FOR THE PARAMETERxSEGMENTATION. Y-LIMS WERE NOT UPDATED.');
        continue
    end
    warning("off");
    tbl_roi = readtable(tbl_roi);
    warning("on");
    tbl_roi = tbl_roi(idx_study,contains(lower(tbl_roi.Properties.VariableNames),lower(roiname)));
    roi_mean = mean(tbl_roi{:,:},'all');

    % Brain parameter std
    tbl_brain = sprintf("%s_synthstrip_std.csv", parameters(jj));
    tbl_brain = fullfile(cfg.cohort.dir,"mri",tbl_brain);
    tbl_brain = readtable(tbl_brain);
    intracranial_std = mean(tbl_brain.intracranial,"omitnan");

    std_f = 0.5;
    param_range = roi_mean + std_f*[-1,1] * intracranial_std;
    Ax(jj).YLim = param_range;

    yline(Ax(jj),roi_mean,'--',Color=[1 1 1]*0.5,Label="ROI mean "+p_display_name(jj),...
        LabelHorizontalAlignment="left", LabelVerticalAlignment="top", FontWeight='bold');
    yline(Ax(jj),param_range(1),'-',Color=[1 1 1]*0.5,Label=sprintf(" – %.1f inracranial SD",std_f),...
        LabelHorizontalAlignment="left", LabelVerticalAlignment="top", FontWeight='bold')
    yline(Ax(jj),param_range(2),'-',Color=[1 1 1]*0.5,Label=sprintf(" + %.1f inracranial SD",std_f),...
        LabelHorizontalAlignment="left", LabelVerticalAlignment="bottom", FontWeight='bold');


    % number of ticks
    max_nticks = 7;
    if length(Ax(jj).YTick) > max_nticks
        Ax(jj).YTick = Ax(jj).YTick(1:2:end);
    end

end


if visualize_posthoc
    % -------------------------------------------------------------------------
    % MIXED-EFFECTS MODELING: DISPLAY STATS
    % -------------------------------------------------------------------------
    for jj = 1:length(parameters)
        param = p_display_name(jj);
    
        
        % -------------------------------------------------------------
        % Display Statistics (beta coefficients)
        % -------------------------------------------------------------
        ALPHA = .05;
        levels = [ALPHA, .0001, 10e-8];
        EffectNames = {'Position','Position:ResearchGroup_PD'}; % relevant effects
    
        idx = lmm_results.Response==param & ...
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
    
            %         txt = cellfun(@(a,b,c) sprintf('%s \\beta = %s, %s',a,b,c),...
            %             Beta_Coeff.Name,Beta_Coeff.Estimate_str,Beta_Coeff.pValue_str,...
            %             'un',0);
    
            % shorter description (no beta, only p value)
            txt = cellfun(@(a,c) sprintf('%s %s',a,c),...
                Beta_Coeff.Name,Beta_Coeff.pValue_str,...
                'un',0);
        end
    
        txt = strrep(txt,'Position','Gradient');
        txt = strrep(txt,'Gradient:ResearchGroup_PD','Gradient x Group');
    
    
        %     if any(contains(txt,'Gradient x Group'))
        %         txt(end:end+1) = textwrap(txt(end), 32);
        %     end
    
        if ~isempty(txt)
    
            %         ind = strfind(txt{:},' p ')+1;
            %         txt = {txt{:}(1:ind-1),txt{:}(ind:end)};
    
            ax = Ax(jj);
            tx = mean(ax.XLim);
            ty = ax.YLim(2) - diff(ax.YLim)/10;
            Hor = 'center';
    
            text(ax,tx,ty,txt,Hor=Hor,Vert='top',Color=[29, 53, 87]/255,FontSize=FontSize.stats);
        end
        % -------------------------------------------------------------
    end
    
    % -------------------------------------------------------------------------
    % POSTHOC LOCALIZATION ANALYSIS: MARK ON GRADIENTS
    % -------------------------------------------------------------------------
    % In models where [position x group] interaction is significant, localize
    % the source of interaction (positions that differ from minimal difference
    % between groups)
    if any(InteractionExist)
        for jj = 1:length(Models)
            if ~InteractionExist(jj)
                continue
            end
            ph = PostHocResults{jj};    
            signif = ph.H1;
    
            % Highlight post hoc positions
            if ~isempty(ph)
                mrgrad_fig_mark_gradient_positions(Ax(jj),signif);
            end
        end
    end

else
    warning('Do not visualize effects and post hoc analysis');
end
diary off % Stop recording

GradAnalysis = struct;
GradAnalysis.roi_name = roiname;
GradAnalysis.parameters = parameters;
GradAnalysis.figure = fig;
GradAnalysis.models = Models;
GradAnalysis.interaction = InteractionExist';
GradAnalysis.posthoc_results = PostHocResults;
GradAnalysis.posthoc_summary = PostHocSummary;
GradAnalysis.lmm_results = lmm_results;
GradAnalysis.log = fileread(diarypath);

% save results
save(analysis_output, "GradAnalysis");

