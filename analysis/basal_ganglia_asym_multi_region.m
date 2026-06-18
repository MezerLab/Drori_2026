function ANALYSIS3 = basal_ganglia_asym_multi_region(force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;
Export = 1;

% Drori 2026 configuration
cfg = drori2026_config();

analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis3_multi_region.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS3 = load(analysis_output).ANALYSIS3;

else

ANALYSIS2 = basal_ganglia_asym_multi_mri(0);
t = ANALYSIS2.feature_table_full;

% study filter
idx_study = drori2026_study_filter();
idx_pd = idx_study & t.ResearchGroup == "PD";


varnames = ANALYSIS2.pca.terms;
term = strjoin(varnames," + ");
formula = "UPDRS3_Asym ~ " + term;
visit_names = ["Baseline", "Month 12", "Month 24", "Month 48"];

models = cell(length(visit_names),1);
input_tables = cell(length(visit_names),1);

Nested = table;
Nested.delta_R2 = nan(1,1);
Nested.p = nan(1,1);
Nested.Properties.RowNames = "Baseline";

for jj = 1:length(visit_names)
    t0 = t(idx_pd & t.Visit==visit_names(jj),:);

    models{jj} = fitlm(t0, formula);
    input_tables{jj} = t0;

    % ---------------------------------------------------------------------
    % Nested F-test
    if visit_names(jj)=="Baseline"
        
        % Find the best single-ROI model
        R_squared = cellfun(@(x) x.Rsquared.Ordinary, ANALYSIS2.pca.models);
        [bestR, bestR_idx] = max(R_squared);
        
        mdl_single = ANALYSIS2.pca.models{bestR_idx};
        mdl_multi = models{jj};
    
        Nested{visit_names(jj), "delta_R2"} = mdl_multi.Rsquared.Ordinary - mdl_single.Rsquared.Ordinary;
        Nested{visit_names(jj), "p"} = nested_pvalue(mdl_single, mdl_multi);
        Nested.p_str = arrayfun(@(p) string(pval_str(p)), Nested.p);
    end
    
end

% -------------------------------------------------------------------------
% Supplementary Table for Multiple Regression Models
% -------------------------------------------------------------------------
T = [];
warning("off");
for jj = 1:length(visit_names)
    mdl0 = models{jj};
    tmp = mdl0.Coefficients;
    tmp.ci = coefCI(mdl0, 0.05);
    tmp(1,:) = [];

    % ADD WHOLE MODEL STATS
    tmp{1,"Model"} = visit_names(jj);
%     tmp{1, "R^2"} = sprintf("%.2f",mdl0.Rsquared.Ordinary);
%     tmp{1, "P"} = sprintf("%.2g",mdl0.ModelFitVsNullModel.Pvalue);

    tmp.("Variable") = tmp.Properties.RowNames;
    tmp.Properties.RowNames = {};
    tmp.("β (95% CI)") = compose("%.2g (%.2f, %.2f)",tmp.Estimate, tmp.ci);
    tmp.("t (DF)") = compose("%.2g (%d)",tmp.tStat, mdl0.DFE);
%     tmp = movevars(tmp,"SE","After", "β (95% CI)");
    tmp.("SE") = compose("%.2g", tmp.SE);
    tmp.("p") = compose("%.2g", tmp.pValue);

    p_fdr = mafdr(tmp.pValue, "BHFDR", true);
    tmp.("p FDR") = compose("%.1g",p_fdr(:));


    % Partial R^2 from t-statistic
    t2 = tmp.tStat.^2;
    partial_r2 = t2./ (t2 + mdl0.DFE);
    tmp.("Partial R^2") = compose("%.2f", partial_r2);
    tmp = tmp(:,["Model","Variable","β (95% CI)","SE","t (DF)","Partial R^2","p", "p FDR"]);
    T = [T; tmp];
end
warning("on");

vars_missing = "Model";
for jj = 1:length(vars_missing)
    T.(vars_missing(jj))(ismissing(T.(vars_missing(jj)))) = "";
end

T.Variable = regexprep(T.Variable, "_PC1", " Asym (PC1)");
T.Variable = regexprep(T.Variable, "massp_SN", "SN");

ANALYSIS3 = struct;
ANALYSIS3.visit_names = visit_names;
ANALYSIS3.input_table_full = t;
ANALYSIS3.input_tables = input_tables;
ANALYSIS3.varnames = varnames;
ANALYSIS3.models = models;
ANALYSIS3.n = cellfun(@(x) x.NumObservations, models');
ANALYSIS3.baseline_nested_f_test = Nested;
ANALYSIS3.results = T;

fprintf("Multi-Region Multiple-Regression Results: Unique contributions of Regions\n");
disp(T);

% save results
save(analysis_output, "ANALYSIS3");

end

% save results
if Export

    % save table (Drori 2026 Supplementary Table 4)
    outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_num = 7;
    tbl_filename = fullfile(outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_multi_roi_info.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(ANALYSIS3.results,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end
