function ANALYSIS2 = basal_ganglia_asym_multi_mri(force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;
Export = 1;

% Drori 2026 configuration
cfg = drori2026_config();

analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis2_multi_mri.mat");

if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS2 = load(analysis_output).ANALYSIS2;
else

ANALYSIS1 = basal_ganglia_asym(0);
t = ANALYSIS1.feature_table_full;


% study filter
idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";
idx_pd = idx_study & t.ResearchGroup == "PD";


reg_names = ["massp_SN", "PP", "PGPe"];
reg_names_disp = ["SN", "PP", "PGPe"];
img_names = ["T1w", "T2w", "PDw"];
meas_names = [img_names, "Volume"];
responseVar = "UPDRS3_Asym";


reg_specs = struct;
reg_specs.("massp_SN").meas = ["T2w","PDw", "Volume"];
reg_specs.("PP").meas = ["T2w","PDw","T1w"];
reg_specs.("PGPe").meas = ["PDw","T1w"];


varnames_all = arrayfun(@(x) ...
    compose("%s_%s_Asym", x, meas_names), ...
    reg_names, 'un', 0);

varnames_selected = arrayfun(@(x) ...
    compose("%s_%s_Asym", x, reg_specs.(x).meas), ...
    reg_names, 'un', 0);

meas_selected = arrayfun(@(x) ...
    reg_specs.(x).meas, ...
    reg_names, 'un', 0);


% -------------------------------------------------------------------------
% PCA within-region, on selected MRI measurements
% We compute the PCA on PD subjects at baseline, and apply PCA loadings on
% other visits for subsequent analysis
% -------------------------------------------------------------------------
pca_summary = table(strings(3,1), nan(3,1), ...
          'VariableNames', ["PCA_variables", "PC1_explained"], 'RowNames',reg_names);
for rr = 1:length(reg_names)
    vars = varnames_selected{rr};

    % compute using v1 only
    idx_pca_fit = idx_pd & idx_baseline;
    X = t{idx_pca_fit,vars};
    X(any(isnan(X),2), :) = [];

    % Standardize using v1 data
    mu = mean(X);
    sigma = std(X);

    x_all = t{:,vars};
    z_all = (x_all - mu) ./ sigma;

    % compute PCA using v1
    z_v1 = z_all(idx_pca_fit, :);
    [coeff_v1, score_v1, ~, ~, explained_v1] = pca(z_v1);

    % Project on all data
    PC1 = z_all * coeff_v1(:,1);

    % Store PC1 scores
    t.(reg_names(rr) + "_PC1") = PC1;

    pca_summary{reg_names(rr), "PCA_variables"} = strjoin(vars,", ");
    pca_summary{reg_names(rr), "PC1_explained"} = round(explained_v1(1));
    
end
disp(pca_summary);

multi_vars = varnames_selected;
multi_meas = meas_selected;

terms_multi_reg = cellfun(@(x) strjoin(x,' + '), multi_vars);
terms_pc1 = reg_names+"_PC1";

t0 = t(idx_pd & idx_baseline,:);
formula_multireg = compose("%s ~ %s",responseVar, terms_multi_reg);
formula_pca = compose("%s ~ %s",responseVar, terms_pc1);


ANALYSIS2 = struct;
ANALYSIS2.feature_table_full = t;
ANALYSIS2.feature_table = t0;

ANALYSIS2.multireg.measurements = multi_meas(:);
ANALYSIS2.multireg.varnames = multi_vars(:);
ANALYSIS2.multireg.terms = terms_multi_reg(:);
ANALYSIS2.multireg.formula = formula_multireg(:);


ANALYSIS2.pca.measurements = meas_selected(:);
ANALYSIS2.pca.varnames = varnames_selected(:);
ANALYSIS2.pca.terms = terms_pc1(:);
ANALYSIS2.pca.formula = formula_pca(:);

for mdl_type = ["multireg", "pca"]
    ANALYSIS2.(mdl_type).models = cell(size(ANALYSIS2.(mdl_type).formula));
    for jj = 1:length(ANALYSIS2.(mdl_type).formula)
        ANALYSIS2.(mdl_type).models{jj} = fitlm(t0,ANALYSIS2.(mdl_type).formula(jj));
    end
end

% -------------------------------------------------------------------------
% Nested F-test
Nested = table;
Nested.delta_R2 = nan(length(reg_names),1);
Nested.p = nan(length(reg_names),1);
Nested.Properties.RowNames = reg_names_disp(:);
for jj = 1:length(reg_names)

    % Find the ROI's best single-contrast model
    roi_name = reg_names(jj);
    roi_results = ANALYSIS1.results(startsWith(ANALYSIS1.results.Variable,roi_name), :);
    [~,best_idx] = max(roi_results.R_squared);
    roi_best = roi_results.("MRI Measurement")(best_idx);

    roi_best = strjoin([roi_name, roi_best, "Asym"], "_");

    mdl_single = ANALYSIS1.models{ANALYSIS1.varnames==roi_best};

    mdl_multi = ANALYSIS2.multireg.models{jj};
    Nested{reg_names_disp(jj), "delta_R2"} = mdl_multi.Rsquared.Ordinary - mdl_single.Rsquared.Ordinary;
    Nested{reg_names_disp(jj), "p"} = nested_pvalue(mdl_single, mdl_multi);
end
Nested.p_FDR = mafdr(Nested.p, "BHFDR", true);
Nested.p_FDR_str = arrayfun(@(p) string(pval_str(p)), Nested.p_FDR);

ANALYSIS2.multireg.nested_f_test = Nested;

fprintf("Multi-MRI Multiple-Regression Results: Improvement against best single-measurement model")
disp(Nested);


% -------------------------------------------------------------------------
% Supplementary Table for Multiple Regression Models
% -------------------------------------------------------------------------
T = [];
t0_z = t0;
all_vars = unique(cat(1,varnames_all{:}));
t0_z{:,all_vars} = zscore(t0_z{:,all_vars});
for jj = 1:length(terms_multi_reg)
    formula0 = sprintf("%s ~ %s",responseVar, terms_multi_reg(jj));
    mdl0 = fitlm(t0_z,formula0);
    tmp = mdl0.Coefficients;
    tmp.ci = coefCI(mdl0, 0.05);
    tmp(1,:) = [];

    tmp.("pValue_FDR") = mafdr(tmp.pValue, "BHFDR", true); % correction across contrasts (ROIs are analysed separately)
    str = split(string(tmp.Properties.RowNames),"_");
    tmp{:,["Model", "Contrast"]} = str(:,1:2);
    tmp.("β (95% CI)") = compose("%.2f (%.2f, %.2f)",tmp.Estimate, tmp.ci);
    tmp.("t (DF)") = compose("%.2g (%d)",tmp.tStat, mdl0.DFE);
    tmp = movevars(tmp,"SE","After", "β (95% CI)");
    tmp.SE = compose("%.2f", tmp.SE);
    tmp.("P") = compose("%.2g", tmp.pValue);
    tmp.("P FDR") = compose("%.2g", tmp.pValue_FDR);

    % Partial R^2 from t-statistic
    t2 = tmp.tStat.^2;
    partial_r2 = t2./ (t2 + mdl0.DFE);
    tmp.("partial R^2") = compose("%.2f", partial_r2);
    tmp = tmp(:,["Model","Contrast","β (95% CI)","SE","t (DF)","partial R^2","P","P FDR"]);
    T = [T; tmp];
end

fprintf("Multi-MRI Multiple-Regression Results: Unique contributions of MRI Measurements")
disp(T);

ANALYSIS2.multireg.unique_contributions = T;

% save results
save(analysis_output, "ANALYSIS2");


end

if Export

    % save table (Drori 2026 Supplementary Table 3)
    outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_num = 6;
    tbl_filename = fullfile(outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_multi_contrast_info.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(ANALYSIS2.multireg.unique_contributions,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end

