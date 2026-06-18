function ANALYSIS_S1 = exploratory_regions_asym(force_reanalysis)
% drori2026_exploratory_rois_asym.m
% Exploratory ROIs asym
% Run first section of drori2026_basal_ganglia_asym.m

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

cfg = drori2026_config();
analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis_s1_exploratory_rois.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS_S1 = load(analysis_output).ANALYSIS_S1;
    return
end

EXPORT = 1;

% asymmetry features
t = build_asym_features(cfg, 0, 1);

% study filter
idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";

idx_pd = idx_study & t.ResearchGroup == "PD";

t0 = t(idx_pd & idx_baseline,:);

varnames = t0.Properties.VariableNames;
idx = startsWith(varnames,...
    ["massp","dbsegment","freesurfer"]) ...
    & contains(varnames,"_T2w_Asym");


varnames = string(sort(varnames(idx)));
varnames = varnames(:);

roi_names = regexprep(varnames,"_T2w_Asym", "");
fs = startsWith(roi_names, 'freesurfer');
roi_names = [roi_names(~fs); roi_names(fs)];

% -------------------------------------------------------------------------
% Remove hypothesis ROIs from exploratory list
ANALYSIS1 = basal_ganglia_asym(0);
varnames_hypoth = ANALYSIS1.varnames;
hypoth_rois = regexprep(varnames_hypoth(contains(varnames_hypoth,"_T2w_Asym")),"_T2w_Asym", "");
roi_names = setdiff(roi_names,hypoth_rois, 'stable');

% -------------------------------------------------------------------------
% Also remove hypothesis ROIs from other segmentation methods
hypoth_rois_extended = ["dbsegment_CA", "dbsegment_PU", "dbsegment_NAC", ...
    "dbsegment_Caudate", "dbsegment_Putamen", "dbsegment_Nucleus_accumbens", ...
    "freesurfer_Accumbens", "freesurfer_Caudate", "freesurfer_Pallidum", "freesurfer_Putamen",...
    "massp_STN"];
roi_names(contains(roi_names, hypoth_rois_extended)) = [];

% -------------------------------------------------------------------------
% Also remove ROIs duplicates from multiple segmentation sources
roi_names_redundant = ["massp_RN", "dbsegment_THAL", "dbsegment_Thalamus", "dbsegment_Lateral_ventricle", "freesurfer_Cerebral_Cortex"];
roi_names(contains(roi_names,roi_names_redundant)) = [];

% -------------------------------------------------------------------------
% Also remove cerebellar WM (due to the bias correction)
roi_names_wm = "freesurfer_Cerebral_White_Matter";
roi_names(contains(roi_names,roi_names_wm)) = [];

fprintf(2, "Analyzing %d exploratory ROIs\n", length(roi_names));
fprintf(2, "Of those, %d cortical regions.\n", nnz(contains(roi_names,'_ctx_')));

% -------------------------------------------------------------------------
% variable names
img_names = ["T1w", "T2w", "PDw"];
varnames = compose("%s_%s_Asym", roi_names, img_names)';
varnames = varnames(:);

responseVar = "UPDRS3_Asym";
% -------------------------------------------------------------------------
% zscore all variables
t_exp = t0(:, [responseVar; varnames]);
t_exp{:,:} = zscore(t_exp{:,:});


% Fit models
formula = compose("%s ~ %s", responseVar, varnames);
models = arrayfun(@(f) fitlm(t_exp,f), formula, 'un', 0);

% r from Pearson's correlation
r = arrayfun(@(v) corr(t_exp.(v), t_exp.(responseVar)), varnames);

% R-squared from fitlm
R_squared = cellfun(@(mdl) mdl.Rsquared.Ordinary, models);

% P value from fitlm
pvalues = cellfun(@(mdl) mdl.Coefficients.pValue(2), models);

% Correct p values (Family 1)
pvalues_corr = mafdr(pvalues, BHFDR=true);
sig = pvalues_corr < 0.05;

% Summarize raw results in table
roiCol = varnames;
results = table;
results.ROI = roiCol(:);
results.r = r(:);
results.R_squared = R_squared(:);
results.p_value = pvalues(:);
results.p_value_FDR = pvalues_corr(:);
results.significant = single(sig);
results.marginally_significant = single(pvalues < 0.05 & ~single(sig));

% -------------------------------------------------------------------------
% SUPPLEMENTARY TABLE (UNUSED): EXPLORATORY ROIs MRI-MOTOR ASYMMETRY RESULTS
% -------------------------------------------------------------------------
T = results;
T.r = compose("%.3f", T.r);
T.R_squared = compose("%.2f", T.R_squared);
T.p_value = compose("%.2g", T.p_value);
T.p_value_FDR = compose("%.3g", T.p_value_FDR);


T_sig = T(T.significant+T.marginally_significant>0,:);

fprintf(2,'ONLY SIGNIFICANT/ MARGINAL (n=%d):\n',height(T_sig));
disp(T_sig);

% -------------------------------------------------------------------------
% Calculate R^2 critical (uncorrected p, ALPHA = 0.05)
ALPHA = 0.05;
N = height(t_exp);
df1 = 1;
df2 = N - 2;
q = ALPHA;
n = length(results.p_value);

Fcrit_unc = finv(1 - ALPHA, df1, df2);
r2crit_unc = Fcrit_unc / (Fcrit_unc + df2);

% % Calculate BH-FDR p-threshold ("Minimum to get >=1 FDR discovery");
% p_min1 = q / n; % minimal p to get at least 1 BH rejection
% F_min1  = finv(1 - p_min1, 1, df2);
% r2_fdr_min1 = F_min1 / (F_min1 + df2);
% -------------------------------------------------------------------------


ANALYSIS_S1 = struct;
ANALYSIS_S1.img_names = img_names;
ANALYSIS_S1.roi_names = roi_names;
ANALYSIS_S1.variable_names = varnames;
ANALYSIS_S1.input_table = t_exp;
ANALYSIS_S1.formula = formula;
ANALYSIS_S1.models = models;
ANALYSIS_S1.results_raw = results;
ANALYSIS_S1.results = T;
ANALYSIS_S1.results_sig = T_sig;
ANALYSIS_S1.Alpha = ALPHA;
ANALYSIS_S1.R2_critical_uncorrected = r2crit_unc;


if EXPORT
    % save results
    save(analysis_output, "ANALYSIS_S1");
end