function ANALYSIS1 = basal_ganglia_asym(force_reanalysis)

% Basal ganglia asymmetry analysis 1: baseline associations with UPDRS3
% asymmetry using T1w, T2w, PDw, and Volume.
% Generate Drori 2026 Table2

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

% Drori 2026 configuration
cfg = drori2026_config();

analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis1_simple_associations.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS1 = load(analysis_output).ANALYSIS1;
    return
end

EXPORT = 1;

% -------------------------------------------------------------------------
% Prepare Data
% -------------------------------------------------------------------------

% asymmetry features
t = build_asym_features(cfg, force_reanalysis, 1);

% study filter
idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";

idx_pd = idx_study & t.ResearchGroup == "PD";

% hypothesis rois
reg_name_hypoth = cfg.basal_ganglia_rois;


meas_names = ["T1w", "T2w", "PDw", "Volume"];

varnames = compose("%s_%s_Asym", reg_name_hypoth(:), meas_names)';
varnames = varnames(:);
responseVar = "UPDRS3_Asym";

t0 = t(idx_pd & idx_baseline, ["SubjectID", "ResearchGroup", "Visit", "SessionID", ...
    varnames(:)', responseVar]);

% Missing ROI data
idx = any(isnan(t0{:,varnames}),1);
if any(idx)
    fprintf("\nThe following ROIs have missing data:\n");
    disp(varnames(idx));
end
% Missing subject data
idx = any(isnan(t0{:,varnames}),2);
if any(idx)
    fprintf("The following subjects have missing data:\n");
    disp(fullfile(string(t0.SubjectID(idx)), t0.SessionID(idx)));
end
pause(.1);
% -------------------------------------------------------------------------
% PrePare output table

T = table;
T.Variable = varnames;

seg_roi_mri = regexprep(varnames, ["Accumbens_area","^PP_","^PGPe_"],...
    ["Accumbens", "mrGrad_"+["PP_","PGPe_"]]);
seg_roi_mri = split(seg_roi_mri,"_");

T{:, ["ROI", "Source", "MRI Measurement"]} = seg_roi_mri(:,[2,1,3]);

% Add volumetric description
T.("Volume_mean") = nan(height(T),1);
T.("Volume_sd") = nan(height(T),1);
for rr = 1:height(T)
    var = regexprep(T.Variable(rr), T.("MRI Measurement")(rr)+"_Asym", "Volume");
    vol = t.(var)(idx_pd & idx_baseline) / 1000;
    T.("Volume_mean")(rr) = mean(vol, "omitnan");
    T.("Volume_sd")(rr) = std(vol, 0, "omitnan");
    T.("Volume (cm^3)")(rr) = sprintf("%.2f ± %.2f", T.("Volume_mean")(rr), T.("Volume_sd")(rr));
end
T = movevars(T, "MRI Measurement", "After", "Volume (cm^3)");

% -------------------------------------------------------------------------
% SIMPLE ASYMMETRY ASSOCIATIONS: MOTOR ~ (REGION x MRI MEASUREMENT)
% -------------------------------------------------------------------------
OUTLIER_TEST = 0;
ALPHA = 0.05;

% Fit simple linear regression models (Region x Contrast combinations)
formula = compose("%s ~ %s", responseVar, varnames);
models = cell(size(formula));
for jj = 1:length(formula)
    t00 = t0;
    
    if OUTLIER_TEST
        perc = 2;
        v = t00{:,varnames(jj)};
        lo = prctile(v, perc);
        hi = prctile(v, 100-perc);

        idx = v < lo | v > hi;
        
        t00(idx,:) = [];
        if any(idx)
            warning("%s: Removed %d outliers", varnames(jj), nnz(idx));
        end
    end

    models{jj} = fitlm(t00,formula(jj));
end

% r from Pearson's correlation
r = arrayfun(@(v) corr(t0.(v)(~isnan(t0.(v))), t0.(responseVar)(~isnan(t0.(v)))), varnames);

% R-squared from fitlm
R_squared = cellfun(@(mdl) mdl.Rsquared.Ordinary, models);

% P value from fitlm
pvalues = cellfun(@(mdl) mdl.Coefficients.pValue(2), models);

% Correct p values across all combinations (Family 1)
pvalues_FDR = mafdr(pvalues, BHFDR=true);
pval_bonf = pvalues * numel(pvalues);
pval_bonf(pval_bonf > 1) = 1;     % cap at 1

% Using FDR Correction
pvalues_corr = pvalues_FDR;
corr_name = 'FDR';

sig = pvalues_corr < ALPHA;
marginally_sig = ~sig & pvalues < ALPHA;

% -------------------------------------------------------------------------
% Update Table
T.("r") = r(:);
T.("R_squared") = R_squared(:);
T.("p_value") = pvalues(:);
T.("p_value_corr") = pvalues_corr(:);
T.("significant") = single(sig(:));
T.("marginally_significant") = single(marginally_sig(:));


% -------------------------------------------------------------------------
% Format table for publication
% -------------------------------------------------------------------------
Table2 = T(:, ["ROI", "Source", "Volume (cm^3)", "MRI Measurement"]);

Table2.Source(Table2.ROI=="PP") = ...
    cfg.putamen.segmentation + " + " + Table2.Source(Table2.ROI=="PP");

Table2.Source(Table2.ROI=="PGPe") = ...
    cfg.gpe.segmentation + " + " + Table2.Source(Table2.ROI=="PGPe");

% Rename segmentation names
Table2.Source = regexprep(Table2.Source, ["fslfirst", "fsl", "dbsegment", "massp", "freesurfer"],...
    ["FSL FIRST","FSL FIRST", "DBSegment", "MASSP Atlas", "FreeSurfer"]);
Table2.ROI = regexprep(Table2.ROI, ["GPE", "GPI", "SNC", "SNR", "Pallidum"],...
    ["GPe", "GPi", "SNc", "SNr", "GP"]);

Table2.ROI(Table2.ROI=="SN" & Table2.Source=="MASSP Atlas") = "SN-area";
Table2.ROI(Table2.ROI=="SN" & Table2.Source=="DBSegment") = "SN-small";

% Format r, R^2, pvals as text
Table2.('Pearson r') = compose("%.3f", T.r);
Table2.('R2') = compose("%.2f", T.R_squared);
Table2.("P") = compose("%.2g", T.p_value);
Table2.(['P ',corr_name]) = compose("%.2g", T.p_value_corr);
Table2.("significant") = T.significant;

% Reorder Table 1 rows by ROI
roi_order = ["SN-area", "SN-small", "PSN", "SNc", "SNr", "Caudate", "Putamen", "PP", "Accumbens",...
    "GP", "GPe", "PGPe", "GPi", "STN"];
roi_order = [roi_order, setdiff(Table2.ROI', roi_order)]; % in case there are more rois in T
Table2 = arrayfun(@(x) Table2(Table2.ROI==x,:), roi_order,'un', 0);
Table2 = cat(1,Table2{:});

Table2_sig = Table2(Table2.significant>0,:);

% Remove redundant entries from main table
Redundant_entry = zeros(height(Table2),1);
for jj = height(Table2):-1:2
    if Table2.ROI(jj)==Table2.ROI(jj-1) && ...
            Table2.Source(jj)==Table2.Source(jj-1)
        Redundant_entry(jj) = 1;
    end
end
Table2{Redundant_entry>0, ["ROI", "Source", "Volume (cm^3)"]} = "";

% Remove redundant entries from mini-table
Redundant_entry = zeros(height(Table2_sig),2);
for jj = height(Table2_sig):-1:2
    if Table2_sig.ROI(jj)==Table2_sig.ROI(jj-1) && ...
            Table2_sig.Source(jj)==Table2_sig.Source(jj-1)
        Redundant_entry(jj) = 1;
    end
end
Table2_sig{Redundant_entry>0, ["ROI", "Source", "Volume (cm^3)"]} = "";

fprintf(2,'HYPOTHESIS ROIS_asym VS. MOTOR_asym RESULTS:\n');
disp(Table2);
fprintf(2,'HYPOTHESIS ROIS SIGNIFICANT RESULTS(n=%d):\n',height(Table2_sig));
disp(Table2_sig);


% Keep analysis
ANALYSIS1 = struct;
ANALYSIS1.feature_table_full = t;
ANALYSIS1.feature_table = t0;
ANALYSIS1.varnames = varnames;
ANALYSIS1.formula = formula;
ANALYSIS1.models = models;
ANALYSIS1.results = T;
ANALYSIS1.Table2 = Table2;
ANALYSIS1.Table2_sig = Table2_sig;


% save results
save(analysis_output, "ANALYSIS1");

% Save Results
if EXPORT

    % save table (Drori 2026 Table 2)
    outdir = fullfile(cfg.outdir, "display_items/Tables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_filename = fullfile(outdir,"Table2_basal_ganglia_asym.xlsx");
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(Table2,tbl_filename,WriteVariableNames=true);
    fprintf("Table 2 saved in: %s\n", tbl_filename);
end



