function ANALYSIS4 = basal_ganglia_asym_datscan(force_reanalysis)
% Supplementary Table 5: Addition over DATSCAN (Baseline)

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;
Export = 1;

% Drori 2026 configuration
cfg = drori2026_config();

analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis4_datscan_baseline.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS4 = load(analysis_output).ANALYSIS4;

    tbl = ANALYSIS4.results;
    fprintf("DaTSCAN vs. MRI (Multi-Region) Comparison at Baseline: association with MDS-UPDRS-III Asym.\n")
    disp(tbl);
else

ANALYSIS3 = basal_ganglia_asym_multi_region(0);
t0 = ANALYSIS3.input_tables{ANALYSIS3.visit_names=="Baseline"};

reg_names = ["massp_SN", "PP", "PGPe"];
reg_names_disp = ["SN", "PP", "PGPe"];

varnames_mri = reg_names + "_PC1";
varnames_spect = "DATSCAN_AntPutamen_Asym";

varnames = [varnames_spect, varnames_mri];
responseVar = "UPDRS3_Asym";

terms = [varnames_spect; strjoin(varnames_mri," + "); strjoin(varnames," + ")];
formula = responseVar + " ~ " + terms;


% check for nans
idx_nan = any(isnan(t0{:, [varnames(:); responseVar]}), 2);
if any(idx_nan)
    fprintf("%d nan records found & removed from analysis\n",...
        nnz(idx_nan));
    t0(idx_nan,:) = [];
end

models = arrayfun(@(f) fitlm(t0, f), formula, 'UniformOutput',false);

% Results Table
tbl = table;
tbl.Modality = ["DaTSCAN"; "MRI"; "DaTSCAN + MRI"];
tbl.ROI = string({'Ant. Putamen'; strjoin(reg_names_disp, ", "); ''});

r_squared = cellfun(@(m) m.Rsquared.Ordinary,models);
p_value = cellfun(@(m) m.ModelFitVsNullModel.Pvalue,models);

tbl.R_squared = arrayfun(@(r) sprintf("%.2f",r),r_squared);
tbl.p_value = arrayfun(@(p) strrep(string(pval_str(p)),"p ",""),p_value);

tbl.Modalitys_Addition = ["";"";""];

mdl_mri_rsquared = r_squared(tbl.Modality=="MRI");
mdl_datscan_rsquared = r_squared(tbl.Modality=="DaTSCAN");
mdl_both_rsquared = r_squared(tbl.Modality=="DaTSCAN + MRI");

tbl.Modalitys_Addition(tbl.Modality=="DaTSCAN") = ...
    sprintf("%.0f%%",round((mdl_both_rsquared - mdl_mri_rsquared)*100));
tbl.Modalitys_Addition(tbl.Modality=="MRI") = ...
    sprintf("%.0f%%",round((mdl_both_rsquared - mdl_datscan_rsquared)*100));
tbl.Modalitys_Addition(tbl.Modality=="DaTSCAN + MRI") = ...
    sprintf("Shared Variance: %.0f%%",round((mdl_mri_rsquared + mdl_datscan_rsquared - mdl_both_rsquared)*100));

fprintf("DaTSCAN vs. MRI (Multi-Region) Comparison at Baseline: association with MDS-UPDRS-III Asym.\n")
disp(tbl);

ANALYSIS4 = struct;
ANALYSIS4.input_table = t0;
ANALYSIS4.varnames = varnames;
ANALYSIS4.terms = terms;
ANALYSIS4.formula = formula;
ANALYSIS4.models = models;
ANALYSIS4.results = tbl;

    % save results
    save(analysis_output, "ANALYSIS4");

end

if Export

    % save table (Drori 2026 Supplementary Table 3)
    outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_num = 8;
    tbl_filename = fullfile(outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_datscan_decriptive.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(tbl,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end
