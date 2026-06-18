function supplementary_harmonization_validation(force_reanalysis, combat_pkg_path)

% PPMI DATA HARMONIZATION VALIDATION
% Compare three pipelines:
%   Raw    = uncorrected MRI-derived features
%   MRI_unbias   = image-level correction using mri_unbias
%   ComBat = feature-level ComBat harmonization
%
% Analyses:
%   A1  General ROI-value harmonization validation
%   A1c Target asymmetry harmonization validation: SN, PP, PGPe
%   A2  MRI asymmetry vs UPDRS3 motor asymmetry, longitudinal LME
%   A2b MRI asymmetry vs UPDRS3 motor asymmetry, baseline fitlm


% Dependencies: 
%   ComBat     https://github.com/Jfortin1/ComBatHarmonization


% ------------------------------------------------------------------------
% Settings
% -------------------------------------------------------------------------
cfg = drori2026_config();
outdir = fullfile(cfg.outdir,"analysis_output");

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

Export = 1;

analysis_output = fullfile(outdir, "harmonization_validation.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    Results = load(analysis_output).Results;

    fprintf("Harmonization Validation Analysis 1: ROI values\n");
    disp(Results.A1);

    fprintf("Harmonization Validation Analysis 2: Target asymmetry features (SN, PP, PGPe)\n");
    disp(Results.A2);

    fprintf("Harmonization Validation Analysis 3: Baseline MRI-clinical associations\n");
    disp(Results.A3);

    return
end

% ComBat package
if exist("combat_pkg_path", "var") && ~isempty(combat_pkg_path)
    addpath(genpath(combat_pkg_path));
elseif isfield(cfg, "code") && isfield(cfg.code, "combat")
    addpath(genpath(cfg.code.combat));
end

if isempty(which("combat"))
    warning("SKIPPED harmonization validation analyses: combat.m not found. ComBat can be downloaded from: https://github.com/Jfortin1/ComBatHarmonization");
    return
end


segname = "freesurfer";      % options: "fslfirst", "freesurfer"
statname = "median";
modalities = ["t1", "t2", "pd"];
modalityLabels = ["T1w", "T2w", "PDw"];
pipelines = ["Raw", "MRI_unbias", "ComBat"];

vars.id    = "SubjectID";
vars.site  = "InstitutionName";
vars.visit = "Visit";
vars.age   = "Age";
vars.sex   = "Sex";
vars.dx    = "ResearchGroup";
vars.motor = "UPDRS3_Asym";


if ~exist(outdir,'dir')
    mkdir(outdir);
end

Results = struct;

% ------------------------------------------------------------------------
% Metadata and filters
% -------------------------------------------------------------------------
meta = readtable(cfg.dataset.meta, ReadRowNames=true);
meta.InstitutionName = regexprep(meta.InstitutionName, "^MV$", "El Camino Hospital");

idx_study = drori2026_study_filter();
idx_pd = idx_study & meta.ResearchGroup == "PD";

% -------------------------------------------------------------------------
%% ANALYSIS 1: GENERAL ROI-VALUE HARMONIZATION VALIDATION
% -------------------------------------------------------------------------
% Uses all study subjects and all visits.
% For each ROI and modality, estimate residual site effect using:
%   full:    ROI_value ~ site + age + sex + diagnosis + visit + (1|subject)
%   reduced: ROI_value ~ age + sex + diagnosis + visit + (1|subject)
% Also estimate longitudinal stability using within-subject CV.
% Namely,
% (1) Quantifies site effect on the measurements in each method (harmonization should reduce it)
% (2) Quantifies within-subject noise (harmonization should reduce or at least not increase it)

AsymFlag = 0;
[tblRoi, roiNames] = loadRoiPipelines(meta, idx_study, modalities, segname, statname, AsymFlag);
tblRoi = addCombatPipeline(tblRoi, modalities, roiNames, vars, false);

A1_site = computeSitePseudoR2(tblRoi, modalities, pipelines, roiNames, vars, true);
A1_cv = computeWithinSubjectCV(tblRoi, modalities, pipelines, roiNames, vars.id, false);
A1 = join(A1_site, A1_cv, Keys=["Modality", "Pipeline"]);

A1.("Site pseudo-R2") = compose("%.3f [%s]", A1.SitePseudoR2_median, A1.SitePseudoR2_IQR);
A1.SitePseudoR2_median = [];
A1.SitePseudoR2_IQR = [];

A1.("Site pseudo-R2 Δ") = compose("%.2f [%s]", A1.SiteR2DeltaVsRaw_median, A1.SiteR2DeltaVsRaw_IQR);
A1.SiteR2DeltaVsRaw_median = [];
A1.SiteR2DeltaVsRaw_IQR = [];

A1.("Site Effect Reduction") = compose("%s [%s]", A1.SiteImprovement_median, A1.SiteImprovement_IQR);
A1.SiteImprovement_median = [];
A1.SiteImprovement_IQR = [];

A1.("Longitudinal within-subject CV") = compose("%.3f",A1.WithinSubjectLongitudinalCV_median);
A1.WithinSubjectLongitudinalCV_median = [];


idx_raw = A1.Pipeline=="Raw";
A1{idx_raw, ["Site pseudo-R2 Δ", "Site Effect Reduction"]} = "";

for jj = height(A1):-1:2
    if A1.Modality(jj)==A1.Modality(jj-1)
        A1.Modality(jj) = "";
    end
end
A1.Modality = regexprep(A1.Modality, modalities, modalityLabels);


Results.A1 = A1;

fprintf("ANALYSIS 1: ROI values (%d %s regions)\n",numel(roiNames), segname);
disp(Results.A1);

if Export
    tbl_outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    tbl_num = 1;
    tbl_filename = fullfile(tbl_outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_harmonization_validation_A1.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(Results.A1,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end

% -------------------------------------------------------------------------
%% ANALYSIS 2: TARGET ASYMMETRY HARMONIZATION VALIDATION
% ========================================================================
% Repeats the site-effect and longitudinal-stability analyses on the exact
% target asymmetry features used later for clinical association:
% SN, PP, PGPe asymmetry in T1w, T2w, PDw.

[targetTbl, targetNames] = loadTargetAsymmetryPipelines(cfg, meta, idx_study, modalities, modalityLabels);
targetTbl = addCombatPipeline(targetTbl, modalities, targetNames, vars, false);

A2_site = computeSitePseudoR2(targetTbl, modalities, pipelines, targetNames, vars, false);
A2_cv = computeWithinSubjectCV(targetTbl, modalities, pipelines, targetNames, vars.id, true);
A2 = join(A2_site, A2_cv, Keys=["Modality", "Pipeline", "ROI"]);

A2.("Site pseudo-R2") = compose("%.3f", A2.SitePseudoR2);
A2.SitePseudoR2 = [];
A2.SitePseudoR2Percent = [];

A2.("Site pseudo-R2 Δ") = compose("%.2f", A2.SiteR2DeltaVsRaw);
A2.SiteR2DeltaVsRaw = [];
A2.SiteR2DeltaVsRawPercent = [];

A2.("Site Effect Reduction") = A2.SiteImprovement;
A2.SiteImprovement = [];

A2.("Longitudinal within-subject CV") = compose("%.3f",A2.WithinSubjectLongitudinalCV_median);
A2.WithinSubjectLongitudinalCV_median = [];


idx_raw = A2.Pipeline=="Raw";
A2{idx_raw, ["Site pseudo-R2 Δ", "Site Effect Reduction"]} = "";

for jj = height(A2):-1:2
    if A2.Modality(jj)==A2.Modality(jj-1)
        A2.Modality(jj) = "";
    end
end
A2.Modality = regexprep(A2.Modality, modalities, modalityLabels);

for jj = height(A2):-1:2
    if A2.Pipeline(jj)==A2.Pipeline(jj-1)
        A2.Pipeline(jj) = "";
    end
end

Results.A2 = A2;

disp("ANALYSIS 2: target asymmetry features");
disp(Results.A2);

if Export
    tbl_outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    tbl_num = 2;
    tbl_filename = fullfile(tbl_outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_harmonization_validation_A2.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(Results.A2,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end

% -------------------------------------------------------------------------
%% ANALYSIS 3: BASELINE MRI ASYMMETRY VS MOTOR ASYMMETRY
% -------------------------------------------------------------------------
% Uses PD subjects, baseline only.
% Model:
%   Motor_Asym ~ MRI_Asym + age + sex + site
% Partial R2 is the added value of MRI_Asym beyond covariates.

[clinTbl, clinNames] = loadTargetAsymmetryPipelines(cfg, meta, idx_pd, modalities, modalityLabels);
clinTbl = addCombatPipeline(clinTbl, modalities, clinNames, vars, false);

A3_baseline = computeMotorAssociationBaselineFitlm(clinTbl, modalities, pipelines, clinNames, vars);

A3_baseline.("MRI_Asym β (95% CI)") = compose("%.2g (%.2f, %.2f)", ...
    A3_baseline.Beta_MRI_Asym, A3_baseline.CI_low, A3_baseline.CI_high);
A3_baseline.Beta_MRI_Asym = [];
A3_baseline.CI_low = [];
A3_baseline.CI_high = [];
A3_baseline.SE = [];

A3_baseline.("P") = compose("%.2g", A3_baseline.P_value);
A3_baseline.P_value = [];

A3_baseline.("MRI_Asym partial R2") = compose("%.2f", A3_baseline.MRI_Asym_PartialR2);
A3_baseline.MRI_Asym_PartialR2 = [];
A3_baseline.MRI_Asym_PartialR2Percent = [];
A3_baseline.Model_R2 = [];

A3_baseline = movevars(A3_baseline, "N", "After", "MRI_Asym β (95% CI)");
A3_baseline = movevars(A3_baseline, "P", "After", "MRI_Asym partial R2");

for jj = height(A3_baseline):-1:2
    if A3_baseline.Modality(jj)==A3_baseline.Modality(jj-1)
        A3_baseline.Modality(jj) = "";
    end
end
A3_baseline.Modality = regexprep(A3_baseline.Modality, modalities, modalityLabels);

for jj = height(A3_baseline):-1:2
    if A3_baseline.Pipeline(jj)==A3_baseline.Pipeline(jj-1)
        A3_baseline.Pipeline(jj) = "";
    end
end

Results.A3 = A3_baseline;

disp("ANALYSIS 3: baseline MRI-motor association");
disp(Results.A3);

if Export
    tbl_outdir = fullfile(cfg.outdir, "display_items/SupplementaryTables");
    tbl_num = 3;
    tbl_filename = fullfile(tbl_outdir,[sprintf('Supplementary_Table%d',tbl_num), ...
        '_harmonization_validation_A3.xlsx']);
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(Results.A3,tbl_filename,WriteVariableNames=true);
    fprintf("Supplementary Table %d saved in: %s\n", tbl_num, tbl_filename);
end

% save results
save(analysis_output, "Results");

end

% -------------------------------------------------------------------------
%% Local functions
% -------------------------------------------------------------------------

function [tbl, roiNames] = loadRoiPipelines(meta, idxRows, modalities, segName, statName, AsymFlag)
    tbl = struct;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);

        tCorr = load_roi_stats(segName, statName, modality);
        tRaw  = load_roi_stats(segName, statName, modality + "_uncorrected");

        if segName == "freesurfer"
            removeTerms = ["vessel", "undetermined", "choroid_plexus", "ventricle", ...
                "hypointensities", "cerebral_white_matter", "inf_lat_vent", ...
                "optic_chiasm", "cc_", "temporalpole"];

            removeVars = tCorr.Properties.VariableNames(contains(lower(tCorr.Properties.VariableNames), removeTerms));
            tCorr(:, removeVars) = [];
            tRaw(:, removeVars) = [];
        end

        if AsymFlag
            regnames = regexprep(tCorr.Properties.VariableNames(startsWith(tCorr.Properties.VariableNames,"Left_")),"^Left_","");
    
            for rr = 1:length(regnames)
                reg_name = regnames{rr};
                varname = sprintf("%s_Asym",reg_name);
                left_varname = sprintf("Left_%s",reg_name);
                right_varname = sprintf("Right_%s",reg_name);
    
                tCorr.(varname) = mrGrad_asymmetry(tCorr.(left_varname),tCorr.(right_varname),0,0);
                tRaw.(varname) = mrGrad_asymmetry(tRaw.(left_varname),tRaw.(right_varname),0,0);
            end
            tCorr = tCorr(:,regnames+"_Asym");
            tRaw = tRaw(:,regnames+"_Asym");
        end


        tCorr = join(meta, tCorr, Keys="RowNames");
        tRaw  = join(meta, tRaw,  Keys="RowNames");

        tbl.Raw.(modality)  = tRaw(idxRows, :);
        tbl.MRI_unbias.(modality) = tCorr(idxRows, :);
    end

    dataStart = width(meta) + 1;
    roiNames = string(tbl.Raw.(modalities(end)).Properties.VariableNames(dataStart:end));
end

function [tbl, asymNames] = loadTargetAsymmetryPipelines(cfg, meta, idxRows, modalities, modalityLabels)
    tCorr = build_asym_features(cfg, 0, 1);
    tRaw  = build_asym_features(cfg, 0, 0);

    tCorr.Properties.VariableNames = regexprep(tCorr.Properties.VariableNames, "massp_SN", "SN");
    tRaw.Properties.VariableNames  = regexprep(tRaw.Properties.VariableNames,  "massp_SN", "SN");

    tCorr.InstitutionName(tCorr.InstitutionName == "MV") = {'El Camino Hospital'};
    tRaw.InstitutionName(tRaw.InstitutionName == "MV") = {'El Camino Hospital'};

    meta.UPDRS3_Asym = tCorr.UPDRS3_Asym;

    roiLabels = ["SN", "PP", "PGPe"];
    allAsymVars = compose("%s_%s_Asym", roiLabels(:), modalityLabels);
    allAsymVars = allAsymVars(:)';

    tbl = struct;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);
        modalityLabel = modalityLabels(iMod);

        modalityVars = allAsymVars(contains(allAsymVars, modalityLabel));
        cleanNames = regexprep(modalityVars, modalityLabel + "_", "");

        tmpRaw  = join(meta, tRaw(:, modalityVars),  Keys="RowNames");
        tmpCorr = join(meta, tCorr(:, modalityVars), Keys="RowNames");

        tmpRaw  = renamevars(tmpRaw,  modalityVars, cleanNames);
        tmpCorr = renamevars(tmpCorr, modalityVars, cleanNames);

        tbl.Raw.(modality)  = tmpRaw(idxRows, :);
        tbl.MRI_unbias.(modality) = tmpCorr(idxRows, :);
    end

    dataStart = width(meta) + 1;
    asymNames = string(tbl.Raw.(modalities(end)).Properties.VariableNames(dataStart:end));
end

function tbl = addCombatPipeline(tbl, modalities, featureNames, vars, includeVisit)
    tbl.ComBat = struct;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);
        T = tbl.Raw.(modality);
        tbl.ComBat.(modality) = T;

        dat = table2array(T(:, featureNames))';  % features x observations
        batch = grp2idx(categorical(T.(vars.site)))';

        age = T.(vars.age);
        sex = dummyvar(categorical(T.(vars.sex)));
        dx = dummyvar(categorical(T.(vars.dx)));

        if size(sex, 2) > 1, sex = sex(:, 2:end); end
        if size(dx, 2) > 1, dx = dx(:, 2:end); end

        mod = [age sex dx];

        if includeVisit
            visit = dummyvar(categorical(T.(vars.visit)));
            if size(visit, 2) > 1, visit = visit(:, 2:end); end
            mod = [mod visit];
        end

        goodObs = all(~isnan(dat), 1)' & all(~isnan(mod), 2) & ~isnan(batch');

        datCombat = combat(dat(:, goodObs), batch(goodObs), mod(goodObs, :), 1);

        combatValues = nan(height(T), numel(featureNames));
        combatValues(goodObs, :) = datCombat';
        tbl.ComBat.(modality){:, featureNames} = combatValues;
    end
end

function results = computeSitePseudoR2(tbl, modalities, pipelines, featureNames, vars, summarizeAcrossFeatures)
    results = table;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);

        siteR2Raw = [];

        for iPipe = 1:numel(pipelines)
            pipeline = pipelines(iPipe);
            T = tbl.(pipeline).(modality);
            siteR2 = nan(numel(featureNames), 1);

            for iFeature = 1:numel(featureNames)
                feature = featureNames(iFeature);

                Tfit = table;
                Tfit.ROI_value = T.(feature);
                Tfit.site = categorical(T.(vars.site));
                Tfit.subject = categorical(T.(vars.id));
                Tfit.visit = categorical(T.(vars.visit));
                Tfit.age = T.(vars.age);
                Tfit.sex = categorical(T.(vars.sex));
                Tfit.diagnosis = categorical(T.(vars.dx));
                Tfit = rmmissing(Tfit);

                Tfit.ROI_value = zscore(Tfit.ROI_value);
                Tfit.age = zscore(Tfit.age);

                fullFormula = 'ROI_value ~ site + age + sex + diagnosis + visit + (1|subject)';
                reducedFormula = 'ROI_value ~ age + sex + diagnosis + visit + (1|subject)';

                lmeFull = fitlme(Tfit, fullFormula, FitMethod="ML");
                lmeReduced = fitlme(Tfit, reducedFormula, FitMethod="ML");
                n = height(Tfit);
                siteR2(iFeature) = 1 - exp((2/n) * (lmeReduced.LogLikelihood - lmeFull.LogLikelihood));
            end

            if pipeline == "Raw"
                siteR2Raw = siteR2;
                siteDelta = zeros(size(siteR2));
            else
                siteDelta = siteR2Raw - siteR2;
            end
            siteImprovement = 100*(siteDelta./siteR2Raw);

            if summarizeAcrossFeatures
                
                siteR2_IQR = sprintf("%.3f-%.3f", prctile(siteR2, 25),prctile(siteR2, 75));
                siteR2delta_IQR = sprintf("%.3f-%.3f", prctile(siteDelta, 25),prctile(siteDelta, 75));
                SiteImprovement_IQR = sprintf("%.0f%%-%.0f%%", prctile(siteImprovement, 25),prctile(siteImprovement, 75));

                row = table;
                row.("Modality") = modality(:);
                row.("Pipeline") = pipeline(:);
                row.("SitePseudoR2_median") = round(median(siteR2(:), "omitnan"), 4);
                row.("SitePseudoR2_IQR") = siteR2_IQR;
                row.("SiteR2DeltaVsRaw_median") = round(median(siteDelta(:), "omitnan"), 4);
                row.("SiteR2DeltaVsRaw_IQR") = siteR2delta_IQR;
                row.("SiteImprovement_median") = round(median(siteImprovement, "omitnan")) + "%";
                row.("SiteImprovement_IQR") = SiteImprovement_IQR;

            else
                roi = erase(featureNames(:), "_Asym");

                row = table;
                row.("Modality") = repmat(modality, numel(featureNames), 1);
                row.("Pipeline") = repmat(pipeline, numel(featureNames), 1);
                row.("ROI") = roi(:);
                row.("SitePseudoR2") = siteR2(:);
                row.("SitePseudoR2Percent") = round(100 * siteR2(:), 1);
                row.("SiteR2DeltaVsRaw") = siteDelta(:);
                row.("SiteR2DeltaVsRawPercent") = round(100 * siteDelta(:), 1);
                row.("SiteImprovement") = round(siteImprovement) + "%";

            end

            results = [results; row]; %#ok<AGROW>
        end
    end
end

function results = computeWithinSubjectCV(tbl, modalities, pipelines, featureNames, idVar, useAbsMean)
    results = table;
    summarizeAcrossFeatures = numel(featureNames) > 3;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);

        for iPipe = 1:numel(pipelines)
            pipeline = pipelines(iPipe);
            T = tbl.(pipeline).(modality);
            subjects = unique(T.(idVar));
            roiCV = nan(numel(featureNames), 1);

            for iFeature = 1:numel(featureNames)
                feature = featureNames(iFeature);
                subjectCV = nan(numel(subjects), 1);

                for iSub = 1:numel(subjects)
                    idx = T.(idVar) == subjects(iSub);
                    vals = T{idx, feature};
                    vals = vals(~isnan(vals));

                    denom = mean(vals);
                    if useAbsMean
                        denom = abs(denom);
                    end

                    if numel(vals) >= 2 && denom ~= 0
                        subjectCV(iSub) = std(vals) / denom;
                    end
                end

                roiCV(iFeature) = median(subjectCV, "omitnan");
            end

            if summarizeAcrossFeatures
                row = table(modality, pipeline, round(median(roiCV, "omitnan"), 4), ...
                    VariableNames=["Modality", "Pipeline", "WithinSubjectLongitudinalCV_median"]);
            else
                roi = erase(featureNames(:), "_Asym");
                row = table(repmat(modality, numel(featureNames), 1), ...
                    repmat(pipeline, numel(featureNames), 1), roi, roiCV, ...
                    VariableNames=["Modality", "Pipeline", "ROI", "WithinSubjectLongitudinalCV_median"]);
            end

            results = [results; row]; %#ok<AGROW>
        end
    end
end

function results = computeMotorAssociationLME(tbl, modalities, pipelines, featureNames, vars)
    results = table;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);

        for iPipe = 1:numel(pipelines)
            pipeline = pipelines(iPipe);
            T = tbl.(pipeline).(modality);

            for iFeature = 1:numel(featureNames)
                feature = featureNames(iFeature);

                Tfit = table;
                Tfit.Motor_Asym = zscore(T.(vars.motor));
                Tfit.MRI_Asym = zscore(T.(feature));
                Tfit.age = zscore(T.(vars.age));
                Tfit.sex = categorical(T.(vars.sex));
                Tfit.site = categorical(T.(vars.site));
                Tfit.visit = categorical(T.(vars.visit));
                Tfit.subject = categorical(T.(vars.id));
                Tfit = rmmissing(Tfit);

                fullFormula = 'Motor_Asym ~ MRI_Asym + age + sex + site + visit + (1|subject)';
                reducedFormula = 'Motor_Asym ~ age + sex + site + visit + (1|subject)';

                try
                    lmeFull = fitlme(Tfit, fullFormula, FitMethod="ML");
                    lmeReduced = fitlme(Tfit, reducedFormula, FitMethod="ML");

                    coefTbl = lmeFull.Coefficients;
                    idxMRI = strcmp(coefTbl.Name, 'MRI_Asym');
                    ci = coefCI(lmeFull);
                    n = height(Tfit);
                    pseudoR2 = 1 - exp((2/n) * (lmeReduced.LogLikelihood - lmeFull.LogLikelihood));

                    row = table(modality, pipeline, erase(feature, "_Asym"), ...
                        coefTbl.Estimate(idxMRI), coefTbl.SE(idxMRI), ...
                        ci(idxMRI, 1), ci(idxMRI, 2), coefTbl.pValue(idxMRI), ...
                        n, pseudoR2, round(100*pseudoR2, 1), ...
                        VariableNames=["Modality", "Pipeline", "ROI", "Beta_MRI_Asym", ...
                        "SE", "CI_low", "CI_high", "P_value", "N", ...
                        "MRI_Asym_PseudoR2", "MRI_Asym_PseudoR2Percent"]);
                catch
                    row = makeEmptyAssociationRow(modality, pipeline, erase(feature, "_Asym"));
                end

                results = [results; row]; %#ok<AGROW>
            end
        end
    end
end

function results = computeMotorAssociationBaselineFitlm(tbl, modalities, pipelines, featureNames, vars)
    results = table;

    for iMod = 1:numel(modalities)
        modality = modalities(iMod);

        for iPipe = 1:numel(pipelines)
            pipeline = pipelines(iPipe);
            T = tbl.(pipeline).(modality);
            T = T(T.(vars.visit) == "Baseline", :);

            for iFeature = 1:numel(featureNames)
                feature = featureNames(iFeature);

                Tfit = table;
                Tfit.Motor_Asym = zscore(T.(vars.motor));
                Tfit.MRI_Asym = zscore(T.(feature));
                Tfit.age = zscore(T.(vars.age));
                Tfit.sex = categorical(T.(vars.sex));
                Tfit.site = categorical(T.(vars.site));
                Tfit = rmmissing(Tfit);

                if height(Tfit) < 20
                    row = makeEmptyBaselineRow(modality, pipeline, erase(feature, "_Asym"));
                    results = [results; row]; %#ok<AGROW>
                    continue
                end

                fullFormula = 'Motor_Asym ~ MRI_Asym + age + sex + site';
                reducedFormula = 'Motor_Asym ~ age + sex + site';

                try
                    lmFull = fitlm(Tfit, fullFormula);
                    lmReduced = fitlm(Tfit, reducedFormula);

                    coefTbl = lmFull.Coefficients;
                    idxMRI = strcmp(coefTbl.Properties.RowNames, 'MRI_Asym');
                    ci = coefCI(lmFull);
                    partialR2 = (lmReduced.SSE - lmFull.SSE) / lmReduced.SSE;

                    row = table(modality, pipeline, erase(feature, "_Asym"), ...
                        coefTbl.Estimate(idxMRI), coefTbl.SE(idxMRI), ...
                        ci(idxMRI, 1), ci(idxMRI, 2), coefTbl.pValue(idxMRI), ...
                        height(Tfit), lmFull.Rsquared.Ordinary, partialR2, ...
                        round(100*partialR2, 1), ...
                        VariableNames=["Modality", "Pipeline", "ROI", "Beta_MRI_Asym", ...
                        "SE", "CI_low", "CI_high", "P_value", "N", ...
                        "Model_R2", "MRI_Asym_PartialR2", "MRI_Asym_PartialR2Percent"]);
                catch
                    row = makeEmptyBaselineRow(modality, pipeline, erase(feature, "_Asym"));
                end

                results = [results; row]; %#ok<AGROW>
            end
        end
    end
end

function row = makeEmptyAssociationRow(modality, pipeline, roi)
    row = table(modality, pipeline, roi, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
        VariableNames=["Modality", "Pipeline", "ROI", "Beta_MRI_Asym", "SE", ...
        "CI_low", "CI_high", "P_value", "N", "MRI_Asym_PseudoR2", ...
        "MRI_Asym_PseudoR2Percent"]);
end

function row = makeEmptyBaselineRow(modality, pipeline, roi)
    row = table(modality, pipeline, roi, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
        VariableNames=["Modality", "Pipeline", "ROI", "Beta_MRI_Asym", "SE", ...
        "CI_low", "CI_high", "P_value", "N", "Model_R2", ...
        "MRI_Asym_PartialR2", "MRI_Asym_PartialR2Percent"]);
end
