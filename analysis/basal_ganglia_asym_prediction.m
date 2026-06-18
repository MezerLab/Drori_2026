
function ANALYSIS5 = basal_ganglia_asym_prediction(force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;

% PREDICTION: Multi-ROI Monte Carlo Cross-Validation with Grouped Holdout by Subject
% Independence of observations within train, and between train and test
% Methods:

% "Performance was evaluated using repeated Monte Carlo cross-validation
% with grouped sampling by subject, in which training sets contained one
% randomly selected visit per subject and test sets contained all visits
% from a disjoint set of subjects."
%
% or more extended:
% Statistical Modeling
% We used standard ordinary least squares (OLS) linear regression to model
% the relationship between UPDRS3_Asym (dependent variable) and three
% independent variables: SN_T2w_Asym, PP_T2w_Asym, and GPE_PDw_Asym.
% Predictors were entered simultaneously, and model coefficients and
% p-values were estimated under the OLS assumption of independent errors.
% To satisfy this assumption, the training data were restricted to one
% randomly selected visit per subject, ensuring that observations within
% the training set were independent.
% 
% Cross-Validation Procedure
% Model performance was evaluated using repeated Monte Carlo
% cross-validation with grouped sampling by subject. In each repeat, a
% fixed fraction of subjects was randomly assigned to the test set, and the
% remaining subjects were assigned to the training set. This grouping
% ensured independence between the training and test sets by preventing any
% subject from appearing in both. The training set contained only one visit
% per subject (as described above), while the test set contained all visits
% from the held-out subjects. Predictions for each observation were
% averaged across the repeats in which it appeared in the test set to
% obtain final performance metrics.


EXPORT = 1;

% Drori 2026 configuration
cfg = drori2026_config();

analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis5_prediction.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS5 = load(analysis_output).ANALYSIS5;
    return
end

ANALYSIS2 = basal_ganglia_asym_multi_mri(0);
varnames_selected = ANALYSIS2.pca.varnames;
t = ANALYSIS2.feature_table_full;

% study filter
idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";
idx_pd = idx_study & t.ResearchGroup == "PD";

reg_names = ["massp_SN", "PP", "PGPe"];

% -------------------------------------------------------------------------
% ANALYSIS VARIABLES
% -------------------------------------------------------------------------
% Analysis A: MRI variabes SN_Asym, PP_Asym, PGPe_Asym
varnames_pc_roi = reg_names + "_PC1";
predictors  = varnames_pc_roi;

% predictors = cat(2,varnames_selected{:}); warning("MAIN MODEL NOT ON ROI_PC1");

% Analysis B: Multi-region PCA
pca_vars = cat(2,varnames_selected{:});

% Analysis C: Addiation over DaTSCAN
varnames_spect = "DATSCAN_AntPutamen_Asym";

responseVar = "UPDRS3_Asym";

% CV hyper-parameters
nRepeats      = 30;     % Monte Carlo repeats
testFraction  = 0.2;    % fraction of subjects held out each repeat

t0 = t(idx_pd,:);

% erase previous PCA (we we'll compute again on train only)
t0{:,varnames_pc_roi} = nan(size(t0{:,varnames_pc_roi}));

t0.YPred = NaN(height(t0), 1);

rng(6);  % reproducibility
subjectIDs = unique(t0.SubjectID);
Ns = numel(subjectIDs);
nTestSubj = max(1, round(testFraction * Ns)); % number of subjects per test split

% Make a deterministic rotating subject holdout so everyone is tested
permSubs = subjectIDs(randperm(Ns));

% -------------------------------------------------------------------------
% Step 1. Compute observed CV R² (Monte-Carlo CV repeats)
% -------------------------------------------------------------------------
% Preallocate collectors
cv_output = struct;
cv_output.train_model = cell(nRepeats,1);
cv_output.test_idx = cell(nRepeats,1);
cv_output.YPredMat = nan(height(t0), nRepeats);

cv_pca = cv_output;
cv_datscan = cv_output;
cv_datscanmri = cv_output;

fprintf('"MCCV Repeat       ');

for k = 1:nRepeats
    msg = sprintf('%d/%d', k, nRepeats);
    fprintf([repmat(sprintf('\b'),1,length(msg)), msg]);

    % ----- choose disjoint subject sets -----
    startIdx   = mod((k-1) * nTestSubj, Ns) + 1;
    testIdxVec = mod(startIdx - 1 + (0:nTestSubj-1), Ns) + 1;
    testSubs   = permSubs(testIdxVec);
    trainSubs  = setdiff(subjectIDs, testSubs);

    % sanity check: none of test subjects appear in train
    if any(ismember(testSubs, trainSubs))
        error();
    end

    % ----- build train/test row indices -----
    trainIdx = false(height(t0),1);
    testIdx  = ismember(t0.SubjectID, testSubs);   % ALL visits of test subjects

    % one (random) visit per *train* subject
    for sid = trainSubs'
        rows = find(t0.SubjectID == sid);
        trainIdx(rows(randi(numel(rows)))) = true;
    end

    % compute PCA on the training data (otherwise we leak information
    % across folds (though the leak is mild, since PCA doesnet use the
    % outcome, but still not strictly correct)

    % ---------------------------------------------------------------------
    % (A) ROI-level PCA
    % Compute SN_Asym, PP_Asym, PGPe_Asym on training data only
    % Each ROI_Asym is the PC1 within ROI across selected measurements from:
    % T1w_asym, T2w_asym, PDw_asym, Volume_asym
    % ---------------------------------------------------------------------
    for rr = 1:length(reg_names)
        vars = varnames_selected{rr};

        % Prepare train, test data
        Xtrain = t0{trainIdx,vars};
        Xtest = t0{testIdx,vars};

        % Standardize using training data only
        mu = mean(Xtrain);
        sigma = std(Xtrain);

        Ztrain = (Xtrain - mu) ./ sigma;
        Ztest = (Xtest - mu) ./ sigma; % standardize test data using *training* mean and sd
        
        % Fit PCA on training data only
        [coeff_train, score_train, ~, ~, explained_train] = pca(Ztrain);


        % Project Data onto PC1
        PC1train = Ztrain * coeff_train(:,1);
        PC1test = Ztest * coeff_train(:,1); % compute test PC1 scores using train loadings
        
        % Store PC1 scores
        t0.(reg_names(rr)+"_PC1")(trainIdx) = PC1train;
        t0.(reg_names(rr)+"_PC1")(testIdx) = PC1test;
    end

    % ---------------------------------------------------------------------
    % (2) Multi-ROI PCA 
    % ---------------------------------------------------------------------
    predictors_pca  = "PC1";
    t0.("PC1") = nan(height(t0), 1);

    % Prepare train, test data
    Xtrain = t0{trainIdx,pca_vars};
    Xtest = t0{testIdx,pca_vars};

    % Standardize using training data only
    mu = mean(Xtrain);
    sigma = std(Xtrain);

    Ztrain = (Xtrain - mu) ./ sigma;
    Ztest = (Xtest - mu) ./ sigma; % standardize test data using *training* mean and sd
    
    % Fit PCA on training data only
    [coeff_train, score_train, ~, ~, explained_train] = pca(Ztrain);

    % Project Data onto PC1
    PC1train = Ztrain * coeff_train(:,1);
    PC1test = Ztest * coeff_train(:,1); % compute test PC1 scores using train loadings
    
    % Store PC1 scores
    t0.PC1(trainIdx) = PC1train;
    t0.PC1(testIdx) = PC1test;      
        

    % ---------------------------------------------------------------------
    % (1) fit main model on training data (80% of subjects, 1 visit per subject)
    % ---------------------------------------------------------------------
    formula = sprintf('%s ~ %s', responseVar, strjoin(predictors, ' + '));
    mdl = fitlm(t0(trainIdx,:), formula);

    % ---------------------------------------------------------------------
    % predict on *unseen subjects* (20% of subjects, all their visits)
    % ---------------------------------------------------------------------
    yPred = predict(mdl, t0(testIdx,:));
    yTrue = t0.(responseVar)(testIdx);

    idx_nan = isnan(yPred) | isnan(yTrue);
    yPred(idx_nan) = nan;
    yTrue(idx_nan) = nan;

    % ---------------------------------------------------------------------
    % Compute predictive R-squared and RMSE
    % ---------------------------------------------------------------------
    ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
    ssRes = sum((yTrue - yPred).^2, "omitnan");
    R2 = 1 - ssRes/ssTot;
    RMSE = sqrt(mean((yTrue - yPred).^2, "omitnan"));

    % ---------------------------------------------------------------------
    % store results of repetition k
    % ---------------------------------------------------------------------
    cv_output.train_model{k} = mdl;
    cv_output.test_idx{k} = testIdx;
    cv_output.formula = formula;
    cv_output.YPredMat(testIdx, k) = yPred;
    cv_output.rsquared.predict(k) = R2;
    cv_output.rmse.predict(k) = RMSE;

    % ---------------------------------------------------------------------
    % ALSO COMPUTE PCA MODEL, DATSCAN MODELS
    % ---------------------------------------------------------------------
    
    % (2) PCA Model
    % ---------------------------------------------------------------------
    formula_pca = sprintf('%s ~ %s', responseVar, strjoin(predictors_pca, ' + '));
    mdl_pca = fitlm(t0(trainIdx,:), formula_pca);
    
    yPred = predict(mdl_pca, t0(testIdx,:));
    yTrue = t0.(responseVar)(testIdx);

    idx_nan = isnan(yPred) | isnan(yTrue);
    yPred(idx_nan) = nan;
    yTrue(idx_nan) = nan;
    
    ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
    ssRes = sum((yTrue - yPred).^2, "omitnan");
    R2 = 1 - ssRes/ssTot;
    RMSE = sqrt(mean((yTrue - yPred).^2, "omitnan"));

    cv_pca.train_model{k} = mdl_pca;
    cv_pca.test_idx{k} = testIdx;
    cv_pca.formula = formula_pca;
    cv_pca.YPredMat(testIdx, k) = yPred;
    cv_pca.rsquared.predict(k) = R2;
    cv_pca.rmse.predict(k) = RMSE;
    cv_pca.pc1_explained(k) = explained_train(1);

    % (3) DaTSCAN Model
    % ---------------------------------------------------------------------
    f1 = sprintf('%s ~ %s', responseVar, strjoin(varnames_spect, ' + '));
    m1 = fitlm(t0(trainIdx,:), f1);

    yPred = predict(m1, t0(testIdx,:));
    yTrue = t0.(responseVar)(testIdx);

    idx_nan = isnan(yPred) | isnan(yTrue);
    yPred(idx_nan) = nan;
    yTrue(idx_nan) = nan;
    
    ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
    ssRes = sum((yTrue - yPred).^2, "omitnan");
    R2 = 1 - ssRes/ssTot;
    RMSE = sqrt(mean((yTrue - yPred).^2, "omitnan"));

    cv_datscan.train_model{k} = m1;
    cv_datscan.test_idx{k} = testIdx;
    cv_datscan.formula = f1;
    cv_datscan.YPredMat(testIdx, k) = yPred;
    cv_datscan.rsquared.predict(k) = R2;
    cv_datscan.rmse.predict(k) = RMSE;

    % (4) MRI + DaTSCAN Model
    % ---------------------------------------------------------------------
    f2 = sprintf('%s ~ %s', responseVar, strjoin([varnames_spect, predictors], ' + '));
    m2 = fitlm(t0(trainIdx,:), f2);

    yPred = predict(m2, t0(testIdx,:));
    yTrue = t0.(responseVar)(testIdx);

    idx_nan = isnan(yPred) | isnan(yTrue);
    yPred(idx_nan) = nan;
    yTrue(idx_nan) = nan;

    ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
    ssRes = sum((yTrue - yPred).^2, "omitnan");
    R2 = 1 - ssRes/ssTot;
    RMSE = sqrt(mean((yTrue - yPred).^2, "omitnan"));

    cv_datscanmri.train_model{k} = m2;
    cv_datscanmri.test_idx{k} = testIdx;
    cv_datscanmri.formula = f2;
    cv_datscanmri.YPredMat(testIdx, k) = yPred;
    cv_datscanmri.rsquared.predict(k) = R2;
    cv_datscanmri.rmse.predict(k) = RMSE;

    % Compare reduced models (MRI / DaTSCAN) vs. full model (MRI + DaTSCAN)
    % ---------------------------------------------------------------------
    cv_output.deltaR2(k) = cv_datscanmri.rsquared.predict(k) - cv_output.rsquared.predict(k);
    cv_datscan.deltaR2(k) = cv_datscanmri.rsquared.predict(k) - cv_datscan.rsquared.predict(k);
    cv_datscanmri.deltaR2(k) = nan; % for structure consistency
    cv_pca.deltaR2(k) = nan; % for structure consistency

end
fprintf('\n');
% -------------------------------------------------------------------------
% MODELS PERFORMANCE
% -------------------------------------------------------------------------

cv_models = struct;
cv_models.("MRI") = cv_output;
cv_models.("MRI_PCA") = cv_pca;
cv_models.("DaTSCAN") = cv_datscan;
cv_models.("DaTSCAN_MRI") = cv_datscanmri;

model_names = string(fieldnames(cv_models));
for m = 1:numel(model_names)

    cv = cv_models.(model_names(m));

    cv.yPred_avg = mean(cv.YPredMat, 2, 'omitnan');
    cv.yTrue = t0.(responseVar);
    
    % AVERAGE STATS 
    % (average stats across repeats)
    cv.rsquared.mean = mean(cv.rsquared.predict); % Out-of-sample cross-validated R²
    cv.rsquared.sd = std(cv.rsquared.predict);
    cv.rmse.mean = mean(cv.rmse.predict); % Out-of-sample cross-validated RMSE
    cv.rmse.sd = std(cv.rmse.predict);
    
    % AGGEREGATE STATS 
    % (average predictions across repeats and then calculate stats)
    yTrue = cv.yTrue;
    yPred = cv.yPred_avg;

    idx_nan = isnan(yPred) | isnan(yTrue);
    yPred(idx_nan) = nan;
    yTrue(idx_nan) = nan;

    ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
    ssRes = sum((yTrue - yPred).^2, "omitnan");
    R2_glob = 1 - ssRes/ssTot;
    RMSE_glob = sqrt(mean((yTrue - yPred).^2, "omitnan"));

    cv.rsquared.global = R2_glob;
    cv.rmse.global = RMSE_glob;
    

    fprintf(2, "%s MODEL:\n", model_names(m));
    fprintf("Predictive R² (mean ± SD): %.2f ± %.2f\n", ...
        cv.rsquared.mean, cv.rsquared.sd);
    fprintf("Predictive RMSE (mean ± SD): %.2f ± %.2f\n", ...
        cv.rmse.mean, cv.rmse.sd);
    fprintf('Predictive R² (Global):   %.2f\n', cv.rsquared.global);
    fprintf('Predictive RMSE (Global): %.2f\n', cv.rmse.global);

    if isfield(cv, 'pc1_explained')
        fprintf('PC1 variance explained: %.1f, range [%.1f %.1f]\n',...
            mean(cv.pc1_explained), min(cv.pc1_explained), max(cv.pc1_explained));
    end

    cv_models.(model_names(m)) = cv;
end

% ------------------------------------
% COMPARISON TO DATSCAN PREDICTION
% ------------------------------------

ModelCompareNames = ["DaTSCAN", "MRI", "DaTSCAN_MRI"];

ModelCompare = cellfun(@(x) cv_models.(x), ModelCompareNames);

R2_obs_global = arrayfun(@(m) m.rsquared.global, ModelCompare);
RMSE_obs_global = arrayfun(@(m) m.rmse.global, ModelCompare);

% Table
tbl = table;
tbl.("Modality") = strrep(ModelCompareNames(:),"DaTSCAN_MRI","DaTSCAN + MRI");
tbl.("ROI") = string(["Ant. Putamen"; strjoin(reg_names,", "); ""]);
tbl.("R2") = compose("%.2f",R2_obs_global(:));
tbl.("RMSE") = compose("%.1f",RMSE_obs_global(:));
tbl.("Modality's ΔR^2") = ["";"";""];

Rsquared_mri = R2_obs_global(ModelCompareNames=="MRI");
Rsquared_dat = R2_obs_global(ModelCompareNames=="DaTSCAN");
Rsquared_both = R2_obs_global(ModelCompareNames=="DaTSCAN_MRI");

DeltaRsquared_mri = Rsquared_both - Rsquared_dat;
DeltaRsquared_dat = Rsquared_both - Rsquared_mri;

tbl.("Modality's ΔR^2")(tbl.Modality=="DaTSCAN") = ...
    sprintf("%.2f",DeltaRsquared_dat);
tbl.("Modality's ΔR^2")(tbl.Modality=="MRI") = ...
    sprintf("%.2f",DeltaRsquared_mri);

tbl.("Modality's ΔR^2")(tbl.Modality=="DaTSCAN + MRI") = ...
    sprintf("Shared Variance: %.0f%%",(Rsquared_both - DeltaRsquared_mri - DeltaRsquared_dat)*100);
disp(tbl);


ANALYSIS5 = struct;
ANALYSIS5.model_names = model_names;
ANALYSIS5.formula = {formula; formula_pca; f1; f2};
ANALYSIS5.responseVar = responseVar;
ANALYSIS5.cv_models = cv_models;


% -------------------------------------------------------------------------
%% Step 2. Permutation test for predictive R² significance
% -------------------------------------------------------------------------
% Motivation: CV gives predictive performance estimates, but not a p-value.
% To test whether performance is greater than chance, we permute
% responses at the SUBJECT level (preserves within-subject structure).
% Then we recompute CV R² on permuted data, to form a null distribution.

fprintf("Permutation test for CV models significance\n");

nModels = numel(model_names);

nPerm =  500;   % number of permutations (increase to 1000+ for stability)

% Observed metrics to compare against (same summary used above: mean across repeats)
R2_obs_global = arrayfun(@(m) cv_models.(m).rsquared.global, model_names');
RMSE_obs_global = arrayfun(@(m) cv_models.(m).rmse.global, model_names');

% Null distributions
perm_R2_mean = nan(nPerm, nModels);
perm_RMSE_mean = nan(nPerm, nModels);

perm_R2_max = nan(nPerm, nModels);
perm_RMSE_min = nan(nPerm, nModels);

perm_R2_global = nan(nPerm, nModels);
perm_RMSE_global = nan(nPerm, nModels);


% ------------------------------------------------------------
% Precompute subject-wise response decomposition (for permutation)
% y = subjMean + subjDev
% ------------------------------------------------------------
y_obs = t0.(responseVar);
subjMean = nan(Ns,1);
subjDev = nan(height(t0),1);

for s = 1:Ns
    sid = subjectIDs(s);
    rows = (t0.SubjectID == sid);
    mu_s = mean(y_obs(rows), "omitnan");
    subjMean(s) = mu_s;
    subjDev(rows) = y_obs(rows) - mu_s;
end

% ------------------------------------------------------------
% Reuse observed test splits exactly (they are already stored)
% Build one train index per repeat with same framework:
%   - train subjects = complement of test subjects
%   - one random visit per train subject
% ------------------------------------------------------------
perm_trainIdx = cell(nRepeats,1);
perm_testIdx  = cv_output.test_idx;   % exact same held-out subjects as observed

rng(6); % reproducible train-visit sampling for permutations
for k = 1:nRepeats
    testIdx = perm_testIdx{k};

    % Identify test/train subjects from the stored test split
    testSubs = unique(t0.SubjectID(testIdx));
    trainSubs = setdiff(subjectIDs, testSubs);

    trainIdx = false(height(t0),1);
    for sid = trainSubs'
        rows = find(t0.SubjectID == sid);
        trainIdx(rows(randi(numel(rows)))) = true;  % one random visit per train subject
    end

    perm_trainIdx{k} = trainIdx;
end

% Column to hold permuted response
permResponseVar = "YPerm";
t0.(permResponseVar) = nan(height(t0),1);

parfor p = 1:nPerm % use PARFOR loop

    tperm = t0;

    % Accumulators for global CV predictions (per model)
    sumPred = zeros(height(tperm), nModels);
    nPred   = zeros(height(tperm), nModels);

    % -------------------------------------------------------------
    % Subject-level permutation preserving within-subject structure
    % -------------------------------------------------------------
    subjPerm = randperm(Ns);
    subjMean_perm = subjMean(subjPerm);


    y_perm = nan(height(tperm),1);
    for s = 1:Ns
        sid = subjectIDs(s);
        rows = (tperm.SubjectID == sid);
        y_perm(rows) = subjMean_perm(s) + subjDev(rows);
    end

    tperm.(permResponseVar) = y_perm;

    % Per-repeat metrics for this permutation
    R2_rep   = nan(nRepeats, nModels);
    RMSE_rep = nan(nRepeats, nModels);


    % -------------------------------------------------------------------------
    % Same CV framework as observed models (same test splits, same train logic)
    % -------------------------------------------------------------------------
    for k = 1:nRepeats
        trainIdx = perm_trainIdx{k};
        testIdx  = perm_testIdx{k};

        % --------------------------------------------------------------------
        % Recompute ROI-level PCA on TRAIN only  (permutation p, repetition k)
        % --------------------------------------------------------------------
        for rr = 1:length(reg_names)
            vars = varnames_selected{rr};

            Xtrain = tperm{trainIdx,vars};
            Xtest  = tperm{testIdx,vars};

            mu = mean(Xtrain);
            sigma = std(Xtrain);

            Ztrain = (Xtrain - mu) ./ sigma;
            Ztest  = (Xtest - mu) ./ sigma;

            [coeff_train, ~] = pca(Ztrain);

            PC1train = Ztrain * coeff_train(:,1);
            PC1test  = Ztest  * coeff_train(:,1);

            tperm.(reg_names(rr)+"_PC1")(trainIdx) = PC1train;
            tperm.(reg_names(rr)+"_PC1")(testIdx)  = PC1test;
        end

        % -------------------------------------------------------------------
        % Recompute Multi-ROI PCA on TRAIN only (permutation p, repetition k)
        % -------------------------------------------------------------------
        tperm.("PC1") = nan(height(tperm), 1);
    
        % Prepare train, test data
        Xtrain = tperm{trainIdx,pca_vars};
        Xtest = tperm{testIdx,pca_vars};
    
        % Standardize using training data only
        mu = mean(Xtrain);
        sigma = std(Xtrain);
    
        Ztrain = (Xtrain - mu) ./ sigma;
        Ztest = (Xtest - mu) ./ sigma; % standardize test data using *training* mean and sd
        
        % Fit PCA on training data only
        [coeff_train, score_train, ~, ~, explained_train] = pca(Ztrain);
    
        % Project Data onto PC1
        PC1train = Ztrain * coeff_train(:,1);
        PC1test = Ztest * coeff_train(:,1); % compute test PC1 scores using train loadings
        
        % Store PC1 scores
        tperm.PC1(trainIdx) = PC1train;
        tperm.PC1(testIdx) = PC1test;

        % --------------------------------------------
        % COMPUTE MODELS (permutation p, repetition k)
        % --------------------------------------------

        for m = 1:nModels
            cv = cv_models.(model_names(m));
            mdl = fitlm(tperm(trainIdx,:), string(cv.train_model{1}.Formula));

            yPred = predict(mdl, tperm(testIdx,:));
            yTrue = tperm.(permResponseVar)(testIdx);

            idx_nan = isnan(yPred) | isnan(yTrue);
            yPred(idx_nan) = nan;
            yTrue(idx_nan) = nan;

            ssTot = sum((yTrue - mean(yTrue, "omitnan")).^2, "omitnan");
            ssRes = sum((yTrue - yPred).^2, "omitnan");
            R2_rep(k,m) = 1 - ssRes/ssTot;
            RMSE_rep(k,m) = sqrt(mean((yTrue - yPred).^2, "omitnan"));

            % accumulate test predictions for global R2
            valid_predictions = ~isnan(yPred);
            idx  = testIdx;
            rows = find(idx);
            rows = rows(valid_predictions);
            sumPred(rows,m) = sumPred(rows,m) + yPred(valid_predictions);
            nPred(rows,m)   = nPred(rows,m) + 1;

        end
        fprintf("Permutation %d, CV repeat %d\n", p, k);
    end
    % ------------------------------------------------
    % SUMMARIZE CROSS_VALIDATED MODELS (permutation p)
    % ------------------------------------------------

    % Compute GLOBAL cross-validated performance for this permutation
    perm_R2_global_row   = nan(1,nModels);
    perm_RMSE_global_row = nan(1,nModels);
    yTrueAll = tperm.(permResponseVar); % permuted outcome for all observations
    
    for m = 1:nModels
        yPred_avg = nan(height(tperm),1);
        has = nPred(:,m) > 0; % rows with ≥1 CV prediction (should be all)
        yPred_avg(has) = sumPred(has,m) ./ nPred(has,m);
    
        idx = ~isnan(yPred_avg) & ~isnan(yTrueAll);
        yPred = yPred_avg(idx);
        yTrue = yTrueAll(idx);
    
        ssTot = sum((yTrue - mean(yTrue,"omitnan")).^2,"omitnan");
        ssRes = sum((yTrue - yPred).^2,"omitnan");
        perm_R2_global_row(m) = 1 - ssRes/ssTot;
        perm_RMSE_global_row(m) = sqrt(mean((yTrue - yPred).^2,"omitnan"));
    end
    
    % store global metrics for all permutations
    perm_R2_global(p,:)   = perm_R2_global_row;
    perm_RMSE_global(p,:) = perm_RMSE_global_row;

    % store mean metrics for all permutations
    perm_R2_mean(p,:)   = mean(R2_rep, 1, "omitnan");
    perm_RMSE_mean(p,:) = mean(RMSE_rep, 1, "omitnan");

    perm_R2_max(p,:) = max(R2_rep);
    perm_RMSE_min(p,:) = min(RMSE_rep);
end

% ------------------------------------------------------------
% Permutation p-values (one-sided, with +1 correction)
% R²: larger is better
% RMSE: smaller is better
% ------------------------------------------------------------

p_perm_R2   = (sum(perm_R2_global   >= R2_obs_global,   1) + 1) / (nPerm + 1);
p_perm_RMSE = (sum(perm_RMSE_global <= RMSE_obs_global, 1) + 1) / (nPerm + 1);

% Display summary
perm_tbl = table;
perm_tbl.("Model") = model_names(:);
perm_tbl.("R2_global_obs") = R2_obs_global(:);
perm_tbl.("R2_global_null(avg)") = mean(perm_R2_global)';
perm_tbl.("R2_global_null(max)") = max(perm_R2_max)';
perm_tbl.("R2_pval") = p_perm_R2(:);

disp(perm_tbl);
ANALYSIS5.perm_tbl = perm_tbl;


% % compute delta R^2
% delta_obs_mri = cv_models.("DaTSCAN_MRI").rsquared.global - cv_models.("DaTSCAN").rsquared.global;
% delta_obs_dat = cv_models.("DaTSCAN_MRI").rsquared.global - cv_models.("MRI").rsquared.global;
% 
% delta_perm_mri = perm_R2_global(:, model_names=="DaTSCAN_MRI") - perm_R2_global(:,model_names=="DaTSCAN");
% delta_perm_dat = perm_R2_global(:, model_names=="DaTSCAN_MRI") - perm_R2_global(:,model_names=="MRI");
% 
% % p_delta_mri = (sum(delta_perm_mri >= delta_obs_mri) + 1) / (nPerm + 1);
% % p_delta_dat = (sum(delta_perm_dat >= delta_obs_dat) + 1) / (nPerm + 1);


% attach p-values back into existing model structs
for m = 1:nModels
    cv = ANALYSIS5.cv_models.(model_names(m));
    cv.permtest.nPerm = nPerm;
    cv.permtest.p_R2_mean = p_perm_R2(m);
    cv.permtest.p_RMSE_mean = p_perm_RMSE(m);
    ANALYSIS5.cv_models.(model_names(m)) = cv;
end

%%


if EXPORT
    % save results
    save(analysis_output, "ANALYSIS5");

    % save table (Drori 2026 Table 3)
    outdir = fullfile(cfg.outdir, "display_items/Tables");
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end
    tbl_filename = fullfile(outdir,"Table3_datscan_predictive.xlsx");
    if exist(tbl_filename,'file')
        delete(tbl_filename);
    end
    writetable(tbl,tbl_filename,WriteVariableNames=true);
    fprintf("Table 3 saved in: %s\n", tbl_filename);

end
