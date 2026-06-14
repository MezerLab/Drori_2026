function ANALYSIS5_b = basal_ganglia_asym_group_diff(force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && ...
    ~isempty(force_reanalysis) && force_reanalysis;
Export = 1;

% GROUP DIFFERENCES IN MULTI-ROI PC1 SCORE
% measurement: PC1 score (PCA across selected regions and contrasts)
% statistics: two-sample t-test
% visit: Baseline

% CAVEAT: Because feature selection was performed using disease-group clinical
% correlations in the same dataset, the subsequent group comparison is not
% statistically independent and its p-value should be interpreted
% cautiously.

cfg = drori2026_config();
analysis_output = fullfile(cfg.outdir, "analysis_output/asym_analysis5b_PDvsHC.mat");
if ~force_reanalysis && exist(analysis_output, 'file')
    ANALYSIS5_b = load(analysis_output).ANALYSIS5_b;
    return
end

ANALYSIS2 = basal_ganglia_asym_multi_mri(0);
t = ANALYSIS2.feature_table_full;
pca_vars = cat(2, ANALYSIS2.pca.varnames{:});


% study filter
idx_study = drori2026_study_filter();
idx_baseline = t.Visit == "Baseline";


% Project HC onto PD-defined PCA
t0 = t(idx_study & idx_baseline,:);
t0.("PC1") = nan(height(t0), 1);

X = t0{:,pca_vars};

trainIdx = t0.ResearchGroup == "PD";
Xtrain = X(trainIdx,:);
mu = mean(Xtrain);
sigma = std(Xtrain);

Z = (X - mu) ./ sigma;

Ztrain = Z(trainIdx,:);
coeff_train = pca(Ztrain);

t0.("PC1") = Z * coeff_train(:,1);
g = string(t0.ResearchGroup);
g(g == "Control") = "HC";

y = abs(t0.("PC1"));

% Assumption checks
[hx, px] = lillietest(y(g=="PD"));
[hy, py] = lillietest(y(g=="HC"));
[hv, pv] = vartest2(y(g=="PD"), y(g=="HC"));

fprintf('Normality p-values: PD = %.4f, HC = %.4f\n', px, py);
fprintf('Variance equality: %s\n', pval_str(pv));
fprintf('Using Welch''s two-sample t test for unequal variances.\n');


%     % test degree of non-normality
%     x = y(g=="PD");
%     x = x(:);
% 
%     % Visual checks
%     figure; histogram(x)
%     figure; qqplot(x)
%     
%     % Formal tests / summaries
%     [h_lillie,p_lillie] = lillietest(x);
%     [h_jb,p_jb]         = jbtest(x);
%     
%     sk = skewness(x,0);     % bias-corrected
%     ku = kurtosis(x,0);     % bias-corrected; normal is about 3
%     excess_ku = ku - 3;
%     
%     q = quantile(x,[0.25 0.5 0.75]);
%     iqr_x = iqr(x);
%     
%     fprintf('n = %d\n', numel(x));
%     fprintf('Lilliefors p = %.4g\n', p_lillie);
%     fprintf('Jarque-Bera p = %.4g\n', p_jb);
%     fprintf('Skewness = %.3f\n', sk);
%     fprintf('Excess kurtosis = %.3f\n', excess_ku);
%     fprintf('Median = %.3f, IQR = %.3f\n', q(2), iqr_x);


% [p,h,stats] = ranksum(y(g=="PD"), y(g=="HC"));

% t-test for UNEQUAL variances
[h,p,ci,stats] = ttest2(y(g=="PD"), y(g=="HC"),Vartype="unequal");

n1 = nnz(g=="PD");
n2 = nnz(g=="HC");
s1 = std(y(g=="PD"));
s2 = std(y(g=="HC"));
m1 = mean(y(g=="PD"));
m2 = mean(y(g=="HC"));

% Classic Cohen's d
sp = sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2));
cohens_d = (m1-m2)/sp;

p_str = sprintf('p < 10^{-%.0f}', ceil(-log10(p)) - 1);

fprintf("t(%.2f) = %.2f, %s; Cohen's d = %.2f\n", stats.df, stats.tstat, p_str, cohens_d);


ANALYSIS5_b = struct;
ANALYSIS5_b.feature_table = t0;
ANALYSIS5_b.pca_variables = pca_vars;
ANALYSIS5_b.variable_name = "PC1";
ANALYSIS5_b.description = "PCA computed on PD and projected onto HC";
ANALYSIS5_b.variable = y;
ANALYSIS5_b.grouping = g;
ANALYSIS5_b.ttest2.variable_name = "Abs. PC1 score";
ANALYSIS5_b.ttest2.stats = stats;
ANALYSIS5_b.ttest2.p = p;
ANALYSIS5_b.cohens_d = cohens_d;


%% Re-compute PCA on pooled sample (PD+HC)

% zscore and pca on all baseline data (PD+HC)
X = t0{:,pca_vars};
Z = zscore(X);

coeff = pca(Z);
t0.("PC1") = Z * coeff(:, 1);

g = string(t0.ResearchGroup);
g(g == "Control") = "HC";

y = abs(t0.("PC1"));

[h,p,ci,stats] = ttest2(y(g=="PD"), y(g=="HC"),Vartype="unequal");

n1 = nnz(g=="PD");
n2 = nnz(g=="HC");
s1 = std(y(g=="PD"));
s2 = std(y(g=="HC"));
m1 = mean(y(g=="PD"));
m2 = mean(y(g=="HC"));

% Classic Cohen's d
sp = sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2));
cohens_d2 = (m1-m2)/sp;

p_str = sprintf('p < 10^{-%.0f}', ceil(-log10(p)) - 1);

fprintf("Re-compute PCA on pooled (PD+HC) sample - Abs. PC1 Group difference:\n")
fprintf("t(%.2f) = %.2f, %s; Cohen's d = %.2f\n", stats.df, stats.tstat, p_str, cohens_d2);


ANALYSIS5_b.control_analysis.description = "PCA computed on pooled PD and HC";
ANALYSIS5_b.control_analysis.variable = y;
ANALYSIS5_b.control_analysis.grouping = g;
ANALYSIS5_b.control_analysis.ttest2.p = p;
ANALYSIS5_b.control_analysis.ttest2.stats = stats;
ANALYSIS5_b.control_analysis.cohens_d = cohens_d2;



if Export
    % save results
    save(analysis_output, "ANALYSIS5_b");
end


% Higher absolute PC1 scores in the PD group could mean that PD subjects
% show a more coherent multiregional asymmetry pattern, while controls are
% more heterogeneous or closer to random around zero.
% It could reflect one or more of these:
% - larger asymmetry magnitudes
% - greater cross-region consistency
% - stronger covariance among the asymmetry variables
% - less noise / less random sign flipping across regions
%
% most informative wording could be: PD patients express the biologically
% expected coordinated asymmetry pattern more strongly and/or more
% consistently across regions than controls.
%
% CAVEAT: Because feature selection was performed using disease-group clinical
% correlations in the same dataset, the subsequent group comparison is not
% statistically independent and its p-value should be interpreted
% cautiously.