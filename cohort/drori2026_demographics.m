function Demo = drori2026_demographics(force_reanalysis)

force_reanalysis = exist("force_reanalysis","var") && force_reanalysis;

cfg = drori2026_config();

outdir = fullfile(cfg.outdir, "analysis_output");
analysis_output = fullfile(outdir, "analysis1_demographics.mat");

if ~force_reanalysis && exist(analysis_output, 'file')
    Demo = load(analysis_output).Demo;
    return
end

t = readtable(cfg.dataset.meta, ReadRowNames=true);
t = t(:,1:find(t.Properties.VariableNames=="SessionID"));

% motor
t0 = readtable(cfg.cohort.calc_motor, ReadRowNames=true);
t0.UPDRSTotal = t0.UPDRS3_Total;
t = join(t,t0(:,["UPDRSTotal", "NHY"]),Keys='RowNames');

% disease duration
t0 = readtable(cfg.cohort.calc_disease_duration, ReadRowNames=true);
t = join(t,t0(:,"DiagnosisDuration_days"),Keys='RowNames');
t.DiseaseDuration = t.DiagnosisDuration_days/365;

% moca
t0 = readtable(cfg.cohort.moca, ReadRowNames=true);
t0.MoCATotal = t0.MCATOT;
t = join(t,t0(:,"MoCATotal"),Keys='RowNames');


% -------------------------------------------------------------------------
% Filter subject sessions

idx_study = drori2026_study_filter();

visit_name = "Baseline";
idx_visit = t.Visit==visit_name;

t = t(idx_study & idx_visit,:);

% -------------------------------------------------------------------------
% Neuronal alpha-Synuclein Disease (NSD) stage
% The NSD-ISS proposed seven distinct stages: Stage 0 (presence of fully
% penetrant pathogenic variants in SNCA gene); Stage 1 (presence of n-asyn
% alone (Stage 1A) or in combination with dopaminergic dysfunction (Stage
% 1B), asymptomatic); Stage 2 (presence of n-asyn alone (Stage 2A) or in
% combination with dopaminergic dysfunction (Stage 2B), and subtle clinical
% signs/symptoms without functional impairment); and Stages 3–6 (presence
% of both n-asyn and dopaminergic dysfunction, and clinical signs/symptoms
% with progressively increasing severity of functional impairment).

infile = fullfile(cfg.dataset.dir,cfg.study.nsd_curated_data);
warning("off");
nsd_tbl = readtable(infile);
warning("on");
nsd_tbl = nsd_tbl(ismember(nsd_tbl.PATNO, string(t.SubjectID)),:);

t.NSD_STAGE = strings(height(t),1);
for ii = 1:height(t)

    nsd_sub = nsd_tbl(nsd_tbl.PATNO == string(t.SubjectID(ii)), :);
    if isempty(nsd_sub)
        continue
    end

    nsd_dates = datetime(nsd_sub.visit_date, 'InputFormat','MM/yyyy');
    ii_date = t.StudyDate(ii);

    % matching year
    idx = year(nsd_dates) == year(ii_date);
    if ~any(idx)
        % find a close date (6 months)
        MonthDiff = 6;
        idx = nsd_dates >= ii_date - calmonths(MonthDiff) & nsd_dates <= ii_date + calmonths(MonthDiff);
    end

    if nnz(idx>1)
        error('multiple matches');
    end

    if any(idx)
        t.NSD_STAGE(ii) = nsd_sub.NSD_STAGE{idx};
    else
        warning('Subject %d exists but no matching date.', t.SubjectID(ii));
    end
end

t.NSD_STAGE(t.NSD_STAGE=="Not NSD") = "0";
t.NSD_STAGE(t.NSD_STAGE=="2a") = "2";
t.NSD_STAGE(t.NSD_STAGE=="2b") = "2";
t.NSD_STAGE = str2double(t.NSD_STAGE);

% -------------------------------------------------------------------------
% TABLE
idx_pd = t.ResearchGroup == "PD";
idx_hc = t.ResearchGroup == "Control";
idx_female = t.Sex=="F";

n_pd = nnz(idx_pd);
n_hc = nnz(idx_hc);

col_pd = sprintf("PD (N=%d)",n_pd);
col_hc = sprintf("HC (N=%d)",n_hc);

ColNames = [col_pd,col_hc,"Test"];

row_age = "Age, years";
row_sex = "Sex, female, n (%)";
row_dur = "Disease Duration, years";
row_nhy = "H&Y scale";
row_nsd = "NSD, n (%)";
row_nsd_stage = "NSD stage";
row_updrs = "MDS-UPDRS III, score";
row_moca = "MoCA, score";
row_moca_normal = "MoCA Normal (>25)";
row_moca_mci = "MoCA MCI (>17)";

RowNames = [row_age,...
    row_sex,...
    row_dur,...
    row_nhy,...
    row_nsd,...
    row_nsd_stage,...
    row_updrs,...
    row_moca,...
    row_moca_normal,...
    row_moca_mci,...
    ];

tbl = array2table(strings(length(RowNames),length(ColNames)),"VariableNames",ColNames,"RowNames",RowNames);

% AGE: two-sample Welch's t-test
[~,p_age,~,stat_age]= ttest2(t.Age(idx_pd),t.Age(idx_hc), 'Vartype','unequal');
tbl{row_age,col_pd} = sprintf("%.1f ± %.1f (range, %.1f-%.1f)",...
    mean(t.Age(idx_pd)),std(t.Age(idx_pd)),min(t.Age(idx_pd)),max(t.Age(idx_pd)));
tbl{row_age,col_hc} = sprintf("%.1f ± %.1f (range, %.1f-%.1f)",...
    mean(t.Age(idx_hc)),std(t.Age(idx_hc)),min(t.Age(idx_hc)),max(t.Age(idx_hc)));
tbl{row_age,"Test"} = sprintf("t(%.1f) = %.2f,  p = %.2g",stat_age.df,stat_age.tstat,p_age);

% Sex: Pearson's Chi-square
n1 = nnz(t.Sex(idx_hc)=="F");
N1 = nnz(idx_hc);
n2 = nnz(t.Sex(idx_pd)=="F");
N2 = nnz(idx_pd);
x1 = [repmat('HC',N1,1); repmat('PD',N2,1)];
x2 = [ones(n1,1); 2*ones(N1-n1,1); ones(n2,1); 2*ones(N2-n2,1)];
[~,chi2stat_sex,p_sex] = crosstab(x1,x2);

tbl{row_sex,col_pd} = sprintf("%d (%.0f%%)",nnz(idx_pd & idx_female),nnz(idx_pd & idx_female)/nnz(idx_pd)*100);
tbl{row_sex, col_hc} = sprintf("%d (%.0f%%)",nnz(idx_hc & idx_female),nnz(idx_hc & idx_female)/nnz(idx_hc)*100);
tbl{row_sex,"Test"} = sprintf("χ^2(%d) = %.2f,  p = %.2g",1,chi2stat_sex,p_sex);

% Disease Duration
tbl{row_dur,col_pd} = sprintf("%.1f ± %.1f (range, %.1f-%.1f)",...
        mean(t.DiseaseDuration(idx_pd),"omitnan"),std(t.DiseaseDuration(idx_pd),"omitnan"),...
        min(t.DiseaseDuration(idx_pd)),max(t.DiseaseDuration(idx_pd)));
tbl{row_dur,col_hc} = "NA";

% Hoehn & Yahr
tbl{row_nhy,col_pd} = sprintf("%.1f ± %.1f (range, %.0f-%.0f)",...
    mean(t.NHY(idx_pd),"omitnan"),std(t.NHY(idx_pd),"omitnan"),...
    min(t.NHY(idx_pd)),max(t.NHY(idx_pd)));
tbl{row_nhy,col_hc} = "NA";

% NSD
tbl{row_nsd,col_pd} = sprintf("%d (%.0f%%)^a",...
    nnz(t.NSD_STAGE(idx_pd)>0),100*nnz(t.NSD_STAGE(idx_pd)>0)/nnz(idx_pd(~isnan(t.NSD_STAGE))));
tbl{row_nsd,col_hc} = "NA";

isnan_nsd = isnan(t.NSD_STAGE(idx_pd));
NDS_footnote = sprintf("^a Percentage calculated among subjects with available data (n = %d); NSD status missing for %d PD subjects.",nnz(idx_pd)-nnz(isnan_nsd), nnz(isnan_nsd));

tbl{row_nsd_stage,col_pd} = sprintf("%.1f ± %.1f (range, %.0f-%.0f)",...
    mean(t.NSD_STAGE(idx_pd),"omitnan"),std(t.NSD_STAGE(idx_pd),"omitnan"),...
    min(t.NSD_STAGE(idx_pd)),max(t.NSD_STAGE(idx_pd)));
tbl{row_nsd_stage,col_hc} = "NA";

% UPDRS-III: one-tailed U test
[p_U,h_U,stats] = ranksum(t.UPDRSTotal(idx_pd),t.UPDRSTotal(idx_hc), 'tail', 'right'); % PD > HC
q_updrs_pd = prctile(t.UPDRSTotal(idx_pd),[25 50 75]);   % [Q1 median Q3]
q_updrs_hc = prctile(t.UPDRSTotal(idx_hc),[25 50 75]);  

n1 = nnz(idx_pd);
n2 = nnz(idx_hc);
W  = stats.ranksum;
U1 = W - n1*(n1+1)/2;
U2 = n1*n2 - U1;
U  = min(U1,U2);

tbl{row_updrs, col_pd} = sprintf("%.1f ± %.1f (range, %d-%d)",mean(t.UPDRSTotal(idx_pd),"omitnan"),std(t.UPDRSTotal(idx_pd),"omitnan"), ...
    min(t.UPDRSTotal(idx_pd)),max(t.UPDRSTotal(idx_pd)));
tbl{row_updrs, col_hc} = sprintf("%.1f ± %.1f (range, %d-%d)",mean(t.UPDRSTotal(idx_hc),"omitnan"),std(t.UPDRSTotal(idx_hc),"omitnan"), ...
    min(t.UPDRSTotal(idx_hc)),max(t.UPDRSTotal(idx_hc)));
tbl{row_updrs,"Test"} = sprintf("U = %.0f,  z = %.2f, p = %.0e",U,stats.zval,p_U);


% MoCA
[~,p_moca,~,stat_moca]= ttest2(t.MoCATotal(idx_pd),t.MoCATotal(idx_hc), 'Vartype', 'unequal');

idx_moca_normal_pd = t.MoCATotal(idx_pd)>25;
idx_moca_mci_pd = t.MoCATotal(idx_pd)>17 & t.MoCATotal(idx_pd)<26;
idx_moca_moderate_pd = t.MoCATotal(idx_pd)>9 & t.MoCATotal(idx_pd)<18;
idx_moca_normal_hc = t.MoCATotal(idx_hc)>25;
idx_moca_mci_hc = t.MoCATotal(idx_hc)>17 & t.MoCATotal(idx_hc)<26;
idx_moca_moderate_hc = t.MoCATotal(idx_hc)>9 & t.MoCATotal(idx_hc)<18;

tbl{row_moca,col_pd} = sprintf("%.1f ± %.1f (range, %d-%d)",...
    mean(t.MoCATotal(idx_pd),"omitnan"),std(t.MoCATotal(idx_pd),"omitnan"),...
    min(t.MoCATotal(idx_pd)),max(t.MoCATotal(idx_pd)));
tbl{row_moca,col_hc} = sprintf("%.1f ± %.1f (range, %d-%d)",...
    mean(t.MoCATotal(idx_hc),"omitnan"),std(t.MoCATotal(idx_hc),"omitnan"),...
    min(t.MoCATotal(idx_hc)),max(t.MoCATotal(idx_hc)));
tbl{row_moca,"Test"} = sprintf("t(%.1f) = %.2f,  p = %.3f",stat_moca.df,stat_moca.tstat,p_moca);

% MocA - normal
tbl{row_moca_normal,col_pd} = sprintf("%d (%.0f%%)",...
    nnz(idx_moca_normal_pd),nnz(idx_moca_normal_pd)/nnz(~isnan(t.MoCATotal(idx_pd)))*100);
tbl{row_moca_normal,col_hc} = sprintf("%d (%.0f%%)",...
    nnz(idx_moca_normal_hc),nnz(idx_moca_normal_hc)/nnz(~isnan(t.MoCATotal(idx_hc)))*100);

% MocA - mci
tbl{row_moca_mci,col_pd} = sprintf("%d (%.0f%%)",...
    nnz(idx_moca_mci_pd),nnz(idx_moca_mci_pd)/nnz(~isnan(t.MoCATotal(idx_pd)))*100);
tbl{row_moca_mci,col_hc} = sprintf("%d (%.0f%%)",...
    nnz(idx_moca_mci_hc),nnz(idx_moca_mci_hc)/nnz(~isnan(t.MoCATotal(idx_hc)))*100);


% Footnote
footnote = "H&Y: Hoehn and Yahr; NSD: Neuronal Synuclein Disease; MCI: Mild cognitive impairment; t: Welch's two-sample t test; U, z: One-tailed (PD>HC) Mann-Whitney U test; χ^2: Pearson's Chi-square test.";

Demo = struct;
Demo.input_table = t;
Demo.results.table = tbl;
Demo.results.table_footnote = footnote;
Demo.results.table_footnote2 = NDS_footnote;

% save results
if ~exist(outdir,"dir")
    mkdir(outdir);
end
save(analysis_output, "Demo");

