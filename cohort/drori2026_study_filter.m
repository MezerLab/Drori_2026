function idx = drori2026_study_filter()

cfg = drori2026_config();
t = readtable(cfg.dataset.meta, ReadRowNames=true);

% -------------------------------------------------------------------------
% Use exact record list as in Drori 2026
% -------------------------------------------------------------------------
Frozen_list = cfg.cohort.use_frozen_list;
if Frozen_list
    warning("Using Drori 2026 frozen subject-session list");
    t_id = fullfile(string(t.SubjectID),string(t.SessionID));
    rec_list = readlines(fullfile(fileparts(mfilename("fullpath")),"cohort_list.txt"));
    rec_list(~arrayfun(@strlength, rec_list)) = [];

    idx = arrayfun(@(x) ismember(x, rec_list), t_id);
    return
end

% -------------------------------------------------------------------------
% Filter as done in Drori 2026
% -------------------------------------------------------------------------

% Add relevant clinical data

% motor
t0 = readtable(cfg.cohort.calc_motor, ReadRowNames=true);
t = join(t,t0(:,"UPDRS3_Total"),Keys='RowNames');

% disease duration
t0 = readtable(cfg.cohort.calc_disease_duration, ReadRowNames=true);
t = join(t,t0(:,["SymptomsDuration_days","DiagnosisDuration_days"]),Keys='RowNames');

t.DiagnosisDuration_yrs = t.DiagnosisDuration_days/365;
t.SymptomsDuration_yrs = t.SymptomsDuration_days/365;

% GBA/LRRK2
t0 = readtable(cfg.cohort.gba1_lrrk2, ReadRowNames=true);
t = join(t, t0(:,["GBA_POS","GBA_PATHVAR","LRRK2_POS","LRRK2_PATHVAR"]),Keys="RowNames");

% -------------------------------------------------------------------------
idx = ~cellfun(@isempty, t.SessionID);

fprintf('-----------------------------------------------------\n');
fprintf("PPMI %s\nTotal records: %d\n",cfg.dataset.cohort_name, nnz(idx));

% Research group: PD, HC
idx_pd = t.ResearchGroup=="PD";
idx_hc = t.ResearchGroup=="Control";
idx0 = idx_pd | idx_hc;
idx = idx & idx0;

fprintf(" - ResearchGroup=[PD, HC] records: %d\n", nnz(idx));

% Only PD subjects with UPDRS-III data
idx0 = ~idx_pd | ~isnan(t.UPDRS3_Total);

idx = idx & idx0;
fprintf(" - With UPDRS III data (for PD): %d\n", nnz(idx));

% Only 'de novo' PD
rm_subjects = t.SubjectID(idx_pd & t.Visit=="Baseline" & ...
    (t.SymptomsDuration_yrs > 10 | t.DiagnosisDuration_yrs > 3));

idx0 = ~ismember(t.SubjectID,rm_subjects);
idx = idx & idx0;

fprintf(" - 'de novo' (for PD): %d\n", nnz(idx));

% QA
if isfield(cfg.cohort, "data_qa") && exist(cfg.cohort.data_qa, "file")
    qa_table = readtable(cfg.cohort.data_qa,TextType="string",ReadRowNames=true);
    idx_rm = ...
               qa_table.image_QA==0 ...
             | qa_table.fslfirst_QA==0 ...
             | qa_table.abnormality_QA==1 ...
             | qa_table.motion_QA==1;

    qa_table.QA_fail = idx_rm;

    if any(qa_table.QA_fail)
        t = join(t,qa_table(:,"QA_fail"),"Keys","RowNames");
        idx0 = ~t.QA_fail;
        fprintf(" - QA: %d  (removed %d PD, %d HC)\n", nnz(idx & idx0),...
            nnz(~idx0 & idx & idx_pd),...
            nnz(~idx0 & idx & idx_hc));
        idx = idx & idx0;
    end
end

% only subjects with t1, t2, pd
idx0 = all(t{:,["T1","T2","PD"]},2);

idx = idx & idx0;
fprintf(" - With all images (t1, t2, pd): %d\n", nnz(idx));

t_filtered = t(idx,:);

if ~exist(cfg.outdir, "dir")
    mkdir(cfg.outdir);
end
writetable(t_filtered, fullfile(cfg.outdir,"metadata_filtered.csv"),"WriteRowNames",true);

% Final Numbers
colnames = ["N", "Visits", "Baseline", "Month 12", "Month 24", "Month 48", "Other"];
tbl = array2table(nan(3, numel(colnames)), "RowNames",["PD", "HC", "All"],...
    "VariableNames",colnames);

tbl{"PD", "N"} = numel(unique(t.SubjectID(idx & idx_pd)));
tbl{"HC", "N"} = numel(unique(t.SubjectID(idx & idx_hc)));
tbl{"All", "N"} = numel(unique(t.SubjectID(idx)));

tbl{"PD", "Visits"} = nnz(idx & idx_pd);
tbl{"HC", "Visits"} = nnz(idx & idx_hc);
tbl{"All", "Visits"} = nnz(idx);

visit_names = ["Baseline", "Month 12", "Month 24", "Month 48"];
for vname = visit_names
    idx_visit = t.Visit==vname;
    tbl{"PD", vname} = nnz(idx & idx_pd & idx_visit);
    tbl{"HC", vname} = nnz(idx & idx_hc & idx_visit);
    tbl{"All", vname} = nnz(idx & idx_visit);
end

vname = "Other";
idx_visit = ~ismember(t.Visit, visit_names);
tbl{"PD", vname} = nnz(idx & idx_pd & idx_visit);
tbl{"HC", vname} = nnz(idx & idx_hc & idx_visit);
tbl{"All", vname} = nnz(idx & idx_visit);


fprintf('Final analysis records: %d\n - Baseline: n = %d\n',nnz(idx),nnz(t.Visit(idx)=="Baseline"));
fprintf('   - PD: n = %d\n',nnz(t.Visit(idx & idx_pd)=="Baseline"));
fprintf('   - HC: n = %d\n',nnz(t.Visit(idx & idx_hc)=="Baseline"));
disp(tbl);
fprintf('-----------------------------------------------------\n');
