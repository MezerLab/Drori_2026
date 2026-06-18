function t = load_roi_stats(seg, stat, param, roi)


cfg = drori2026_config();


seg = string(lower(seg));
stat = string(lower(stat));


if endsWith(param,"_uncorrected")
    param = regexprep(param,"_uncorrected$","");
    mri_stat_dir = fullfile(cfg.dataset.roi_stats.uncorrected);
else
    mri_stat_dir = fullfile(cfg.dataset.roi_stats.corrected);
end

if stat=="volume"
    filename = strjoin([seg,stat],"_") + ".csv";
else
    filename = strjoin([seg,param,stat],"_") + ".csv";
end

% filename = strjoin([seg,stat],"_") + ".csv";
%
% if stat~="volume"
%     filename = strjoin([param,filename],"_");
% end

table_path = fullfile(mri_stat_dir,filename);
if ~exist(table_path,"file")
    error("Couldn't find table %s",table_path);
end
warning("off")
t = readtable(table_path,"TextType","string", "ReadRowNames",true);
warning("on")

t(:,startsWith(t.Properties.VariableNames,"MRI_")) = [];
t(:,ismember(t.Properties.VariableNames, ["SubjectID","SessionID"])) = [];

% Rename ROI names to harmonize across segmentations:
% Replace left, right terms to "Left_", "Right_" across all methods
varNames = t.Properties.VariableNames;
varNames = regexprep(varNames, {'^ctx_lh','^ctx_rh','(.*)_L$','(.*)_R$'},...
    {'Left_ctx','Right_ctx','Left_$1','Right_$1'},'ignorecase');
t.Properties.VariableNames = varNames;

if exist("roi","var") && ~isempty(roi)
    idx = contains(lower(t.Properties.VariableNames),lower(roi));
    t = t(:,idx);
end

% Remove trailing "_" (e.g.: synthseg "Thalamus_Proper_"
t.Properties.VariableNames = regexprep(t.Properties.VariableNames, '^_+|_+$', '');

% Correct specific names
t.Properties.VariableNames = strrep(t.Properties.VariableNames, 'Thalamus_Proper', 'Thalamus');


