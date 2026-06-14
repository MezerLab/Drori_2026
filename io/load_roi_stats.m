function t = load_roi_stats(seg, stat, param, roi)


cfg = drori2026_config();

mri_stat_dir = cfg.dataset.roi_stats;

seg = string(lower(seg));
stat = string(lower(stat));

filename = strjoin([seg,stat],"_") + ".csv";

if stat~="volume"
    filename = strjoin([param,filename],"_");
end

table_path = fullfile(mri_stat_dir,filename);
if ~exist(table_path,"file")
    error("Couldn't find table %s",table_path);
end
warning("off")
t = readtable(table_path,"TextType","string", "ReadRowNames",true);
warning("on")

t(:,startsWith(t.Properties.VariableNames,"MRI_")) = [];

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


