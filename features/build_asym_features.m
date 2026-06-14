function t = build_asym_features(cfg, force_flag, correction_flag)
% This function returns all main asymmetry variables for this project

force_flag = exist('force_flag','var') && ~isempty(force_flag) && force_flag;
correction_flag = ~exist('correction_flag','var') || isempty(correction_flag) || correction_flag;

ABS_ASYM = 0;
NORM_ASYM = 0;

outdir = fullfile(cfg.outdir, "analysis_output");

csv_path = fullfile(outdir,'asym_features.csv');
if ~correction_flag
    csv_path = regexprep(csv_path,".csv$", "_uncorrected.csv");
end
if ~force_flag && exist(csv_path,'file')
    t = readtable(csv_path,ReadRowNames=true);
    return
end

% load metadata table
t = readtable(cfg.dataset.meta, ReadRowNames=true);


parameter_name = ["t1", "t2", "pd"];
parameter_name_disp = ["T1w", "T2w", "PDw"];

if ~correction_flag
    parameter_name = parameter_name + "_uncorrected";
end

% -------------------------------------------------------------------------
% SUBSTANTIA NIGRA (SN_Asym) ----------------------------------------------
% -------------------------------------------------------------------------
segname = 'massp';
roiname = 'SN';

left_varname = sprintf("Left_%s", roiname);
right_varname = sprintf("Right_%s", roiname);

for jj = 1:length(parameter_name)
    varname = sprintf("%s_%s_%s_Asym",regexprep(segname, "_erode", ""), roiname, parameter_name_disp(jj));
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj), roiname);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% sn volume
varname = sprintf("%s_%s_Volume_Asym",regexprep(segname, "_erode", ""), roiname);
ttmp = load_roi_stats(segname, 'volume', 'volume', roiname);
asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
ttmp.(varname) = asym;

varname_mean = regexprep(varname, "_Asym$", "");
Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
ttmp.(varname_mean) = Mean;

t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');

% -------------------------------------------------------------------------
% POSTERIOR PUTAMEN, POSTERIOR GPe (PP_Asym, PGPe_Asym)
% -------------------------------------------------------------------------
mrGradROIs = ["Putamen", "GPe"];
mrGradSubregions = ["PP", "PGPe"];

for kk = 1:numel(mrGradROIs)
    roi_name = mrGradROIs(kk);
    subregion_name = mrGradSubregions(kk);
    subregion_segments = cfg.(lower(roi_name)).(lower(subregion_name));
    
    left_varname = "Left_" + subregion_name;
    right_varname = "Right_" + subregion_name;
    
    [ttmp, RG] = mrgrad_load_data(cfg, roi_name, ~correction_flag);
    for jj = 1:length(parameter_name)
        varname = sprintf("%s_%s_Asym",subregion_name,parameter_name_disp(jj));
        
        str = subregion_segments + "_" + parameter_name(jj);
        left_vars = (sprintf("left_%s_axis1_seg",lower(roi_name)) + str)';
        right_vars = (sprintf("right_%s_axis1_seg",lower(roi_name)) + str)';
        idx_left = ismember(ttmp.Properties.VariableNames,left_vars);
        idx_right = ismember(ttmp.Properties.VariableNames,right_vars);
    
        ttmp.(left_varname) = mean(ttmp{:,idx_left},2);
        ttmp.(right_varname) = mean(ttmp{:,idx_right},2);
    
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;
    
        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
    
    % PP / PGPe volume
    data_left = RG.("Left_"+roi_name).individual_data;
    data_right = RG.("Right_"+roi_name).individual_data;
    idx_data_exist = ~cellfun(@isempty, data_left);
    
    left_vol = nan(height(ttmp),1);
    right_vol = nan(height(ttmp),1);
    
    left_vol(idx_data_exist) = cellfun(@(x) ...
        sum(cellfun(@length, x(1).segment_inds_linear(subregion_segments))), data_left(idx_data_exist));
    
    right_vol(idx_data_exist) = cellfun(@(x) ...
        sum(cellfun(@length, x(1).segment_inds_linear(subregion_segments))), data_right(idx_data_exist));
    
    asym = mrGrad_asymmetry(left_vol,right_vol,ABS_ASYM,NORM_ASYM);
    varname = subregion_name + "_Volume_Asym";
    ttmp.(varname) = asym;
    
    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (left_vol+right_vol)/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% -------------------------------------------------------------------------
% DBSegment ---------------------------------------------------------------
% Hypothesis ROIs (Basal Ganglia): Caudate, Putamen, GPe, GPi, NAc, SNc, SNr, STN
% Exploratory ROIs: Habenula, RN, Thalamus, VPL, VIM

segname = 'dbsegment';

% Volume
ttmp = load_roi_stats(segname, 'volume', 'volume');
regnames = regexprep(ttmp.Properties.VariableNames(startsWith(ttmp.Properties.VariableNames,"Left_")),"^Left_","");
regnames = setdiff(regnames,{'IC', 'VENT'});
for rr = 1:length(regnames)
    reg_name = regnames{rr};
    varname = sprintf("%s_%s_Volume_Asym",segname,reg_name);

    left_varname = sprintf("Left_%s",reg_name);
    right_varname = sprintf("Right_%s",reg_name);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% MRI Intensities
for jj = 1:length(parameter_name)
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj));
    for rr = 1:length(regnames)
        reg_name = regnames{rr};
        varname = sprintf("%s_%s_%s_Asym",segname,reg_name,parameter_name_disp(jj));
        left_varname = sprintf("Left_%s",reg_name);
        right_varname = sprintf("Right_%s",reg_name);
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;

        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
end

% DBSegment Whole GP, SN---------------------------------------------------
segname = 'dbsegment_whole';

% Volume
ttmp = load_roi_stats(segname, 'volume', 'volume');
regnames = regexprep(ttmp.Properties.VariableNames(startsWith(ttmp.Properties.VariableNames,"Left_")),"^Left_","");
for rr = 1:length(regnames)
    reg_name = regnames{rr};
    varname = sprintf("%s_%s_Volume_Asym",'dbsegment',reg_name);

    left_varname = sprintf("Left_%s",reg_name);
    right_varname = sprintf("Right_%s",reg_name);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');

end

% MRI Intensities
for jj = 1:length(parameter_name)
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj));
    for rr = 1:length(regnames)
        reg_name = regnames{rr};
        varname = sprintf("%s_%s_%s_Asym",'dbsegment',reg_name,parameter_name_disp(jj));
        left_varname = sprintf("Left_%s",reg_name);
        right_varname = sprintf("Right_%s",reg_name);
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;

        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
end

% -------------------------------------------------------------------------
% MASSP ---------------------------------------------------------------
% Hypothesis ROIs (Basal Ganglia): SN, STN
% Exploratory ROIs (Brainstem nuclei): RN, VTA, PAG, PPN

% segname = 'massp_erode';
segname = 'massp';

% Volume
ttmp = load_roi_stats(segname, 'volume', 'volume');
% regnames = regexprep(ttmp.Properties.VariableNames(startsWith(ttmp.Properties.VariableNames,"Left_")),"^Left_","");
regnames = {'STN','RN', 'VTA', 'PAG', 'PPN'};
for rr = 1:length(regnames)
    reg_name = regnames{rr};
    varname = sprintf("%s_%s_Volume_Asym",regexprep(segname,"_erode",""),reg_name);

    left_varname = sprintf("Left_%s",reg_name);
    right_varname = sprintf("Right_%s",reg_name);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% MRI Intensities
for jj = 1:length(parameter_name)
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj));
    for rr = 1:length(regnames)
        reg_name = regnames{rr};
        varname = sprintf("%s_%s_%s_Asym",regexprep(segname,"_erode",""),reg_name,parameter_name_disp(jj));
        left_varname = sprintf("Left_%s",reg_name);
        right_varname = sprintf("Right_%s",reg_name);
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;

        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
end

% -------------------------------------------------------------------------
% FSL FIRST ---------------------------------------------------------------
% Hypothesis ROIs (Basal Ganglia): Caudate, Putamen, GP, NAc
% Exploratory ROIs: Thalamus, Hippocampus, Amygdala
segname = 'fslfirst';

% Volume
ttmp = load_roi_stats(segname, 'volume', 'volume');
regnames = regexprep(ttmp.Properties.VariableNames(startsWith(ttmp.Properties.VariableNames,"Left_")),"^Left_","");
for rr = 1:length(regnames)
    reg_name = regnames{rr};
    varname = sprintf("%s_%s_Volume_Asym",segname,reg_name);

    left_varname = sprintf("Left_%s",reg_name);
    right_varname = sprintf("Right_%s",reg_name);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% MRI Intensities
for jj = 1:length(parameter_name)
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj));
    for rr = 1:length(regnames)
        reg_name = regnames{rr};
        varname = sprintf("%s_%s_%s_Asym",segname,reg_name,parameter_name_disp(jj));
        left_varname = sprintf("Left_%s",reg_name);
        right_varname = sprintf("Right_%s",reg_name);
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;

        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
end

% FREESURFER ---------------------------------------------------------------
% Hypothesis ROIs (Basal Ganglia): Caudate, Putamen, GP, NAc
% Exploratory ROIs: Right-VentralDC, Thalamus, Hippocampus, Amygdala
segname = 'freesurfer';

% Volume
ttmp = load_roi_stats(segname, 'volume', 'volume');
% fs_vars = ttmp.Properties.VariableNames;
regnames = regexprep(ttmp.Properties.VariableNames(startsWith(ttmp.Properties.VariableNames,"Left_")),"^Left_","");
regnames = setdiff(regnames,{'vessel', 'undetermined', 'choroid_plexus'});
for rr = 1:length(regnames)
    reg_name = regnames{rr};
    varname = sprintf("%s_%s_Volume_Asym",segname,reg_name);

    left_varname = sprintf("Left_%s",reg_name);
    right_varname = sprintf("Right_%s",reg_name);
    asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
    ttmp.(varname) = asym;

    varname_mean = regexprep(varname, "_Asym$", "");
    Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
    ttmp.(varname_mean) = Mean;
    
    t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
end

% MRI Intensities
for jj = 1:length(parameter_name)
    ttmp = load_roi_stats(segname, 'median', parameter_name(jj));
    for rr = 1:length(regnames)
        reg_name = regnames{rr};
        varname = sprintf("%s_%s_%s_Asym",segname,reg_name,parameter_name_disp(jj));
        left_varname = sprintf("Left_%s",reg_name);
        right_varname = sprintf("Right_%s",reg_name);
        asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
        ttmp.(varname) = asym;

        varname_mean = regexprep(varname, "_Asym$", "");
        Mean = (ttmp.(left_varname)+ttmp.(right_varname))/2;
        ttmp.(varname_mean) = Mean;
        t = join(t,ttmp(:,[varname, varname_mean]),Keys='RowNames');
    end
end

% MDS-UPDRS-III Asymmetry (UPDRS3_Asym) -----------------------------------
varname = "UPDRS3_Asym";
ttmp_name = cfg.cohort.calc_motor;
ttmp = readtable(ttmp_name, ReadRowNames=true);
left_varname = "UPDRS3_L";
right_varname = "UPDRS3_R";
asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
ttmp.(varname) = asym;
t = join(t,ttmp(:,varname),Keys='RowNames');

% DATSCAN Asymmetry (Older Version: I/P PPMI Core Lab) ----------------------------------------------------
ttmp_name = fullfile(cfg.cohort.datscan);
ttmp = readtable(ttmp_name, ReadRowNames=true);

varname = "DATSCAN_Putamen_Asym";
left_varname = "DATSCAN_PUTAMEN_L";
right_varname = "DATSCAN_PUTAMEN_R";
asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
ttmp.(varname) = asym;

t = join(t,ttmp(:,varname),Keys='RowNames');

varname = "DATSCAN_AntPutamen_Asym";
left_varname = "DATSCAN_PUTAMEN_L_ANT";
right_varname = "DATSCAN_PUTAMEN_R_ANT";
asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
ttmp.(varname) = asym;
t = join(t,ttmp(:,varname),Keys='RowNames');

varname = "DATSCAN_Caudate_Asym";
left_varname = "DATSCAN_CAUDATE_L";
right_varname = "DATSCAN_CAUDATE_R";
asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
ttmp.(varname) = asym;
t = join(t,ttmp(:,varname),Keys='RowNames');


% % DATSCAN Asymmetry (New Version: XI PPMI Core Lab) ----------------------------------------------------
% % NOTE: DATA IS MISSING FOR MOST RECORDS
% ttmp_name = fullfile(cfg.cohort.datscan_xi);
% ttmp = readtable(ttmp_name, ReadRowNames=true);
% regnames = ttmp.Properties.VariableNames(contains(ttmp.Properties.VariableNames,"_L_"));
% for rr = 1:length(regnames)
%     left_varname = regnames{rr};
%     right_varname = strrep(left_varname,"_L_", "_R_");
%     varname = "DATSCAN_XI_"+strrep(left_varname,"_L_", "_") + "_Asym";
% 
%     asym = mrGrad_asymmetry(ttmp.(left_varname),ttmp.(right_varname),ABS_ASYM,NORM_ASYM);
%     ttmp.(varname) = asym;
%     t = join(t,ttmp(:,varname),Keys='RowNames');
% end



% Remove all problematic characters from variable names (T1w/T2w >> T1wT2w)
t.Properties.VariableNames = regexprep(t.Properties.VariableNames,...
    {'+','-'},'_');
t.Properties.VariableNames = regexprep(t.Properties.VariableNames,...
    '[^a-zA-Z0-9_]','');

if ~exist(outdir,"dir")
    mkdir(outdir);
end
writetable(t,csv_path,WriteRowNames=true,WriteVariableNames=true);