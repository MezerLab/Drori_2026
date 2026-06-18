function generate_mrgrad_gradients(force_flag)

force_flag = exist('force_flag','var') && ~isempty(force_flag) && force_flag;

cfg = drori2026_config();
meta = readtable(cfg.dataset.meta,ReadRowNames=true);

parameters = ["t1", "t2", "pd"];
roinames_disp = ["Putamen", "GPe"];

segmentation_method = 'equidistance';
output_mode = 'extended';

for jj = 1:numel(roinames_disp)

    roiname = roinames_disp(jj);
    roi_names = ["Left-","Right-"] + roiname;
    roiname = lower(roiname);
    max_change = [2 3 1];

    segname = cfg.(roiname).segmentation;
    nsegments = cfg.(roiname).nsegments;
    roi_labels = cfg.(roiname).labels;

    Axes = 1;

    output_dir = cfg.(roiname).mrgrad;
    output_name = sprintf('mrGrad_%s.mat',roiname);

    % SKIP if done
    if force_flag || ~exist(fullfile(output_dir,output_name),'file')

        segpath = cfg.segmentation.(segname);

        % use eroded masks for putamen, caudate
        if ismember(roiname, "putamen")
            segpath = regexprep(segpath,".nii.gz$",cfg.segmentation.erosion_sfx+".nii.gz"); % use eroded masks
        end

        param = parameters;
        filename = arrayfun(@(x) cfg.image.(x), parameters);

        % Pass one input for all rois, parameters
        Data = struct();
        Data.seg_list = fullfile(cfg.dataset.analysis,meta.AnalysisDir,segpath);
        Data.map_list = compose("%s/%s",fullfile(cfg.dataset.analysis,meta.AnalysisDir),filename(:)');

        Data.subject_ids = meta.SubjectID +"_"+  meta.SessionID;
        idx_noSession = cellfun(@isempty, meta.SessionID);
        Data.subject_ids(idx_noSession) = Data.subject_ids(idx_noSession) + meta.RowID(idx_noSession);

        % make sure subject_ids are unique
        if ~isequal(Data.subject_ids, unique(Data.subject_ids,'stable'))
            error('Subject IDs are not unique');
        end

        Data.research_group = meta.ResearchGroup;
        Data.meta_row_id = meta.RowID;

        tic
        mrGrad(Data,'ROI',roi_labels,'n_segments',nsegments,'segmenting_method',segmentation_method,...
            'Axes',Axes,'parameter_names',param,'output_dir',output_dir,'output_name',output_name,'allow_missing',1,...
            'output_mode',output_mode,'Parallel',1,...
            'roi_names',roi_names,'max_change',max_change);
        toc

    end
end
