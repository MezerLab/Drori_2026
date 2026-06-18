function mask = cortex_mask(segmentation_path,outFile,varargin)

[~, hemisphere, varargin] = argParse(varargin, 'hemisphere');
if ~isempty(hemisphere) && ~ismember(lower(hemisphere), {'left', 'right'})
    error("HEMISPHERE argument can be 'left' | 'right' or empty");
end

[found, cerebellum_flag, varargin] = argParse(varargin, 'cerebellum');
if ~found
    cerebellum_flag = false;
end

switch lower(hemisphere)
    case 'left'
        hemisphere = {'left','ctx-lh','_l$', '-l$'};
    case 'right'
        hemisphere = {'right','ctx-rh','_r$', '-r$'};
end

% Load cortex segmentation (freesurfer / synthseg etc.)
file = readFileNifti(char(segmentation_path));
seg = file.data;

% seg = niftiread(segmentation_path);
% info = niftiinfo(segmentation_path);

% create cortex
allrois = unique(seg(:));
allrois(allrois==0)=[];
roiNames = lower(ROI_name(allrois));

% logicals (hemisphere, cortex, cerebellum)
if isempty(hemisphere)
    idx_hemisphere = true(size(roiNames));
else
    idx_hemisphere = cellfun(@(x) any(cellfun(@(h) ~isempty(regexp(x,h,'once')), hemisphere)), roiNames);
end

idx_cortex = contains(roiNames,'ctx') | contains(roiNames,'cortex');
idx_cerebellum = contains(roiNames,'cerebellum') * cerebellum_flag;

idx = (idx_cortex | idx_cerebellum) & idx_hemisphere;
rois = allrois(idx);

mask = single(zeros(size(seg)));
mask(ismember(seg,rois)) = 1;

if exist('outFile','var') && ~isempty(outFile)
    dtiWriteNiftiWrapper(mask,file.qto_xyz,char(outFile));
end