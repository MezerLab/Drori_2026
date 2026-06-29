function [im, range] = ppmi_image_slice(ImageType, Region, BM_flag, SPECS)
% make a slice with a region outline

BM_flag = exist('BM_flag','var') && ~isempty(BM_flag) && BM_flag;

cfg = drori2026_config;
ex_sub = cfg.example2;

img_path = ex_sub.image.(ImageType);

if exist('SPECS','var') && isfield(SPECS,'color')
    clr = SPECS.color;
else
    clr = [238, 155, 0]/255;
end

roiname = lower(Region);

switch roiname
    case 'sn'
        segname = cfg.(roiname).segmentation;
        seg_path = ex_sub.segmentation.(segname);
        roi_lbls = cfg.(roiname).labels;
        mask = ismember(niftiread(seg_path),roi_lbls);
        slice = 121;

    case 'putamen'
        segname = cfg.(roiname).segmentation;
        seg_path = ex_sub.segmentation.(segname);
        roi_lbls = cfg.(roiname).labels;
        mask = ismember(niftiread(seg_path),roi_lbls);
        slice = 140;
        
    case 'gpe'
        segname = cfg.(roiname).segmentation;
        seg_path = ex_sub.segmentation.(segname);
        roi_lbls = cfg.(roiname).labels;
        mask = ismember(niftiread(seg_path),roi_lbls);
        slice = 138;
    case {'pp', 'pgpe'}
        if roiname=="pp"
            wholeRoi = "putamen";
            slice = 140;
        elseif roiname=="pgpe"
            wholeRoi = "gpe";
            slice = 138;
        end

        seg_l = fullfile(cfg.(wholeRoi).mrgrad,"mrGradSeg", strrep(ex_sub.sub,"/","_"),...
            sprintf("mrGradSeg_left-%s_axis1_%dsegments.nii.gz",wholeRoi, cfg.(wholeRoi).nsegments));
        seg_r = strrep(seg_l,"left","right");
        seg_path = seg_l;

        sl = niftiread(seg_l);
        sr = niftiread(seg_r);
    
        nodes = cfg.(wholeRoi).(roiname);
        mask = ismember(sl,nodes) | ismember(sr,nodes);
        
        % whole roi mask
        seg_path0 = ex_sub.segmentation.(cfg.(wholeRoi).segmentation);
        roi_lbls = cfg.(wholeRoi).labels;
        mask2 = ismember(niftiread(seg_path0),roi_lbls);
end

% create outline of mask
MASKS = {mask};
if exist('mask2','var')
    MASKS = [MASKS, mask2];
end

for jj = 1:length(MASKS)
    mask = MASKS{jj};

    if jj==1 && lower(Region)=="pp" || lower(Region)=="sn"
        mask_dil = imdilate(mask,strel('sphere',1));
        mask = single(mask_dil & ~mask);
    else
        mask_erode = imerode(mask,strel('sphere',1));
        mask = single(mask & ~mask_erode);
    end
    tmpdir = fullfile(tempdir, 'Drori_2026', strrep(ex_sub.sub, '/', '_'));
    if ~exist(tmpdir,'dir')
        mkdir(tmpdir);
    end
    outline_seg = fullfile(tmpdir,sprintf("%s%d_outline_seg.nii.gz",Region,jj));
    info = niftiinfo(seg_path);
    info.Datatype = 'single';
    niftiwrite(mask,regexprep(outline_seg,'.gz$',''),info,Compressed=true);
end

% read image and outline
image = niftiread(img_path);
if BM_flag
    bm_path = ex_sub.segmentation.synthstrip;
    bm = niftiread(bm_path);
    image(~bm) = 0;
else
    bm = [];
end

outline_seg = fullfile(tmpdir,compose("%s%d_outline_seg.nii.gz",Region,1:length(MASKS)));

MASKS = arrayfun(@niftiread, outline_seg, 'un',0);
mask = MASKS{1};
if length(MASKS)>1
    mask2 = MASKS{2};
else
    mask2 = [];
end

% make rgb slice image
[im0, range] = make_slice(image,mask,slice,bm,clr,mask2);

% remove zero (or small value) padding around head
im = im0;
im1channel = sum(im,3);
im1channel_idx = im1channel > 0.5;
idx = any(im1channel_idx,1);
im(:,~idx,:) = [];
idx = any(im1channel_idx,2);
im(~idx,:,:) = [];

% also remove any uniform-colored padding in the rows or columns
row_uniform = all(all(im == im(:,1,:), 3), 2); % true if the entire row has the same color
col_uniform = all(all(im == im(1,:,:), 3), 1);  % true if the entire column has the same color

im = im(~row_uniform, ~col_uniform, :);

% % re-pad to make image square
% sz = size(im);
% dif = sz(1)-sz(2);
% if dif > 0
%     block = zeros(sz(1),1,3);
%     im = [repmat(block,1,floor(dif/2),1),...
%         im,...
%         repmat(block,1,ceil(dif/2),1)];
% elseif dif < 0
%     block = zeros(1,sz(2),3);
%     im = [repmat(block,floor(dif/2),1,1);...
%         im;...
%         repmat(block,ceil(dif/2),1,1)];    
% end

end

function [im, range] = make_slice(image,mask,slice,bm,c,mask2)
    I = image;
    if ~isempty(bm)
        I(~bm) = nan;
    end
    % Calculate range for visualization (using the 1st and 99th percentiles of non-zero values)
    img_array = I(:,:,slice);
    img_array = img_array(~isnan(img_array) & img_array > 0); % Exclude zero values
    range = [prctile(img_array, 1), prctile(img_array, 99)];
    
    % Create RGB image for visualization
    grey_img = mat2gray(I(:,:,slice));
    grey_img(isnan(grey_img)) = max(grey_img(:));
    rgb_img = repmat(grey_img, [1 1 3]);  % Convert grayscale to RGB

    if exist('mask2','var') && ~isempty(mask2)
        mask_slice = mask2(:,:,slice);
        c2 = [1 1 1];

        % Apply the mask color (use the RGB vector c)
        rgb_img(:,:,1) = rgb_img(:,:,1) .* ~mask_slice + c2(1) * mask_slice;  % Red channel
        rgb_img(:,:,2) = rgb_img(:,:,2) .* ~mask_slice + c2(2) * mask_slice;  % Green channel
        rgb_img(:,:,3) = rgb_img(:,:,3) .* ~mask_slice + c2(3) * mask_slice;  % Blue channel    
    end

    % Apply mask: Here we choose red (for example) for the mask
    if ~isempty(mask)
        if ~exist('c','var') || isempty(c)
            c = [250, 240, 202]/255;
        end

        mask_slice = mask(:,:,slice);

        % Apply the mask color (use the RGB vector c)
        rgb_img(:,:,1) = rgb_img(:,:,1) .* ~mask_slice + c(1) * mask_slice;  % Red channel
        rgb_img(:,:,2) = rgb_img(:,:,2) .* ~mask_slice + c(2) * mask_slice;  % Green channel
        rgb_img(:,:,3) = rgb_img(:,:,3) .* ~mask_slice + c(3) * mask_slice;  % Blue channel    
    end

    im = imrotate(rgb_img,90);

%     % Crop out any rows or columns that are entirely empty
%     ind = any(sum(im,3),2);
%     im = im(ind,:,:);
%     ind = any(sum(im,3),1);
%     im = im(:,ind,:);
end
