function Output = ppmi_roi_rendering(ROI,varargin)

% -------------------------------------------------------------------------
% Dependencies
%       VistaSoft:  https://github.com/vistalab/vistasoft
%       AFQ:        https://github.com/yeatmanlab/afq
%       MRtrix3     https://www.mrtrix.org/download/
%       FSL:        https://fsl.fmrib.ox.ac.uk/fsl/docs/install/index.html
% -------------------------------------------------------------------------
%
% INPUTS
%
%   ROI    A struct array. Field names are ROI names (e.g., 'left_putamen').
%          For each ROI field, nest the following fields: 
%
%   ROI.(ROI NAME).segname          ROI segmentation name as appears in
%                                   drori2026_config()
%
%   ROI.(ROI NAME).label            the ROI label (e.g., 12)
%
%   ROI.(ROI NAME).display_name     (Optional) Display the ROI name above
%                                   the ROI rendering (e.g., 'Put').
%
%   ROI.(ROI NAME).mrgrad.path      (Optional) Path to ROI's mrgrad directory, if a
%                                   gradient / axis should be visualized. 
%
%   ROI.(ROI NAME).mrgrad.axis      (Optional) mrgrad axis for visualization
%
%   ROI.(ROI NAME).mrgrad.gradient  (Optional) values for visualization along mrgrad axis
%
% OPTIONAL INPUTS
%
%   ParentAxes          An existing figure axes handle
%
%   View                [az, el] Camera line of sight (see MATLAB's view())
%
%   Alpha               Transparency alpha for ROIs
%
%   FontSize            Font size for all text in the figure
%
%   ColorMap            Color map for ROI.(ROI NAME).mrgrad.gradient
%
%   ColorBarTitle       Color bar title for ROI.(ROI NAME).mrgrad.gradient
%
%   crange              Color range for ROI.(ROI NAME).mrgrad.gradient
% -------------------------------------------------------------------------

[~, ParentAxes, varargin] = argParse(varargin, 'ParentAxes');
[~, View, varargin] = argParse(varargin, 'View');

[~, Alpha, varargin] = argParse(varargin, 'Alpha');
if isempty(Alpha); Alpha = .6; end

[~, FontSize, varargin] = argParse(varargin, 'FontSize');
if isempty(FontSize); FontSize = 12; end

[~, ColorMap, varargin] = argParse(varargin, 'ColorMap');
if isempty(ColorMap); ColorMap = cool; end

[~, ColorBarTitle, varargin] = argParse(varargin, 'ColorBarTitle');

[~, crange, varargin] = argParse(varargin, 'crange');

% -------------------------------------------------------------------------

cfg = drori2026_config();

roi_names = fieldnames(ROI);
nrois = length(roi_names);
tmpdir = fullfile(tempdir, 'Drori_2026');
if ~exist(tmpdir, 'dir')
    mkdir(tmpdir);
end

% -------------------------------------------------------------------------
% AC-PC transformation flag (true unless FSL is missing)
ACPC = 1;

[flirt_missing,~] = system("command -v flirt");
fsldir_missing = isempty(getenv('FSLDIR'));

if flirt_missing || fsldir_missing
    ACPC = 0;
    warning("FSL is missing. Can't transform to ACPC space");
end

% -------------------------------------------------------------------------
% Example subject data
ex_sub = 'example1';
subject_id = cfg.(ex_sub).sub;
synth_seg = cfg.(ex_sub).segmentation.synthseg;
t1 = cfg.(ex_sub).image.t1;

% ROI segmentation paths
for ii = 1:nrois
    ROI.(roi_names{ii}).segmentation_path_native = cfg.(ex_sub).segmentation.(ROI.(roi_names{ii}).segname);
end

% Cortex rendering fig
ctx_fig = cfg.(ex_sub).ctx_rendering_fig;
if ACPC
    ctx_fig = regexprep(ctx_fig,'.fig$','_acpc.fig');
end

% -------------------------------------------------------------------------
% Create the cortex rendering fig if not exist

% file paths
mni = '$FSLDIR/data/standard/MNI152_T1_1mm.nii.gz';
matfile = fullfile(fileparts(ctx_fig),'T1_2MNI_dof6_mat');
t1_acpc = fullfile(fileparts(ctx_fig),'T1_in_MNI.nii.gz');


if ~exist(ctx_fig,'file')

    outdir = fileparts(ctx_fig);
    if ~exist(outdir,"dir")
        mkdir(outdir);
    end

    if ACPC
        
        % t1 --> AC-PC
        cmd = sprintf('flirt -in %s -ref %s -out %s -omat %s -dof 6',...
            t1, mni, t1_acpc, matfile);
        [a,b]=system(cmd);

        % apply transformation on synthseg
        synth_seg_in = synth_seg;
        synth_seg_out = [tempname(tmpdir), '.nii.gz'];
        cmd_apply = sprintf('flirt -in %s -ref %s -out %s -applyxfm -init %s -interp nearestneighbour',...
            synth_seg_in, mni, synth_seg_out, matfile);    
        [a,b]=system(cmd_apply);
        synth_seg = synth_seg_out;
    end

    % create cortex mask from synthseg
    ctx_nii = [tempname(tmpdir), '.nii.gz'];
    cortex_mask(synth_seg,ctx_nii,'cerebellum',true,'hemisphere','right');

    % convert to positive strides
    cmd = sprintf('mrconvert -force -strides +1,+2,+3 %s %s', ctx_nii, ctx_nii);
    [a,b]=system(cmd);

    % create a mask for brainstem + ventricles
    bs_seg = readFileNifti(char(synth_seg));
    bs_mask = zeros(size(bs_seg.data));
    bs_mask(ismember(bs_seg.data,[16,4,5,14,15,28])) = 1;
    bs_mask_nii = [tempname(tmpdir), '.nii.gz'];
    dtiWriteNiftiWrapper(bs_mask,bs_seg.qto_xyz,bs_mask_nii);

    % convert to positive strides
    cmd = sprintf('mrconvert -force -strides +1,+2,+3 %s %s', bs_mask_nii, bs_mask_nii);
    [a,b]=system(cmd);

    % render cortex with ventricles and brainstem
    additional_masks = {bs_mask_nii};
    fprintf("Generating Cortex rendering... ");
    brain_rendering(ctx_nii, additional_masks,[.3 .3 .3],ctx_fig);
    fprintf("done.\n");
end

% -------------------------------------------------------------------------
% Open and adjust the cortex figure

f0 = openfig(ctx_fig,'invisible');
ax0 = findobj(f0,'Type','axes');
if isempty(ParentAxes)
    fig = f0;
    ax  = ax0;
    fig.Color = 'w';
    fig.WindowState = 'maximized';
else
    ax = ParentAxes;
    fig = ancestor(ax,'figure');
    copyobj(allchild(ax0), ax);
    close(f0);
end

axis(ax, 'equal');
if ~isempty(View)
    view(View);
end
pause(1);
hold on

ax.Tag = 'Cortex Rendering';
ax.XTick = [];
ax.YTick = [];
ax.ZTick = [];
ax.XAxis.Color = [1 1 1];
ax.YAxis.Color = [1 1 1];
ax.ZAxis.Color = [1 1 1];


ht1 = cell(1,nrois);
ht2 = cell(1,nrois);
h_roiname = cell(1,nrois);
line_plot = cell(1,nrois);

% -------------------------------------------------------------------------
% Render ROIs and add to the figure

for ii = 1:nrois
    roiname = roi_names{ii};

    % ---------------------------------------------------------------------
    % Generate ROI mask
    ROI.(roiname).segmentation_path = ROI.(roiname).segmentation_path_native;

    % ROI segmentation --> ACPC
    if ACPC
        ROI.(roiname).segmentation_path = [tempname(tmpdir), '.nii.gz'];
        seg_in = ROI.(roiname).segmentation_path_native;
        seg_out = ROI.(roiname).segmentation_path;
        cmd_apply = sprintf('flirt -in %s -ref %s -out %s -applyxfm -init %s -interp nearestneighbour',...
            seg_in, mni, seg_out, matfile);
        [a,b]=system(cmd_apply);
    end

    ROI.(roiname).seg = niftiread(ROI.(roiname).segmentation_path);
    ROI.(roiname).mask = ROI.(roiname).seg == ROI.(roiname).label;

    % flip negative strides to achieve [+1,+2,+3]
    [strides,im_dims] = keep_strides(ROI.(roiname).segmentation_path);
    dimsflip = im_dims(strides < 0);
    for d = dimsflip
        ROI.(roiname).mask = flip(ROI.(roiname).mask,d);
    end

    % ---------------------------------------------------------------------
    % Generate ROI isosurface
    iso_value = 0.5; % This is the threshold for the surface extraction. In case of a binary image (0,1) 0.5 is a good threshold separating mask from background
    [f, v] = isosurface(ROI.(roiname).mask, iso_value);

    % ---------------------------------------------------------------------
    % Smooth ROI isosurface
    FV.faces = f;
    FV.vertices = v;
    FV_smooth = smoothpatch(FV,1,3,1,0.5);
    f_smooth = FV_smooth.faces;
    v_smooth = FV_smooth.vertices;

    ROI.(roiname).v = v;
    ROI.(roiname).v_smooth = v_smooth(:,[2,1,3]);
    ROI.(roiname).f_smooth = f_smooth(:,[2,1,3]);
    % ---------------------------------------------------------------------
    % mrGrad data
    if isfield(ROI.(roiname),'mrgrad')
        rg_dir = ROI.(roiname).mrgrad.path;
        mrgrad_roi = strrep(lower(roiname),'_','-');

        rg_path = dir(fullfile(rg_dir,"*.mat"));
        rg_path = fullfile(rg_path.folder, rg_path.name);
        RG = load(rg_path).RG.(roiname);
        subject_id = strrep(subject_id,'/','_');
        subIdx = RG.subject_ids == string(subject_id);

        mrgard_seg = fullfile(rg_dir, 'mrGradSeg',subject_id,...
            sprintf('mrGradSeg_%s_axis1_*.nii.gz',mrgrad_roi));
        mrgard_seg = dir(mrgard_seg);
        ROI.(roiname).mrgard.segmentation_native = fullfile(mrgard_seg.folder,mrgard_seg.name);
        ROI.(roiname).mrgard.segmentation = ROI.(roiname).mrgard.segmentation_native;

        % mrGrad segmentation --> ACPC
        if ACPC
            ROI.(roiname).mrgard.segmentation = [tempname(tmpdir), '.nii.gz'];
            seg_in = ROI.(roiname).mrgard.segmentation_native;
            seg_out = ROI.(roiname).mrgard.segmentation;
            cmd_apply = sprintf('flirt -in %s -ref %s -out %s -applyxfm -init %s -interp nearestneighbour',...
                seg_in, mni, seg_out, matfile);
            [a,b]=system(cmd_apply);
        end
        
        segment_image = niftiread(ROI.(roiname).mrgard.segmentation);
        segment_image = double(segment_image);

        % flip negative strides to achieve [+1,+2,+3]
        for d = dimsflip
            segment_image = flip(segment_image, d);
        end

        gradient = ROI.(roiname).mrgrad.gradient;
        unique_vals = unique(segment_image);
        if ~isequal(length(unique_vals)-1, length(gradient))
            error('gradient length doesnt match mrgrad segmentation');
        end
        for kk = 1:length(gradient)
            segment_image(segment_image==kk) = gradient(kk);
        end
        ROI.(roiname).mrgrad.segment_image = segment_image;

        % Gradient Color
        colorValues_data = segment_image;
        meanColors = interp3(colorValues_data, v(:,1), v(:,2), v(:,3));
        
        % resize color map
        xN = linspace(0,1,size(ColorMap, 1));
        xM = linspace(0,1,length(gradient));
        cmap = interp1(xN, ColorMap, xM, 'linear');

        % Gradient color Range
        % Default: minmax(gradient). If a different range is provided (crange), we
        % will define the colors of the gradient as a sub-range within ColorMap
        if isempty(crange)
            crange = minmax(gradient);
        end
        if ~isequal(crange,minmax(gradient)) % this condition is actually unnecessary
            default_range = minmax(gradient);
            a = linspace(crange(1),crange(2),length(ColorMap));
            [~,i1] = min(abs(a-default_range(1)));
            [~,i2] = min(abs(a-default_range(2)));
            cmap = ColorMap(i1:i2,:);
        end
        ROI.(roiname).clrs = vals2colormap(meanColors,cmap,minmax(meanColors));
        colormap_minmax = arrayfun(@(x) num2str(x,2),crange,'un',0);  
        
        % add putamen rendering with gradient
        patch( ...
            'Parent', ax, ...
            'Faces', ROI.(roiname).f_smooth, ...
            'Vertices', ROI.(roiname).v_smooth, ...
            'FaceColor','flat', ...
            'FaceAlpha', Alpha, ...
            'FaceVertexCData', ROI.(roiname).clrs, ...
            'EdgeColor','none', ...
            'SpecularStrength', .5);
        
        % Adjust colorbar appearance
        colormap(ax,ColorMap);
        Colorbar = colorbar;
        
        Colorbar.Ticks = Colorbar.Limits;
        Colorbar.TickLabels = colormap_minmax;
        Colorbar.Location = 'south';
        w = Colorbar.Position(3);
        w_new = w/2;
        Colorbar.Position(3) = w_new;
        
        ax.Units = 'pixels';
        Colorbar.Units = 'pixels';
        AxisHeight = ax.Position(4);
        h_new = AxisHeight/40;
        Colorbar.Position(4) = h_new;
        
        ax.Units = 'normalized';
        Colorbar.Units = 'normalized';
        
        Colorbar.Position(1) = Colorbar.Position(1) + w/3 - w_new/2;
        Colorbar.Position(2) = Colorbar.Position(2) + Colorbar.Position(4)*6;
        Colorbar.AxisLocation = 'out';
        Colorbar.Label.String = ColorBarTitle;
        Colorbar.FontSize = FontSize;

        % Add mrGrad Axis (pc 1) - already in positive strides
        hold(ax, 'on')
        pc_line =  RG.individual_data{subIdx}.analysisPC_line;
        P1 = pc_line(:,1);
        P2 = pc_line(:,end);

        if ACPC
            % 3D points --> flip positive strides back to negative (native)
            imgSz_native = niftiinfo(ROI.(roiname).mrgard.segmentation_native).ImageSize; 
            for d = dimsflip
                P1(d) = imgSz_native(d) - P1(d) + 1;
                P2(d) = imgSz_native(d) - P2(d) + 1;
            end
    
            % 3D points --> ACPC
            A = readmatrix(matfile);
            P1 = A * [P1(:); 1];
            P1 = P1(1:3);
    
            P2 = A * [P2(:); 1];
            P2 = P2(1:3);
    
            % 3D points --> flip negative strides
            imgSz_mni = niftiinfo(ROI.(roiname).mrgard.segmentation).ImageSize; 
            for d = dimsflip
                P1(d) = imgSz_mni(d) - P1(d) + 1;
                P2(d) = imgSz_mni(d) - P2(d) + 1;
            end
        end

        dist = 15;
        [P_ext1, P_ext2] = extrapolate3D(P1, P2, dist);
        pc_line_ext = [P_ext1, P_ext2];
        line_plot{ii} = plot3(ax, ...
            pc_line_ext(1,:), ...
            pc_line_ext(2,:), ...
            pc_line_ext(3,:), ...
            ':','LineWidth',2,'Color',[.5 .5 .5]);    
    
        % Add A, P notations (of ROI)
        txt_color = [0 0 0];
        
        [tp1, tp2] = extrapolate3D(P_ext1, P_ext2, 5);
        tp1(2) = P_ext1(2) + 5;
        tp2(2) = P_ext2(2) - 5;    
        
        ht1{ii} = text(ax, tp1(1),tp1(2),tp1(3),'A',Color=txt_color,FontSize=FontSize,...
            HorizontalAlignment='center',VerticalAlignment='middle');
        ht2{ii} = text(ax, tp2(1),tp2(2),tp2(3),'P',Color=txt_color,FontSize=FontSize,...
            HorizontalAlignment='center',VerticalAlignment='middle');


        if isfield(ROI.(roiname), 'display_name')
            V = ROI.(roiname).v_smooth;   % Nx3 [X Y Z]
            centroid = mean(V, 1); % [cx cy cz]
            z_max = max(V(:,3));
            z_offset = 5;   % voxels (tune as needed)
            
            label_pos = centroid;
            label_pos(3) = z_max + z_offset;

            h_roiname{ii} = text(ax, ...
                label_pos(1), ...
                label_pos(2), ...
                label_pos(3), ...
                ROI.(roiname).display_name, ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontSize', FontSize, ...
                'FontWeight','normal', ...
                'Color',txt_color);


        end
    end
end
% -------------------------------------------------------------------------

% camlight; 
lighting gouraud;

if nrois > 1
    A_ypos = max(cellfun(@(x) x.Position(2),ht1));
    P_ypos = min(cellfun(@(x) x.Position(2),ht2));
    
    for jj = 1:nrois
        ht1{jj}.Position(2) = A_ypos;
        ht2{jj}.Position(2) = P_ypos;
    end
end
AP_text = struct;
AP_text.A = ht1;
AP_text.P = ht2;

% -------------------------------------------------------------------------
% Pack output

Output = struct;
Output.figure = fig;
Output.axes = ax;
Output.colorbar = Colorbar;
Output.line_plot = line_plot;
Output.AP_text = AP_text;
Output.roi_label = h_roiname;
