function cfg = drori2026_config()

% cfg = drori2026_config_mezerlab_local(); return

% =========================================================================
% USER SETTINGS:

% Local PPMI Data Paths ---------------------------------------------------

PREP_ROOT = [];         % Path to PPMI preprocessed data directory, generated with https://github.com/eliord/drori_ppmi_prep
STUDY_TABLES_ROOT = []; % Optional. path to PPMI Study Tables directory

% Local MATLAB code dependencies ------------------------------------------

MRGRAD_PKG = [];        % Path to mrGrad MATLAB package (https://github.com/MezerLab/mrGrad)
BOUNDEDLINE_PKG = [];   % Optional. Path to boundedline MATLAB package (https://www.mathworks.com/matlabcentral/fileexchange/27485-boundedline-m)
VISTASOFT_PKG = [];     % Optional. Path to VistaSoft MATLAB package (https://github.com/vistalab/vistasoft)
AFQ_PKG = [];           % Optional. Path to AFQ MATLAB package (https://github.com/yeatmanlab/afq)
COMBAT_PKG = [];        % Optional. Path to ComBat MATLAB package (https://github.com/Jfortin1/ComBatHarmonization)

% =========================================================================

ANALYSIS_OUT = fullfile(PREP_ROOT, "group_analysis/Drori2026_rep");

if isempty(PREP_ROOT) || ~exist(PREP_ROOT, "dir")
    error("Please set PREP_ROOT=/path/to/ppmi/preprocessed/data/directory/ in drori2026_config.m")
end
if (isempty(MRGRAD_PKG) || ~exist(MRGRAD_PKG, "dir")) && isempty(which('mrGrad'))
    error("Please set MRGRAD_PKG in drori2026_config.m or add mrGrad to path (download: https://github.com/MezerLab/mrGrad)")
end

cfg = struct;
cfg.descrip = "This is a configuration struct for https://github.com/eliord/Drori_2026";

% Local MATLAB code dependencies ------------------------------------------
cfg.code.mrgrad = MRGRAD_PKG;
cfg.code.boundedline = BOUNDEDLINE_PKG;
cfg.code.vistasoft = VISTASOFT_PKG;
cfg.code.afq = AFQ_PKG;
cfg.code.combat = COMBAT_PKG;
% -------------------------------------------------------------------------

COHORT_NAME = "trio"; % unimportant
cfg.dataset.cohort_name = COHORT_NAME;
cfg.dataset.dir = PREP_ROOT;
cfg.dataset.analysis = fullfile(PREP_ROOT, 'PPMI_analysis');

% -------------------------------------------------------------------------
% NEW CONFIG 2026/06/15
cfg.dataset.roi_stats.root = fullfile(PREP_ROOT, 'group_analysis/ROI_stats');
cfg.dataset.roi_stats.corrected = fullfile(cfg.dataset.roi_stats.root,"t1_space/mri_unbias_deg2");
cfg.dataset.roi_stats.uncorrected = fullfile(cfg.dataset.roi_stats.root,"t1_space");

cfg.dataset.meta = fullfile(PREP_ROOT, "ppmi_metadata.csv");
cfg.dataset.mrgrad = fullfile(PREP_ROOT, "group_analysis/mrGrad");

cfg.outdir = ANALYSIS_OUT;
cfg.dpi = 300;

if exist(STUDY_TABLES_ROOT, "dir")
    cfg.study.nsd_curated_data = fullfile(STUDY_TABLES_ROOT,"Curated_Data_Cuts/PPMI_Curated_Data_Cut_Public_20251112.xlsx");
end

cfg.cohort.dir = fullfile(PREP_ROOT,"cohort_tables");
cfg.cohort.calc_motor = fullfile(cfg.cohort.dir, "calculated", "ppmi_cohort_calc_motor.csv");
cfg.cohort.calc_disease_duration = fullfile(cfg.cohort.dir, "calculated", "ppmi_cohort_calc_disease_duration.csv");
cfg.cohort.moca = fullfile(cfg.cohort.dir, "ppmi_cohort_moca.csv");
cfg.cohort.gba1_lrrk2 = fullfile(cfg.cohort.dir, "ppmi_cohort_gba1_lrrk2.csv");
cfg.cohort.datscan = fullfile(cfg.cohort.dir, "ppmi_cohort_datscan.csv");

cfg.cohort.data_qa = fullfile(cfg.cohort.dir,"ppmi_cohort_imaging_QA.csv");

cfg.cohort.use_frozen_list = true; % use exact subject records as in Drori 2026

% -------------------------------------------------------------------------
% % OLD CONFIG
% cfg.dataset.roi_stats.root = fullfile(cfg.dataset.dir,'cohort_tables/mri');
% cfg.dataset.roi_stats.corrected = cfg.dataset.roi_stats.root;
% cfg.dataset.roi_stats.uncorrected = cfg.dataset.roi_stats.root;
%
% cfg.dataset.meta = fullfile(cfg.dataset.dir, sprintf("cohort_tables_/%s_cohort_meta.csv",cfg.dataset.cohort_name));
% cfg.dataset.mrgrad = fullfile(cfg.dataset.dir, "group_analysis/mrGrad");
%
% cfg.outdir = fullfile(cfg.dataset.dir, "group_analysis/Drori2026");
% cfg.dpi = 300;
%
% cfg.study.nsd_curated_data = fullfile(cfg.dataset.dir,"Study/Curated_Data_Cuts/PPMI_Curated_Data_Cut_Public_20251112.xlsx");
%
% cfg.cohort.dir = fullfile(cfg.dataset.dir,"cohort_tables_");
% cfg.cohort.calc_motor = fullfile(cfg.cohort.dir, sprintf("%s_cohort_calc_motor.csv",cfg.dataset.cohort_name));
% cfg.cohort.calc_disease_duration = fullfile(cfg.cohort.dir, sprintf("%s_cohort_calc_disease_duration.csv",cfg.dataset.cohort_name));
% cfg.cohort.moca = fullfile(cfg.cohort.dir, sprintf("%s_cohort_moca.csv",cfg.dataset.cohort_name));
% cfg.cohort.gba1_lrrk2 = fullfile(cfg.cohort.dir, sprintf("%s_cohort_gba1_lrrk2.csv",cfg.dataset.cohort_name));
% cfg.cohort.datscan = fullfile(cfg.cohort.dir, sprintf("%s_cohort_datscan.csv",cfg.dataset.cohort_name));
%
% cfg.cohort.data_qa = fullfile(cfg.cohort.dir,sprintf("%s_cohort_imaging_QA.csv",cfg.dataset.cohort_name));
%
% cfg.cohort.use_frozen_list = false; % use exact subject records as in Drori 2026

% -------------------------------------------------------------------------

cfg.segmentation.fsl = "t1_space/segmentation/fslfirst/first_all_fast_firstseg.nii.gz";
cfg.segmentation.fslfirst = cfg.segmentation.fsl;
cfg.segmentation.dbsegment = "t1_space/segmentation/dbsegment/T1.nii.gz";
cfg.segmentation.massp = "t1_space/segmentation/massp/ahead2sub_ants/massp2021-parcellation_decade-61to80_2ref.nii.gz";
cfg.segmentation.synthseg = "t1_space/segmentation/synthseg_v2/synthseg.nii.gz";
cfg.segmentation.synthstrip = "t1_space/segmentation/synthstrip/T1_brainmask_mask.nii.gz";
cfg.segmentation.synthstrip_nocsf = "t1_space/segmentation/synthstrip/T1_brainmask_nocsf_mask.nii.gz";
cfg.segmentation.freesurfer_dir = "t1_space/segmentation/freesurfer/t1_space_outputs";
cfg.segmentation.erosion_sfx = "_eroded";

cfg.image.t1 = "t1_space/mri_unbias_deg2/T1.nii.gz";
cfg.image.t2 = "t1_space/mri_unbias_deg2/T2.nii.gz";
cfg.image.pd = "t1_space/mri_unbias_deg2/PD.nii.gz";

cfg.image_raw.t1 = "t1_space/T1.nii.gz";
cfg.image_raw.t2 = "t1_space/T2.nii.gz";
cfg.image_raw.pd = "t1_space/PD.nii.gz";


% -------------------------------------------------------------------------
% Analysis ROIs specifications
% -------------------------------------------------------------------------

% Putamen
cfg.putamen.segmentation = 'fsl';
cfg.putamen.labels = [12, 51];
cfg.putamen.smooth = 0;
cfg.putamen.nsegments = 10;
cfg.putamen.pp = 7:9; % post hoc signif: 8-9; post-hoc high mean-abs-beta: 7-9
cfg.putamen.mrgrad = fullfile(cfg.dataset.mrgrad,...
   strjoin(["mrgrad","putamen",cfg.putamen.segmentation,cfg.putamen.nsegments],"-")+"seg");

% GPe
cfg.gpe.segmentation = 'dbsegment';
cfg.gpe.labels = [4, 5];
cfg.gpe.smooth = 0;
cfg.gpe.nsegments = 5;
cfg.gpe.pgpe = 3:4; % post hoc signif: 3-5; post-hoc high mean-abs-beta: 3-4
cfg.gpe.mrgrad = fullfile(cfg.dataset.mrgrad,...
   strjoin(["mrgrad","gpe",cfg.gpe.segmentation,cfg.gpe.nsegments+"seg"],"-"));

% SN
cfg.sn.segmentation = 'massp';
cfg.sn.labels = [5, 6];

% Basal Ganglia ROIs
cfg.basal_ganglia_rois = [
    "fslfirst_Putamen"          % Putamen using fslfirst (anatomically more correct)

    "freesurfer_Caudate"        % Other subcortical regions using Freesurfer
    "freesurfer_Accumbens_area" % Other subcortical regions using Freesurfer

    "dbsegment_GP"              % GP whole + subregions using DBSegment
    "dbsegment_GPe"             % GP whole + subregions using DBSegment
    "dbsegment_GPi"             % GP whole + subregions using DBSegment

    "massp_SN"                  % SN Area using MASSP
    "dbsegment_SN"              % SN (small) using DBSegment
    "dbsegment_SNc"             % SN subregions using DBSegment
    "dbsegment_SNr"             % SN subregions using DBSegment

    "dbsegment_STN"             % STN using DBSegment

    "PP"                        % mrGrad putamen hotspot
    "PGPe"                      % mrGrad GPe hotspot
];

% -------------------------------------------------------------------------
% Example subject paths (for visualizations)
% -------------------------------------------------------------------------

% ---------------------------
ex = "example1"; % For Fig. 2
% ---------------------------
cfg.(ex).sub = "3105/2011-03-24_13_04_58.0";
cfg.(ex).image = cfg.image;

image_fields = string(fieldnames(cfg.image))';
for im=image_fields
    cfg.(ex).image.(im) = fullfile(cfg.dataset.analysis,cfg.(ex).sub,cfg.image.(im));
end
segmentation_fields = string(fieldnames(cfg.segmentation))';
for seg=segmentation_fields
    cfg.(ex).segmentation.(seg) = fullfile(cfg.dataset.analysis,cfg.(ex).sub,cfg.segmentation.(seg));
end

cfg.(ex).segmentation.fsl = regexprep(cfg.(ex).segmentation.fsl,...
        '.nii.gz$', cfg.segmentation.erosion_sfx+'.nii.gz'); % use eroded fsl first

cfg.(ex).ctx_rendering_fig = fullfile(cfg.outdir,...
    sprintf('visualization/cortex_surface_render_%s.fig', strrep(cfg.(ex).sub, "/","_")));

% ---------------------------
ex = "example2"; % For Fig. 3
% ---------------------------
cfg.(ex).sub = "3112/2012-05-23_10_29_19.0";
cfg.(ex).image = cfg.image;

image_fields = string(fieldnames(cfg.image))';
for im=image_fields
    cfg.(ex).image.(im) = fullfile(cfg.dataset.analysis,cfg.(ex).sub,cfg.image.(im));
end
segmentation_fields = string(fieldnames(cfg.segmentation))';
for seg=segmentation_fields
    cfg.(ex).segmentation.(seg) = fullfile(cfg.dataset.analysis,cfg.(ex).sub,cfg.segmentation.(seg));
end

cfg.(ex).segmentation.fsl = regexprep(cfg.(ex).segmentation.fsl,...
        '.nii.gz$', cfg.segmentation.erosion_sfx+'.nii.gz'); % use eroded fsl first

cfg.(ex).ctx_rendering_fig = fullfile(cfg.outdir,...
    sprintf('visualization/cortex_surface_render_%s.fig', strrep(cfg.(ex).sub, "/","_")));

% ------------------------------------------------------------------------
