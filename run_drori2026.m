%% Drori 2026: Spatial patterns of the Basal Ganglia
% -------------------------------------------------------------------------
% Dependencies:
%
%       mrGrad (v2):      https://github.com/MezerLab/mrGrad
%
%       drori_ppmi_prep:  https://github.com/eliord/drori_ppmi_prep
%
% -------------------------------------------------------------------------
% Optional dependencies:
%
% For better plot visualizations:
%       boundedline:      https://www.mathworks.com/matlabcentral/fileexchange/27485-boundedline-m
%
% For brain rendering visualization in Figure 2:
%       VistaSoft:        https://github.com/vistalab/vistasoft
%       AFQ:              https://github.com/yeatmanlab/afq
%       MRtrix3           https://www.mrtrix.org/download/
%       FSL:              https://fsl.fmrib.ox.ac.uk/fsl/docs/install/index.html
%
% For harmonization validation analyses (Supplementary Tables 1-3):
%       ComBat:           https://github.com/Jfortin1/ComBatHarmonization
%
% -------------------------------------------------------------------------
export_figures = 1;
force_reanalysis = 0;

% Add Drori 2026 to path
addpath(genpath(fileparts(mfilename('fullpath'))));

% ---------------------------------------------
% ----- EDIT drori2026_config() IF NEEDED -----
% ---------------------------------------------

% Add MATLAB dependencies
cfg = drori2026_config();
if isfield(cfg, 'code')
    matlab_pkgs = fieldnames(cfg.code);
    for jj = 1:numel(matlab_pkgs)
        pkg = cfg.code.(matlab_pkgs{jj});
        if ~isempty(pkg) && exist(pkg,'dir')
            addpath(genpath(pkg));
        end
    end
end

%% Replicate Drori 2026 PPMI Preprocessing

% =========================================================================
% Preprocessing
% =========================================================================
% Preprocessing done using PPMI_pipeline.m (from PPMI_DIR code)
% A new preprocessing done using drori_ppmi_prep
% (https://github.com/eliord/drori_ppmi_prep)


%% Replicate Drori 2026 analyses and display items

% =========================================================================
% DEMOGRAPHICS
% =========================================================================
% > Table 1 (Demograpichs and PD characteristics at Baseline)
drori2026_table1_demographics(export_figures, force_reanalysis);

% =========================================================================
% Data Harmonization
% =========================================================================
% > Figure 1 (Image histograms before and after correction)
drori2026_figure1_data_harmonization(export_figures);

% > Supplementary Tables 1-3
supplementary_harmonization_validation(force_reanalysis);

% =========================================================================
% PUTAMEN AND GPe GRADIENTS
% =========================================================================
% > Figure 2 (Gradients)
% > Supplementary Table 4 (Gradient statistics)
% > Supplementary Table 5 (Posterior subregions)

CortexRender = 0; % Optional cortex rendering visualization. Requires dependencies
drori2026_figure2_gradients(export_figures, force_reanalysis, CortexRender);

% =========================================================================
% BASAL GANGLIA ASYMMETRY
% =========================================================================
% -------------------------------------------
% Simple MRI x Motor associations at Baseline
% > Table 2 (Correlation statistics)
% > Figure 3 (SN, PP, PGPe associations with Motor Asym)
% -------------------------------------------
extra_visualization = 0;
drori2026_figure3(export_figures, force_reanalysis, extra_visualization);

% -----------------------------------------------
% Exploratory MRI x Motor associations outside BG
% > Supplementary Figure 1 (R-squares of ROI associations)
% -----------------------------------------------
drori2026_supplementary_figure1(export_figures, force_reanalysis);

% ----------------------------------------------------------
% MRI multi-measurement asymmetry models within SN, PP, PGPe
% > Supplementary Table 6 (Unique contributions of MRI meas.)
% > Figure 4 (Multivariate and PCA models)
% ----------------------------------------------------------
drori2026_figure4(export_figures, force_reanalysis);

% ---------------------------------------------------------
% Multi-Region asymmetry model and longitudinal consistency
% > Supplementary Table 7 (Unique contributions of ROIs)
% > Figure 5 (Multi-region models and longitudinal follow-up)
% ---------------------------------------------------------
drori2026_figure5(export_figures, force_reanalysis);

% -------------------------------------------------------------------------
% DaTSCAN vs. MRI comparison (Baseline) and longitudinal consistency
% > Supplementary Table 8 (DaTSCAN, MRI comparison at baseline)
basal_ganglia_asym_datscan(force_reanalysis);

% -------------------------------------------------------------------------
% Multi-region Multi-measurement Prediction + comparison to DaTSCAN
% > Table 3 (DaTSCAN, MRI prediction comparison)
% > Figure 6 (Cross-validated models: MRI, MRI PCA, DaTSCAN, MRI + DaTSCAN)
drori2026_figure6(export_figures, force_reanalysis);

% -------------------------------------------------------------------------
% PD vs. HC PC1 difference
% > Supplementary Figure 2 (MRI asymmetry PC1 score: PD vs. HC group test) 
drori2026_supplementary_figure2(export_figures, force_reanalysis)
