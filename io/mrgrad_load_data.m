function [t, RG] = mrgrad_load_data(cfg, roi_name, uncorrected)

roi_name = lower(roi_name);
uncorrected = exist("uncorrected", "var") && ~isempty(uncorrected) && uncorrected; % use raw images (not bias corrected)

mrgrad_dir = cfg.(roi_name).mrgrad;
if uncorrected
    mrgrad_dir = regexprep(mrgrad_dir,fileparts(mrgrad_dir), fileparts(mrgrad_dir)+"_uncorrected");
end
mrgrad_path = fullfile(mrgrad_dir, sprintf("mrGrad_%s.mat",roi_name));

% load (and possibly smooth) data
[t, RG] = load_data(mrgrad_path, cfg.(roi_name).smooth);

t.Properties.RowNames = string(t.meta_row_id);

end

function [t, RG] = load_data(mrgrad_path, smooth_data)
    % load data
    RG = load(mrgrad_path).RG;
    
    % smooth data
    if smooth_data
        smoothing_window = smooth_data;
        RG = mrGrad_smooth(RG,smoothing_window);
        warning('Gradients are smoothed using gaussian-weighted moving average with window of %d',smoothing_window);
    end
    % table
    t = mrgrad_rg2table(RG);
end

