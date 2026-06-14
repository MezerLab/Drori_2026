function build_image_histograms(force_flag)

% Compute image histograms and quantify overlap before and after normalization
% Quantify how image normalizatiion reduced the variance

force_flag = exist("force_flag","var") && ~isempty(force_flag) && force_flag;

% -------------------------------------------------------------------------
% Initialize

cfg = drori2026_config();
analysis_dir = cfg.dataset.analysis;
outdir = fullfile(cfg.outdir,'analysis_output/image_histograms');
meta = readtable(cfg.dataset.meta,TextType="string");

if ~exist(outdir,"dir")
    mkdir(outdir);
end

% -------------------------------------------------------------------------
% Define MRI image names for analysis
img_names = ["t1","t2","pd"];
img_paths = arrayfun(@(x) cfg.image.(x), img_names(:));
img_paths_uncorrected = arrayfun(@(x) cfg.image_raw.(x), img_names(:));

brainmask_path = cfg.segmentation.synthstrip_nocsf;

% -------------------------------------------------------------------------
% Specify bin edges in a general range that fits all parameters [0-2000]
thresh = 2000;
common_bin_edges = 0:.03:thresh;
common_bin_centers = (common_bin_edges(1:end-1) + common_bin_edges(2:end)) / 2;
bin_labels_str = arrayfun(@(v) sprintf('%.4f', v), common_bin_centers, 'un', 0);
clearvars common_bin_edges

% -------------------------------------------------------------------------
% Generate Histogram Tables
% For each combination of image type (t1, t2, pd) and correction status
% (uncorrected, corrected), loop over subjects to generate histograms

subdirs = fullfile(analysis_dir, meta.AnalysisDir);
nfiles = length(img_names);
for jj = 1:nfiles
    correction_stati = [false, true];

    for kk = 1:length(correction_stati)

        correction_status = correction_stati(kk);

        fname = img_names(jj);
        fpath = img_paths(jj);
        if ~correction_status
            fname = fname+ "_uncorrected";
            fpath = img_paths_uncorrected(jj);
        end

        outfile = fullfile(outdir,sprintf("histograms_%s.csv",fname));
        if ~force_flag && exist(outfile,"file")
            continue
        end
        gcp();
        fprintf("Generating %s brain histograms (this should take a few minutes)...\n", fname);
        
        hist_mat = single(zeros(height(subdirs),length(common_bin_centers)));
        parfor ii = 1:height(subdirs)
            if isempty(subdirs(ii))
                continue
            end
    
            % Load image and brain mask
            image_path = fullfile(subdirs(ii),fpath);
            bm_path = fullfile(subdirs(ii), brainmask_path);
            if ~exist(image_path,"file") || ~exist(bm_path,"file")
                continue
            end
            bm = logical(niftiread(bm_path));
            im = niftiread(image_path);
            im_data = (im(im>0 & bm));
            
            hist_mat(ii,:) = compute_normalized_histogram(im_data, common_bin_centers);
        end

        % Remove empty (all-zero) columns before and after relevant range
        idx_vals = sum(hist_mat,1) > 0.001;
        idx_vals = find(idx_vals,1,"first"):find(idx_vals,1,"last");
        hist_mat = hist_mat(:,idx_vals);
        var_names = bin_labels_str(idx_vals);
    
        % Create histogram table: first column is Subject/Session info (copied from meta)
        tbl = [meta(:, 1), array2table(hist_mat, 'VariableNames', var_names)];
    
        % Save table to CSV
        writetable(tbl, outfile);
        fprintf("  Done. Output saved in: %s\n", outfile);
        
    end
end