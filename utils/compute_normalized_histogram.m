function [hist, common_bins] = compute_normalized_histogram(data, common_bins)

% Ensure column vector
data = single(data(:));

% Remove invalid entries
data = data(~isnan(data) & data > 0);
if isempty(data)
    hist = zeros(1, numel(common_bins));
    return
end

% % Clip to 1st–99th percentile to reduce outlier influence
% p1  = prctile(data, 0.5);
% p99 = prctile(data, 99.5);
% data = data(data >= p1 & data <= p99);

% -------------------------------------------------------------------------
% % Estimate smooth density using ksdensity
% n_points = 200;
% xi = linspace(p1, p99, n_points);
% [f, xi] = ksdensity(data, xi, Function='pdf');
% 
% % Normalize to peak of 1
% f = f / max(f + eps);
% 
% % Interpolate onto common bin grid
% hist = interp1(xi, f, common_bins, 'linear', 0);  % No extrapolation
% -------------------------------------------------------------------------
% Compute histogram
n_bins = 200;

[counts,bin_edges] = histcounts(data, n_bins, 'Normalization', 'probability');
bin_centers = (bin_edges(1:end-1) + bin_edges(2:end)) / 2;

% Smooth the histogram to reduce spikes
counts = smoothdata(counts, 'gaussian', 12);

% Normalize so that the peak (max) is 1
counts = counts / max(counts + eps);  % eps avoids division by zero

% Interpolate onto common bin grid
hist = interp1(bin_centers, counts, common_bins, 'linear', 0);%, 'extrap');
hist(hist<0) = 0;
% -------------------------------------------------------------------------

