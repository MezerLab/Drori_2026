function J = removeWhitePadding(I, nrows, ncols)
% nrows = []  -> leave rows unchanged
% ncols = []  -> leave cols unchanged
% otherwise: trim white border in that dimension, then add that much white padding

    if nargin < 2
        nrows = 0;
    end
    if nargin < 3
        ncols = 0;
    end

    if ndims(I) ~= 3 || size(I,3) ~= 3
        error('Input must be an RGB image of size HxWx3.');
    end

    if ~isempty(nrows) && (~isscalar(nrows) || nrows < 0 || nrows ~= floor(nrows))
        error('nrows must be [] or a nonnegative integer scalar.');
    end

    if ~isempty(ncols) && (~isscalar(ncols) || ncols < 0 || ncols ~= floor(ncols))
        error('ncols must be [] or a nonnegative integer scalar.');
    end

    % White value based on image class
    if isinteger(I)
        whiteVal = intmax(class(I));
    elseif islogical(I)
        whiteVal = true;
    else
        whiteVal = 1;
    end

    whiteMask = all(I == whiteVal, 3);

    % Start with full image
    rowStart = 1;
    rowEnd   = size(I,1);
    colStart = 1;
    colEnd   = size(I,2);

    % Trim rows only if requested
    if ~isempty(nrows)
        nonWhiteRows = any(~whiteMask, 2);
        if any(nonWhiteRows)
            rowStart = find(nonWhiteRows, 1, 'first');
            rowEnd   = find(nonWhiteRows, 1, 'last');
        end
    end

    % Trim cols only if requested
    if ~isempty(ncols)
        nonWhiteCols = any(~whiteMask, 1);
        if any(nonWhiteCols)
            colStart = find(nonWhiteCols, 1, 'first');
            colEnd   = find(nonWhiteCols, 1, 'last');
        end
    end

    core = I(rowStart:rowEnd, colStart:colEnd, :);

    padTopBottom = 0;
    if ~isempty(nrows)
        padTopBottom = nrows;
    end

    padLeftRight = 0;
    if ~isempty(ncols)
        padLeftRight = ncols;
    end

    [h, w, ~] = size(core);
    J = repmat(cast(whiteVal, 'like', I), [h + 2*padTopBottom, w + 2*padLeftRight, 3]);

    J(padTopBottom + (1:h), padLeftRight + (1:w), :) = core;
end