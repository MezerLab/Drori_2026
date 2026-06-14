function [str, ranges] = array_to_range(a, delim)
% converts an array of integers to a summarized string

% example data
% a = [-1:2, 5:9, 23, 12:18 20 100, 22:76, 0 -15];
%   >> str = '-15, -1—2, 5—9, 12—18, 20, 22—76, 100'
% a = [1,2,4,8,5,6];
%   >> str = '1—2, 4—6, 8';

if ~exist('delim', 'var') || isempty(delim)
    delim = ", ";
end

a = unique(a(:)');

if ~all(a == round(a), "all")
    error("Array contains non-integer numbers");
end
ranges = {};
for jj = 1:length(a)

    isFirst = jj==1;
    isStart = isFirst || ~ismember(a(jj)-1, a);
    isEnd = ~isStart && (jj==length(a) || ~ismember(a(jj)+1, a));

    num = a(jj);
    numStr = string(num);
    if isFirst
        str = numStr;
        ranges{end+1} = num;
    elseif isStart
        str = strjoin([str, numStr], delim);
        ranges{end+1} = num;
    elseif isEnd
        str = strjoin([str, numStr], "—");
        ranges{end} = [ranges{end}, num];
    end
end