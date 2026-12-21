function [m, se] = mean_sem(x, dim)
%MEAN_SEM Mean and standard error of the mean along dim, ignoring NaNs.
%   SEM = std / sqrt(n), with the N-1 standard deviation.
if nargin < 2, dim = 1; end
n = sum(~isnan(x), dim);
m = mean(x, dim, 'omitnan');
se = std(x, 0, dim, 'omitnan') ./ sqrt(n);
end
