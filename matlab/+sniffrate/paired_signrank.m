function r = paired_signrank(before, after)
%PAIRED_SIGNRANK Two-sided Wilcoxon signed-rank test on paired samples.
%   r = sniffrate.paired_signrank(before, after) returns a struct with n,
%   medians, the median log2(after/before) and p. Each animal gives one
%   'before' and one 'after' value, so the test is paired. For n <= 15,
%   signrank uses the exact null distribution. Requires the Statistics and
%   Machine Learning Toolbox. Note: 'statistic' is MATLAB's W+ (sum of the
%   positive ranks); the Python version reports scipy's min(W+, W-), so the
%   two columns differ while the p-values agree.
keep = ~(isnan(before) | isnan(after));
before = before(keep);
after = after(keep);
[p, ~, st] = signrank(after, before);
r = struct( ...
    'n', numel(before), ...
    'median_before', median(before), ...
    'median_after', median(after), ...
    'median_log2_ratio', median(log2(after ./ before)), ...
    'statistic', st.signedrank, ...
    'p', p);
end
