function idx = detect_sniffs(x, fs, opts)
%DETECT_SNIFFS Inhalation peaks with a threshold that adapts to slow changes.
%   idx = sniffrate.detect_sniffs(x, fs) returns the sample indices of sniffs
%   in the smoothed trace x (a vector).
%
%   The trace is cut into consecutive, non-overlapping segments of SegmentS
%   seconds (the last takes what is left). In each segment the threshold is
%   mean + KStd * std of that segment. Peaks are searched on the whole trace,
%   so a sniff on a segment boundary is not lost, and must be at least
%   MinIntervalS apart.
arguments
    x (1,:) double
    fs (1,1) double {mustBePositive}
    opts.SegmentS (1,1) double = 10
    opts.KStd (1,1) double = 0.3
    opts.MinIntervalS (1,1) double = 0.065
end
n = numel(x);
seg = round(opts.SegmentS * fs);
threshold = zeros(1, n);
for s = 1:seg:n
    e = min(s + seg - 1, n);                 % s:e is exactly one segment
    chunk = x(s:e);
    threshold(s:e) = mean(chunk) + opts.KStd * std(chunk);
end
[~, idx] = findpeaks(x, 'MinPeakDistance', max(1, round(opts.MinIntervalS * fs)));
idx = idx(x(idx) >= threshold(idx));
idx = idx(:).';
end
