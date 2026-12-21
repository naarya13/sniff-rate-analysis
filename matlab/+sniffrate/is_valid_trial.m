function ok = is_valid_trial(idx, fs, nSamples, opts)
%IS_VALID_TRIAL Reject trials with a breathing pause or signal loss.
%   ok = sniffrate.is_valid_trial(idx, fs, nSamples) is true when the trial
%   has at least MinSniffs sniffs and no gap longer than MaxGapS seconds
%   between consecutive sniffs or between a trial edge and the nearest sniff.
arguments
    idx (1,:) double
    fs (1,1) double
    nSamples (1,1) double
    opts.MaxGapS (1,1) double = 3
    opts.MinSniffs (1,1) double = 2
end
if numel(idx) < opts.MinSniffs
    ok = false;
    return
end
edges = [1, idx, nSamples];
ok = all(diff(edges) <= opts.MaxGapS * fs);
end
