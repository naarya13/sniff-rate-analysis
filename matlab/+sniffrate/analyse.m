function res = analyse(ds, p)
%ANALYSE Smooth -> detect sniffs -> quality control -> rates -> statistics.
%   res = sniffrate.analyse(ds) runs the analysis on a data set loaded with
%   sniffrate.load_dataset. p is an optional struct of parameters (see
%   sniffrate.default_params). Returns a struct with fields:
%     trials    table, one row per trial (mouse, stimulus, valid, pre_rate, post_rate)
%     perMouse  table, one row per mouse x stimulus (valid trials averaged)
%     stats     table, one row per stimulus (signed-rank test, Holm-corrected)
%     peaks     cell array of detected sniff indices per trial
%     smoothed  smoothed traces, nTrials x nSamples
if nargin < 2, p = sniffrate.default_params(); end

y = sniffrate.smooth_respiration(ds.signals, ds.fs, 'LowpassHz', p.lowpassHz);
nTrials = size(y, 1);
nSamples = size(y, 2);
on = ds.onset_s;

peaks = cell(nTrials, 1);
valid = false(nTrials, 1);
preRate = zeros(nTrials, 1);
postRate = zeros(nTrials, 1);
for i = 1:nTrials
    peaks{i} = sniffrate.detect_sniffs(y(i, :), ds.fs, 'SegmentS', p.segmentS, ...
        'KStd', p.kStd, 'MinIntervalS', p.minIntervalS);
    valid(i) = sniffrate.is_valid_trial(peaks{i}, ds.fs, nSamples, 'MaxGapS', p.maxGapS);
    preRate(i) = sniffrate.window_rate(peaks{i}, ds.fs, on + p.preWindow(1), on + p.preWindow(2));
    postRate(i) = sniffrate.window_rate(peaks{i}, ds.fs, on + p.postWindow(1), on + p.postWindow(2));
end
trials = table(ds.mouse(:), ds.stimulus(:), valid, preRate, postRate, ...
    'VariableNames', {'mouse', 'stimulus', 'valid', 'pre_rate', 'post_rate'});

% Average each mouse's valid trials: the animal is the unit of replication.
perMouse = groupsummary(trials(trials.valid, :), {'mouse', 'stimulus'}, 'mean', ...
    {'pre_rate', 'post_rate'});
perMouse = renamevars(perMouse, {'mean_pre_rate', 'mean_post_rate'}, {'pre_rate', 'post_rate'});
perMouse.log2_ratio = log2(perMouse.post_rate ./ perMouse.pre_rate);

stims = unique(perMouse.stimulus);
rows = cell(numel(stims), 1);
for s = 1:numel(stims)
    g = perMouse(strcmp(perMouse.stimulus, stims{s}), :);
    r = sniffrate.paired_signrank(g.pre_rate, g.post_rate);
    r.stimulus = string(stims{s});
    rows{s} = struct2table(r);
end
stats = vertcat(rows{:});
stats.p_holm = sniffrate.holm(stats.p);

res = struct('trials', trials, 'perMouse', perMouse, 'stats', stats, ...
    'peaks', {peaks}, 'smoothed', y);
end
