function ds = load_dataset(file)
%LOAD_DATASET Read a sniffing data set (.mat) written by either generator.
%   ds = sniffrate.load_dataset(file) returns a struct with fields
%     fs, onset_s     sampling rate (Hz), stimulus onset (s from trial start)
%     signals         nTrials x nSamples respiration traces
%     mouse, stimulus cell arrays of char, one per trial
%     truth           (synthetic data only) .sniffIdx cell of 1-based indices,
%                     .valid logical vector
m = load(file);
ds.fs = double(m.fs);
ds.onset_s = double(m.onset_s);
ds.signals = double(m.signals);
ds.mouse = cellstr(m.mouse(:));
ds.stimulus = cellstr(m.stimulus(:));
ds.truth = struct();
if isfield(m, 'true_sniff_idx')
    ds.truth.sniffIdx = cellfun(@(v) double(v(:).'), m.true_sniff_idx(:), 'UniformOutput', false);
    ds.truth.valid = logical(m.true_valid(:));
end
end
