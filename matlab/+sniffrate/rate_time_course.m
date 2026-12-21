function rate = rate_time_course(peaks, fs, nSamples, smoothS)
%RATE_TIME_COURSE Smoothed instantaneous sniff rate (Hz) for each trial.
%   rate = sniffrate.rate_time_course(peaks, fs, nSamples) takes a cell array
%   of sniff indices (one cell per trial) and returns nTrials x nSamples.
%   Each trial's 0/1 event train is averaged in a centred boxcar of smoothS
%   seconds (default 0.5). At the trial edges the window is shortened to the
%   samples that exist instead of padding with zeros.
if nargin < 4, smoothS = 0.5; end
w = 2 * round(smoothS * fs / 2) + 1;           % odd => centred window
kernel = ones(1, w);
support = conv(ones(1, nSamples), kernel, 'same');
rate = zeros(numel(peaks), nSamples);
for i = 1:numel(peaks)
    train = zeros(1, nSamples);
    train(peaks{i}) = 1;
    rate(i, :) = conv(train, kernel, 'same') ./ support * fs;
end
end
