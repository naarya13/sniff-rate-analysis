function ds = make_synthetic_dataset(seed, nMice, nTrials)
%MAKE_SYNTHETIC_DATASET Respiration traces with known sniff times.
%   ds = sniffrate.make_synthetic_dataset(seed, nMice, nTrials) mirrors the
%   Python generator (same design; random numbers differ). Each trial is a
%   sinusoid-like breathing trace with a hand-set instantaneous frequency, so
%   every true inhalation peak is known. At onset_s an odour multiplies the
%   frequency by 'gain', decaying back with a 5-s time constant; 'blank' has
%   gain 1. One trial per mouse has a 4-s dropout and should be rejected.
if nargin < 1, seed = 0; end
if nargin < 2, nMice = 8; end
if nargin < 3, nTrials = 6; end
rng(seed);
stimNames = {'odor_A', 'odor_B', 'blank'};
gains = [2.0, 1.5, 1.0];
fs = 1000; durationS = 30; onsetS = 15; latencyS = 0.3; decayS = 5; noiseSd = 0.15;
n = round(durationS * fs);
t = (0:n-1) / fs;

total = nMice * numel(gains) * nTrials;
signals = zeros(total, n);
mouse = cell(total, 1); stimulus = cell(total, 1);
sniffIdx = cell(total, 1); valid = true(total, 1);
row = 0;
for m = 1:nMice
    f0Mouse = 2.5 + 1.5 * rand;                       % resting frequency, Hz
    bad = [randi(numel(gains)), randi(nTrials)];      % trial with a dropout
    for s = 1:numel(gains)
        for k = 1:nTrials
            row = row + 1;
            f0 = f0Mouse * (0.95 + 0.1 * rand);
            h = (t >= onsetS + latencyS) .* exp(-(t - onsetS - latencyS) / decayS);
            f = f0 * (1 + (gains(s) - 1) * h);
            phase = 2 * pi * cumsum(f) / fs + 2 * pi * rand;
            nCyc = floor(phase(end) / (2 * pi)) + 2;
            amp = interp1(0:nCyc-1, 1 + 0.12 * randn(1, nCyc), phase / (2 * pi));
            drift = 0.15 * sin(2 * pi * (0.02 + 0.04 * rand) * t + 2 * pi * rand);
            x = amp .* sin(phase) + drift + noiseSd * randn(1, n);

            % true peaks of sin(phase): phase crosses pi/2 + 2*pi*j
            wrapped = floor((phase - pi/2) / (2 * pi));
            idx = find(diff(wrapped) > 0) + 1;

            if isequal([s, k], bad)
                a = 5 * fs + 1; b = 9 * fs;                % 4-s dropout
                x(a:b) = drift(a:b) + 0.02 * randn(1, b - a + 1);
                idx = idx(idx < a | idx > b);
                valid(row) = false;
            end
            signals(row, :) = x;
            mouse{row} = sprintf('mouse%02d', m);
            stimulus{row} = stimNames{s};
            sniffIdx{row} = idx;
        end
    end
end
ds = struct('fs', fs, 'onset_s', onsetS, 'signals', signals, ...
    'mouse', {mouse}, 'stimulus', {stimulus}, ...
    'truth', struct('sniffIdx', {sniffIdx}, 'valid', valid));
end
