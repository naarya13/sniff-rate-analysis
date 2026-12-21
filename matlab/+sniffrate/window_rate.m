function r = window_rate(idx, fs, tStart, tStop)
%WINDOW_RATE Sniff rate (Hz) in the half-open window [tStart, tStop) seconds.
%   Times are relative to the first sample of the trial (sample 1 = 0 s).
if tStop <= tStart
    error('sniffrate:window', 'tStop must be after tStart.');
end
t = (idx - 1) / fs;
r = nnz(t >= tStart & t < tStop) / (tStop - tStart);
end
