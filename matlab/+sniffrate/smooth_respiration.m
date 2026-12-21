function y = smooth_respiration(x, fs, opts)
%SMOOTH_RESPIRATION Savitzky-Golay smoothing followed by a zero-phase low-pass.
%   y = sniffrate.smooth_respiration(x, fs) smooths each row of x (one trial
%   per row) sampled at fs Hz.
%
%   Options (name-value):
%     SgOrder      Savitzky-Golay polynomial order          (default 3)
%     SgWindow     Savitzky-Golay window, samples, odd      (default 21)
%     LowpassHz    Butterworth cut-off in Hz, < fs/2        (default 30)
%     FilterOrder  Butterworth order                        (default 2)
%
%   The cut-off is normalised by the Nyquist frequency (fs/2), as butter
%   expects. Forward-backward filtering (filtfilt) avoids shifting the sniff
%   peaks in time. Requires the Signal Processing Toolbox.
arguments
    x double
    fs (1,1) double {mustBePositive}
    opts.SgOrder (1,1) double = 3
    opts.SgWindow (1,1) double = 21
    opts.LowpassHz (1,1) double {mustBePositive} = 30
    opts.FilterOrder (1,1) double = 2
end
if opts.LowpassHz >= fs/2
    error('sniffrate:cutoff', 'LowpassHz must be below fs/2 = %g Hz.', fs/2);
end
y = sgolayfilt(x, opts.SgOrder, opts.SgWindow, [], 2);   % along time (dim 2)
[z, p, k] = butter(opts.FilterOrder, opts.LowpassHz / (fs/2), 'low');
[sos, g] = zp2sos(z, p, k);                              % second-order sections
y = filtfilt(sos, g, y.').';                             % filtfilt works on columns
end
