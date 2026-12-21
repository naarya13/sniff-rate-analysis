function p = default_params()
%DEFAULT_PARAMS Analysis parameters (windows in seconds relative to stimulus onset).
p.lowpassHz = 30;          % low-pass cut-off of the respiration signal
p.segmentS = 10;           % segment length for the adaptive threshold
p.kStd = 0.3;              % threshold = mean + kStd * std per segment
p.minIntervalS = 0.065;    % minimum time between sniffs
p.maxGapS = 3;             % longer pause -> trial rejected
p.preWindow = [-5 0];      % baseline window
p.postWindow = [2 7];      % response window
end
