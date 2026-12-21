%DEMO_SNIFF Sniffing analysis end to end on synthetic data.
%   Run from this folder. Makes a synthetic data set, writes it to
%   ../data/synthetic_sniff_matlab.mat, reads it back with the loader, runs
%   the analysis and saves tables and figures to ../results/.
%   Needs the Signal Processing and Statistics and Machine Learning toolboxes.

here = fileparts(mfilename('fullpath'));
dataFile = fullfile(here, '..', 'data', 'synthetic_sniff_matlab.mat');
outDir = fullfile(here, '..', 'results');
if ~isfolder(outDir), mkdir(outDir); end

sniffrate.save_dataset(sniffrate.make_synthetic_dataset(0), dataFile);
ds = sniffrate.load_dataset(dataFile);
fprintf('%d trials, %g s each at %g Hz\n', size(ds.signals, 1), ...
    size(ds.signals, 2) / ds.fs, ds.fs);

res = sniffrate.analyse(ds);
fprintf('rejected %d trial(s) by quality control\n', nnz(~res.trials.valid));
disp(res.stats)

writetable(res.trials, fullfile(outDir, 'matlab_trials.csv'));
writetable(res.stats, fullfile(outDir, 'matlab_stats.csv'));
stims = unique(ds.stimulus);
for s = 1:numel(stims)
    fig = sniffrate.plot_stimulus(ds, res, stims{s});
    exportgraphics(fig, fullfile(outDir, ['matlab_' stims{s} '.png']), 'Resolution', 120);
    close(fig)
end
