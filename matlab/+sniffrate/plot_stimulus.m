function fig = plot_stimulus(ds, res, stimulus, p)
%PLOT_STIMULUS Example trace, raster, mean rate +/- SEM and per-mouse before/after.
if nargin < 4, p = sniffrate.default_params(); end
sel = find(strcmp(res.trials.stimulus, stimulus) & res.trials.valid);
nSamples = size(ds.signals, 2);
t = (0:nSamples-1) / ds.fs - ds.onset_s;
fig = figure('Color', 'w', 'Position', [100 100 700 800]);

subplot(4, 1, 1)
i0 = sel(1);
plot(t, res.smoothed(i0, :), 'Color', [0.3 0.3 0.3]); hold on
plot(t(res.peaks{i0}), res.smoothed(i0, res.peaks{i0}), 'r.', 'MarkerSize', 8)
title(sprintf('%s: example trial with detected sniffs', stimulus), 'Interpreter', 'none')
ylabel('signal (a.u.)')

subplot(4, 1, 2); hold on
for r = 1:numel(sel)
    tp = t(res.peaks{sel(r)});
    plot([tp; tp], [r - 0.4; r + 0.4] * ones(1, numel(tp)), 'k')
end
ylabel('trial'); ylim([0.5, numel(sel) + 0.5])

subplot(4, 1, 3); hold on
rate = sniffrate.rate_time_course(res.peaks(sel), ds.fs, nSamples);
[m, se] = sniffrate.mean_sem(rate, 1);
fill([t, fliplr(t)], [m - se, fliplr(m + se)], [0.6 0.75 0.9], 'EdgeColor', 'none')
plot(t, m, 'Color', [0.1 0.35 0.7])
xlabel('time from stimulus onset (s)'); ylabel('sniff rate (Hz)')
for k = 1:3
    subplot(4, 1, k); xline(0, '--k'); xlim(t([1 end]))
end

subplot(4, 1, 4); hold on
pm = res.perMouse(strcmp(res.perMouse.stimulus, stimulus), :);
plot([0 1], [pm.pre_rate, pm.post_rate].', '-o', 'Color', [0.5 0.5 0.5])
st = res.stats(res.stats.stimulus == stimulus, :);
set(gca, 'XTick', [0 1], 'XTickLabel', {'pre', 'post'}, 'XLim', [-0.5 1.5])
ylabel('sniff rate (Hz)')
title(sprintf('per mouse (n=%d), signed-rank p=%.3g, Holm p=%.3g', st.n, st.p, st.p_holm))
end
