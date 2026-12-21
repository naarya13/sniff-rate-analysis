%TEST_SNIFFRATE Check the MATLAB analysis against the synthetic ground truth.
%   Run from this folder; errors on the first failed check.

ds = sniffrate.make_synthetic_dataset(1);
res = sniffrate.analyse(ds);
tol = round(0.040 * ds.fs);   % 40 ms: see the Python test for the reasoning

% 1. detection: sensitivity and false detections on valid trials
hits = 0; nTrue = 0; nDet = 0;
for i = find(ds.truth.valid).'
    det = res.peaks{i};
    tr = ds.truth.sniffIdx{i};
    d = min(abs(tr(:) - det(:).'), [], 2);   % distance of each true sniff to nearest detection
    hits = hits + nnz(d <= tol);
    nTrue = nTrue + numel(tr);
    nDet = nDet + numel(det);
end
assert(hits / nTrue > 0.98, 'sensitivity too low');
assert((nDet - hits) / nDet < 0.02, 'too many false detections');

% 2. quality control flags exactly the dropout trials
assert(isequal(res.trials.valid, ds.truth.valid), 'QC flags differ from truth');

% 3. effect sizes match the generator
tt = linspace(2, 7, 5001);
meanH = mean(exp(-(tt - 0.3) / 5));
names = {'odor_A', 'odor_B', 'blank'}; gains = [2 1.5 1];
for s = 1:3
    st = res.stats(res.stats.stimulus == names{s}, :);
    expected = log2(1 + (gains(s) - 1) * meanH);
    assert(abs(st.median_log2_ratio - expected) < 0.05, 'effect size off for %s', names{s});
end
assert(all(res.stats.p_holm(res.stats.stimulus ~= "blank") < 0.05), 'odour effect missed');
assert(res.stats.p_holm(res.stats.stimulus == "blank") > 0.05, 'false positive on blank');

% 4. low-pass cut-off is in Hz: 10 Hz passes, 100 Hz is removed
fs = 1000; t = (0:4999) / fs;
y10 = sniffrate.smooth_respiration(sin(2*pi*10*t), fs, 'SgWindow', 3, 'SgOrder', 1);
y100 = sniffrate.smooth_respiration(sin(2*pi*100*t), fs, 'SgWindow', 3, 'SgOrder', 1);
assert(abs(std(y10(1001:end-1000)) / std(sin(2*pi*10*t)) - 1) < 0.05);
assert(std(y100(1001:end-1000)) / std(sin(2*pi*100*t)) < 0.05);

disp('All sniffrate checks passed.')
