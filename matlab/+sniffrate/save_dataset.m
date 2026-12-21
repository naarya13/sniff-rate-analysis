function save_dataset(ds, file)
%SAVE_DATASET Write a data set in the layout read by load_dataset (MATLAB and Python).
fs = ds.fs; %#ok<NASGU>
onset_s = ds.onset_s; %#ok<NASGU>
signals = single(ds.signals); %#ok<NASGU>
mouse = ds.mouse(:).'; %#ok<NASGU>
stimulus = ds.stimulus(:).'; %#ok<NASGU>
vars = {'fs', 'onset_s', 'signals', 'mouse', 'stimulus'};
if isfield(ds, 'truth') && isfield(ds.truth, 'sniffIdx')
    true_sniff_idx = ds.truth.sniffIdx(:).'; %#ok<NASGU>
    true_valid = uint8(ds.truth.valid(:).'); %#ok<NASGU>
    vars = [vars, {'true_sniff_idx', 'true_valid'}];
end
folder = fileparts(file);
if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
save(file, vars{:}, '-v7');
end
