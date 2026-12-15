function run_folder = get_run_folder(runs_root, p, info)
%GET_RUN_FOLDER Folder for one ULM run, with the settings saved next to the tracks
%
%   run_folder = GET_RUN_FOLDER(runs_root, p, info)
%
%   runs_root   parent folder holding run_001, run_002, ...
%   p           ULM parameters (from ulm_pipeline_parameters, after your changes)
%   info        struct with run information that is not in p, e.g.
%                 info.acquisition = 'mouse_16_acquisition_1';
%                 info.data_folder = data_folder;
%                 info.note        = 'cutoff 19, lag-1, TGC 9';   % free text
%                 info.scan        = scan;          % beamforming grid (not in p, but changes the tracks)
%
%   If a run with identical settings (p and info.acquisition) already exists, its
%   folder is returned, so an interrupted run resumes in the same place. Otherwise
%   a new run_### is created with:
%     params.mat    p and info, to load back into MATLAB (load(..., 'p'))
%     params.json   the same, human-readable
%   and a row is added to runs_root/runs.csv (one row per run).
%
%   Fields that are set during a run rather than chosen (e.g. framerate) are
%   ignored when comparing settings; edit RUNTIME_FIELDS below if you add more.

% Ignored when comparing runs: set from the data (framerate) or do not change the tracks
% (batch_size only changes memory use, keep_b_data only what is saved, code only CPU/GPU)
% Written with assistance from Claude (Anthropic), 2026.

RUNTIME_FIELDS = {'framerate', 'batch_size', 'keep_b_data', 'code'};

if nargin < 3, info = struct(); end
if ~isfield(info, 'acquisition'), info.acquisition = ''; end
if ~isfield(info, 'note'),        info.note = '';        end
if isfield(info, 'scan')                                  % store the grid as plain numbers
    s = info.scan;
    info.grid = struct('x_first_mm', 1e3*s.x_axis(1), 'x_last_mm', 1e3*s.x_axis(end), ...
        'dx_um', 1e6*(s.x_axis(2) - s.x_axis(1)), 'z_first_mm', 1e3*s.z_axis(1), ...
        'z_last_mm', 1e3*s.z_axis(end), 'dz_um', 1e6*(s.z_axis(2) - s.z_axis(1)));
    info = rmfield(info, 'scan');
end
if ~isfield(info, 'grid'), info.grid = struct(); end
if ~exist(runs_root, 'dir'), mkdir(runs_root); end

key = settings_key(p, info, RUNTIME_FIELDS);

%% Reuse an existing run with the same settings
runs = dir(fullfile(runs_root, 'run_*'));
runs = runs([runs.isdir]);
for r = 1:numel(runs)
    f = fullfile(runs_root, runs(r).name, 'params.mat');
    if ~isfile(f), continue, end
    S = load(f, 'p', 'info');
    if ~isfield(S, 'info'), S.info = struct('acquisition', '', 'grid', struct()); end
    if ~isfield(S.info, 'grid'), S.info.grid = struct(); end
    if isequal(settings_key(S.p, S.info, RUNTIME_FIELDS), key)
        run_folder = fullfile(runs_root, runs(r).name);
        fprintf('Using existing %s (same settings)\n', runs(r).name);
        return
    end
end

%% Create a new run folder
nums = cellfun(@(n) sscanf(n, 'run_%d'), {runs.name});
if isempty(nums), n = 1; else, n = max(nums) + 1; end
run_name   = sprintf('run_%03d', n);
run_folder = fullfile(runs_root, run_name);
mkdir(run_folder);

info.run     = run_name;
info.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
info.matlab  = version;
save(fullfile(run_folder, 'params.mat'), 'p', 'info');

fid = fopen(fullfile(run_folder, 'params.json'), 'w');
fprintf(fid, '%s', jsonencode(struct('info', info, 'p', to_plain(p)), 'PrettyPrint', true));
fclose(fid);

%% One row per run in runs.csv (the most-varied settings; everything is in params.json)
c = get_or(p, 'svd_cutoff', NaN);
if c >= 1
    svd_text = sprintf('remove %d', c - 1);                 % cutoff = first component kept
else
    svd_text = sprintf('remove %g%% of frames', 100*c);     % fraction, as in ULMShare
end
alg = get_or(p, 'algorithm', '');  trk = get_or(p, 'tracking', '');
row = table(string(run_name), string(info.created), string(info.acquisition), string(svd_text), ...
    get_or(p, 'use_lag1', NaN), get_or(p, 'lag1_window', NaN), get_or(p, 'normalization_sigma', NaN), ...
    get_or(p, 'snr_threshold', NaN), get_or(p, 'number_of_particles', NaN), ...
    get_or(p, 'min_length', NaN), get_or(p, 'max_linking_distance', NaN), ...
    string(mat2str(get_or(p, 'fwhm', NaN))), get_or(p, 'n_local_max', NaN), ...
    get_or(p, 'f_number', NaN), string(strjoin(cellstr(get_or(p, 'beamformers', {''})), '+')), ...
    string(alg), string(trk), string(info.note), ...
    'VariableNames', {'run', 'created', 'acquisition', 'svd', 'lag1', 'lag1_window', 'tgc_sigma', ...
                      'snr_threshold', 'n_particles', 'min_length', 'max_linking', 'fwhm', ...
                      'n_local_max', 'f_number', 'beamformers', 'algorithm', 'tracking', 'note'});
csv = fullfile(runs_root, 'runs.csv');
if isfile(csv)
    old = readtable(csv, 'TextType', 'string', 'Delimiter', ',');
    row = [old; row];
end
writetable(row, csv);
fprintf('Created %s\n', run_name);
end

%% ---------------------------------------------------------------------
function key = settings_key(p, info, runtime_fields)
% Text form of the settings, used to decide whether two runs are the same
q = p;
for f = runtime_fields
    if isfield(q, f{1}), q = rmfield(q, f{1}); end
end
acq = '';
if isfield(info, 'acquisition'), acq = info.acquisition; end
grid = struct();
if isfield(info, 'grid'), grid = info.grid; end
key = jsonencode(struct('acquisition', acq, 'grid', grid, 'p', to_plain(q)));
end

function q = to_plain(p)
% Objects and enumerations (e.g. ulm.algorithm, uff.window) become text,
% so the parameters can be written to JSON and compared
q = p;
for f = string(fieldnames(q)).'
    v = q.(f);
    if isobject(v)
        try
            q.(f) = string(class(v)) + ": " + string(v);
        catch
            q.(f) = string(class(v));
        end
    end
end
end

function v = get_or(s, name, default)
if isfield(s, name), v = s.(name); else, v = default; end
end
