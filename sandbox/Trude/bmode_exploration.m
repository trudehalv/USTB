%% Beamformed images of ULMShare mouse 16 with different SVD / bandpass settings
%
% 1. Set the settings below and run "Run" (beamforms DAS and CF, saves uff)
% 2. Run "Plot this run" (saves a figure for this setting)
% 3. After a few runs, list them in "Compare runs" for a side-by-side figure
%
% Output, all named after the settings:
%   Data/results/mouse_16_acquisition_1/buffer_050/svd1_nobp/    (svdN = N singular values removed)
%       params.json   all settings used
%       das.uff       beamformed DAS, read with uff.read_object(file, '/b_data')
%       cf.uff        beamformed CF
%       removed_das.uff  beamformed DAS of what the SVD removed (not for nosvd)
%   Data/figures/buffer_050_svd1_nobp.pdf
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% Settings: change these between runs
cutoff_list = [20];     % USTB cutoffs: 1 = no SVD, 2 = remove 1 singular value, N = remove N-1
%s.svd_cutoff = 0.15;          % fraction of frames (pipeline rule); 1 = no SVD
s.band       = [];            % bandpass [f_low f_high] in Hz, e.g. [12e6 20e6]; [] = none
s.frames     = 1:400;         % frames to beamform (the SVD always uses all 400)
s.buffer     = 23;

%% Fixed setup (as the ULMShare pipeline script)
p = ulm_pipeline_parameters();
p.receive_window = uff.window.hanning;
p.batch_size = 10;

scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';

data_dir_res   = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');
data_dir = fullfile('/Volumes', 'Passport', 'data');
acquisition = 'mouse_16_acquisition_1';
results_dir = fullfile(data_dir_res, 'results', acquisition, sprintf('buffer_%03d', s.buffer));


%% Run: one setting per cutoff, channel data loaded once
channel_data0 = openhrf_to_uff(fullfile(data_dir, 'OpenH-RF', 'ulmshare', acquisition, ...
    sprintf('buffer_%03d.hdf5', s.buffer)));
if ~isempty(s.band), channel_data0 = bandpass(channel_data0, s.band); end

for c = cutoff_list
    s.svd_cutoff = c;
    name    = run_name(s);
    run_dir = fullfile(results_dir, name);

    done_file = 'removed_das.uff';  if c == 1, done_file = 'cf.uff'; end
    if exist(fullfile(run_dir, done_file), 'file')
        fprintf('%s already exists, skipping\n', name);
        continue
    end

    params = s;
    params.svd_removed = max(c - 1, 0);      % singular values actually removed
    params.acquisition    = acquisition;
    params.f_number       = p.f_number;
    params.receive_window = char(p.receive_window);
    params.x_range = scan.x_axis([1 end]).';  params.dx = scan.x_axis(2) - scan.x_axis(1);
    params.z_range = scan.z_axis([1 end]).';  params.dz = scan.z_axis(2) - scan.z_axis(1);
    write_params(run_dir, params);

    channel_data = channel_data0;
    if s.svd_cutoff ~= 1, channel_data = pipeline_svd(channel_data0, s.svd_cutoff); end

    [b_das, b_cf] = beamform(channel_data, scan, p, s.frames);
    b_das.write(fullfile(run_dir, 'das.uff'), '/b_data');
    b_cf.write(fullfile(run_dir, 'cf.uff'),  '/b_data');

    % What the SVD removed = raw - filtered (DAS only), same frames
    if s.svd_cutoff ~= 1
        removed = copy_channel_data(channel_data0, ...
            channel_data0.data(:, :, :, s.frames) - channel_data.data(:, :, :, s.frames));
        b_rem = beamform(removed, scan, p, 1:numel(s.frames));   % first output = DAS
        b_rem.write(fullfile(run_dir, 'removed_das.uff'), '/b_data');
        clear removed b_rem
    end
    fprintf('Saved %s\n', run_dir);
    clear channel_data b_das b_cf
end


%% ---------------------------------------------------------------------
function name = run_name(s)
% Folder and figure name from the settings, e.g. svd1_nobp (cutoff 2 = 1 singular value removed)
if s.svd_cutoff <= 1, a = 'nosvd'; else, a = sprintf('svd%d', s.svd_cutoff - 1); end
if isempty(s.band),   b = 'nobp';  else, b = sprintf('bp%g-%g', s.band / 1e6); end
name = [a '_' b];
end

function write_params(run_dir, params)
% Save settings as params.json; refuse to overwrite different settings
file = fullfile(run_dir, 'params.json');
if exist(file, 'file')
    stored = jsondecode(fileread(file));
    stored = rmfield(stored, intersect(fieldnames(stored), {'git_commit', 'created'}));
    if ~isequal(stored, jsondecode(jsonencode(params)))
        error('%s has different settings in params.json. Delete it or change the name.', run_dir);
    end
    return
end
if ~exist(run_dir, 'dir'), mkdir(run_dir); end
[~, commit] = system(sprintf('git -C "%s" rev-parse --short HEAD', ustb_path()));
params.git_commit = strtrim(commit);
params.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
fid = fopen(file, 'w'); fprintf(fid, '%s', jsonencode(params, 'PrettyPrint', true)); fclose(fid);
end


function cd_out = pipeline_svd(cd, cutoff)
% Same SVD clutter filter and cutoff rule as ulm_process_buffer
svd = preprocess.svd_filter();
svd.input = cd;
if cutoff < 1
    svd.cutoff = max(2, round(cutoff * size(cd.data, 4)));
else
    svd.cutoff = cutoff;
end
cd_out = svd.go();
end

function cd_out = bandpass(cd, band)
% Fast-time bandpass with 1 MHz raised-cosine edges. band in Hz (RF).
nt = size(cd.data, 1);
f = (0:nt-1).' * cd.sampling_frequency / nt;
f(f >= cd.sampling_frequency/2) = f(f >= cd.sampling_frequency/2) - cd.sampling_frequency;
if cd.modulation_frequency > 0
    f = f + cd.modulation_frequency;          % IQ: baseband bin -> RF frequency
else
    f = abs(f);                               % RF
end
ramp = @(d) min(max(d / 1e6, 0), 1);
mask = 0.5 * (1 - cos(pi * ramp(f - band(1)))) .* 0.5 .* (1 - cos(pi * ramp(band(2) - f)));
cd_out = copy_channel_data(cd, ifft(fft(cd.data, [], 1) .* mask, [], 1));
end

function [b_das, b_cf] = beamform(cd, scan, p, frames)
% Identical to ulm_process_buffer steps 2-3: DAS on transmit in batches of
% frames, then coherent compounding (DAS) and coherence factor (CF) on receive.
das = midprocess.das();
das.scan = scan;
das.dimension = dimension.transmit;
das.code = p.code;
das.receive_apodization.window = p.receive_window;
das.receive_apodization.f_number = p.f_number;

rx.CF  = postprocess.coherence_factor();    rx.CF.dimension  = dimension.receive;
rx.DAS = postprocess.coherent_compounding();  rx.DAS.dimension = dimension.receive;

das_parts = {}; cf_parts = {};
for first = 1:p.batch_size:numel(frames)
    batch = frames(first:min(first + p.batch_size - 1, numel(frames)));

    channel_batch = uff.channel_data(cd);            % full copy, as in the pipeline
    channel_batch.data = cd.data(:, :, :, batch);
    das.channel_data = channel_batch;
    b_data_tx = das.go();

    rx.DAS.input = b_data_tx;  b_das_k = rx.DAS.go();
    rx.CF.input  = b_data_tx;  b_cf_k  = rx.CF.go();

    das_parts{end+1} = b_das_k.data; cf_parts{end+1} = b_cf_k.data; %#ok<AGROW>
    if first == 1, b_das = b_das_k; b_cf = b_cf_k; end
end
b_das.data = cat(4, das_parts{:});
b_cf.data  = cat(4, cf_parts{:});
end

function cd_out = copy_channel_data(src, data)
cd_out = uff.channel_data(src);     % copies all properties, as the pipeline does
cd_out.data = data;
end


