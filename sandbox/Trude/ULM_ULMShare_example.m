%% ULM of the OpenH-RF ULMShare mouse brain data with the shared ULM pipeline
%
% Same processing as ULM_PALA_pipeline_example.m, only the data loading and
% the dataset-dependent parameters differ. Download the buffers first, see
% sandbox/OpenHRF/ULMShare_ULM_example.m.
%
% Every parameter combination gets its own run folder (run_001, run_002, ...)
% with the settings saved next to the tracks (params.mat, params.json) and one
% row per run in runs/runs.csv. Running again with the same settings resumes the
% existing run; changing any setting starts a new one.
%
% Data: Rauby et al. (2026), ULMShare, doi:10.20383/103.01550 (CC BY 4.0)
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% Data and output folders
acquisition = 'mouse_16_acquisition_1';
save_on_drive = false; % True, save on computer

drive_root  = fullfile('/Volumes', 'Passport');
data_folder = fullfile(drive_root, 'data', 'OpenH-RF', 'ulmshare', acquisition);
if save_on_drive
    track_base = fullfile(drive_root, 'results', acquisition);
else
    track_base = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data', 'results', acquisition);
end
runs_root = fullfile(track_base, 'runs');
assert(isfolder(data_folder), 'Data folder not found - is the drive connected?')
fprintf('Tracks are saved in %s\n', runs_root);


buffers = 0;                    % e.g. 0, [0 50 100], 50:149 (Grade A range), 0:399

% Beamforming grid: 25 um axially as the ULMShare reference processing,
% 31.25 um laterally. fwhm and normalization_sigma are in pixels.
scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
% With the +2.56 us time offset everything is ~2 mm deeper than in the
% ULMShare processing (skull top ~2.7 mm, skull base of mouse 16 ~9 mm)
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';

%% Parameters for this run (everything else from ulm_pipeline_parameters)
p = ulm_pipeline_parameters();
p.svd_cutoff           = 20;     % USTB cutoff: removes the first 19 components (as ULMShare)
p.receive_window       = uff.window.hanning;
p.batch_size           = 10;
p.use_lag1             = false;  % lag-1 off
p.normalization_sigma  = 9;      % TGC [pixels], 0 disables it
p.number_of_particles  = 300;
p.max_linking_distance = 1.5;    % [lambda] (~150 mm/s at 1 kHz)

%% Run folder with the settings saved
info.acquisition = acquisition;
info.data_folder = data_folder;
info.scan        = scan;
info.note        = 'cutoff 19, TGC 9, no lag-1';   % free text: why this run
track_folder = get_run_folder(runs_root, p, info);

%% Process one buffer at a time; existing tracks are reused
for n_buffer = buffers
    track_file = fullfile(track_folder, sprintf('tracks_%03d.mat', n_buffer));
    if exist(track_file, 'file'), continue; end
    buffer_file = fullfile(data_folder, sprintf('buffer_%03d.hdf5', n_buffer));
    if ~exist(buffer_file, 'file')
        warning('Missing %s, skipping.', buffer_file);
        continue;
    end
    t0 = tic;
    channel_data = load_buffer(buffer_file);
    p.framerate = channel_data.PRF;     % frame rate stored by openhrf_to_uff
    out = ulm_process_buffer(channel_data, scan, p);
    save(track_file, '-struct', 'out');
    save(track_file, 'p', '-append');   % settings stored in every tracks file
    fprintf('Buffer %d done in %.0f s\n', n_buffer, toc(t0));
end

%% Render this run
ulm_pipeline_show(track_folder, scan, p, sprintf('ULMShare mouse 16, %s', info.note));

%% ---------------------------------------------------------------------
function channel_data = load_buffer(buffer_file)
% openhrf_to_uff corrects the ULMShare geometry (100 um pitch, +2.56 us
% receive time offset); the stored 1540 m/s is kept
channel_data = openhrf_to_uff(buffer_file);
end
