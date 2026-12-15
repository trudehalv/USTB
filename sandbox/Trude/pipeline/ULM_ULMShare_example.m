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
save_on_drive = true; 

drive_root  = fullfile('/Volumes', 'Passport');
data_folder = fullfile(drive_root, 'data', 'OpenH-RF', 'ulmshare', acquisition);
if save_on_drive
    track_base = fullfile(drive_root, 'results', acquisition);
else
    track_base = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data', 'results', acquisition);
end
runs_root = fullfile(track_base, 'runs');
%assert(isfolder(data_folder), 'Data folder not found - is the drive connected?')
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
p.svd_cutoff           = 20;     % USTB cutoff: removes svd_cutoff - 1
p.receive_window       = uff.window.hanning;
p.batch_size           = 10;
p.use_lag1             = true;  % lag-1 
p.normalization_sigma  = 9;      % TGC [pixels], 0 disables it
p.number_of_particles  = 300;
p.max_linking_distance = 1.5;    % [lambda] (~150 mm/s at 1 kHz)
p.min_length = 20;

%% Run folder with the settings saved
info.acquisition = acquisition;
info.data_folder = data_folder;
info.scan        = scan;
info.note        = 'cutoff , TGC , lag-1';   % free text: why this run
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


%% Diff image of the ULM density maps, CF vs DAS (same idea as "Show RF-TX diff")
run_name   = 'run_002';                                   % <- the run to look at
run_folder = fullfile(runs_root, run_name);
S = load(fullfile(run_folder, 'params.mat'), 'p');

% 1) Get the CF and DAS density maps from ulm_pipeline_show
figs_before = findall(0, 'Type', 'figure');
ulm_pipeline_show(run_folder, scan, S.p, run_name);
new_figs = setdiff(findall(0, 'Type', 'figure'), figs_before);
maps = struct();
for k = 1:numel(new_figs)
    ax  = findobj(new_figs(k), 'Type', 'axes');
    ttl = get(get(ax(1), 'Title'), 'String');
    if iscell(ttl), ttl = strjoin(ttl, ' '); end
    bf  = regexp(char(ttl), 'ULM (\w+)', 'tokens', 'once');      % 'CF' or 'DAS'
    h   = findobj(new_figs(k), 'Type', 'image');
    maps.(bf{1}) = double(h(1).CData);
    x = h(1).XData;  z = h(1).YData;
end
close(new_figs);
x_mm = linspace(x(1), x(end), size(maps.CF, 2));
z_mm = linspace(z(1), z(end), size(maps.CF, 1));

% 2) Normalise each to its own maximum (as in their code) and subtract
% img_das = maps.DAS / max(maps.DAS, [], 'all');
% img_cf  = maps.CF  / max(maps.CF,  [], 'all');
img_das = min(maps.DAS / prctile(maps.DAS(maps.DAS > 0), 99), 1);
img_cf  = min(maps.CF  / prctile(maps.CF(maps.CF > 0), 99), 1);
d = img_das - img_cf;                                     % > 0: DAS stronger, < 0: CF stronger

% 3) Their red-white-blue colour map, made smooth, with CF blue and DAS red
rgb = [165 0 38; 215 48 39; 244 109 67; 253 174 97; 254 224 144; 255 255 255;
       224 243 248; 171 217 233; 116 173 209; 69 117 180; 49 54 149] / 255;
cmap = interp1(linspace(0, 1, size(rgb, 1)), flipud(rgb), linspace(0, 1, 256));

% 4) Figure: CF, DAS, difference
fig = figure('Color', 'white', 'Position', [50 50 1500 420]);
ax1 = subplot(1, 3, 1); imagesc(x_mm, z_mm, img_cf);  axis image
colormap(ax1, hot); caxis(ax1, [0 1]); title('CF', 'Interpreter', 'none');
xlabel('x [mm]'); ylabel('z [mm]');

ax2 = subplot(1, 3, 2); imagesc(x_mm, z_mm, img_das); axis image
colormap(ax2, hot); caxis(ax2, [0 11]); title('DAS', 'Interpreter', 'none');
xlabel('x [mm]');

ax3 = subplot(1, 3, 3); imagesc(x_mm, z_mm, d); axis image
colormap(ax3, cmap); caxis(ax3, [-0.3 0.3]); colorbar(ax3);
title('DAS - CF', 'Interpreter', 'none'); xlabel('x [mm]');

exportgraphics(fig, fullfile(run_folder, 'cf_das_diff.png'), 'Resolution', 300);
%% Choose a region by clicking, then show the zoomed CF vs DAS comparison
fig_pick = figure; imshow(cf); axis on
title('Click the TOP-LEFT corner, then the BOTTOM-RIGHT corner');
[xc, yc] = ginput(2);                                  % two clicks, in pixel coordinates
close(fig_pick);

cols = max(1, round(min(xc))) : min(size(cf,2), round(max(xc)));
rows = max(1, round(min(yc))) : min(size(cf,1), round(max(yc)));
assert(numel(rows) > 1 && numel(cols) > 1, 'Region too small, click two corners further apart.');
fprintf('Region: rows %d-%d, cols %d-%d\n', rows(1), rows(end), cols(1), cols(end));

cf_z  = cf(rows, cols);
das_z = das(rows, cols);

figure; tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile; imshow(cf_z);  title('CF');
nexttile; imshow(das_z); title('DAS');
nexttile; imshowpair(cf_z, das_z);                     % green = CF only, magenta = DAS only
title('CF (green) vs DAS (magenta)');
nexttile; imshowpair(cf_z, das_z, 'diff');             % |CF - DAS|
title('|CF - DAS|');
%% ---------------------------------------------------------------------
function channel_data = load_buffer(buffer_file)
% openhrf_to_uff corrects the ULMShare geometry (100 um pitch, +2.56 us
% receive time offset); the stored 1540 m/s is kept
channel_data = openhrf_to_uff(buffer_file);
end
