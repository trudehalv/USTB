%% Full ULM for several SVD cutoffs and buffers: number of tracks and track lengths
% Runs ulm_process_buffer (SVD -> DAS/CF -> lag-1 -> TGC -> ulm.ULM) on all 400 frames of a buffer
% and counts the tracks. Tracks are saved per run, so an interrupted run resumes.
%
% Fair comparison: only the SVD cutoff (and beamformer) changes; every other ULM parameter
% is the same for all runs and all buffers.
% Buffer 0 should contain (almost) no bubbles, so its tracks estimate the false-track level.
%
% Data is read from the external drive; tracks, tables and figures are written to this computer.
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% ---- Choose here -------------------------------------------------------
buffers     = [0 30 399];       % buffers to process (first = suspected control)
removed_set = [5 10 19];        % singular values removed; the USTB cutoff is removed + 1
beamformers = {'CF'};           % {'DAS'}, {'CF'} or {'DAS','CF'}
use_lag1    = true;
tgc_sigma   = 9;
min_length  = 20;               % as in ULMShare; the default here is 15
n_particles = 300;               % number of particles in the ULM (p.number_of_particles)
% ------------------------------------------------------------------------

%% Fixed setup (same as the beamforming script)
p = ulm_pipeline_parameters();
p.framerate           = 1000;                   % compounded frame rate (Hz)
p.receive_window      = uff.window.hanning;
p.batch_size          = 10;
p.beamformers         = beamformers;
p.keep_b_data         = false;
p.use_lag1            = use_lag1;
p.normalization_sigma = tgc_sigma;
p.min_length          = min_length;
p.number_of_particles = n_particles;            % change the field name if yours differs
fprintf(['Fixed ULM parameters: use_lag1 = %d, lag1_window = %d, normalization_sigma = %g, ' ...
         'min_length = %g, number_of_particles = %d\n'], ...
    p.use_lag1, p.lag1_window, p.normalization_sigma, p.min_length, p.number_of_particles);

scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';

data_dir_res = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');   % results: this computer
% data_dir     = fullfile('/Volumes', 'Passport', 'data');              % raw data: external drive
data_dir     = data_dir_res;
acquisition  = 'mouse_16_acquisition_1';
assert(isfolder(data_dir), 'Data folder not found - is the drive connected?')

% Tag for the CSV file names: which buffers, cutoffs and number of particles
run_tag = sprintf('buf%s_rm%s_np%d', strjoin(string(buffers), '-'), ...
    strjoin(string(removed_set), '-'), n_particles);

%% Run
rows = {};                                       % collected statistics
for b = 1:numel(buffers)
    buf = buffers(b);
    track_dir = fullfile(data_dir_res, 'results', acquisition, sprintf('buffer_%03d', buf), 'ulm_tracks');
    if ~exist(track_dir, 'dir'), mkdir(track_dir); end

    channel_data0 = [];                          % loaded only if some run is missing
    for m = 1:numel(removed_set)
        p.svd_cutoff = removed_set(m) + 1;       % USTB cutoff: removed + 1
        file = fullfile(track_dir, sprintf('tracks_removed%d_%s_lag%d_np%d.mat', ...
            removed_set(m), strjoin(beamformers, '-'), p.use_lag1, n_particles));
        if exist(file, 'file')
            fprintf('Buffer %d, %d removed: loading saved tracks\n', buf, removed_set(m));
            loaded = load(file, 'tracks');  tracks = loaded.tracks;
        else
            if isempty(channel_data0)
                channel_data0 = openhrf_to_uff(fullfile(data_dir, 'OpenH-RF', 'ulmshare', acquisition, ...
                    sprintf('buffer_%03d.hdf5', buf)));
            end
            t0 = tic;
            out = ulm_process_buffer(channel_data0, scan, p);
            tracks = out.tracks;                 % struct with one field per beamformer
            save(file, 'tracks', 'p');
            fprintf('Buffer %d, %d removed: done in %.0f s\n', buf, removed_set(m), toc(t0));
        end
        for k = 1:numel(beamformers)
            rows(end+1, :) = [{buf, removed_set(m), n_particles, beamformers{k}}, ...
                track_stats(tracks.(beamformers{k}))]; %#ok<AGROW>
        end
    end
end

%% Table of everything that was run (loaded or computed)
T = cell2table(rows, 'VariableNames', {'buffer', 'removed', 'n_particles', 'beamformer', ...
    'n_tracks', 'n_detections', 'mean_len', 'median_len', 'max_len'});
disp(T);
writetable(T, fullfile(data_dir_res, 'results', acquisition, ...
    sprintf('ulm_track_stats_%s_%s.csv', strjoin(beamformers, '-'), run_tag)));

%% Analysis settings
cutoffs     = removed_set;       % singular values removed (saved tracks must exist)
bufs        = buffers;
fr          = 1000;              % frame rate (Hz)
roi_x       = [-3 3];            % interior region (mm)
roi_z       = [4.5 8.5];
minlen = 20;
show_cutoff = 10;                 % cutoff for the track maps
base = fullfile(data_dir_res, 'results', acquisition);
bf = 'DAS';                       % beamformer to analyse (must be in beamformers)

%% 1. Table: counts, interior counts, length and speed of the interior tracks
rows2 = {};
for b = 1:numel(bufs)
    for c = 1:numel(cutoffs)
        K = load_tracks(base, bufs(b), cutoffs(c), fr, bf, use_lag1, n_particles);
        long   = K.n > minlen;
        inside = K.mx >= roi_x(1) & K.mx <= roi_x(2) & K.mz >= roi_z(1) & K.mz <= roi_z(2);
        sel    = long & inside;
        rows2(end+1, :) = {bufs(b), cutoffs(c), n_particles, numel(K.n), sum(long), sum(sel), ...
            mean(K.n(sel)), mean(K.spd(sel))}; %#ok<SAGROW>
    end
end
R = cell2table(rows2, 'VariableNames', {'buffer', 'removed', 'n_particles', 'n_all', 'n_long', ...
    'n_interior', 'mean_len_interior', 'speed_interior_mm_s'});
disp(R)
writetable(R, fullfile(base, sprintf('ulm_track_analysis_%s_%s.csv', bf, run_tag)));

%% 2. Interior tracks and their length versus cutoff, one line per buffer
figure('Color', 'w', 'Position', [50 50 900 380]); tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on
for b = 1:numel(bufs)
    s = R.buffer == bufs(b);
    plot(R.removed(s), R.n_interior(s), 'o-', 'DisplayName', sprintf('buffer %d', bufs(b)));
end
grid on; xlabel('Singular values removed'); ylabel('Interior tracks'); title('Interior tracks (long)'); legend show
nexttile; hold on
for b = 1:numel(bufs)
    s = R.buffer == bufs(b);
    plot(R.removed(s), R.mean_len_interior(s), 'o-', 'DisplayName', sprintf('buffer %d', bufs(b)));
end
grid on; xlabel('Singular values removed'); ylabel('Mean detections per track'); title('Interior track length'); legend show

%% 3. Track maps: long tracks, interior ones in colour, others grey
figure('Color', 'w', 'Position', [50 50 1400 450]); tiledlayout(1, numel(bufs), 'TileSpacing', 'compact');
for b = 1:numel(bufs)
    K = load_tracks(base, bufs(b), show_cutoff, fr, bf, use_lag1, n_particles);
    long   = K.n > minlen;
    inside = K.mx >= roi_x(1) & K.mx <= roi_x(2) & K.mz >= roi_z(1) & K.mz <= roi_z(2);
    nexttile; hold on
    for k = find(long(:).' & ~inside(:).')                % outside the box: grey
        t = K.T{k};  plot(t(:,2)*1e3, t(:,1)*1e3, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
    end
    for k = find(long(:).' & inside(:).')                 % inside the box: colour
        t = K.T{k};  plot(t(:,2)*1e3, t(:,1)*1e3, '-', 'LineWidth', 1);
    end
    rectangle('Position', [roi_x(1) roi_z(1) diff(roi_x) diff(roi_z)], 'EdgeColor', 'k', 'LineStyle', '--');
    set(gca, 'YDir', 'reverse'); axis image; xlim([-5 5]); ylim([2.5 10]);
    xlabel('x (mm)'); ylabel('z (mm)');
    title(sprintf('buffer %d, %d removed: %d interior', bufs(b), show_cutoff, sum(long & inside)));
end

%% ---------------------------------------------------------------------
% Local functions: keep these at the END of the file
function r = track_stats(tracks)
% tracks: cell array, each [z x vz vx t]; n = detections per track from the time column
tracks = tracks(cellfun(@(x) size(x,2) >= 5 && size(x,1) > 1, tracks));   % drop dummy tracks
if isempty(tracks)
    r = {0, 0, NaN, NaN, NaN};
    return
end
n = cellfun(@(t) round(double(t(end,5) - t(1,5)) * 1000) + 1, tracks);   % 1000 = frame rate
r = {numel(n), sum(n), mean(n), median(n), max(n)};
end

function K = load_tracks(base, buf, removed, fr, bf, use_lag1, np)
% Loads saved tracks for one beamformer (bf = 'DAS' or 'CF') and returns, per track:
% n = detections, mx/mz = mean position (mm), spd = mean speed (mm/s).
% Dummy tracks (no tracks found) are dropped.
S = load(fullfile(base, sprintf('buffer_%03d', buf), 'ulm_tracks', ...
    sprintf('tracks_removed%d_%s_lag%d_np%d.mat', removed, bf, use_lag1, np)));
T = S.tracks.(bf);
T = T(cellfun(@(x) size(x, 2) >= 5 && size(x, 1) > 1, T));
K.T   = T(:);
K.n   = cellfun(@(t) round(double(t(end,5) - t(1,5)) * fr) + 1, K.T);
K.mx  = cellfun(@(t) mean(double(t(:,2))) * 1e3, K.T);
K.mz  = cellfun(@(t) mean(double(t(:,1))) * 1e3, K.T);
K.spd = cellfun(@(t) mean(hypot(double(t(:,3)), double(t(:,4)))) * 1e3, K.T);
end