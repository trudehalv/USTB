%% B-mode comparison: choose which cutoffs (columns) and which images (rows)
% Reads saved runs (das.uff, cf.uff, removed_das.uff). Nothing is beamformed here.
%
% Choose one beamformer ('das' or 'cf') at the top; the rows below use that beamformer.
% Available modes (rows, in the order you list them):
%   'bmode'     the chosen beamformer on the SVD-filtered data (what remains)
%   'removed'   DAS of what the SVD removed (always DAS, empty for no SVD)
%   'lag1'      lag-1 autocorrelation of the chosen beamformer, sqrt(|R1|)  (as ulm_process_buffer)
%   'lag1tgc'   lag-1, then TGC: divided by its smoothed RMS over time (pipeline step 5, input to the ULM)
%
% Each panel is normalised to its own 0 dB reference (over all frames of that panel).
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));

%% ---- Choose here -------------------------------------------------------
removed_list  = [19];                         % singular values removed (folder svdN); 0 = nosvd
beamformer    = 'das';                             % 'das' or 'cf': used for bmode, lag1 and lag1tgc
modes         = {'bmode', 'removed', 'lag1', 'lag1tgc'};   % rows, top to bottom
frame_to_show = 35;                                % still image frame (1..69, lag-1 has one frame less)
make_video    = true;                              % true: also write an MP4 of all 69 frames
ref_pct       = 100;                               % 0 dB reference: 100 = maximum, 99.9 = 99.9th percentile

thesis_style  = false;                             % false: plain PNG, true: LaTeX style 16 cm PDF
s.band   = [];                                     % must match the runs you want to read
s.buffer = 23;

% Dynamic range (dB) per mode
dr_of = struct('bmode', 50, 'removed', 60, 'lag1', 50, 'lag1tgc', 40);
% Row labels (the beamformer name is added automatically)
BF = upper(beamformer);
label_of = struct('bmode', BF, 'removed', 'DAS removed', ...
                  'lag1', ['Lag-1 (' BF ')'], 'lag1tgc', ['Lag-1 + TGC (' BF ')']);
play_fps = 10;  frame_rate = 1000;
style.width_cm = 16;  style.font_size = 9;
% ------------------------------------------------------------------------

%% Fixed setup (same as the run script)
p = ulm_pipeline_parameters();
scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';
Nz = numel(scan.z_axis);  Nx = numel(scan.x_axis);
x = scan.x_axis * 1e3;    z = scan.z_axis * 1e3;

data_dir    = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');
acquisition = 'mouse_16_acquisition_1';
results_dir = fullfile(data_dir, 'results', acquisition, sprintf('buffer_%03d', s.buffer));
fig_dir = fullfile(data_dir, 'figures', acquisition, sprintf('buffer_%03d', s.buffer));   % one subfolder per buffer
% results_dir = fullfile(data_dir, 'results', acquisition, sprintf('buffer_%03d_all_frames', s.buffer));
% fig_dir = fullfile(data_dir, 'figures', acquisition, sprintf('buffer_%03d_all_frames', s.buffer));   % one subfolder per buffer
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

if thesis_style
    set(groot, 'defaultAxesFontSize', style.font_size, 'defaultTextFontSize', style.font_size, ...
        'defaultTextInterpreter', 'latex', 'defaultAxesTickLabelInterpreter', 'latex', ...
        'defaultLegendInterpreter', 'latex', 'defaultColorbarTickLabelInterpreter', 'latex');
end

win = hann(p.lag1_window);  win = reshape(win ./ sum(win), 1, 1, []);   % as ulm_process_buffer

%% Load and compute the chosen panels (single precision to save memory)
nC = numel(removed_list);
nR = numel(modes);
row_names = cellfun(@(k) label_of.(k), modes, 'UniformOutput', false);
dr_row    = cellfun(@(k) dr_of.(k),    modes);

E = cell(nR, nC);
for m = 1:nC
    s.svd_cutoff = removed_list(m) + 1;          % USTB cutoff: 1 = no SVD, N+1 = N removed
    rd = fullfile(results_dir, run_name(s));
    fprintf('Reading %s\n', rd);
    for r = 1:nR
        E{r, m} = load_mode(modes{r}, beamformer, rd, removed_list(m), Nz, Nx, win, p.normalization_sigma);
    end
end
nF = min(cellfun(@(a) size(a, 3), E(:)));        % 69 if any lag-1 mode is used, otherwise 70


% 0 dB reference per panel (an all-zero panel gets 1)
ref = ones(nR, nC);
for r = 1:nR
    for m = 1:nC
        if ref_pct >= 100, mx = max(E{r, m}, [], 'all'); else, mx = pick_percentile(E{r, m}, ref_pct); end
        if mx > 0, ref(r, m) = mx; end
    end
end

ref = repmat(max(ref, [], 2), 1, nC);     % shared reference per row: the brightest value among all cutoffs

dB = @(Y, ref_val) min(20 * log10(double(Y) / ref_val + eps), 0);
frame_to_show = min(frame_to_show, nF);

%% Figure (one frame)
if thesis_style
    aspect = (z(end) - z(1)) / (x(end) - x(1));
    height_cm = nR * style.width_cm / nC * aspect + 2.2;
    fig = figure('Units', 'centimeters', 'Position', [2 2 style.width_cm height_cm], 'Color', 'w');
else
    fig = figure('Color', 'w', 'Position', [20 20 300 * nC + 120 270 * nR + 100]);
end
tl = tiledlayout(nR, nC, 'TileSpacing', 'compact');
im = gobjects(nR, nC);
for r = 1:nR
    for m = 1:nC
        ax = nexttile;
        im(r, m) = imagesc(ax, x, z, dB(E{r, m}(:, :, frame_to_show), ref(r, m)));
        axis(ax, 'image'); colormap(ax, gray); clim(ax, [-dr_row(r) 0]);

       
        if r == 1, title(ax, sprintf('SVD: %d removed', removed_list(m))); end
        if m == 1, ylabel(ax, row_names{r}); else, ax.YTickLabel = []; end
        if r < nR, ax.XTickLabel = []; end
    end
end
xlabel(tl, 'Lateral position (mm)');
title(tl, sprintf('Mouse 16, frame %d', frame_to_show));

removed_str = strjoin(string(removed_list), '_');
mode_str    = [beamformer '_' strjoin(modes, '_')];
base = fullfile(fig_dir, sprintf('buffer_%03d_removed_%s_%s_frame%02d', s.buffer, removed_str, mode_str, frame_to_show));
if thesis_style
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'image', 'Resolution', 300);
    fprintf('Saved %s.pdf\n', base);
else
    exportgraphics(fig, [base '.png'], 'Resolution', 200);
    fprintf('Saved %s.png\n', base);
end

%% Video: same layout, all frames
if make_video
    vname = [base(1:end-numel(sprintf('_frame%02d', frame_to_show))) '.mp4'];
    vw = VideoWriter(vname, 'MPEG-4');  vw.FrameRate = play_fps;  vw.Quality = 90;  open(vw);
    sz = [];
    for kk = 1:nF
        for r = 1:nR
            for m = 1:nC
                im(r, m).CData = dB(E{r, m}(:, :, kk), ref(r, m));
            end
        end
        title(tl, sprintf('Mouse 16 - frame %d (t = %.0f ms)', kk, (kk - 1) / frame_rate * 1e3));
        drawnow;
        fr = getframe(fig);
        if isempty(sz), sz = size(fr.cdata); end
        if ~isequal(size(fr.cdata), sz), fr.cdata = imresize(fr.cdata, sz(1:2)); end
        writeVideo(vw, fr);
    end
    close(vw);
    fprintf('Saved %s\n', vname);
end


%% ---------------------------------------------------------------------
function img = load_mode(mode, beamformer, rd, n_removed, Nz, Nx, win, sigma)
% Returns [Nz x Nx x frames] single for one panel
file = [beamformer '.uff'];
switch mode
    case 'bmode'
        img = single(abs(read_b(rd, file, Nz, Nx)));
    case 'removed'
        if n_removed > 0
            img = single(abs(read_b(rd, 'removed_das.uff', Nz, Nx)));
        else                                      % no SVD: nothing removed
            img = zeros(Nz, Nx, size(read_b(rd, file, Nz, Nx), 3), 'single');
        end
    case 'lag1'
        img = single(lag1_env(read_b(rd, file, Nz, Nx), win));
    case 'lag1tgc'
        img = single(tgc(lag1_env(read_b(rd, file, Nz, Nx), win), sigma));
    otherwise
        error('Unknown mode "%s"', mode);
end
end

function data = read_b(rd, file, Nz, Nx)
b = uff.read_object(fullfile(rd, file), '/b_data');
data = reshape(b.data, Nz, Nx, []);
end

function env = lag1_env(data, win)
% Lag-1 autocorrelation over time, same formula as ulm_process_buffer (one frame shorter)
env = sqrt(abs(convn(data(:, :, 1:end-1) .* conj(data(:, :, 2:end)), win, 'same')));
end

function env = tgc(env, sigma)
% Pipeline step 5: divide each pixel by its RMS over time, smoothed by a Gaussian
if sigma > 0
    env = env ./ imgaussfilt(sqrt(mean(env.^2, 3)), sigma);
end
end

function v = pick_percentile(a, pct)
a = sort(a(:));
v = a(max(1, ceil(pct / 100 * numel(a))));
end

function name = run_name(s)
% Folder name from the settings, e.g. svd1_nobp (cutoff 2 = 1 singular value removed)
if s.svd_cutoff <= 1, a = 'nosvd'; else, a = sprintf('svd%d', s.svd_cutoff - 1); end
if isempty(s.band),   b = 'nobp';  else, b = sprintf('bp%g-%g', s.band / 1e6); end
name = [a '_' b];
end

%-----
function v = ref_value(A, frames, pct)
% 0 dB reference: percentile (or maximum) over the chosen frames
if ~isempty(frames), A = A(:, :, frames(frames <= size(A, 3))); end
if pct >= 100, v = max(A, [], 'all'); else, v = pick_percentile(A, pct); end
if ~(v > 0), v = 1; end
end