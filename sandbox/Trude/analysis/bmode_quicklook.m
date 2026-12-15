%% Quick look at B-mode images of ULMShare buffers for one or more SVD cutoffs
% For each buffer: load it, SVD-filter it (always on all 400 frames, as the pipeline),
% beamform the chosen frames and show one frame as a grid:
%   columns = SVD cutoffs, rows = image types. One figure per buffer.
% Nothing is saved except (optionally) the figures and videos.
%
% Row types:
%   'bmode'    chosen beamformer on the SVD-filtered data (what remains)
%   'removed'  DAS of what the SVD removed (raw - filtered); empty for 0 removed
%   'lag1'     lag-1 autocorrelation, sqrt(|R1|), as ulm_process_buffer
%   'lag1tgc'  lag-1, then TGC (divided by its smoothed RMS over time), the ULM input
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% ---- Choose here -------------------------------------------------------
% buffers       = [0 10 20 23 50 100 300 399];                    % one figure per buffer
buffers = [50];
removed_list  = [0 5 19];                          % singular values removed, one column each
beamformer    = 'DAS';                             % 'DAS' or 'CF'
modes         = {'bmode', 'removed', 'lag1', 'lag1tgc'};   % rows, top to bottom
frames        = 1:70;                              % frames to beamform (fewer = faster)
frame_to_show = 35;                                % index within 'frames'
same_scale    = true;                              % true: one 0 dB reference per row across ALL buffers
make_video    = false;                             % true: also an MP4 per buffer
save_figure   = false;                             % true: save a PNG per buffer
dr_of = struct('bmode', 50, 'removed', 60, 'lag1', 50, 'lag1tgc', 40);   % dynamic range (dB)

acquisition = 'mouse_16_acquisition_1';
if ispc, drive_root = 'E:\'; else, drive_root = fullfile('/Volumes', 'Passport'); end
%fig_dir = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data', 'figures', acquisition);
fig_dir = fullfile(drive_root, 'figures', aquisition );
% ------------------------------------------------------------------------

%% Setup (as the ULMShare pipeline script)
p = ulm_pipeline_parameters();
p.receive_window = uff.window.hanning;
p.batch_size = 10;

scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';
Nz = numel(scan.z_axis);  Nx = numel(scan.x_axis);
x = scan.x_axis * 1e3;    z = scan.z_axis * 1e3;
win = hann(p.lag1_window);  win = reshape(win ./ sum(win), 1, 1, []);
nR = numel(modes);  nC = numel(removed_list);
BF = upper(beamformer);
label_of = struct('bmode', BF, 'removed', 'DAS removed', 'lag1', ['Lag-1 (' BF ')'], ...
                  'lag1tgc', ['Lag-1 + TGC (' BF ')']);
dB = @(Y, ref_val) 20 * log10(double(Y) / ref_val + eps);

%% Compute every panel for every buffer: E{b}{row, column} is [Nz x Nx x frames]
E = cell(numel(buffers), 1);
for ib = 1:numel(buffers)
    buf = buffers(ib);
    data_file = fullfile(drive_root, 'data', 'OpenH-RF', 'ulmshare', acquisition, sprintf('buffer_%03d.hdf5', buf));
    if ~isfile(data_file), warning('Not found, skipping: %s', data_file); continue, end
    cd0 = openhrf_to_uff(data_file);
    E{ib} = compute_panels(cd0, scan, p, frames, beamformer, removed_list, modes, win, Nz, Nx);
    clear cd0
end

% 0 dB reference per row: shared across the columns, and across buffers if same_scale
ref = cell(numel(buffers), 1);
for ib = 1:numel(buffers)
    if isempty(E{ib}), continue, end
    ref{ib} = row_max(E{ib});
end
if same_scale
    all_ref = max(cat(2, ref{:}), [], 2);
    ref(~cellfun(@isempty, ref)) = {all_ref};
end

%% One figure per buffer
for ib = 1:numel(buffers)
    if isempty(E{ib}), continue, end
    buf = buffers(ib);  Eb = E{ib};
    nF = min(cellfun(@(a) size(a, 3), Eb(:)));               % lag-1 has one frame less
    fs = min(frame_to_show, nF);

    fig = figure('Color', 'w', 'Position', [20 20 300*nC + 120 260*nR + 100]);
    tl  = tiledlayout(nR, nC, 'TileSpacing', 'compact');
    im  = gobjects(nR, nC);
    for r = 1:nR
        for m = 1:nC
            ax = nexttile;
            im(r, m) = imagesc(ax, x, z, dB(Eb{r, m}(:, :, fs), ref{ib}(r)));
            axis(ax, 'image'); colormap(ax, gray); caxis(ax, [-dr_of.(modes{r}) 0]);
            if r == 1, title(ax, sprintf('%d removed', removed_list(m))); end
            if m == 1, ylabel(ax, label_of.(modes{r})); else, ax.YTickLabel = []; end
            if r < nR, ax.XTickLabel = []; end
        end
    end
    xlabel(tl, 'Lateral position (mm)');
    title(tl, sprintf('Mouse 16, buffer %d, frame %d', buf, frames(fs)));

    base = fullfile(fig_dir, sprintf('quicklook_buf%03d_%s_removed_%s_frame%03d', buf, lower(BF), ...
        strjoin(string(removed_list), '-'), frames(fs)));
    if save_figure || make_video, if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end, end
    if save_figure
        exportgraphics(fig, [base '.png'], 'Resolution', 200);
        fprintf('Saved %s.png\n', base);
    end
    if make_video
        vw = VideoWriter([base '.mp4'], 'MPEG-4');  vw.FrameRate = 10;  open(vw);
        for kk = 1:nF
            for r = 1:nR
                for m = 1:nC
                    im(r, m).CData = dB(Eb{r, m}(:, :, kk), ref{ib}(r));
                end
            end
            title(tl, sprintf('Mouse 16, buffer %d, frame %d', buf, frames(kk)));
            drawnow;  writeVideo(vw, getframe(fig));
        end
        close(vw);  fprintf('Saved %s.mp4\n', base);
    end
end

%% ---------------------------------------------------------------------
function E = compute_panels(cd0, scan, p, frames, beamformer, removed_list, modes, win, Nz, Nx)
% All panels for one buffer: E{row, column}
E = cell(numel(modes), numel(removed_list));
for m = 1:numel(removed_list)
    k = removed_list(m);
    fprintf('  removed %d: SVD and beamforming...\n', k);
    if k > 0
        f = preprocess.svd_filter();  f.input = cd0;  f.cutoff = k + 1;   % USTB cutoff = removed + 1
        cd_f = f.go();
    else
        cd_f = cd0;
    end
    B = beamform_frames(cd_f, scan, p, frames, beamformer, Nz, Nx);
    R = [];
    if any(strcmp(modes, 'removed')) && k > 0
        cd_r = uff.channel_data(cd0);
        cd_r.data = cd0.data - cd_f.data;                                 % what the SVD removed
        R = beamform_frames(cd_r, scan, p, frames, 'DAS', Nz, Nx);
    end
    for r = 1:numel(modes)
        switch modes{r}
            case 'bmode',   E{r, m} = single(abs(B));
            case 'removed', if isempty(R), E{r, m} = zeros(Nz, Nx, numel(frames), 'single');
                            else,          E{r, m} = single(abs(R)); end
            case 'lag1',    E{r, m} = single(lag1_env(B, win));
            case 'lag1tgc', E{r, m} = single(tgc(lag1_env(B, win), p.normalization_sigma));
            otherwise,      error('Unknown mode "%s"', modes{r});
        end
    end
end
end

function ref = row_max(E)
% Brightest value per row (over all columns and frames); 1 for an all-zero row
ref = zeros(size(E, 1), 1);
for r = 1:size(E, 1)
    ref(r) = max(cellfun(@(a) max(a, [], 'all'), E(r, :)));
    if ref(r) <= 0, ref(r) = 1; end
end
end

function iq = beamform_frames(cd, scan, p, frames, beamformer, Nz, Nx)
% DAS on transmit in batches, then CF or coherent compounding on receive.
% New process objects for every batch, so USTB cannot reuse a previous batch's result.
iq = complex(zeros(Nz, Nx, numel(frames), 'single'));
for first = 1:p.batch_size:numel(frames)
    idx = first:min(first + p.batch_size - 1, numel(frames));

    das = midprocess.das();
    das.scan = scan;
    das.dimension = dimension.transmit;
    das.code = p.code;
    das.receive_apodization.window = p.receive_window;
    das.receive_apodization.f_number = p.f_number;
    batch = uff.channel_data(cd);
    batch.data = cd.data(:, :, :, frames(idx));
    das.channel_data = batch;
    b_tx = das.go();

    if strcmpi(beamformer, 'CF'), rx = postprocess.coherence_factor();
    else,                         rx = postprocess.coherent_compounding(); end
    rx.dimension = dimension.receive;
    rx.input = b_tx;
    b = rx.go();
    iq(:, :, idx) = reshape(b.data, Nz, Nx, []);
end
end

function env = lag1_env(data, win)
% Lag-1 autocorrelation over time, as ulm_process_buffer (one frame shorter)
env = sqrt(abs(convn(data(:, :, 1:end-1) .* conj(data(:, :, 2:end)), win, 'same')));
end

function env = tgc(env, sigma)
% Divide each pixel by its RMS over time, smoothed by a Gaussian (0 disables)
if sigma > 0
    env = env ./ imgaussfilt(sqrt(mean(env.^2, 3)), sigma);
end
end
