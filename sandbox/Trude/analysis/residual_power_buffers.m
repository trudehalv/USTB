%% Residual power after SVD for each buffer (all channel data, same as preprocess.svd_filter)
% svd_filter reshapes ALL non-temporal dimensions (samples, channels, waves) into one column per
% frame (X), and works with the Gram matrix X'*X. Its eigenvalues are the squared singular values.
% We build X'*X one wave at a time (identical result, much less memory) and keep the eigenvalues.
% Results are cached per buffer, so adding buffers later only processes the new ones.
clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% 1. Define paths and out-files
data_dir_res   = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');
data_dir = fullfile('/Volumes', 'Passport', 'data', 'OpenH-RF', 'ulmshare', 'mouse_16_acquisition_2');

out_dir  = fullfile(data_dir_res, 'results', 'mouse_16_acquisition_2');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
cache = fullfile(out_dir, 'svd_eigenvalues_full.mat');

% Set thesis style for plotting
s = thesis_style();

%% 2. Find all buffers in acquisition
f = dir(fullfile(data_dir, 'buffer_*.hdf5'));
bufs = sort(cellfun(@(n) sscanf(n, 'buffer_%d.hdf5'), {f.name}));
%bufs_wanted = bufs; 
%kmax     = 60;               % largest k in the residual-versus-k plot


%% 3. Calculate the eigenvalues of X'X per buffer (sigma^2)
% Load cache file
if exist(cache, 'file')
    load(cache, 'EV'); 
else 
    EV = struct('buffer', {}, 'ev', {});
end

for b = bufs
    if any([EV.buffer] == b), continue, end
    file = fullfile(data_dir, sprintf('buffer_%03d.hdf5', b));
    if ~exist(file, 'file'), fprintf('Buffer %d: file not found, skipped\n', b); continue, end

    t0 = tic;

    ch_data = openhrf_to_uff(file);
    n_frames = size(ch_data.data, 4);

    % Casorati matrix
    X = reshape(ch_data.data, [], n_frames);
    clear ch_data

    [~, S] = svd(X'*X);
    clear X

    ev = diag(S);

    EV(end+1).buffer = b;
    EV(end).ev = ev(:).';
    save(cache, 'EV');
    fprintf('Buffer %d: done in %.0f s\n', b, toc(t0));

end

%% 4. Eigenvalues for all buffers 
EV = EV(ismember([EV.buffer], bufs));                     
[~, order] = sort([EV.buffer]);  
EV = EV(order);
bufs = [EV.buffer];
ev_all = vertcat(EV.ev);                                             % buffers x components


%% 5. a) Residual power versus k (components removed), relative to the each buffer's total power 
bufs_sel = [0 50 100 200 300 399];  % Buffers to plot
kmax = 60; % Max components removed to plot

[found, rows] = ismember(bufs_sel, bufs);          % Which row of ev_all each buffer is in
assert(all(found), 'Buffer(s) %s not in the cache', mat2str(bufs_plot(~found)));
ev_sel = ev_all(rows, :);                            % Eigenvalues of selected buffers

k = 0:kmax;
resid = zeros(numel(bufs_sel), numel(k));
for j = 1:numel(k)
    resid(:, j) = sum(ev_sel(:, k(j)+1:end), 2);
end


fig = s.figure();
plot(k, 10*log10(resid ./ sum(ev_sel, 2)).', 'LineWidth', s.line_width); 
grid on
title('Residual power after SVD');
xlabel('Components removed'); ylabel('Residual power / total power (dB)');
legend("buffer " + bufs_sel);
s.save(fig, fullfile(out_dir, 'residual_power_vs_components_removed'));

%% 5. b) Residual power versus k (components removed), relative to the each buffer's total power with easier to visualise plotting
resid_dB = 10*log10(resid ./ sum(ev_sel, 2));    % buffers x k, dB re. each buffer's total

nb      = numel(bufs_sel);
cmap    = turbo(nb);                              % early = blue, late = red
styles  = {'-', '--', ':', '-.'};
markers = {'o', 's', '^', 'd', 'v', 'x', '+'};


fig = s.figure();
hold on
for b = 1:nb
    plot(k, resid_dB(b, :), ...
        'Color',         cmap(b, :), ...
        'LineWidth',     1.2, ...
        'LineStyle',     styles{mod(b-1, numel(styles)) + 1}, ...
        'Marker',        markers{mod(b-1, numel(markers)) + 1}, ...
        'MarkerIndices', 1 + mod(b, 5) : 10 : numel(k), ...
        'DisplayName',   sprintf('buffer %d', bufs_sel(b)));
end
hold off; 
grid on; 
box on;
title('Residual power after SVD');
xlabel('Components removed'); ylabel('Residual power / total (dB)');
legend('Location', 'east');
xlim([0 kmax]);

s.save(fig, fullfile(out_dir, 'residual_power_vs_components_removed_visual'));

%% 6. Total and residual power vs. buffer at different cutoffs
k_cut = [6 10 19 25 ];                                        % components removed

P_tot = sum(ev_all, 2);                                   % total power per buffer
P_mean = mean(P_tot);            % fixed reference: mean total power over all buffers

P_res = zeros(numel(bufs), numel(k_cut));            % Residual power per buffer, one column per cutoff
for c = 1:numel(k_cut)
    P_res(:, c) = sum(ev_all(:, k_cut(c)+1:end), 2);
end

P_tot_dB = 10*log10(P_tot / P_mean); % Total power, each buffer scaled to mean power of all buffers
P_res_rel_dB = 10*log10(P_res ./ P_tot); % Residual power, each buffer scaled to its own total power
P_res_abs_dB = 10*log10(P_res / P_mean); %  Residual power, each buffer scaled to mean power of all buffers

%% 6. a) Residual power vs. buffer for different cutoffs, relative to each buffers own total power
fig = s.figure();
plot(bufs, P_res_rel_dB, 'LineWidth', 1.0); 
grid on
xlabel('Buffer'); 
ylabel('Residual power / own total power (dB)');
legend("k = " + k_cut, 'Location', 'best');
title('Residual power');

%s.save(fig, fullfile(out_dir, 'residual_power_vs_buffer'));    
%% 6. b) Total and residual power vs. buffer at different cutoff, relative to mean power off all buffers 
% If using time insted of buffer number
frames_per_buffer = 400;
frame_rate        = 1000;                                   % frames per second
t_buf = bufs * frames_per_buffer / frame_rate;              % start time of each buffer (s)

fig = s.figure(12);
tl  = tiledlayout(3, 1, 'TileSpacing', 'compact');

ax1 = nexttile;                                  
plot(bufs, P_tot_dB, 'k-', 'LineWidth', s.line_width);
%plot(t_buf, P_tot_dB, 'k-', 'LineWidth', s.line_width); % Time
grid on; ax1.XTickLabel = [];
ylabel('Total');

ax2 = nexttile([2 1]);                           
plot(bufs, P_res_abs_dB, 'LineWidth', s.line_width);
%plot(t_buf, P_res_abs_dB, 'LineWidth', s.line_width);

grid on
ylabel('Residual');
legend("$k = " + k_cut + "$", 'Location', 'northeast');
linkaxes([ax1 ax2], 'x');

xlabel(tl, 'Buffer', 'Interpreter', 'latex');
%xlabel(tl, 'Time (s)', 'Interpreter', 'latex');
ylabel(tl, 'Power / mean total power (dB)', 'Interpreter', 'latex');

%s.save(fig, fullfile(out_dir, 'total_and_residual_power_vs_buffer'));

%% 7. Knee position per buffer, for several flatness limits
slope_lims = [1.0 0.5 0.3 0.2 0.1];             % dB per component: from lenient to strict
kmax_knee  = 60;

stats = zeros(numel(slope_lims), 3);            % median, 95th percentile, max
for s_i = 1:numel(slope_lims)
    k_knee = zeros(numel(bufs), 1);
    for b = 1:numel(bufs)
        res_dB = 10*log10(flip(cumsum(flip(ev_all(b, :)))) / P_tot(b));
        drop   = -diff(res_dB(1:kmax_knee+1));
        j = find(drop < slope_lims(s_i), 1);
        if isempty(j), j = kmax_knee + 1; end   % never flat within kmax_knee
        k_knee(b) = j - 1;
    end
    stats(s_i, :) = [median(k_knee), round(prctile(k_knee, 95)), max(k_knee)];
end

T_knee = array2table([slope_lims(:) stats], ...
    'VariableNames', {'slope_lim_dB', 'median_k', 'p95_k', 'max_k'});
disp(T_knee)
%% 7. Knee position per buffer, for several flatness limits
slope_lims = [1.0 0.5 0.3 0.2 0.1];             % dB per component: from lenient to strict
kmax_knee  = 60;

K_knee = zeros(numel(bufs), numel(slope_lims));  % knee per buffer (rows) and threshold (columns)
for s_i = 1:numel(slope_lims)
    for b = 1:numel(bufs)
        res_dB = 10*log10(flip(cumsum(flip(ev_all(b, :)))) / P_tot(b));
        drop   = -diff(res_dB(1:kmax_knee+1));
        j = find(drop < slope_lims(s_i), 1);
        if isempty(j), j = kmax_knee + 1; end   % never flat within kmax_knee
        K_knee(b, s_i) = j - 1;
    end
end

stats  = [median(K_knee); round(prctile(K_knee, 95)); max(K_knee)].';
T_knee = array2table([slope_lims(:) stats], ...
    'VariableNames', {'slope_lim_dB', 'median_k', 'p95_k', 'max_k'});
disp(T_knee)

%% 8. Which buffers need many components (movement?), and is it periodic?
slope_ref = 0.3;                                  % threshold used for the movement analysis
k_knee    = K_knee(:, slope_lims == slope_ref);
k_lim     = 10;                                   % "needs more than this" = suspected movement
t_buf     = bufs * 400 / 1000;                    % buffer start time (s)

bufs_motion = bufs(k_knee > k_lim);
fprintf('%d of %d buffers have knee > %d:\n', numel(bufs_motion), numel(bufs), k_lim);
disp(bufs_motion)
fprintf('Spacing between them (buffers):\n'); disp(diff(bufs_motion))

% Knee position over time, with total power for comparison
fig = s.figure(10);
tl  = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile
stem(t_buf, k_knee, 'filled', 'MarkerSize', 3); hold on
yline(k_lim, '--', 'HandleVisibility', 'off'); hold off
grid on; ylabel('Knee, $k$');
nexttile
plot(t_buf, P_tot_dB, 'k-', 'LineWidth', s.line_width);
grid on; ylabel('Total (dB)');
xlabel(tl, 'Time (s)', 'Interpreter', 'latex');

% Periodicity: spectrum of the knee position over time
kk = k_knee - mean(k_knee);
f  = (0:numel(kk)-1) / (numel(kk) * 0.4);         % Hz, one sample per 0.4 s buffer
A  = abs(fft(kk));
half = 2:floor(numel(kk)/2);
fig2 = s.figure(6);
plot(f(half), A(half), 'LineWidth', s.line_width); grid on
xlabel('Frequency (Hz)'); ylabel('$|$FFT of knee position$|$');
[~, i_pk] = max(A(half));
fprintf('Strongest period: %.2f s (%.3f Hz)\n', 1/f(half(i_pk)), f(half(i_pk)));


%% 10. Are consecutive buffers continuous in time? Frame-to-frame correlation
ncc = @(a, b) abs(a' * b) / (norm(a) * norm(b));    % normalised correlation, 1 = identical
pairs = 0:20;                                        % buffer b -> b+1, before contrast
c_within = zeros(size(pairs));  c_across = zeros(size(pairs));
for i = 1:numel(pairs)
    b  = pairs(i);
    A  = openhrf_to_uff(fullfile(data_dir, sprintf('buffer_%03d.hdf5', b)));
    B  = openhrf_to_uff(fullfile(data_dir, sprintf('buffer_%03d.hdf5', b+1)));
    XA = reshape(A.data, [], size(A.data, 4));  XB = reshape(B.data, [], size(B.data, 4));
    c_within(i) = ncc(double(XA(:, end-1)), double(XA(:, end)));   % frames 399 -> 400 of buffer b
    c_across(i) = ncc(double(XA(:, end)),   double(XB(:, 1)));     % frame 400 of b -> frame 1 of b+1
    clear A B XA XB
end
fprintf('Within buffer: median %.4f   Across boundary: median %.4f\n', median(c_within), median(c_across));