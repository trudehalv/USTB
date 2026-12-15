%% Residual power after SVD for each buffer (all channel data, same as preprocess.svd_filter)
% svd_filter reshapes ALL non-temporal dimensions (samples, channels, waves) into one column per
% frame (X), and works with the Gram matrix X'*X. Its eigenvalues are the squared singular values.
% We build X'*X one wave at a time (identical result, much less memory) and keep the eigenvalues.
% Results are cached per buffer, so adding buffers later only processes the new ones.
clear all; close all;


%% PALA
data_dir_res = fullfile(ustb_path(), 'data');
data_dir = fullfile(data_dir_res, 'PALA', 'raw', 'RF');
out_dir = fullfile(data_dir_res, 'PALA_results');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
cache = fullfile(out_dir, 'svd_eigenvalues_full_PALA.mat');
s = thesis_style();
f = dir(fullfile(data_dir, 'RF_*.hdf5'));
bufs = sort(cellfun(@(n) sscanf(n, 'RF_%d.hdf5'), {f.name}));

% Device setup, same as in the conversion script
P = load(fullfile(data_dir_res, 'PALA', 'raw', 'param.mat'));
angles = P.param.Angles;
TX = struct('waveform', {}, 'Origin', {}, 'Steer', {}, 'Apod', {}, 'Delay', {});
for tx_i = 1:P.param.numRcv
    z_pos = -60;
    x_pos = z_pos*tan(angles(tx_i));
    TX(1,tx_i) = struct('waveform', 1, ...
        'Origin', [x_pos,0,z_pos], ...
        'Steer', [angles(tx_i),0], ...
        'Apod', ones(1,P.Trans.numelements)', ...
        'Delay', zeros(1,P.Trans.numelements)');
end
device = verasonics();
device.Trans = P.Trans;
device.TW = P.transmit_waveform;
device.TX = TX;
device.angles = angles;
device.Receive = P.receive;
P.param.speedOfSound = P.param.SpeedOfSound;
device.Resource = struct('Parameters', P.param, ...
    'RcvBuffer', struct('numFrames', P.param.BlocSize));


%% 3. Calculate the eigenvalues of X'X per buffer (sigma^2)
% Load cache file
if exist(cache, 'file')
    load(cache, 'EV'); 
else 
    EV = struct('buffer', {}, 'ev', {});
end

for b = bufs
    if any([EV.buffer] == b), continue, end
       file = fullfile(data_dir, sprintf('RF_%03d.hdf5', b));
    if ~exist(file, 'file'), fprintf('Buffer %d: file not found, skipped\n', b); continue, end

    t0 = tic;

    % Same steps as the PALA conversion: read, sort with Verasonics module, RF -> IQ
    device.RcvData = {h5read(file, '/rf/rf')};
    ch_data = device.create_cpw_channeldata_RatBrain();
    RF = single(ch_data.data);
    clear ch_data
    IQ = RF(1:2:end-1,:,:,:) - 1j * RF(2:2:end,:,:,:);
    clear RF
    n_frames = size(IQ, 4);

    % Casorati matrix: one column per frame
    X = reshape(IQ, [], n_frames);
    clear IQ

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
bufs_sel = [1 25 50 75 100 125];  % Buffers to plot
kmax = 20; % Max components removed to plot
k_paper = 4; % PALA paper: 4 components removed
[found, rows] = ismember(bufs_sel, bufs);          % Which row of ev_all each buffer is in
assert(all(found), 'Buffer(s) %s not in the cache', mat2str(bufs_sel(~found)));
ev_sel = ev_all(rows, :);                            % Eigenvalues of selected buffers
k = 0:kmax;
resid = zeros(numel(bufs_sel), numel(k));
for j = 1:numel(k)
    resid(:, j) = sum(ev_sel(:, k(j)+1:end), 2);
end
fig = s.figure();
plot(k, 10*log10(resid ./ sum(ev_sel, 2)).', 'LineWidth', s.line_width); 
xline(k_paper, '--', 'HandleVisibility', 'off');
grid on
title('Residual power');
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
title('Residual power');
xlabel('Components removed'); ylabel('Residual power / total (dB)');
legend('Location', 'east');
xlim([0 kmax]);

%s.save(fig, fullfile(out_dir, 'residual_power_vs_components_removed_visual'));

%% 5. c) Singular values per component, relative to the largest one
kmax_sv = 60;                                    % number of components to show
sv_dB = 10*log10(ev_sel ./ ev_sel(:, 1));         % = 20*log10(sigma_i / sigma_1)

fig = s.figure();
colororder(gca, turbo(numel(bufs_sel)));  hold on
plot(1:kmax_sv, sv_dB(:, 1:kmax_sv).', 'LineWidth', s.line_width);
xline(k_paper + 0.5, '--', 'HandleVisibility', 'off');   % between last removed and first kept
hold off; grid on
xlim([1 kmax_sv]);
title('Singular values');
xlabel('Component number $i$');
ylabel('$\sigma_i / \sigma_1$ (dB)');
legend("buffer " + bufs_sel, 'Location', 'northeast');
s.save(fig, fullfile(out_dir, 'singular_values'));

%% 6. Total and residual power vs. buffer at different cutoffs
k_cut = [ 4 5];                                        % components removed. PALA paper remoces 4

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
title('Residual power vs. buffer');

s.save(fig, fullfile(out_dir, 'total_and_residual_power_vs_buffer_4_5'));


%% Time course of the first components in one buffer
b = 26;                                            % <- a spike buffer (try also 25 for comparison)
device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
ch = device.create_cpw_channeldata_RatBrain();
RF = single(ch.data);  clear ch
X  = reshape(RF(1:2:end-1,:,:,:) - 1j*RF(2:2:end,:,:,:), [], size(RF,4));  clear RF
[V, S] = svd(X'*X);  clear X                       % columns of V = time course of each component

figure; tiledlayout(6, 1, 'TileSpacing', 'tight');
idx = 3:14;                                          % components to show
figure; tiledlayout(numel(idx)/2, 2, 'TileSpacing', 'tight');
for i = idx
    nexttile; plot(real(V(:, i))); ylabel(sprintf('%d', i)); grid on
end
sgtitle(sprintf('Temporal singular vectors, buffer %d', b));
%% Find peaks
c = 1;
%y = P_res_rel_dB(:, c);
y = P_res_abs_dB(:, c);
is_pk = islocalmax(y, 'MinProminence', 1.5, 'MinSeparation', 6);
locs = bufs(is_pk);  pks = y(is_pk);
disp(locs);

%% Difference between peaks
d = diff(locs);
for i = 1:numel(d)
    fprintf('Peak %d -> %d: buffer %d -> %d = %d buffers\n', ...
        i, i+1, locs(i), locs(i+1), d(i));
end
fprintf('Mean spacing: %.1f buffers -> %.2f s per buffer (if boluses are 30 s apart)\n', ...
    mean(d), 30 / mean(d));
%% Corrupted frame?
%% Inspect the odd frame in one buffer
b = 26;  f0 = 656;                                     % buffer and suspected frame
device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
ch = device.create_cpw_channeldata_RatBrain();
RF = single(ch.data);  clear ch                        % samples x channels x angles x frames

% 1) Power per frame and per angle around f0
P_fa = squeeze(sum(sum(RF.^2, 1), 2));                 % angles x frames
fr   = f0-5:f0+5;
disp(array2table([fr(:) 10*log10(P_fa(:, fr).' ./ median(P_fa, 2).')], ...
    'VariableNames', ['frame', "angle_" + (1:size(RF,3))]))

% 2) Correlation between neighbouring frames (1 = identical)
Xr  = reshape(RF, [], size(RF, 4));
ncc = arrayfun(@(i) abs(Xr(:,i)' * Xr(:,i+1)) / (norm(Xr(:,i)) * norm(Xr(:,i+1))), 1:size(Xr,2)-1);
figure; plot(1:numel(ncc), ncc); grid on
xlabel('Frame i'); ylabel('Correlation frame i \rightarrow i+1'); title(sprintf('Buffer %d', b));

% 3) Frames around f0 on a shared dB scale, plus frame-to-frame differences
fr  = f0-1:f0+1;
env = @(x) 20*log10(abs(hilbert(double(x))) + eps);       % envelope in dB (per channel)
A   = RF(:, :, 3, fr);                                     % angle 3 = 0 deg
ref = max(env(A(:)));
figure; tiledlayout(2, 3, 'TileSpacing', 'compact');
for i = 1:3
    nexttile; imagesc(env(A(:,:,1,i)) - ref); caxis([-60 0]); colormap gray
    title(sprintf('Frame %d', fr(i))); xlabel('Channel'); ylabel('Sample');
end
for i = 1:2
    nexttile; imagesc(env(A(:,:,1,i+1) - A(:,:,1,i)) - ref); caxis([-60 0]);
    title(sprintf('Frame %d - %d', fr(i+1), fr(i)));
end
fprintf('Min / max per frame:\n'); disp([fr; squeeze(min(A, [], [1 2])).'; squeeze(max(A, [], [1 2])).'])

%% B-mode of frames around the odd frame: raw, k = 4, k = 5
b = 26;  fr = 655:658;
device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
ch = device.create_cpw_channeldata_RatBrain();
RF = single(ch.data);
ch.data = RF(1:2:end-1,:,:,:) - 1j * RF(2:2:end,:,:,:);  clear RF       % same as the conversion script
ch.sampling_frequency   = ch.sampling_frequency / 2;
ch.modulation_frequency = ch.sampling_frequency;
sz = size(ch.data);
X  = reshape(ch.data, [], sz(4));
[V, ~] = svd(X'*X);

% Scan from PixelData, as in the conversion script
PD = P.PixelData;
scan = uff.linear_scan();
scan.x_axis = (PD.Origin(1) + (0:PD.Size(2)-1).' * PD.PDelta(1)) * ch.lambda;
scan.z_axis = (PD.Origin(3) + (0:PD.Size(1)-1).' * PD.PDelta(3)) * ch.lambda;

versions = {'raw', 0; 'k = 4', 4; 'k = 5', 5};
figure; tl = tiledlayout(size(versions,1), numel(fr), 'TileSpacing', 'tight');
for v = 1:size(versions, 1)
    k  = versions{v, 2};
    Xs = X(:, fr);
    if k > 0, Xs = Xs - X * (V(:, 1:k) * V(fr, 1:k)'); end     % remove first k components
    ch_sub = uff.channel_data(ch);
    ch_sub.data = reshape(Xs, [sz(1:3) numel(fr)]);

    das = midprocess.das();                                     % new object each time
    das.channel_data = ch_sub;  das.scan = scan;
    das.dimension = dimension.both();
    das.receive_apodization.window   = uff.window.hanning;
    das.receive_apodization.f_number = 1.4;
    bd  = das.go();
    img = abs(reshape(bd.data, numel(scan.z_axis), numel(scan.x_axis), numel(fr)));
    ref = max(img(:));                                          % shared scale within each row
    for i = 1:numel(fr)
        nexttile; imagesc(scan.x_axis*1e3, scan.z_axis*1e3, 20*log10(img(:,:,i)/ref));
        caxis([-40 0]); colormap gray; axis image
        title(sprintf('%s, frame %d', versions{v,1}, fr(i)));
    end
end
%% Is component 5 a single-frame artifact in the spike buffers?%% Find corrupted frames in all buffers
bad_frames = cell(numel(bufs), 1);
for ib = 1:numel(bufs)
    b = bufs(ib);
    device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
    ch = device.create_cpw_channeldata_RatBrain();
    RF = single(ch.data);
    clear ch
    X = reshape(RF(1:2:end-1,:,:,:) - 1j*RF(2:2:end,:,:,:), [], size(RF, 4));
    clear RF

    d   = vecnorm(diff(X, 1, 2));
    d_n = d / median(d);
    bad = find(d_n(1:end-1) > 5 & d_n(2:end) > 5) + 1;
    bad_frames{ib} = bad;
    fprintf('Buffer %3d: suspicious frames: %s\n', b, mat2str(bad));
    clear X
end

n_bad = cellfun(@numel, bad_frames);
fprintf('\n%d of %d buffers have at least one suspicious frame (%d frames in total)\n', ...
    nnz(n_bad), numel(bufs), sum(n_bad));

%% Component 5 and 6 in the new buffers
for b = [17 64 93]
    device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
    ch = device.create_cpw_channeldata_RatBrain();
    RF = single(ch.data);  clear ch
    X  = reshape(RF(1:2:end-1,:,:,:) - 1j*RF(2:2:end,:,:,:), [], size(RF,4));  clear RF
    [V, ~] = svd(X'*X);  clear X
    for c = 4:7
        [w, f] = max(abs(V(:, c)).^2);
        fprintf('Buffer %3d, component %d: %3.0f %% in frame %d\n', b, c, 100*w, f);
    end
end

%% Power per frame inside one block
b = 33;                                              % <- the block you want
device.RcvData = {h5read(fullfile(data_dir, sprintf('RF_%03d.hdf5', b)), '/rf/rf')};
ch = device.create_cpw_channeldata_RatBrain();
RF = single(ch.data);  clear ch
X  = reshape(RF(1:2:end-1,:,:,:) - 1j*RF(2:2:end,:,:,:), [], size(RF, 4));  clear RF
p  = sum(abs(X).^2, 1);  clear X                     % power of each frame

figure;
plot((0:numel(p)-1)/1000, 10*log10(p / mean(p)), 'LineWidth', 1); grid on
xlabel('Time within block (s)'); ylabel('Frame power / block mean (dB)');
title(sprintf('Frame power, block %d', b));
