%% Residual power and total power analysis of ULMShare data

clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff


for remove_tag = [true, false]          % first without the tag, then with it

%% 1. Paths and settings
acquisition = 'mouse_16_acquisition_1';
data_dir = fullfile('/Volumes', 'Passport', 'data', 'OpenH-RF', 'ulmshare', acquisition);
res_dir = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data', 'results', acquisition);
if ~exist(res_dir, 'dir'), mkdir(res_dir); end

%remove_tag = false; % true = zero IQ sample 1 (the time tag)

if remove_tag, tag_str = "notag"; else, tag_str = "tag"; end
cache = fullfile(res_dir, "svd_eigenvalues_" + tag_str + ".mat");   % one cache per version

%% 2. Find all buffer files
files = dir(fullfile(data_dir, '*.hdf5'));
fprintf('Found %d buffer files\n', numel(files));

%% 3. Eigenvalues of X'X per buffer (cached)
if exist(cache, 'file'), load(cache, 'EV'); else, EV = struct('buffer', {}, 'ev', {}); end

bufs = [0, 2:399];                                   % all buffers except 1 (damaged)
for b = bufs
    file = fullfile(data_dir, sprintf('buffer_%03d.hdf5', b));
    if ~isfile(file) || any([EV.buffer] == b), continue, end   % skip missing files and cached buffers

    ch_data = openhrf_to_uff(file);
    if remove_tag, ch_data.data(1, :, :, :) = 0; end           % remove the time tag

    X  = double(reshape(ch_data.data, [], size(ch_data.data, 4)));
    ev = sort(real(eig(X' * X)), 'descend');

    EV(end+1).buffer = b;
    EV(end).ev = ev.';
    save(cache, 'EV');
    fprintf('Buffer %d done\n', b);
end

%% 4. Eigenvalues for all buffers, sorted by buffer number
[~, order] = sort([EV.buffer]);
EV     = EV(order);
bufs   = [EV.buffer];
ev_all = vertcat(EV.ev);  % buffers x components

%% 5. a) Residual power versus components removed, relative to each buffers total power

bufs_sel = [0 50 100 200 300 399];  % Buffers to plot
kmax = 60; % Max components removed to plot

[found, rows] = ismember(bufs_sel, bufs);          % Which row of ev_all each buffer is in
assert(all(found), 'Buffer(s) %s not in the cache', mat2str(bufs_sel(~found)));
ev_sel = ev_all(rows, :);                            % Eigenvalues of selected buffers

k = 0:kmax;
resid = zeros(numel(bufs_sel), numel(k));
for j = 1:numel(k)
    resid(:, j) = sum(ev_sel(:, k(j)+1:end), 2);
end

fig = figure();
plot(k, 10*log10(resid ./ sum(ev_sel, 2)).', 'LineWidth', 1.0); 
xline(19);
grid on
xlabel('Components removed'); ylabel('Residual power / total power (dB)');
legend("buffer " + bufs_sel);
exportgraphics(fig, fullfile(res_dir, 'ULMShare_residual_power_vs_components_removed_' + tag_str + '.png'),'Resolution', 300);

%% 5. b) Singular values per component, relative to the largest one
sv_dB = 10*log10(ev_sel ./ ev_sel(:, 1));         % = 20*log10(sigma_i / sigma_1)

fig = figure();
colororder(gca, turbo(numel(bufs_sel)));  hold on
plot(1:kmax, sv_dB(:, 1:kmax).', 'LineWidth', 1.0);
xline(19.5);
hold off; grid on
xlim([1 kmax]);
xlabel('Component number $i$');
ylabel('$\sigma_i / \sigma_1$ (dB)');
legend("buffer " + bufs_sel, 'Location', 'northeast');
exportgraphics(fig, fullfile(res_dir, 'ULMShare_singular_values_vs_components_' + tag_str + '.png'), 'Resolution', 300);



%% 6. Total and residual power vs. buffer at different cutoffs
k_cut = [6 10 19 25]; % components removed

P_tot = sum(ev_all, 2); % total power per buffer
P_mean = mean(P_tot); % fixed reference: mean total power over all buffers

P_res = zeros(numel(bufs), numel(k_cut)); % Residual power per buffer, one column per cutoff
for c = 1:numel(k_cut)
    P_res(:, c) = sum(ev_all(:, k_cut(c)+1:end), 2);
end

P_tot_dB = 10*log10(P_tot / P_mean); % Total power, each buffer scaled to mean power of all buffers
P_res_rel_dB = 10*log10(P_res ./ P_tot); % Residual power, each buffer scaled to its own total power
P_res_abs_dB = 10*log10(P_res / P_mean); %  Residual power, each buffer scaled to mean power of all buffers

%% 6. a) Residual power vs. buffer for different cutoffs, relative to each buffers own total power
fig = figure;
plot(bufs, P_res_rel_dB, 'LineWidth', 1.0); 
grid on
xlabel('Buffer'); 
ylabel('Residual power / own total power (dB)');
legend("k = " + k_cut, 'Location', 'best');

exportgraphics(fig, fullfile(res_dir, 'ULMShare_residual_power_vs_buffer_' + tag_str + '.png'), 'Resolution',300);    
%% 6. b) Total and residual power vs. buffer at different cutoff, relative to mean power off all buffers 
% If using time insted of buffer number
frames_per_buffer = 400;
frame_rate        = 1000;                                   % frames per second
t_buf = bufs * frames_per_buffer / frame_rate;              % start time of each buffer (s)

fig = figure(12);
tl  = tiledlayout(3, 1, 'TileSpacing', 'compact');

ax1 = nexttile;                                  
plot(bufs, P_tot_dB, 'k-', 'LineWidth', 1.0);
%plot(t_buf, P_tot_dB, 'k-', 'LineWidth', s.line_width); % Time
grid on; ax1.XTickLabel = [];
ylabel('Total');

ax2 = nexttile([2 1]);                           
plot(bufs, P_res_abs_dB, 'LineWidth', 1.0);
%plot(t_buf, P_res_abs_dB, 'LineWidth', s.line_width);

grid on
ylabel('Residual');
legend("$k = " + k_cut + "$", 'Location', 'northeast');
linkaxes([ax1 ax2], 'x');

xlabel(tl, 'Buffer', 'Interpreter', 'latex');
%xlabel(tl, 'Time (s)', 'Interpreter', 'latex');
ylabel(tl, 'Power / mean total power (dB)', 'Interpreter', 'latex');

exportgraphics(fig, fullfile(res_dir, 'ULMShare_total_and_residual_power_vs_buffer_' + tag_str + '.png'), 'Resolution',300);
end
