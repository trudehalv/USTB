%% Residual power and total power analysis of PALA data

clear all; close all;

for remove_tag = [true, false]          % first without the tag, then with it

%% 1. Paths and settings
acquisition = 'PALA_InVivoRatBrain';
data_dir = fullfile(ustb_path(), 'data', 'PALA', 'raw', 'RF');
res_dir = fullfile(ustb_path(), 'data', 'PALA', 'results');
if ~exist(res_dir, 'dir'), mkdir(res_dir); end
ds = '/rf/rf';                                       % dataset name: frames x angles x samples x channels

%remove_tag = true; % true = zero IQ sample 1 (the time tag)

if remove_tag, tag_str = "notag"; else, tag_str = "tag"; end
cache = fullfile(res_dir, "svd_eigenvalues_" + tag_str + ".mat");   % one cache per version

%% 2. Find all buffer files
files = dir(fullfile(data_dir, '*.hdf5'));
fprintf('Found %d buffer files\n', numel(files));

%% 3. Eigenvalues of X'X per buffer (cached)

if exist(cache, 'file'), load(cache, 'EV'); else, EV = struct('buffer', {}, 'ev', {}); end

bufs = 1:250;                                        % all PALA buffers (RF_001 to RF_125)
for b = bufs
    file = fullfile(data_dir, sprintf('RF_%03d.hdf5', b));
    if ~isfile(file) || any([EV.buffer] == b), continue, end   % skip missing files and cached buffers

    data = h5read(file, ds);                                    % frames x angles x samples x channels (int16)
    RF   = permute(single(data), [3 4 2 1]);  clear data        % samples x channels x angles x frames
    IQ   = RF(1:2:end-1, :, :, :) - 1j * RF(2:2:end, :, :, :);  % RF sample pairs -> IQ (as in the pipeline)
    clear RF
    if remove_tag, IQ(1, :, :, :) = 0; end                      % remove the time tag (RF samples 1-2)

    X  = double(reshape(IQ, [], size(IQ, 4)));  clear IQ
    ev = sort(real(eig(X' * X)), 'descend');
    clear X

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
bufs_sel = [1 50 100 150 200 250];  % Buffers to plot
kmax = 60; % Max components removed to plot
k_paper = 4; % Components removed in the PALA paper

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
xline(k_paper);
grid on
xlabel('Components removed'); ylabel('Residual power / total power (dB)');
legend("buffer " + bufs_sel);
exportgraphics(fig, fullfile(res_dir, 'PALA_residual_power_vs_components_removed_' + tag_str + '.png'),'Resolution', 300);

%% 5. b) Singular values per component, relative to the largest one
sv_dB = 10*log10(ev_sel ./ ev_sel(:, 1));         % = 20*log10(sigma_i / sigma_1)

fig = figure();
colororder(gca, turbo(numel(bufs_sel)));  hold on
plot(1:kmax, sv_dB(:, 1:kmax).', 'LineWidth', 1.0);
xline(k_paper + 0.5);
hold off; grid on
xlim([1 kmax]);
xlabel('Component number $i$');
ylabel('$\sigma_i / \sigma_1$ (dB)');
legend("buffer " + bufs_sel, 'Location', 'northeast');
exportgraphics(fig, fullfile(res_dir, 'PALA_singular_values_vs_components_' + tag_str + '.png'), 'Resolution', 300);



%% 6. Total and residual power vs. buffer at different cutoffs
k_cut = [4 5]; % components removed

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

exportgraphics(fig, fullfile(res_dir, 'PALA_residual_power_vs_buffer_' + tag_str + '.png'), 'Resolution',300);
%% 6. b) Total and residual power vs. buffer at different cutoff, relative to mean power off all buffers
% If using time instead of buffer number
buffer_period = 2.5;                                        % s from one buffer start to the next (from the time tag)
t_buf = (bufs - 1) * buffer_period;                         % approximate start time of each buffer (s)

fig = figure(12);
tl  = tiledlayout(3, 1, 'TileSpacing', 'compact');

ax1 = nexttile;
plot(bufs, P_tot_dB, 'k-', 'LineWidth', 1.0);
%plot(t_buf, P_tot_dB, 'k-', 'LineWidth', 1.0); % Time
grid on; ax1.XTickLabel = [];
ylabel('Total');

ax2 = nexttile([2 1]);
plot(bufs, P_res_abs_dB, 'LineWidth', 1.0);
%plot(t_buf, P_res_abs_dB, 'LineWidth', 1.0);

grid on
ylabel('Residual');
legend("$k = " + k_cut + "$", 'Location', 'northeast');
linkaxes([ax1 ax2], 'x');

xlabel(tl, 'Buffer', 'Interpreter', 'latex');
%xlabel(tl, 'Time (s)', 'Interpreter', 'latex');
ylabel(tl, 'Power / mean total power (dB)', 'Interpreter', 'latex');

exportgraphics(fig, fullfile(res_dir, 'PALA_total_and_residual_power_vs_buffer_' + tag_str + '.png'), 'Resolution',300);

end