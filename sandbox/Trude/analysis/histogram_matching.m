%% Load saved beamformed data (das.uff / cf.uff) for one buffer and cutoff
clear all; close all;

buffer  = 23;
removed = 19;                       % 0 = no SVD (folder nosvd_nobp)

acquisition = 'mouse_16_acquisition_1';
data_dir    = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');
if removed > 0, run = sprintf('svd%d_nobp', removed); else, run = 'nosvd_nobp'; end
rd = fullfile(data_dir, 'results', acquisition, sprintf('buffer_%03d', buffer), run);
assert(isfolder(rd), 'No saved run in %s', rd);

b_das = uff.read_object(fullfile(rd, 'das.uff'), '/b_data');    % uff.beamformed_data
b_cf  = uff.read_object(fullfile(rd, 'cf.uff'),  '/b_data');

%%
figure;
b_das.plot([], 'DAS', 60);

figure;
b_cf.plot([], 'CF', 60);


%% Histogram matching
[img_out, b_data_out] = tools.histogram_match(b_das, b_cf);

%%
k = 35;                                             % frame to compare
b_ref = uff.beamformed_data(b_das);  b_ref.data = b_das.data(:, :, :, k);
b_in  = uff.beamformed_data(b_cf);   b_in.data  = b_cf.data(:, :, :, k);
[img_out, b_data_out] = tools.histogram_match(b_ref, b_in);

Nz = b_das.scan.N_z_axis;  Nx = b_das.scan.N_x_axis;
figure;
imagesc(b_das.scan.x_axis*1e3, b_das.scan.z_axis*1e3, reshape(img_out, Nz, Nx));
axis image; colormap gray; caxis([-60 0]); colorbar;
title(sprintf('CF matched to DAS, frame %d', k));


%%
%% Histogram matching: CF matched to DAS, one frame
k  = 35;                                            % frame to look at
Nz = b_das.scan.N_z_axis;  Nx = b_das.scan.N_x_axis;
x  = b_das.scan.x_axis * 1e3;  z = b_das.scan.z_axis * 1e3;

% One-frame copies, so the function works on a single image
b_ref = uff.beamformed_data(b_das);  b_ref.data = b_das.data(:, :, :, k);
b_in  = uff.beamformed_data(b_cf);   b_in.data  = b_cf.data(:, :, :, k);

img_matched = tools.histogram_match(b_ref, b_in);         % in dB, as a column
img_matched = reshape(img_matched, Nz, Nx);
img_das     = reshape(b_ref.get_image(), Nz, Nx);   % dB images for comparison
img_cf      = reshape(b_in.get_image(),  Nz, Nx);

dr = 50;  edges = -dr-20:1:0;
imgs   = {img_das, img_cf, img_matched};
titles = {'DAS (reference)', 'CF', 'CF matched to DAS'};

figure('Color', 'w', 'Position', [20 20 1150 700]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
for i = 1:3
    ax = nexttile(tl, i);
    imagesc(ax, x, z, imgs{i}); axis(ax, 'image'); colormap(ax, gray); clim(ax, [-dr 0]);
    title(ax, titles{i}); xlabel(ax, 'x (mm)');
    if i == 1, ylabel(ax, 'z (mm)'); else, ax.YTickLabel = []; end
end
for i = 1:3
    ax = nexttile(tl, 3 + i);
    v = imgs{i}(isfinite(imgs{i}));
    histogram(ax, v, edges, 'Normalization', 'probability', 'EdgeColor', 'none'); hold(ax, 'on');
    if i > 1
        histogram(ax, img_das(isfinite(img_das)), edges, 'Normalization', 'probability', ...
            'DisplayStyle', 'stairs', 'LineWidth', 1.2);
        legend(ax, titles{i}, 'DAS', 'Location', 'northwest');
    end
    hold(ax, 'off'); grid(ax, 'on'); xlabel(ax, 'Pixel value (dB)');
    if i == 1, ylabel(ax, 'Share of pixels'); end
end
title(tl, sprintf('Histogram matching, frame %d', k));