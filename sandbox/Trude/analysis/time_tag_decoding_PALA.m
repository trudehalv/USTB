%% Time Tag Decoding PALA
% [frames x waves x samples x channels]
% [800 x 5 x 512 x 128]
% The time tag is stored in the two first RF samples
clear all; close all;
%% Define path to PALA data
PALA_data_dir = fullfile(ustb_path(), 'data', 'PALA', 'raw', 'RF');
ds = '/rf/rf';

%% 1. Check first 10 RF samples of a few buffers
bufs_check = [4, 5, 6, 7];
for i = 1:numel(bufs_check)
    file = fullfile(PALA_data_dir, sprintf('RF_%03d.hdf5', bufs_check(i)));
    samples = h5read(file, ds, [1 1 1 1], [1 1 20 1]);
    fprintf('Buffer %d:\n', bufs_check(i));
    disp(squeeze(samples)); % Show RF samples (2x10 samples -> 10 pairs)
end

%% 2. Find timing and break between buffers
bufs = 1:20;  % choose buffers to look at

seconds = nan(size(bufs));
for i = 1:numel(bufs)
    file = fullfile(PALA_data_dir, sprintf('RF_%03d.hdf5', bufs(i)));
    samples = h5read(file, ds, [1 1 1 1], [1 1 2 1 ]);
    LSB = samples(1);
    MSB = samples(2);  

    LSB_u = double(typecast(LSB, 'uint16'));   % lower half as unsigned and double
    MSB_u = double(typecast(MSB, 'uint16'));   % upper half as unsigned and double

    ticks   = MSB_u * 65536 + LSB_u; % full 32 bit counter value (number of ticks)
    seconds(i) = ticks * 25e-6; % each tick is 25 us
end
%% 2. c) Display timing and gap between buffers
disp('Time since counter start (s)');
disp([bufs' seconds']); 
gaps = diff(seconds);
disp('Time between start of two consecutive buffers (s)')
disp([bufs(2:end)' gaps']);     

%% Power per frame within one PALA block: with and without the time tag

b = 5;  % Choose buffer                                          
data = h5read(fullfile(PALA_data_dir, sprintf('RF_%03d.hdf5', b)), ds);  

p_tag   = squeeze(mean(double(data).^2,              [2 3 4]));   % all samples
p_notag = squeeze(mean(double(data(:, :, 3:end, :)).^2, [2 3 4]));   % RF samples 1–2 (the tag) removed
p_tag_dB = 10*log10(p_tag/mean(p_tag));
p_notag_dB = 10*log10(p_notag/mean(p_notag));

% Choose to visualise with time (s) or frame number
t = (0:size(data, 1)-1) / 1000;   
fr = 1:size(data, 1);

figure;
subplot(2,1,1); plot(t, p_tag_dB);   grid on; ylabel('dB rel. mean'); title(sprintf('Buffer %d, with time tag', b));
subplot(2,1,2); plot(t, p_notag_dB); grid on; ylabel('dB rel. mean'); title('Time tag removed'); xlabel('Frame');


