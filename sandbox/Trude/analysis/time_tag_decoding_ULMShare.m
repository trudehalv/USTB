%% Time Tag Decoding ULMShare
% Data: [2 x channels x samples x angles x frames]
% [2 x 128 x 320 x 11 x 400]
% Dimension 1 holds two RF samples in each pair, the second stored negative
% Dimension 3 holds the sample pairs along the depth (320 pairs = 640 RF
% samples). 
% The first pair is the time tag, and the rest is
% echo data
clear all; close all;


%% Define path for ULMShare 
ULMShare_data_dir = fullfile('/Volumes', 'Passport', 'data', 'OpenH-RF', 'ulmshare', 'mouse_16_acquisition_1');

ds = '/tracks/track_0/data/raw_data'; % tag for data

%% 1. Check first 10 RF samples of a few buffers
bufs_check = [4, 5, 6, 7];
for i = 1:numel(bufs_check)
    file = fullfile(ULMShare_data_dir, sprintf('buffer_%03d.hdf5', bufs_check(i)));
    samples = h5read(file, ds, [1 1 1 1 1], [2 1 10 1 1]);
    fprintf('Buffer %d:\n', bufs_check(i));
    disp(squeeze(samples)); % Show RF samples (2x10 samples -> 10 pairs)
end

%% 2. Find timing and break between buffers
bufs = 0:19;  % choose buffers to look at

seconds = nan(size(bufs)); 
for i = 1:numel(bufs)
    file = fullfile(ULMShare_data_dir, sprintf('buffer_%03d.hdf5', bufs(i)));
    samples = h5read(file, ds, [1 1 1 1 1], [2 1 1 1 1]);
    LSB = samples(1);
    MSB = -samples(2);  % most significant bit is stored negative

    LSB_u = double(typecast(LSB, 'uint16'));   % lower half as unsigned and double
    MSB_u = double(typecast(MSB, 'uint16'));   % upper half as unsigned and double

    ticks   = MSB_u * 65536 + LSB_u; % full 32 bit counter value (number of ticks)
    seconds(i) = ticks * 25e-6; % each tick is 25 us
end
%% 3. Display timing and gap between buffers
disp('Time since counter start (s)');
disp([bufs' seconds']); 
gaps = diff(seconds);
disp('Time between start of two consecutive buffers (s)')
disp([bufs(2:end)' gaps']);                        

%% 4. Power per frame within one buffer: with and without the time tag
b = 5;  % Choose buffer                                          
data = h5read(fullfile(ULMShare_data_dir, sprintf('buffer_%03d.hdf5', b)), ds);  

p_tag   = squeeze(sum(double(data).^2, [1 2 3 4]));   % all samples (I^2 + Q^2)
p_notag = squeeze(sum(double(data(:, :, 2:end, :, :)).^2, [1 2 3 4]));   % sample pair 1 (the tag) removed
p_tag_dB = 10*log10(p_tag/mean(p_tag));
p_notag_dB = 10*log10(p_notag/mean(p_notag));

% Choose to visualise with time (s) or frame number
%t = (0:size(data, 5)-1) / 1000;   
fr = 1:size(data, 5);

figure;
subplot(2,1,1); plot(fr, p_tag_dB);   grid on; ylabel('dB rel. mean'); title(sprintf('Buffer %d, with time tag', b));
subplot(2,1,2); plot(fr, p_notag_dB); grid on; ylabel('dB rel. mean'); title('Time tag removed'); xlabel('Frame');


