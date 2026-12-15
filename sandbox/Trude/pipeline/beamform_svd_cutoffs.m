%% Beamforming ULMShare data with different SVD settings
% Output:
%   Data/results/mouse_16_acquisition_1/buffer_050/svd1/    (svdN = N singular values removed)
%       params.mat   all settings used
%       das.uff       beamformed DAS
%       cf.uff        beamformed CF
%       removed_das.uff  beamformed DAS of what the SVD removed (not for nosvd)

clear all; close all;
addpath(fullfile(ustb_path(), 'sandbox', 'ulm_pipeline'));
addpath(fullfile(ustb_path(), 'sandbox', 'OpenHRF'));   % openhrf_to_uff

%% 1. Set up run settings
acquisition = 'mouse_16_acquisition_1';
use_disk = true; 

cutoff_list = [20, 21];     % USTB cutoffs: 1 = no SVD, 2 = remove 1 singular value, N = remove N-1
s.frames     = 1:400;         % frames to beamform (the SVD always uses all 400)
s.buffer     = 23;

% Fixed setup with fixed ulm pipeline parameters
p = ulm_pipeline_parameters();
p.receive_window = uff.window.hanning;
p.batch_size = 10;

% Scan
scan = uff.linear_scan();
scan.x_axis = (-5e-3:31.25e-6:5e-3-31.25e-6).';
scan.z_axis = (2.5e-3:25e-6:10e-3-25e-6).';

% Define paths and folders (use disk or local computer)
if use_disk == true
    data_dir = fullfile('/Volumes', 'Passport', 'data');
    results_dir = fullfile(data_dir, 'results', acquisition, sprintf('buffer_%03d', s.buffer));
else
    data_dir = fullfile(ustb_path(), 'sandbox', 'OpenHRF', 'Data');
    results_dir = fullfile(data_dir, 'results', acquisition, sprintf('buffer_%03d', s.buffer));

end

%% 2. One setting per cutoff, channel data loaded once
channel_data = openhrf_to_uff(fullfile(data_dir, 'OpenH-RF', 'ulmshare', acquisition, sprintf('buffer_%03d.hdf5', s.buffer)));

for c = cutoff_list
    s.svd_cutoff = c;

    % Create name for this runs folder
    if s.svd_cutoff <= 1
       name = 'nosvd';
    else
        name = sprintf('svd%d', s.svd_cutoff - 1); % number of components removed
    end

    % Skip if this setting has already been run
    run_dir = fullfile(results_dir, name);
    if isfolder(run_dir)
        fprintf('%s exists, skipping\n', name);
        continue
    end

    mkdir(run_dir); % make folder if it does not exist
    save(fullfile(run_dir, 'params.mat'), 's', 'p', 'scan', 'acquisition'); % save all parameters and settings used for this run

    % Apply SVD filter
    if s.svd_cutoff ~= 1 
        svd = preprocess.svd_filter();
        svd.cutoff = s.svd_cutoff;
        svd.input = channel_data;
        ch_data_input = svd.go();
    else
        ch_data_input = channel_data;
    end

    % write das and cf beamformed files
    [b_das, b_cf] = beamform(ch_data_input, scan, p, s.frames);
    b_das.write(fullfile(run_dir, 'das.uff'), '/b_data');
    b_cf.write(fullfile(run_dir, 'cf.uff'),  '/b_data');

    % What the SVD removed
    if s.svd_cutoff ~= 1
        removed = uff.channel_data(channel_data);
        removed.data = channel_data.data(:,:,:,s.frames) - ch_data_input.data(:,:,:,s.frames); 
        b_rem_das = beamform(removed, scan, p, 1:numel(s.frames));  
        b_rem_das.write(fullfile(run_dir, 'removed_das.uff'), '/b_data');
        clear removed b_rem_das
    end
    fprintf('Saved %s\n', run_dir);
    clear ch_data_input b_das b_cf
end


function [b_das, b_cf] = beamform(cd, scan, p, frames)
% Beamform channel data with DAS and CF in batches (as in ulm_process_buffer)
n_frames = numel(frames);

das = midprocess.das();
das.scan = scan;
das.dimension = dimension.transmit;
das.code = p.code;
das.receive_apodization.window = p.receive_window;
das.receive_apodization.f_number = p.f_number;

rx.DAS = postprocess.coherent_compounding();  rx.DAS.dimension = dimension.receive;
rx.CF  = postprocess.coherence_factor();      rx.CF.dimension  = dimension.receive;

iq = struct();  out = struct();
for first_frame = 1:p.batch_size:n_frames
    frame_idx = first_frame:min(first_frame + p.batch_size - 1, n_frames);
    channel_batch = uff.channel_data(cd);
    channel_batch.data = cd.data(:, :, :, frames(frame_idx));
    das.channel_data = channel_batch;
    b_data_tx = das.go();
    for bf = {'DAS', 'CF'}
        rx.(bf{1}).input = b_data_tx;
        b_batch = rx.(bf{1}).go();
        if first_frame == 1
            iq.(bf{1})  = zeros(scan.N_pixels, n_frames, 'like', b_batch.data);
            out.(bf{1}) = uff.beamformed_data(b_batch);       
        end
        iq.(bf{1})(:, frame_idx) = reshape(b_batch.data, scan.N_pixels, []);
    end
    clear channel_batch b_data_tx b_batch
end

b_das = out.DAS;  b_das.data = reshape(iq.DAS, scan.N_pixels, 1, 1, n_frames);
b_cf  = out.CF;   b_cf.data  = reshape(iq.CF,  scan.N_pixels, 1, 1, n_frames);
end



