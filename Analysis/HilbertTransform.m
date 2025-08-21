%% HILBERT TRANSFORM 
clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path
rawdata_path = '';
cd(rawdata_path); 

% Save path
wheretosave = '';

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H']; 

%%
% Frequency band of interest
alpha_band = 8:12;

for sub_idx = 1:size(subjects, 1) % subjects **************
    temp_vis = [];
    temp_inv = [];
    for run_idx = 1:length(runtypes) % run type **************
        datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx) '*_final'];
        
        curdatafile = dir([datafilenames '*.mat']); % load all .eeg files corresponding to current subject and run type 
        load(curdatafile.name);
        
        cfg = [];
        cfg.demean = 'no';
        ac_data = ft_preprocessing(cfg, ac_data);

        ac_data.cfg.previous = [];
        fs = ac_data.fsample;
       
        % Select trials
        visible = find(ac_data.trialinfo==1.111);
        invisible = find(ac_data.trialinfo==1.0 | ac_data.trialinfo==1.01);
        
        chansel = ac_data.label(1:64); % choose all EEG channels

        for chan_idx = 1:numel(chansel)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            cfg             = [];
            cfg.bpfilter    = 'yes'; % bandpass filter (4th order Butterworth filter)
            cfg.bpfreq      = alpha_band; % 8 - 12 Hz
            cfg.hilbert     = 'abs'; % absolute values of Hilbert transform
            cfg.channel     = chansel(chan_idx); 
            cfg.trials      = 'all';
    
            filt_data_gfs = ft_preprocessing(cfg,ac_data);
    
            for tr = 1:size(filt_data_gfs.trial,2)
                alphatemptr(tr,:,chan_idx) = mean(filt_data_gfs.trial{tr}(:, 1:(5*fs)),1); % 5 second trial
            end;
        end;
        
      
        if strcmp(runtypes(run_idx), 'R')
            R_alltr{:,sub_idx}.alpha = alphatemptr;
            R_alltr{:,sub_idx}.label = chansel;
            R_alltr{:,sub_idx}.dimord = 'trials_time_chan';
            R_alltr{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;
            R_alltr{:,sub_idx}.trialinfo = ac_data.trialinfo;

            Rvis_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(visible,:,:),1))';
            Rvis_alpha{:,sub_idx}.label = chansel;
            Rvis_alpha{:,sub_idx}.dimord = 'chan_time';
            Rvis_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            Rinv_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(invisible,:,:),1))';
            Rinv_alpha{:,sub_idx}.label = chansel;
            Rinv_alpha{:,sub_idx}.dimord = 'chan_time';
            Rinv_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            R_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr([visible;invisible],:,:),1))';
            R_alpha{:,sub_idx}.label = chansel;
            R_alpha{:,sub_idx}.dimord = 'chan_time';
            R_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

        elseif strcmp(runtypes(run_idx), 'L')
            L_alltr{:,sub_idx}.alpha = alphatemptr;
            L_alltr{:,sub_idx}.label = chansel;
            L_alltr{:,sub_idx}.dimord = 'trials_time_chan';
            L_alltr{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;
            L_alltr{:,sub_idx}.trialinfo = ac_data.trialinfo;

            Lvis_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(visible,:,:),1))';
            Lvis_alpha{:,sub_idx}.label = chansel;
            Lvis_alpha{:,sub_idx}.dimord = 'chan_time';
            Lvis_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            Linv_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(invisible,:,:),1))';
            Linv_alpha{:,sub_idx}.label = chansel;
            Linv_alpha{:,sub_idx}.dimord = 'chan_time';
            Linv_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            L_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr([visible;invisible],:,:),1))';
            L_alpha{:,sub_idx}.label = chansel;
            L_alpha{:,sub_idx}.dimord = 'chan_time';
            L_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

        elseif strcmp(runtypes(run_idx), 'H')
            H_alltr{:,sub_idx}.alpha = alphatemptr;
            H_alltr{:,sub_idx}.label = chansel;
            H_alltr{:,sub_idx}.dimord = 'trials_time_chan';
            H_alltr{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;
            H_alltr{:,sub_idx}.trialinfo = ac_data.trialinfo;

            Hvis_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(visible,:,:),1))';
            Hvis_alpha{:,sub_idx}.label = chansel;
            Hvis_alpha{:,sub_idx}.dimord = 'chan_time';
            Hvis_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            Hinv_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr(invisible,:,:),1))';
            Hinv_alpha{:,sub_idx}.label = chansel;
            Hinv_alpha{:,sub_idx}.dimord = 'chan_time';
            Hinv_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;

            H_alpha{:,sub_idx}.alpha = squeeze(mean(alphatemptr([visible;invisible],:,:),1))';
            H_alpha{:,sub_idx}.label = chansel;
            H_alpha{:,sub_idx}.dimord = 'chan_time';
            H_alpha{:,sub_idx}.time = 0:(5/(size(alphatemptr,2)-1)):5;
        end;
        
        temp_vis = [temp_vis; alphatemptr(visible,:,:)];
        temp_inv = [temp_inv; alphatemptr(invisible,:,:)];

        clear  ac_data filt_data_gfs alphatemptr
        
    end;

    vis_alpha{:,sub_idx}.alpha = squeeze(mean(temp_vis,1))';
    vis_alpha{:,sub_idx}.label = chansel;
    vis_alpha{:,sub_idx}.dimord = 'chan_time';
    vis_alpha{:,sub_idx}.time = 0:(5/(size(temp_vis,2)-1)):5;


    inv_alpha{:,sub_idx}.alpha = squeeze(mean(temp_inv,1))';
    inv_alpha{:,sub_idx}.label = chansel;
    inv_alpha{:,sub_idx}.dimord = 'chan_time';
    inv_alpha{:,sub_idx}.time = 0:(5/(size(temp_inv,2)-1)):5;

end;

save([wheretosave 'Hilbert_Xsubjs_8to12Hz_allchannels_nobasecorr.mat'], 'Rvis_alpha', 'Rinv_alpha', 'R_alpha', 'Lvis_alpha', 'Linv_alpha', 'L_alpha', 'Hvis_alpha', 'Hinv_alpha', 'H_alpha', 'vis_alpha', 'inv_alpha', '-v7.3');


%% Group analysis - Grand average
cfg = [];
cfg.parameter = 'alpha';

% Main effect of cycling
GHilbert_R = ft_timelockgrandaverage(cfg, R_alpha{:});
GHilbert_L = ft_timelockgrandaverage(cfg, L_alpha{:});
GHilbert_H = ft_timelockgrandaverage(cfg, H_alpha{:});

% Main effect of perception
GHilbert_vis = ft_timelockgrandaverage(cfg, vis_alpha{:});
GHilbert_inv = ft_timelockgrandaverage(cfg, inv_alpha{:});

% Interaction effect of cycling and perception
GHilbert_Rvis = ft_timelockgrandaverage(cfg, Rvis_alpha{:});
GHilbert_Rinv = ft_timelockgrandaverage(cfg, Rinv_alpha{:});

GHilbert_Lvis = ft_timelockgrandaverage(cfg, Lvis_alpha{:});
GHilbert_Linv = ft_timelockgrandaverage(cfg, Linv_alpha{:});

GHilbert_Hvis = ft_timelockgrandaverage(cfg, Hvis_alpha{:});
GHilbert_Hinv = ft_timelockgrandaverage(cfg, Hinv_alpha{:});

save([wheretosave 'Hilbertgrdavg_Xsubjs_8to12Hz_allchannels_nobasecorr.mat'], 'GHilbert_R', 'GHilbert_L', 'GHilbert_H', 'GHilbert_vis', 'GHilbert_inv', 'GHilbert_Rvis', 'GHilbert_Rinv', 'GHilbert_Lvis', 'GHilbert_Linv', 'GHilbert_Hvis', 'GHilbert_Hinv', '-v7.3');


%% Select parieto-occipital channels


cfg           = [];
cfg.channel   = {'O1','O2','Oz','POz','PO3','PO4','PO7','PO8','Iz'};
cfg.trials    = 'all';

for sub_idx = 1:size(subjects, 1) 
    R_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, R_alpha{:,sub_idx});
    L_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, L_alpha{:,sub_idx});
    H_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, H_alpha{:,sub_idx});
    
    vis_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, vis_alpha{:,sub_idx});
    inv_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, inv_alpha{:,sub_idx});
    
    Rvis_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Rvis_alpha{:,sub_idx});
    Rinv_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Rinv_alpha{:,sub_idx});
    Lvis_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Lvis_alpha{:,sub_idx});
    Linv_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Linv_alpha{:,sub_idx});
    Hvis_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Hvis_alpha{:,sub_idx});
    Hinv_alpha_occipital{:,sub_idx} = ft_selectdata(cfg, Hinv_alpha{:,sub_idx});
end;

save([wheretosave 'Hilbert_Xsubjs_8to12Hz_parietooccichannels_nobasecorr.mat'], 'R_alpha_occipital', 'L_alpha_occipital', 'H_alpha_occipital', 'vis_alpha_occipital', 'inv_alpha_occipital', 'Rvis_alpha_occipital', 'Rinv_alpha_occipital', 'Lvis_alpha_occipital', 'Linv_alpha_occipital', 'Hvis_alpha_occipital', 'Hinv_alpha_occipital', '-v7.3');

% Calculate pareito-occipital channels' average for each subject
R_alpha_occipital_chanavg = [];
L_alpha_occipital_chanavg = [];
H_alpha_occipital_chanavg = [];

vis_alpha_occipital_chanavg = [];
inv_alpha_occipital_chanavg = [];

Rvis_alpha_occipital_chanavg = [];
Rinv_alpha_occipital_chanavg = [];
Lvis_alpha_occipital_chanavg = [];
Linv_alpha_occipital_chanavg = [];
Hvis_alpha_occipital_chanavg = [];
Hinv_alpha_occipital_chanavg = [];

for sub_idx = 1:size(subjects, 1) 
    R_alpha_occipital_chanavg(sub_idx,:) = mean(R_alpha_occipital{:, sub_idx}.alpha,1);
    L_alpha_occipital_chanavg(sub_idx, :) = mean(L_alpha_occipital{:, sub_idx}.alpha,1);
    H_alpha_occipital_chanavg(sub_idx, :) = mean(H_alpha_occipital{:, sub_idx}.alpha,1);

    vis_alpha_occipital_chanavg(sub_idx, :) = mean(vis_alpha_occipital{:, sub_idx}.alpha,1);
    inv_alpha_occipital_chanavg(sub_idx, :) = mean(inv_alpha_occipital{:, sub_idx}.alpha,1);

    Rvis_alpha_occipital_chanavg(sub_idx, :) = mean(Rvis_alpha_occipital{:, sub_idx}.alpha,1);
    Rinv_alpha_occipital_chanavg(sub_idx, :) = mean(Rinv_alpha_occipital{:, sub_idx}.alpha,1);
    Lvis_alpha_occipital_chanavg(sub_idx, :) = mean(Lvis_alpha_occipital{:, sub_idx}.alpha,1);
    Linv_alpha_occipital_chanavg(sub_idx, :) = mean(Linv_alpha_occipital{:, sub_idx}.alpha,1);
    Hvis_alpha_occipital_chanavg(sub_idx, :) = mean(Hvis_alpha_occipital{:, sub_idx}.alpha,1);
    Hinv_alpha_occipital_chanavg(sub_idx, :) = mean(Hinv_alpha_occipital{:, sub_idx}.alpha,1);
end;

% Calculate average for each subject for each time window
statwins_begin_end = [1 256; 257 512; 513 768; 769 1024; 1025 1152]; % 256 Hz

R_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
L_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
H_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));

vis_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
inv_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));

Rvis_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
Rinv_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
Lvis_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
Linv_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
Hvis_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));
Hinv_alpha_occipital_statwinavg = zeros(size(subjects, 1), size(statwins_begin_end,1));


for win_idx = 1:size(statwins_begin_end,1)
    R_alpha_occipital_statwinavg(:, win_idx) = mean(R_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    L_alpha_occipital_statwinavg(:, win_idx) = mean(L_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    H_alpha_occipital_statwinavg(:, win_idx) = mean(H_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);

    vis_alpha_occipital_statwinavg(:, win_idx) = mean(vis_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    inv_alpha_occipital_statwinavg(:, win_idx) = mean(inv_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);

    Rvis_alpha_occipital_statwinavg(:, win_idx) = mean(Rvis_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    Rinv_alpha_occipital_statwinavg(:, win_idx) = mean(Rinv_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    Lvis_alpha_occipital_statwinavg(:, win_idx) = mean(Lvis_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    Linv_alpha_occipital_statwinavg(:, win_idx) = mean(Linv_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    Hvis_alpha_occipital_statwinavg(:, win_idx) = mean(Hvis_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
    Hinv_alpha_occipital_statwinavg(:, win_idx) = mean(Hinv_alpha_occipital_chanavg(:,statwins_begin_end(win_idx,1):statwins_begin_end(win_idx,2)),2);
end;

% Calculate average across subjects (whole time course)
R_alpha_occipital_groupavg = [];
L_alpha_occipital_groupavg = [];
H_alpha_occipital_groupavg = [];

vis_alpha_occipital_groupavg = [];
inv_alpha_occipital_groupavg = [];

Rvis_alpha_occipital_groupavg = [];
Rinv_alpha_occipital_groupavg = [];
Lvis_alpha_occipital_groupavg = [];
Linv_alpha_occipital_groupavg = [];
Hvis_alpha_occipital_groupavg = [];
Hinv_alpha_occipital_groupavg = [];


R_alpha_occipital_groupavg = mean(R_alpha_occipital_chanavg,1);
L_alpha_occipital_groupavg = mean(L_alpha_occipital_chanavg,1);
H_alpha_occipital_groupavg = mean(H_alpha_occipital_chanavg,1);

vis_alpha_occipital_groupavg = mean(vis_alpha_occipital_chanavg,1);
inv_alpha_occipital_groupavg = mean(inv_alpha_occipital_chanavg,1);

Rvis_alpha_occipital_groupavg = mean(Rvis_alpha_occipital_chanavg,1);
Rinv_alpha_occipital_groupavg = mean(Rinv_alpha_occipital_chanavg,1);
Lvis_alpha_occipital_groupavg = mean(Lvis_alpha_occipital_chanavg,1);
Linv_alpha_occipital_groupavg = mean(Linv_alpha_occipital_chanavg,1);
Hvis_alpha_occipital_groupavg = mean(Hvis_alpha_occipital_chanavg,1);
Hinv_alpha_occipital_groupavg = mean(Hinv_alpha_occipital_chanavg,1);


save([wheretosave 'Hilbert_chanavg_statwinavg_grdavg_Xsubjs_8to12Hz_pareitooccichannels_nobasecorr.mat'], 'R_alpha_occipital_chanavg', 'L_alpha_occipital_chanavg', 'H_alpha_occipital_chanavg', ...
    'vis_alpha_occipital_chanavg', 'inv_alpha_occipital_chanavg', ...
    'Rvis_alpha_occipital_chanavg', 'Rinv_alpha_occipital_chanavg', 'Lvis_alpha_occipital_chanavg', 'Linv_alpha_occipital_chanavg', 'Hvis_alpha_occipital_chanavg', 'Hinv_alpha_occipital_chanavg', ...
    'R_alpha_occipital_statwinavg', 'L_alpha_occipital_statwinavg', 'H_alpha_occipital_statwinavg', ...
    'vis_alpha_occipital_statwinavg', 'inv_alpha_occipital_statwinavg', ...
    'Rvis_alpha_occipital_statwinavg', 'Rinv_alpha_occipital_statwinavg', 'Lvis_alpha_occipital_statwinavg', 'Linv_alpha_occipital_statwinavg', 'Hvis_alpha_occipital_statwinavg', 'Hinv_alpha_occipital_statwinavg', ...
    'R_alpha_occipital_groupavg', 'L_alpha_occipital_groupavg', 'H_alpha_occipital_groupavg', ...
    'vis_alpha_occipital_groupavg', 'inv_alpha_occipital_groupavg', ...
    'Rvis_alpha_occipital_groupavg', 'Rinv_alpha_occipital_groupavg', 'Lvis_alpha_occipital_groupavg', 'Linv_alpha_occipital_groupavg', 'Hvis_alpha_occipital_groupavg', 'Hinv_alpha_occipital_groupavg', '-v7.3');

preTar = [R_alpha_occipital_statwinavg(:,1) L_alpha_occipital_statwinavg(:,1)  H_alpha_occipital_statwinavg(:,1)  vis_alpha_occipital_statwinavg(:,1)  inv_alpha_occipital_statwinavg(:,1) Rvis_alpha_occipital_statwinavg(:,1)  Rinv_alpha_occipital_statwinavg(:,1)  Lvis_alpha_occipital_statwinavg(:,1)  Linv_alpha_occipital_statwinavg(:,1)  Hvis_alpha_occipital_statwinavg(:,1)  Hinv_alpha_occipital_statwinavg(:,1)]; 
postTar = [R_alpha_occipital_statwinavg(:,2) L_alpha_occipital_statwinavg(:,2)  H_alpha_occipital_statwinavg(:,2)  vis_alpha_occipital_statwinavg(:,2)  inv_alpha_occipital_statwinavg(:,2) Rvis_alpha_occipital_statwinavg(:,2)  Rinv_alpha_occipital_statwinavg(:,2)  Lvis_alpha_occipital_statwinavg(:,2)  Linv_alpha_occipital_statwinavg(:,2)  Hvis_alpha_occipital_statwinavg(:,2)  Hinv_alpha_occipital_statwinavg(:,2)];
preRDM = [R_alpha_occipital_statwinavg(:,3) L_alpha_occipital_statwinavg(:,3)  H_alpha_occipital_statwinavg(:,3)  vis_alpha_occipital_statwinavg(:,3)  inv_alpha_occipital_statwinavg(:,3) Rvis_alpha_occipital_statwinavg(:,3)  Rinv_alpha_occipital_statwinavg(:,3)  Lvis_alpha_occipital_statwinavg(:,3)  Linv_alpha_occipital_statwinavg(:,3)  Hvis_alpha_occipital_statwinavg(:,3)  Hinv_alpha_occipital_statwinavg(:,3)]; 
postRDM = [R_alpha_occipital_statwinavg(:,4) L_alpha_occipital_statwinavg(:,4)  H_alpha_occipital_statwinavg(:,4)  vis_alpha_occipital_statwinavg(:,4)  inv_alpha_occipital_statwinavg(:,4) Rvis_alpha_occipital_statwinavg(:,4)  Rinv_alpha_occipital_statwinavg(:,4)  Lvis_alpha_occipital_statwinavg(:,4)  Linv_alpha_occipital_statwinavg(:,4)  Hvis_alpha_occipital_statwinavg(:,4)  Hinv_alpha_occipital_statwinavg(:,4)];
postRDM_1s_halfwin = [R_alpha_occipital_statwinavg(:,5) L_alpha_occipital_statwinavg(:,5)  H_alpha_occipital_statwinavg(:,5)  vis_alpha_occipital_statwinavg(:,5)  inv_alpha_occipital_statwinavg(:,5) Rvis_alpha_occipital_statwinavg(:,5)  Rinv_alpha_occipital_statwinavg(:,5)  Lvis_alpha_occipital_statwinavg(:,5)  Linv_alpha_occipital_statwinavg(:,5)  Hvis_alpha_occipital_statwinavg(:,5)  Hinv_alpha_occipital_statwinavg(:,5)];
