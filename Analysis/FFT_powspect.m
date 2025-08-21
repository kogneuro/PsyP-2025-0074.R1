%% FFT - Power spectrum
clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder containing artifact corrected EEG data 
rawdata_path = '';
cd(rawdata_path); 

% Save path
wheretosave = '';

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H']; 


%%
statwins_begin_end = [1 256; 257 512; 513 768; 769 1024; 1025 1152];

for stat_win = 1:size(statwins_begin_end, 1)
    for sub_idx = 1:size(subjects, 1) % subjects **************
        temp_vis = {};
        temp_inv = {};
        for run_idx = 1:length(runtypes) % run type **************
            datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx) '*_final'];
            
            curdatafile = dir([datafilenames '*.mat']); % load all .eeg files corresponding to current subject and run type 
            load(curdatafile.name);
    
            cfg = [];
            cfg.trials = find(ac_data.trialinfo==1.111);
            wholetr_visible = ft_selectdata(cfg, ac_data);
    
            cfg = [];
            cfg.trials = find(ac_data.trialinfo==1.0 | ac_data.trialinfo==1.01);
            wholetr_invisible = ft_selectdata(cfg, ac_data);
    
            cfg = [];
            cfg.trials = find(ac_data.trialinfo==1.111 | ac_data.trialinfo==1.0 | ac_data.trialinfo==1.01);
            wholetr_vis_inv = ft_selectdata(cfg, ac_data);

            cfg           = [];
            cfg.channel   = 'EEG';
            cfg.trials    = 'all';
            cfg.begsample = statwins_begin_end(stat_win, 1);
            cfg.endsample = statwins_begin_end(stat_win, 2);

            visible   = ft_redefinetrial(cfg, wholetr_visible);
            invisible = ft_redefinetrial(cfg, wholetr_invisible);
            vis_inv   = ft_redefinetrial(cfg, wholetr_vis_inv);
    
            temp_vis = [temp_vis, visible];
            temp_inv = [temp_inv, invisible];
    
            cfg = [];
    
            cfg.output  = 'pow';
            cfg.channel = 'EEG';
            cfg.method  = 'mtmfft';
            cfg.taper   = 'hanning';
            cfg.foi     = 0.5:1:100; % 1/cfg1.length  = 1;
    
            if strcmp(runtypes(run_idx), 'R')
                base_freq_Rvis = ft_freqanalysis(cfg, visible);
                base_freq_Rinv = ft_freqanalysis(cfg, invisible);
                base_freq_R = ft_freqanalysis(cfg, vis_inv);
            elseif strcmp(runtypes(run_idx), 'L')
                base_freq_Lvis = ft_freqanalysis(cfg, visible);
                base_freq_Linv = ft_freqanalysis(cfg, invisible);
                base_freq_L = ft_freqanalysis(cfg, vis_inv);
            elseif strcmp(runtypes(run_idx), 'H')
                base_freq_Hvis = ft_freqanalysis(cfg, visible);
                base_freq_Hinv = ft_freqanalysis(cfg, invisible);
                base_freq_H = ft_freqanalysis(cfg, vis_inv);
            end;
        end;
        
        cfg                 = [];
        cfg.keepsampleinfo  = 'yes';
        all_vis = ft_appenddata(cfg, temp_vis{:});
        all_inv = ft_appenddata(cfg, temp_inv{:});
    
        cfg = [];
    
        cfg.output  = 'pow';
        cfg.channel = 'EEG';
        cfg.method  = 'mtmfft';
        cfg.taper   = 'hanning';
        cfg.foi     = 0.5:1:100; % 1/cfg1.length  = 1;
    
        base_freq_vis = ft_freqanalysis(cfg, all_vis);
        base_freq_inv = ft_freqanalysis(cfg, all_inv);

        if stat_win == 1
            FFTdata_name = [curdatafile.name(1:15), 'FFTpowspect_preTarget'];
        elseif stat_win == 2
            FFTdata_name = [curdatafile.name(1:15), 'FFTpowspect_postTarget'];
        elseif stat_win == 3
            FFTdata_name = [curdatafile.name(1:15), 'FFTpowspect_preRDM'];
        elseif stat_win == 4
            FFTdata_name = [curdatafile.name(1:15), 'FFTpowspect_postRDM'];
        elseif stat_win == 5
            FFTdata_name = [curdatafile.name(1:15), 'FFTpowspect_postRDM1s_halfwin'];
        end;
    
        save([wheretosave FFTdata_name], 'base_freq_R', 'base_freq_L', 'base_freq_H', 'base_freq_vis', 'base_freq_inv', 'base_freq_Rvis', 'base_freq_Rinv', 'base_freq_Lvis', 'base_freq_Linv', 'base_freq_Hvis', 'base_freq_Hinv', '-v7.3');
    
    end;
end;

%% GROUP AVERAGE FFT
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

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 


%%
statwins_begin_end = [1 256; 257 512; 513 768; 769 1024; 1025 1152];

for stat_win = 1:size(statwins_begin_end, 1)
    if stat_win == 5
        R_FFT = zeros(1, 51, size(subjects, 1));
        L_FFT = zeros(1, 51, size(subjects, 1));
        H_FFT = zeros(1, 51, size(subjects, 1));

        vis_FFT = zeros(1, 51, size(subjects, 1));
        inv_FFT = zeros(1, 51, size(subjects, 1));

        Rvis_FFT = zeros(1, 51, size(subjects, 1));
        Rinv_FFT = zeros(1, 51, size(subjects, 1));
        Lvis_FFT = zeros(1, 51, size(subjects, 1));
        Linv_FFT = zeros(1, 51, size(subjects, 1));
        Hvis_FFT = zeros(1, 51, size(subjects, 1));
        Hinv_FFT = zeros(1, 51, size(subjects, 1));
    else
        R_FFT = zeros(1, 100, size(subjects, 1));
        L_FFT = zeros(1, 100, size(subjects, 1));
        H_FFT = zeros(1, 100, size(subjects, 1));

        vis_FFT = zeros(1, 100, size(subjects, 1));
        inv_FFT = zeros(1, 100, size(subjects, 1));

        Rvis_FFT = zeros(1, 100, size(subjects, 1));
        Rinv_FFT = zeros(1, 100, size(subjects, 1));
        Lvis_FFT = zeros(1, 100, size(subjects, 1));
        Linv_FFT = zeros(1, 100, size(subjects, 1));
        Hvis_FFT = zeros(1, 100, size(subjects, 1));
        Hinv_FFT = zeros(1, 100, size(subjects, 1));
    end;

    for sub_idx = 1:size(subjects, 1) % subjects **************
            if stat_win == 1
                datafilenames = ['*S' subjects(sub_idx, :) '*FFTpowspect_preTarget'];
            elseif stat_win == 2
                datafilenames = ['*S' subjects(sub_idx, :) '*FFTpowspect_postTarget'];
            elseif stat_win == 3
                datafilenames = ['*S' subjects(sub_idx, :) '*FFTpowspect_preRDM'];
            elseif stat_win == 4
                datafilenames = ['*S' subjects(sub_idx, :) '*FFTpowspect_postRDM'];
            elseif stat_win == 5
                rawdata_path = '';
                cd(rawdata_path);

                datafilenames = ['*S' subjects(sub_idx, :) '*FFTpowspect_postRDM1s_halfwin'];
            end;

            curdatafile = dir([datafilenames '*.mat']); 
            load(curdatafile.name);

            R_FFT(:,:,sub_idx) = base_freq_R.powspctrm(64,:);
            Rvis_FFT(:,:,sub_idx) = base_freq_Rvis.powspctrm(64,:);
            Rinv_FFT(:,:,sub_idx) = base_freq_Rinv.powspctrm(64,:);

            L_FFT(:,:,sub_idx) = base_freq_L.powspctrm(64,:);
            Lvis_FFT(:,:,sub_idx) = base_freq_Lvis.powspctrm(64,:);
            Linv_FFT(:,:,sub_idx) = base_freq_Linv.powspctrm(64,:);

            H_FFT(:,:,sub_idx) = base_freq_H.powspctrm(64,:);
            Hvis_FFT(:,:,sub_idx) = base_freq_Hvis.powspctrm(64,:);
            Hinv_FFT(:,:,sub_idx) = base_freq_Hinv.powspctrm(64,:);

            vis_FFT(:,:,sub_idx) = base_freq_vis.powspctrm(64,:);
            inv_FFT(:,:,sub_idx) = base_freq_inv.powspctrm(64,:);
    end;

    plotfreqs = base_freq_inv.freq;

    % Calculate average over all subjects for plotting
    R_pow_mean = mean(R_FFT, 3);
    L_pow_mean = mean(L_FFT, 3);
    H_pow_mean = mean(H_FFT, 3);

    vis_pow_mean = mean(vis_FFT, 3);
    inv_pow_mean = mean(inv_FFT, 3);

    Rvis_pow_mean = mean(Rvis_FFT, 3);
    Rinv_pow_mean = mean(Rinv_FFT, 3);
    Lvis_pow_mean = mean(Lvis_FFT, 3);
    Linv_pow_mean = mean(Linv_FFT, 3);
    Hvis_pow_mean = mean(Hvis_FFT, 3);
    Hinv_pow_mean = mean(Hinv_FFT, 3);

    % Power at IAF
    [R_powatIAF, R_IAF_ind] = max(squeeze(R_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [L_powatIAF, L_IAF_ind] = max(squeeze(L_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [H_powatIAF, H_IAF_ind] = max(squeeze(H_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);

    [vis_powatIAF, vis_IAF_ind] = max(squeeze(vis_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [inv_powatIAF, inv_IAF_ind] = max(squeeze(inv_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);

    [Rvis_powatIAF, Rvis_IAF_ind] = max(squeeze(Rvis_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [Rinv_powatIAF, Rinv_IAF_ind] = max(squeeze(Rinv_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [Lvis_powatIAF, Lvis_IAF_ind] = max(squeeze(Lvis_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [Linv_powatIAF, Linv_IAF_ind] = max(squeeze(Linv_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [Hvis_powatIAF, Hvis_IAF_ind] = max(squeeze(Hvis_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    [Hinv_powatIAF, Hinv_IAF_ind] = max(squeeze(Hinv_FFT(:,dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12),:)),[],1);
    
    % IAF
    alpha_freqs = plotfreqs(dsearchn(plotfreqs', 8):dsearchn(plotfreqs', 12));
    R_IAF = alpha_freqs(R_IAF_ind);
    L_IAF = alpha_freqs(L_IAF_ind);
    H_IAF = alpha_freqs(H_IAF_ind);

    vis_IAF = alpha_freqs(vis_IAF_ind);
    inv_IAF = alpha_freqs(inv_IAF_ind);
    
    Rvis_IAF = alpha_freqs(Rvis_IAF_ind);
    Rinv_IAF = alpha_freqs(Rinv_IAF_ind);
    Lvis_IAF = alpha_freqs(Lvis_IAF_ind);
    Linv_IAF = alpha_freqs(Linv_IAF_ind);
    Hvis_IAF = alpha_freqs(Hvis_IAF_ind);
    Hinv_IAF = alpha_freqs(Hinv_IAF_ind);
    
    powatIAF_table = [R_powatIAF' L_powatIAF' H_powatIAF' vis_powatIAF' inv_powatIAF' Rvis_powatIAF' Rinv_powatIAF' Lvis_powatIAF' Linv_powatIAF' Hvis_powatIAF' Hinv_powatIAF'];
    IAF_table = [R_IAF' L_IAF' H_IAF' vis_IAF' inv_IAF' Rvis_IAF' Rinv_IAF' Lvis_IAF' Linv_IAF' Hvis_IAF' Hinv_IAF'];
    
    if stat_win == 1
        GroupFFTdata_name = 'GFS_C_30subjs_GroupFFTpowspect_preTarget.mat';
    elseif stat_win == 2
        GroupFFTdata_name = 'GFS_C_30subjs_GroupFFTpowspect_postTarget.mat';
    elseif stat_win == 3
        GroupFFTdata_name = 'GFS_C_30subjs_GroupFFTpowspect_preRDM.mat';
    elseif stat_win == 4
        GroupFFTdata_name = 'GFS_C_30subjs_GroupFFTpowspect_postRDM.mat';
    elseif stat_win == 5
        GroupFFTdata_name = 'GFS_C_30subjs_GroupFFTpowspect_postRDM1s_halfwin.mat';
    end;

    save([rawdata_path GroupFFTdata_name], 'plotfreqs', 'R_FFT', 'Rvis_FFT', 'Rinv_FFT', 'L_FFT', 'Lvis_FFT', 'Linv_FFT', 'H_FFT', 'Hvis_FFT', 'Hinv_FFT', 'vis_FFT', 'inv_FFT', 'R_pow_mean', 'L_pow_mean', 'H_pow_mean', 'vis_pow_mean', 'inv_pow_mean', 'Rvis_pow_mean', 'Rinv_pow_mean', 'Lvis_pow_mean', 'Linv_pow_mean', 'Hvis_pow_mean', 'Hinv_pow_mean', 'powatIAF_table', 'IAF_table', '-v7.3');

end;

