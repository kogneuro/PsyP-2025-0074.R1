%% HEP
% https://www.fieldtriptoolbox.org/tutorial/preprocessing_erp/
% https://www.fieldtriptoolbox.org/tutorial/eventrelatedaveraging/#timelockanalysis
% https://www.fieldtriptoolbox.org/workshop/paris2019/handson_groupanalysis/

% Statistics
% https://www.fieldtriptoolbox.org/tutorial/cluster_permutation_timelock/
% https://www.fieldtriptoolbox.org/tutorial/eventrelatedstatistics/
% https://benediktehinger.de/blog/science/statistics-cluster-permutation-test/
% https://www.fieldtriptoolbox.org/example/threshold_free_cluster_enhancement/
% https://benediktehinger.de/blog/science/threshold-free-cluster-enhancement-explained/
% https://www.fieldtriptoolbox.org/faq/should_I_use_t_or_F_values_for_cluster-based_permutation_tests/
% https://www.fieldtriptoolbox.org/faq/how_can_i_test_an_interaction_effect_using_cluster-based_permutation_tests/
% https://www.fieldtriptoolbox.org/faq/how_not_to_interpret_results_from_a_cluster-based_permutation_test/

% https://stats.stackexchange.com/questions/134434/is-it-wise-to-use-permutation-test-with-many-electrodes-and-many-conditions
% 2x3 anova in cluster analysis: https://mailman.science.ru.nl/pipermail/fieldtrip/2011-December/017428.html
% 2x3 ANOVA depsamplesHotTsqr: https://mailman.science.ru.nl/pipermail/fieldtrip/2016-December/037075.html
% 2x2 depsamplesF: https://mailman.science.ru.nl/pipermail/fieldtrip/2011-January/003447.html
% My questions on mailing list:
% https://mailman.science.ru.nl/pipermail/fieldtrip/2024-April/042463.html
% https://mailman.science.ru.nl/pipermail/fieldtrip/2024-May/042484.html

% https://meg.univ-amu.fr/wiki/MEG:ANOVA_dans_Fieldtrip
% https://de.mathworks.com/matlabcentral/fileexchange/2844-hotellingt2

% Miscellaneous:
% https://www.fieldtriptoolbox.org/faq/how_can_i_test_for_correlations_between_neuronal_data_and_quantitative_stimulus_and_behavioural_variables/
% https://www.fieldtriptoolbox.org/example/samplesize/
% https://www.fieldtriptoolbox.org/example/effectsize/

%% INDIVIDUAL HEP ANALYSIS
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
ECG_savepath = '';
VCC_savepath = '';


% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H']; 

%%
Rinvis_trials = [];
Rvis_trials = [];
Linvis_trials = [];
Lvis_trials = [];
Hinvis_trials = [];
Hvis_trials = [];

trial_count_table = table('Size', [size(subjects,1), 7], 'VariableTypes', ["string", "double", "double", "double", "double", "double", "double"], 'VariableNames', ["Subj", "Rvis", "Rinv", "Lvis", "Linv", "Hvis", "Hinv"]);

for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************

        % Load artifact corrected EEG data
        datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx) '*_final'];
        curdatafile = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type 
        load(curdatafile.name);

        cfg = [];
        cfg.channel = 'ECG1'; 

        
        ECGchannel = ft_selectdata(cfg, ac_data);

        fs = double(int64(ECGchannel.fsample)); % sampling frequency

        gr = 0; % graphical display from pt_rpeaks.m
        
        % For saving HEP trial inds and Tpeak timings
        trials_kept = [];
        Tpeak_timings = [];

        % Create empty structs for storing processed ECG data
        ECGfid_data              = {}; % new data struct
        ECGfid_data.Type         = []; % Run type
        ECGfid_data.Subject      = []; % Subject number
        ECGfid_data.fs           = []; % Sampling frequency

        ECGfid_data.Type    = runtypes(run_idx);
        ECGfid_data.Subject = subjects(sub_idx, :);
        ECGfid_data.fs      = fs;

        if strcmp(runtypes(run_idx), 'R') | strcmp(runtypes(run_idx), 'L') | strcmp(runtypes(run_idx), 'H')
            % Invisible / target disappeared
            ECGfid_data.inv          = {}; % sub struct for invisible / target disappeared trials

            % Target Visible
            ECGfid_data.vis          = {}; % sub struct for target visible trials

        end;

        for k = 1:numel(ECGchannel.trialinfo)
            ecg_curr = ECGchannel.trial{k}(1, :); % ECG data
   
            %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % Pan & Tompkins, 1985

            [Rpeak_amp_raw, Rpeak_i_raw, Rpeak_delay, ecg_h] = pt_rpeaks(ecg_curr, fs, gr);

            % R-peak indices in seconds
            Rpeak_i_secs  = Rpeak_i_raw/fs;

             %%%%%%%% QPST fiducial points detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             % Leutheuser et al., 2016

             outPQST_baseline  = PQSTdetection(Rpeak_i_secs, Rpeak_i_raw, fs, ecg_h);

             % Transfer data to structs for saving
             % could change function output in order to pre-assign these variables while running function
             % P-peaks
             Ppeak_amp_raw  = [outPQST_baseline.P_amp_raw]; % amplitude of P peaks
             Ppeak_i_secs   = [outPQST_baseline.P_i_sec]; % indices of P peaks in seconds
             Ppeak_i_raw    = [outPQST_baseline.P_i_raw]; % indices of P peaks

             % Q-peaks
             Qpeak_amp_raw  = [outPQST_baseline.Q_amp_raw]; % amplitude of Q peaks
             Qpeak_i_secs   = [outPQST_baseline.Q_i_sec]; % indices of Q peaks in seconds
             Qpeak_i_raw    = [outPQST_baseline.Q_i_raw]; % indices of Q peaks

             % S-peaks
             Speak_amp_raw  = [outPQST_baseline.S_amp_raw]; % amplitude of S peaks
             Speak_i_secs   = [outPQST_baseline.S_i_sec]; % indices of S peaks in seconds
             Speak_i_raw    = [outPQST_baseline.S_i_raw]; % indices of S peaks

             % T-peaks
             Tpeak_amp_raw  = [outPQST_baseline.T_amp_raw]; % amplitude of T peaks
             Tpeak_i_secs   = [outPQST_baseline.T_i_sec]; % indices of T peaks in seconds
             Tpeak_i_raw    = [outPQST_baseline.T_i_raw]; % indices of T peaks

             %%%%%%%% Tend and Pbegin detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             % Vázquez-Seisdedos et al., 2011

             [Tend_i_raw, Tend_i_secs, Tend_amp_raw]       = WaveendDetection('T', outPQST_baseline.T_i_raw, outPQST_baseline.T_i_sec, outPQST_baseline.T_amp_raw, fs, ecg_h, 0);

             [Pbegin_i_raw, Pbegin_i_secs, Pbegin_amp_raw] = WaveendDetection('P', outPQST_baseline.P_i_raw, outPQST_baseline.P_i_sec, outPQST_baseline.P_amp_raw, fs, ecg_h, 0);

             RDMonset = 3*fs; % RDM onset happens 3 s into trial
             u = ceil(RDMonset-(0.4*fs)); % find T peak which was at least 400 ms before RDM onset

             max_Tpeak = max(Tpeak_i_raw(Tpeak_i_raw<u));

             
             %%%% Rule 1 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             if max_Tpeak > ceil(1.3*fs) % Find T peak which was between 1300 ms (300 ms after target onset) and 2600 ms (400 ms before RDM onset) of the trial. If none exists then exclude trial.
                 curr_T_secs = Tpeak_i_secs(Tpeak_i_raw == max_Tpeak); % Find current T peak in seconds

                 curr_Tend_secs = Tend_i_secs(Tpeak_i_raw == max_Tpeak); % Find current Tend in seconds

                 Tpeak_ind = find(Tpeak_i_raw == max_Tpeak);
                 next_Pbegin_secs = Pbegin_i_secs(Tpeak_ind + 1);

                if next_Pbegin_secs - curr_T_secs > 0.2344 & curr_Tend_secs - curr_T_secs < 0.1328 % rule 2 - next P begin should be at least 0.2344 s away from the Tpeak and Tend should be no more than 0.1328 s away from Tpeak
                     trials_kept = [trials_kept k]; % index of trial being kept
    
                     Tpeak_timings = [Tpeak_timings; Tpeak_i_raw(Tpeak_i_raw == max_Tpeak)-(1*fs) Tpeak_i_raw(Tpeak_i_raw == max_Tpeak)+(2*fs)]; % Note time period 1000 ms before and 2000 ms after T peak
    
                end;
             end;

             
        end;

        if ~isempty(trials_kept)
            cfg          = [];
            cfg.channel  = 'all';
            cfg.trials   = trials_kept;
    
            EEGtrials_wTpeak = ft_selectdata(cfg, ac_data); % Exclude trials without T peak in the given time range
    
            cfg           = [];
            cfg.channel   = 'all';
            cfg.trials    = 'all';
            cfg.begsample = Tpeak_timings(:,1); 
            cfg.endsample = Tpeak_timings(:,2);
    
            HEPtrials = ft_redefinetrial(cfg, EEGtrials_wTpeak); % Then redefine trial according to noted time periods for HEP analysis
    
            for idx = 1:length(HEPtrials.time)
                HEPtrials.time(1,idx) = {-1:1/fs:2}; % values in seconds
            end;
            
            
            if ~isempty(find(HEPtrials.trialinfo == 1.111))
                cfg = [];
                cfg.channel = 'EEG';
                cfg.trials = find(HEPtrials.trialinfo == 1.111);
                visible = ft_selectdata(cfg, HEPtrials);

                cfg          = [];
                if strcmp(subjects(sub_idx, :), '0034') && strcmp(runtypes(run_idx), 'R')
                    cfg.channel = 'ECG2';
                else
                    cfg.channel = 'ECG1';
                end;
                cfg.trials = find(HEPtrials.trialinfo == 1.111);

                ecg_vis_struct = ft_selectdata(cfg, HEPtrials);

                GFS_vis_trials = find(HEPtrials.trialinfo == 1.111);

                cfg = [];
                avg_ECG_vis = ft_timelockanalysis(cfg, ecg_vis_struct);
                
                for k = 1:numel(ecg_vis_struct.trialinfo) % loop for processing trials where target remained visible **************************************************************
                    
                    ecg_vis = ecg_vis_struct.trial{k};
                    

                    %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Pan & Tompkins, 1985

                    [Rpeak_amp_raw_vis, Rpeak_i_raw_vis, ECGfid_data.vis{end+1}.Rpeak_delay, ECGfid_data.vis{end+1}.ecg_h] = pt_rpeaks(ecg_vis, fs, gr);

                    % R-peak indices in seconds
                    Rpeak_i_secs_vis  = Rpeak_i_raw_vis/fs; % pre-RDM onset

                    ECGfid_data.vis{end}.trialnum = GFS_vis_trials(k);              % trial number

                    RDMonset_ind = dsearchn(ecg_vis_struct.time{1,k}', 4); % index of RDM onset
                    ECGfid_data.vis{end}.RDMonset_ind = RDMonset_ind;

                    % Pre-RDM
                    preRDM_inds = find(Rpeak_i_secs_vis < 4);     % pre-RDM R-peaks indices in Rpeak_i_secs_vis
                    ECGfid_data.vis{end}.preRDM_inds = preRDM_inds;

                    ECGfid_data.vis{end}.preRDM.ecg_h = ECGfid_data.vis{end}.ecg_h(1:RDMonset_ind); % pre-RDM ECG

                    % Post-RDM
                    postRDM_inds = find(Rpeak_i_secs_vis > 4);    % post-RDM R-peaks indices in Rpeak_i_secs_vis
                    ECGfid_data.vis{end}.postRDM_inds = postRDM_inds;

                    ECGfid_data.vis{end}.postRDM.ecg_h = ECGfid_data.vis{end}.ecg_h((RDMonset_ind+1):end); % post-RDM ECG

                    %%%%%%%% QPST fiducial points detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Leutheuser et al., 2016

                    outPQST_vis  = PQSTdetection(Rpeak_i_secs_vis, Rpeak_i_raw_vis, fs, ECGfid_data.vis{end}.ecg_h);

                    % Transfer data to structs for saving later
                    % P-peaks
                    Ppeak_amp_raw_vis  = [outPQST_vis.P_amp_raw]; % amplitude of P peaks
                    Ppeak_i_secs_vis   = [outPQST_vis.P_i_sec]; % indices of P peaks in seconds
                    Ppeak_i_raw_vis    = [outPQST_vis.P_i_raw]; % indices of P peaks

                    % Q-peaks
                    Qpeak_amp_raw_vis  = [outPQST_vis.Q_amp_raw]; % amplitude of Q peaks
                    Qpeak_i_secs_vis   = [outPQST_vis.Q_i_sec]; % indices of Q peaks in seconds
                    Qpeak_i_raw_vis    = [outPQST_vis.Q_i_raw]; % indices of Q peaks

                    % S-peaks
                    Speak_amp_raw_vis  = [outPQST_vis.S_amp_raw]; % amplitude of S peaks
                    Speak_i_secs_vis   = [outPQST_vis.S_i_sec]; % indices of S peaks in seconds
                    Speak_i_raw_vis    = [outPQST_vis.S_i_raw]; % indices of S peaks

                    % T-peaks
                    Tpeak_amp_raw_vis  = [outPQST_vis.T_amp_raw]; % amplitude of T peaks
                    Tpeak_i_secs_vis   = [outPQST_vis.T_i_sec]; % indices of T peaks in seconds
                    Tpeak_i_raw_vis    = [outPQST_vis.T_i_raw]; % indices of T peaks

                    %%%%%%%% Tend and Pbegin detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Vázquez-Seisdedos et al., 2011

                    [Tend_i_raw_vis, Tend_i_secs_vis, Tend_amp_raw_vis]       = WaveendDetection('T', outPQST_vis.T_i_raw, outPQST_vis.T_i_sec, outPQST_vis.T_amp_raw, fs, ECGfid_data.vis{end}.ecg_h, 0, 0);

                    [Pbegin_i_raw_vis, Pbegin_i_secs_vis, Pbegin_amp_raw_vis] = WaveendDetection('P', outPQST_vis.P_i_raw, outPQST_vis.P_i_sec, outPQST_vis.P_amp_raw, fs, ECGfid_data.vis{end}.ecg_h, 0, 0);

                    %%%%%%%% Fiducial points summary %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Tables containing amplitudes of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_amp_raw_vis", "Ppeak_amp_raw_vis", "Qpeak_amp_raw_vis", "Rpeak_amp_raw_vis", "Speak_amp_raw_vis", "Tpeak_amp_raw_vis", "Tend_amp_raw_vis"];
                    ECGfid_data.vis{end}.fiducial_summary_amp_raw = table(Pbegin_amp_raw_vis', Ppeak_amp_raw_vis', Qpeak_amp_raw_vis', Rpeak_amp_raw_vis', Speak_amp_raw_vis', Tpeak_amp_raw_vis', Tend_amp_raw_vis','VariableNames',varNames);

                    varNames = ["Pbegin_amp_raw_vis_preRDM", "Ppeak_amp_raw_vis_preRDM", "Qpeak_amp_raw_vis_preRDM", "Rpeak_amp_raw_vis_preRDM", "Speak_amp_raw_vis_preRDM", "Tpeak_amp_raw_vis_preRDM", "Tend_amp_raw_vis_preRDM"];
                    ECGfid_data.vis{end}.preRDM.fiducial_summary_amp_raw  = table(Pbegin_amp_raw_vis(preRDM_inds)', Ppeak_amp_raw_vis(preRDM_inds)', Qpeak_amp_raw_vis(preRDM_inds)', Rpeak_amp_raw_vis(preRDM_inds)', Speak_amp_raw_vis(preRDM_inds)', Tpeak_amp_raw_vis(preRDM_inds)', Tend_amp_raw_vis(preRDM_inds)','VariableNames',varNames);

                    varNames = ["Pbegin_amp_raw_vis_postRDM", "Ppeak_amp_raw_vis_postRDM", "Qpeak_amp_raw_vis_postRDM", "Rpeak_amp_raw_vis_postRDM", "Speak_amp_raw_vis_postRDM", "Tpeak_amp_raw_vis_postRDM", "Tend_amp_raw_vis_postRDM"];
                    ECGfid_data.vis{end}.postRDM.fiducial_summary_amp_raw = table(Pbegin_amp_raw_vis(postRDM_inds)', Ppeak_amp_raw_vis(postRDM_inds)', Qpeak_amp_raw_vis(postRDM_inds)', Rpeak_amp_raw_vis(postRDM_inds)', Speak_amp_raw_vis(postRDM_inds)', Tpeak_amp_raw_vis(postRDM_inds)', Tend_amp_raw_vis(postRDM_inds)','VariableNames',varNames);


                    %%%% Tables containing indices of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_i_raw_vis", "Ppeak_i_raw_vis", "Qpeak_i_raw_vis", "Rpeak_i_raw_vis", "Speak_i_raw_vis", "Tpeak_i_raw_vis", "Tend_i_raw_vis"];
                    ECGfid_data.vis{end}.fiducial_summary_i_raw = table(Pbegin_i_raw_vis', Ppeak_i_raw_vis', Qpeak_i_raw_vis', Rpeak_i_raw_vis', Speak_i_raw_vis', Tpeak_i_raw_vis', Tend_i_raw_vis','VariableNames',varNames);

                    varNames = ["Pbegin_i_raw_vis_preRDM", "Ppeak_i_raw_vis_preRDM", "Qpeak_i_raw_vis_preRDM", "Rpeak_i_raw_vis_preRDM", "Speak_i_raw_vis_preRDM", "Tpeak_i_raw_vis_preRDM", "Tend_i_raw_vis_preRDM"];
                    ECGfid_data.vis{end}.preRDM.fiducial_summary_i_raw  = table(Pbegin_i_raw_vis(preRDM_inds)', Ppeak_i_raw_vis(preRDM_inds)', Qpeak_i_raw_vis(preRDM_inds)', Rpeak_i_raw_vis(preRDM_inds)', Speak_i_raw_vis(preRDM_inds)', Tpeak_i_raw_vis(preRDM_inds)', Tend_i_raw_vis(preRDM_inds)','VariableNames',varNames);

                    % Post-RDM indices have to be shifted for segmented data (otherwise, indexing is relative to whole trial data)
                    varNames = ["Pbegin_i_raw_vis_postRDM", "Ppeak_i_raw_vis_postRDM", "Qpeak_i_raw_vis_postRDM", "Rpeak_i_raw_vis_postRDM", "Speak_i_raw_vis_postRDM", "Tpeak_i_raw_vis_postRDM", "Tend_i_raw_vis_postRDM"];
                    ECGfid_data.vis{end}.postRDM.fiducial_summary_i_raw = table((Pbegin_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Ppeak_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Qpeak_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Rpeak_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Speak_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Tpeak_i_raw_vis(postRDM_inds)-RDMonset_ind)', (Tend_i_raw_vis(postRDM_inds)-RDMonset_ind)','VariableNames',varNames);


                    %%%% Tables containing indices in seconds of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_i_secs_vis", "Ppeak_i_secs_vis", "Qpeak_i_secs_vis", "Rpeak_i_secs_vis", "Speak_i_secs_vis", "Tpeak_i_secs_vis", "Tend_i_secs_vis"];
                    ECGfid_data.vis{end}.fiducial_summary_i_secs = table(Pbegin_i_secs_vis', Ppeak_i_secs_vis', Qpeak_i_secs_vis', Rpeak_i_secs_vis', Speak_i_secs_vis', Tpeak_i_secs_vis', Tend_i_secs_vis','VariableNames',varNames);

                    varNames = ["Pbegin_i_secs_vis_preRDM", "Ppeak_i_secs_vis_preRDM", "Qpeak_i_secs_vis_preRDM", "Rpeak_i_secs_vis_preRDM", "Speak_i_secs_vis_preRDM", "Tpeak_i_secs_vis_preRDM", "Tend_i_secs_vis_preRDM"];
                    ECGfid_data.vis{end}.preRDM.fiducial_summary_i_secs  = table(Pbegin_i_secs_vis(preRDM_inds)', Ppeak_i_secs_vis(preRDM_inds)', Qpeak_i_secs_vis(preRDM_inds)', Rpeak_i_secs_vis(preRDM_inds)', Speak_i_secs_vis(preRDM_inds)', Tpeak_i_secs_vis(preRDM_inds)', Tend_i_secs_vis(preRDM_inds)','VariableNames',varNames);

                    % Post-RDM indices have to be shifted for segmented data (otherwise, indexing is relative to whole trial data)
                    varNames = ["Pbegin_i_secs_vis_postRDM", "Ppeak_i_secs_vis_postRDM", "Qpeak_i_secs_vis_postRDM", "Rpeak_i_secs_vis_postRDM", "Speak_i_secs_vis_postRDM", "Tpeak_i_secs_vis_postRDM", "Tend_i_secs_vis_postRDM"];
                    ECGfid_data.vis{end}.postRDM.fiducial_summary_i_secs = table((Pbegin_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Ppeak_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Qpeak_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Rpeak_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Speak_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Tpeak_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))', (Tend_i_secs_vis(postRDM_inds)-(RDMonset_ind/fs))','VariableNames',varNames);

                end;
            end;
            
            if ~isempty(find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))
                cfg = [];
                cfg.channel = 'EEG';
                cfg.trials = find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01);
                invisible = ft_selectdata(cfg, HEPtrials);

                cfg          = [];
                cfg.channel = 'ECG1';

                cfg.trials = find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01);

                ecg_inv_struct = ft_selectdata(cfg, HEPtrials);

                GFS_inv_trials = find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01);

                cfg = [];
                avg_ECG_inv = ft_timelockanalysis(cfg, ecg_inv_struct);
                
                for k = 1:numel(ecg_inv_struct.trialinfo) % loop for processing trials where target disappeared **************************************************************
                    
                    ecg_inv = ecg_inv_struct.trial{k};
                    

                    %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Pan & Tompkins, 1985

                    [Rpeak_amp_raw_inv, Rpeak_i_raw_inv, ECGfid_data.inv{end+1}.Rpeak_delay, ECGfid_data.inv{end+1}.ecg_h] = pt_rpeaks(ecg_inv, fs, gr);

                    % R-peak indices in seconds
                    Rpeak_i_secs_inv  = Rpeak_i_raw_inv/fs; % pre-RDM onset

                    ECGfid_data.inv{end}.trialnum = GFS_inv_trials(k);              % trial number

                    RDMonset_ind = dsearchn(ecg_inv_struct.time{1,k}', 4); % index of RDM onset
                    ECGfid_data.inv{end}.RDMonset_ind = RDMonset_ind;

                    % Pre-RDM
                    preRDM_inds = find(Rpeak_i_secs_inv < 4);     % pre-RDM R-peaks indices in Rpeak_i_secs_inv
                    ECGfid_data.inv{end}.preRDM_inds = preRDM_inds;

                    ECGfid_data.inv{end}.preRDM.ecg_h = ECGfid_data.inv{end}.ecg_h(1:RDMonset_ind); % pre-RDM ECG

                    % Post-RDM
                    postRDM_inds = find(Rpeak_i_secs_inv > 4);    % post-RDM R-peaks indices in Rpeak_i_secs_inv
                    ECGfid_data.inv{end}.postRDM_inds = postRDM_inds;

                    ECGfid_data.inv{end}.postRDM.ecg_h = ECGfid_data.inv{end}.ecg_h((RDMonset_ind+1):end); % post-RDM ECG

                    %%%%%%%% QPST fiducial points detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Leutheuser et al., 2016

                    outPQST_inv  = PQSTdetection(Rpeak_i_secs_inv, Rpeak_i_raw_inv, fs, ECGfid_data.inv{end}.ecg_h);

                    % Transfer data to structs for saving later
                    % P-peaks
                    Ppeak_amp_raw_inv  = [outPQST_inv.P_amp_raw]; % amplitude of P peaks
                    Ppeak_i_secs_inv   = [outPQST_inv.P_i_sec]; % indices of P peaks in seconds
                    Ppeak_i_raw_inv    = [outPQST_inv.P_i_raw]; % indices of P peaks

                    % Q-peaks
                    Qpeak_amp_raw_inv  = [outPQST_inv.Q_amp_raw]; % amplitude of Q peaks
                    Qpeak_i_secs_inv   = [outPQST_inv.Q_i_sec]; % indices of Q peaks in seconds
                    Qpeak_i_raw_inv    = [outPQST_inv.Q_i_raw]; % indices of Q peaks

                    % S-peaks
                    Speak_amp_raw_inv  = [outPQST_inv.S_amp_raw]; % amplitude of S peaks
                    Speak_i_secs_inv   = [outPQST_inv.S_i_sec]; % indices of S peaks in seconds
                    Speak_i_raw_inv    = [outPQST_inv.S_i_raw]; % indices of S peaks

                    % T-peaks
                    Tpeak_amp_raw_inv  = [outPQST_inv.T_amp_raw]; % amplitude of T peaks
                    Tpeak_i_secs_inv   = [outPQST_inv.T_i_sec]; % indices of T peaks in seconds
                    Tpeak_i_raw_inv    = [outPQST_inv.T_i_raw]; % indices of T peaks

                    %%%%%%%% Tend and Pbegin detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Vázquez-Seisdedos et al., 2011

                    [Tend_i_raw_inv, Tend_i_secs_inv, Tend_amp_raw_inv]       = WaveendDetection('T', outPQST_inv.T_i_raw, outPQST_inv.T_i_sec, outPQST_inv.T_amp_raw, fs, ECGfid_data.inv{end}.ecg_h, 0, 0);

                    [Pbegin_i_raw_inv, Pbegin_i_secs_inv, Pbegin_amp_raw_inv] = WaveendDetection('P', outPQST_inv.P_i_raw, outPQST_inv.P_i_sec, outPQST_inv.P_amp_raw, fs, ECGfid_data.inv{end}.ecg_h, 0, 0);

                    %%%%%%%% Fiducial points summary %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Tables containing amplitudes of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_amp_raw_inv", "Ppeak_amp_raw_inv", "Qpeak_amp_raw_inv", "Rpeak_amp_raw_inv", "Speak_amp_raw_inv", "Tpeak_amp_raw_inv", "Tend_amp_raw_inv"];
                    ECGfid_data.inv{end}.fiducial_summary_amp_raw = table(Pbegin_amp_raw_inv', Ppeak_amp_raw_inv', Qpeak_amp_raw_inv', Rpeak_amp_raw_inv', Speak_amp_raw_inv', Tpeak_amp_raw_inv', Tend_amp_raw_inv','VariableNames',varNames);

                    varNames = ["Pbegin_amp_raw_inv_preRDM", "Ppeak_amp_raw_inv_preRDM", "Qpeak_amp_raw_inv_preRDM", "Rpeak_amp_raw_inv_preRDM", "Speak_amp_raw_inv_preRDM", "Tpeak_amp_raw_inv_preRDM", "Tend_amp_raw_inv_preRDM"];
                    ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw  = table(Pbegin_amp_raw_inv(preRDM_inds)', Ppeak_amp_raw_inv(preRDM_inds)', Qpeak_amp_raw_inv(preRDM_inds)', Rpeak_amp_raw_inv(preRDM_inds)', Speak_amp_raw_inv(preRDM_inds)', Tpeak_amp_raw_inv(preRDM_inds)', Tend_amp_raw_inv(preRDM_inds)','VariableNames',varNames);

                    varNames = ["Pbegin_amp_raw_inv_postRDM", "Ppeak_amp_raw_inv_postRDM", "Qpeak_amp_raw_inv_postRDM", "Rpeak_amp_raw_inv_postRDM", "Speak_amp_raw_inv_postRDM", "Tpeak_amp_raw_inv_postRDM", "Tend_amp_raw_inv_postRDM"];
                    ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw = table(Pbegin_amp_raw_inv(postRDM_inds)', Ppeak_amp_raw_inv(postRDM_inds)', Qpeak_amp_raw_inv(postRDM_inds)', Rpeak_amp_raw_inv(postRDM_inds)', Speak_amp_raw_inv(postRDM_inds)', Tpeak_amp_raw_inv(postRDM_inds)', Tend_amp_raw_inv(postRDM_inds)','VariableNames',varNames);


                    %%%% Tables containing indices of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_i_raw_inv", "Ppeak_i_raw_inv", "Qpeak_i_raw_inv", "Rpeak_i_raw_inv", "Speak_i_raw_inv", "Tpeak_i_raw_inv", "Tend_i_raw_inv"];
                    ECGfid_data.inv{end}.fiducial_summary_i_raw = table(Pbegin_i_raw_inv', Ppeak_i_raw_inv', Qpeak_i_raw_inv', Rpeak_i_raw_inv', Speak_i_raw_inv', Tpeak_i_raw_inv', Tend_i_raw_inv','VariableNames',varNames);

                    varNames = ["Pbegin_i_raw_inv_preRDM", "Ppeak_i_raw_inv_preRDM", "Qpeak_i_raw_inv_preRDM", "Rpeak_i_raw_inv_preRDM", "Speak_i_raw_inv_preRDM", "Tpeak_i_raw_inv_preRDM", "Tend_i_raw_inv_preRDM"];
                    ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw  = table(Pbegin_i_raw_inv(preRDM_inds)', Ppeak_i_raw_inv(preRDM_inds)', Qpeak_i_raw_inv(preRDM_inds)', Rpeak_i_raw_inv(preRDM_inds)', Speak_i_raw_inv(preRDM_inds)', Tpeak_i_raw_inv(preRDM_inds)', Tend_i_raw_inv(preRDM_inds)','VariableNames',varNames);

                    % Post-RDM indices have to be shifted for segmented data (otherwise, indexing is relative to whole trial data)
                    varNames = ["Pbegin_i_raw_inv_postRDM", "Ppeak_i_raw_inv_postRDM", "Qpeak_i_raw_inv_postRDM", "Rpeak_i_raw_inv_postRDM", "Speak_i_raw_inv_postRDM", "Tpeak_i_raw_inv_postRDM", "Tend_i_raw_inv_postRDM"];
                    ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw = table((Pbegin_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Ppeak_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Qpeak_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Rpeak_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Speak_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Tpeak_i_raw_inv(postRDM_inds)-RDMonset_ind)', (Tend_i_raw_inv(postRDM_inds)-RDMonset_ind)','VariableNames',varNames);


                    %%%% Tables containing indices in seconds of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_i_secs_inv", "Ppeak_i_secs_inv", "Qpeak_i_secs_inv", "Rpeak_i_secs_inv", "Speak_i_secs_inv", "Tpeak_i_secs_inv", "Tend_i_secs_inv"];
                    ECGfid_data.inv{end}.fiducial_summary_i_secs = table(Pbegin_i_secs_inv', Ppeak_i_secs_inv', Qpeak_i_secs_inv', Rpeak_i_secs_inv', Speak_i_secs_inv', Tpeak_i_secs_inv', Tend_i_secs_inv','VariableNames',varNames);

                    varNames = ["Pbegin_i_secs_inv_preRDM", "Ppeak_i_secs_inv_preRDM", "Qpeak_i_secs_inv_preRDM", "Rpeak_i_secs_inv_preRDM", "Speak_i_secs_inv_preRDM", "Tpeak_i_secs_inv_preRDM", "Tend_i_secs_inv_preRDM"];
                    ECGfid_data.inv{end}.preRDM.fiducial_summary_i_secs  = table(Pbegin_i_secs_inv(preRDM_inds)', Ppeak_i_secs_inv(preRDM_inds)', Qpeak_i_secs_inv(preRDM_inds)', Rpeak_i_secs_inv(preRDM_inds)', Speak_i_secs_inv(preRDM_inds)', Tpeak_i_secs_inv(preRDM_inds)', Tend_i_secs_inv(preRDM_inds)','VariableNames',varNames);

                    % Post-RDM indices have to be shifted for segmented data (otherwise, indexing is relative to whole trial data)
                    varNames = ["Pbegin_i_secs_inv_postRDM", "Ppeak_i_secs_inv_postRDM", "Qpeak_i_secs_inv_postRDM", "Rpeak_i_secs_inv_postRDM", "Speak_i_secs_inv_postRDM", "Tpeak_i_secs_inv_postRDM", "Tend_i_secs_inv_postRDM"];
                    ECGfid_data.inv{end}.postRDM.fiducial_summary_i_secs = table((Pbegin_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Ppeak_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Qpeak_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Rpeak_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Speak_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Tpeak_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))', (Tend_i_secs_inv(postRDM_inds)-(RDMonset_ind/fs))','VariableNames',varNames);

                end;
            end;
            
            if ~isempty(find(HEPtrials.trialinfo == 1.111 | (HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01)))
                visinvis = [];
                cfg.channel = 'EEG';
                cfg.trials = find(HEPtrials.trialinfo == 1.111 | (HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01));
                visinvis = ft_selectdata(cfg, HEPtrials); 


                cfg          = [];
                cfg.channel = 'ECG1';

                cfg.trials = find(HEPtrials.trialinfo == 1.111 | (HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01));

                ecg_visinv_struct = ft_selectdata(cfg, HEPtrials);

                GFS_visinv_trials = find(HEPtrials.trialinfo == 1.111 | (HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01));

                cfg = [];
                avg_ECG_visinv = ft_timelockanalysis(cfg, ecg_visinv_struct);
            end;
            
            cfg = [];
            if ~isempty(find(HEPtrials.trialinfo == 1.111))
                avg_vis = ft_timelockanalysis(cfg, visible);
            end;

            if ~isempty(find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))
                avg_invis = ft_timelockanalysis(cfg, invisible);
            end;

            if ~isempty(find(HEPtrials.trialinfo == 1.111 | (HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))) 
                avg_visinvis = ft_timelockanalysis(cfg, visinvis);
            end;

            HEPdata_name = [curdatafile.name(1:18), 'HEPdata_nobaseCorr'];
    
            save([wheretosave HEPdata_name], 'trials_kept', 'Tpeak_timings','HEPtrials', 'visible', 'invisible', 'avg_vis', 'avg_invis', 'avg_visinvis', '-v7.3'); 
            
            rpeak_name = [ECG_savepath,  curdatafile.name(1:18), 'ECG_PQRST_HEP_noBaseCorr.mat'];   

            save(rpeak_name, 'ECGfid_data');

            VCC_name = [VCC_savepath,  curdatafile.name(1:18), 'VCC_noBaseCorr.mat'];

            save(VCC_name, 'avg_ECG_vis', 'avg_ECG_inv', 'avg_ECG_visinv');


            if strcmp(runtypes(run_idx), 'R')
                Rinvis_trials = [Rinvis_trials; numel(find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))];
                Rvis_trials = [Rvis_trials; numel(find(HEPtrials.trialinfo == 1.111))];
            elseif strcmp(runtypes(run_idx), 'L')
                Linvis_trials = [Linvis_trials; numel(find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))];
                Lvis_trials = [Lvis_trials; numel(find(HEPtrials.trialinfo == 1.111))];
            elseif strcmp(runtypes(run_idx), 'H')
                Hinvis_trials = [Hinvis_trials; numel(find(HEPtrials.trialinfo == 1 | HEPtrials.trialinfo == 1.01))];
                Hvis_trials = [Hvis_trials; numel(find(HEPtrials.trialinfo == 1.111))];
            end;

        else
            if strcmp(runtypes(run_idx), 'R')
                Rinvis_trials = [Rinvis_trials; 0];
                Rvis_trials = [Rvis_trials; 0];
            elseif strcmp(runtypes(run_idx), 'L')
                Linvis_trials = [Linvis_trials; 0];
                Lvis_trials = [Lvis_trials; 0];
            elseif strcmp(runtypes(run_idx), 'H')
                Hinvis_trials = [Hinvis_trials; 0];
                Hvis_trials = [Hvis_trials; 0];
            end;

        end;
    end;
end;




%% GROUP HEP ANALYSIS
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

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H'];  


%%
for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
    
        datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx)];
        
        curdatafile = dir([datafilenames '*nobaseCorr.mat']); % load all .mat files corresponding to current subject and run type 
        dum = load(curdatafile.name, 'avg_vis', 'avg_invis', 'avg_visinvis');

        if strcmp(runtypes(run_idx), 'R')
            Rinvis_HEP{sub_idx} = dum.avg_invis;
            Rvis_HEP{sub_idx} = dum.avg_vis;

            R_HEP{sub_idx} = dum.avg_visinvis;

        elseif strcmp(runtypes(run_idx), 'L')
            Linvis_HEP{sub_idx} = dum.avg_invis;
            Lvis_HEP{sub_idx} = dum.avg_vis;

            L_HEP{sub_idx} = dum.avg_visinvis;

        elseif strcmp(runtypes(run_idx), 'H')
            Hinvis_HEP{sub_idx} = dum.avg_invis;
            Hvis_HEP{sub_idx} = dum.avg_vis;

            H_HEP{sub_idx} = dum.avg_visinvis;

        end;

        vis_HEP{sub_idx} = dum.avg_vis;
        invis_HEP{sub_idx} = dum.avg_invis;

        clear dum
  
    end;
end;

cfg = [];

% Main effect of cycling
GHEP_R = ft_timelockgrandaverage(cfg, R_HEP{:});
GHEP_L = ft_timelockgrandaverage(cfg, L_HEP{:});
% % GHEP_H = ft_timelockgrandaverage(cfg, H_HEP{:});

% Main effect of perception
GHEP_vis = ft_timelockgrandaverage(cfg, vis_HEP{:});
GHEP_invis = ft_timelockgrandaverage(cfg, invis_HEP{:});

% Interaction effect of cycling and perception
GHEP_Rvis = ft_timelockgrandaverage(cfg, Rvis_HEP{:});
GHEP_Rinvis = ft_timelockgrandaverage(cfg, Rinvis_HEP{:});

GHEP_Lvis = ft_timelockgrandaverage(cfg, Lvis_HEP{:});
GHEP_Linvis = ft_timelockgrandaverage(cfg, Linvis_HEP{:});

% % GHEP_Hvis = ft_timelockgrandaverage(cfg, Hvis_HEP{:});
% % GHEP_Hinvis = ft_timelockgrandaverage(cfg, Hinvis_HEP{:});

save('HEPgrdavg_GFS_C_Xsubjs_nobaseCorr.mat', 'R_HEP', 'L_HEP', 'GHEP_R', 'GHEP_L', ...
    'vis_HEP', 'invis_HEP', 'GHEP_vis', 'GHEP_invis', ...
    'Rvis_HEP', 'Rinvis_HEP', 'Lvis_HEP', 'Linvis_HEP', 'GHEP_Rvis', 'GHEP_Rinvis', 'GHEP_Lvis', 'GHEP_Linvis',  '-v7.3');



%% Group - volume conduction control
% Data path
rawdata_path = '';
cd(rawdata_path);  

%%
for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
    
        datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx)];
        
        curdatafile = dir([datafilenames '*VCC_noBaseCorr.mat']); % load all .mat files corresponding to current subject and run type 
        vcc_dum = load(curdatafile.name, 'avg_ECG_vis', 'avg_ECG_inv', 'avg_ECG_visinv');

        if strcmp(runtypes(run_idx), 'R')
            Rinvis_VCC{sub_idx} = vcc_dum.avg_ECG_inv;
            Rvis_VCC{sub_idx} = vcc_dum.avg_ECG_vis;

            R_VCC{sub_idx} = vcc_dum.avg_ECG_visinv;

        elseif strcmp(runtypes(run_idx), 'L')
            Linvis_VCC{sub_idx} = vcc_dum.avg_ECG_inv;
            Lvis_VCC{sub_idx} = vcc_dum.avg_ECG_vis;

            L_VCC{sub_idx} = vcc_dum.avg_ECG_visinv;

        elseif strcmp(runtypes(run_idx), 'H')
            Hinvis_VCC{sub_idx} = vcc_dum.avg_ECG_inv;
            Hvis_VCC{sub_idx} = vcc_dum.avg_ECG_vis;

            H_VCC{sub_idx} = vcc_dum.avg_ECG_visinv;

        end;

        clear vcc_dum
  
    end;
end;

cfg = [];
cfg.parameter = 'avg';

% Interaction effect of cycling and perception
GVCC_Rvis = ft_timelockgrandaverage(cfg, Rvis_VCC{:});
GVCC_Rinvis = ft_timelockgrandaverage(cfg, Rinvis_VCC{:});
GVCC_R = ft_timelockgrandaverage(cfg, R_VCC{:});

% Initialize an empty matrix to hold the combined avg fields
Rvis_combined_avg = zeros(29, 769);
Rinvis_combined_avg = zeros(29, 769);
R_combined_avg = zeros(29, 769);

% Loop through each cell 
for i = 1:NumSubjects
    % Extract the avg field from the struct
    Rvis_avg_cell_array = Rvis_VCC{i}.avg;
    
    % Store the numeric array in the combined_avg matrix
    Rvis_combined_avg(i, :) = Rvis_avg_cell_array;

    % Extract the avg field from the struct
    Rinvis_avg_cell_array = Rinvis_VCC{i}.avg;

    % Store the numeric array in the combined_avg matrix
    Rinvis_combined_avg(i, :) = Rinvis_avg_cell_array;

    % Extract the avg field from the struct
    R_avg_cell_array = R_VCC{i}.avg;
    
    % Store the numeric array in the combined_avg matrix
    R_combined_avg(i, :) = R_avg_cell_array;

end

GVCC_Rvis.avg = mean(Rvis_combined_avg, 1);
GVCC_Rvis.var = std(Rvis_combined_avg, 1);
GVCC_Rvis.time = Rvis_VCC{1,1}.time;
GVCC_Rvis.label = Rvis_VCC{1,1}.label;
GVCC_Rvis.dimord = Rvis_VCC{1,1}.dimord;

GVCC_Rinvis.avg = mean(Rinvis_combined_avg, 1);
GVCC_Rinvis.var = std(Rinvis_combined_avg, 1);
GVCC_Rinvis.time = Rinvis_VCC{1,1}.time;
GVCC_Rinvis.label = Rinvis_VCC{1,1}.label;
GVCC_Rinvis.dimord = Rinvis_VCC{1,1}.dimord;

GVCC_R.avg = mean(R_combined_avg, 1);
GVCC_R.var = std(R_combined_avg, 1);
GVCC_R.time = R_VCC{1,1}.time;
GVCC_R.label = R_VCC{1,1}.label;
GVCC_R.dimord = R_VCC{1,1}.dimord;

GVCC_Lvis = ft_timelockgrandaverage(cfg, Lvis_VCC{:});
GVCC_Linvis = ft_timelockgrandaverage(cfg, Linvis_VCC{:});
GVCC_L = ft_timelockgrandaverage(cfg, L_VCC{:});

GVCC_Hvis = ft_timelockgrandaverage(cfg, Hvis_VCC{:});
GVCC_Hinvis = ft_timelockgrandaverage(cfg, Hinvis_VCC{:});
GVCC_H = ft_timelockgrandaverage(cfg, H_VCC{:});


save('VCCgrdavg_GFS_C_Xsubjs_nobaseCorr.mat', 'Rvis_VCC', 'Rinvis_VCC', 'R_VCC', 'Lvis_VCC', 'Linvis_VCC', 'L_VCC', 'GVCC_Rvis', 'GVCC_Rinvis', 'GVCC_R', 'GVCC_Lvis', 'GVCC_Linvis', 'GVCC_L', '-v7.3');
