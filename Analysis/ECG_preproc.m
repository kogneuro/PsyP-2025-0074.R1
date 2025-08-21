%% Check channel quality and choose channel for analysis, preprocess, segment into trials
clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder where raw data is stored
cd_path = [''];
cd(cd_path);  

% Save path
save_path = [''];

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs
runtypes = ['R','L','H'];

%%
for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
        datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx)];
        
        alldatafiles = dir([datafilenames '*.eeg']); % load all .eeg files corresponding to current subject and run type 
        allhdrfiles = dir([datafilenames '*.vhdr']); % load all .vhdr files corresponding to current subject and run type
        
        for file_idx = 1:size(alldatafiles, 1)
            datafile = dir(alldatafiles(file_idx).name); % load appropriate .eeg file
            datafile.name
            hdrfile = dir(allhdrfiles(file_idx).name); % load appropriate .vhdr file
            
            curdir = pwd;
            
            channels = {'ECG1', 'ECG2'};
            
            %%%% CHECK CHANNEL QUALITY
            for chan_idx = 1:length(channels)
                %%%% DEFINE WHOLE EXPERIMENTAL RUN FOR PREPROCESSING
                cfg = [];  
                cfg.dataset = sprintf('%s\\%s',curdir, datafile.name);
                cfg.trialdef.eventtype = 'Stimulus';
                if strcmp(runtypes(run_idx), 'B')
                    cfg.trialfun = 'trialfun_Baseline_GFSC';
                else
                    cfg.trialfun = 'trialfun_GFSC_continuous';
                end;
                
                cfg = ft_definetrial(cfg); % Define trials

                %%%% PRE-PROCESSING
                cfg.continuous = 'yes';
                cfg.preproc.demean = 'no'; % whether to apply baseline correction 
                cfg.preproc.detrend = 'yes';
                cfg.channel = char(channels(chan_idx)); 
                cfg.feedback = 'no';

                preprocdata = ft_preprocessing(cfg); % pre-process

                rawecg = preprocdata.trial{1}(1, :);
                fs = preprocdata.fsample; 
                [qrs_amp_raw, qrs_i_raw, delay, ecg_h] = pt_rpeaks(rawecg, fs, 1);

                fprintf('Continue by typing dbcont  ')
                keyboard; % continue by typing dbcont

                close all
            end;
            
            final_chan = input('Choose between ECG1 and ECG2:  ', 's'); 


            %%%% Select appropriate ECG channel
            cfg              = [];
            cfg.dataset      = hdrfile.name;
            whole_data       = ft_preprocessing(cfg); % open continuous dataset

            cfg              = [];
            cfg.channel      = final_chan;
            chosenECGdata    = ft_selectdata(cfg, whole_data);

            %%%% PRE-PROCESSING
            %%%%%%%% Detrend continuous GFS_C ECG data and apply band-stop filter
            cfg                 = [];
            cfg.continuous      = 'yes';
            cfg.preproc.demean  = 'no'; % whether to apply baseline correction 
            cfg.preproc.detrend = 'yes';
            cfg.bsfilter  = 'yes'; % band-stop method for removing 50 Hz line noise
            cfg.bsfreq    = [48 52; 98 102]; % +/-2 Hz around 50 Hz and harmonics; for 256 Hz data
    
            gfsECG_preprocdata = ft_preprocessing(cfg, chosenECGdata); % pre-process ECG


            if strcmp(runtypes(run_idx), 'B')
                %%%% DEFINE BASELINE FOR PREPROCESSING
                cfg = [];
                cfg.dataset = sprintf('%s\\%s',curdir, datafile.name);
                cfg.trialdef.eventtype  = 'Stimulus';
                cfg.trialfun = 'trialfun_Baseline_GFSC'; % Whole experimental run

                cfg = ft_definetrial(cfg);  % define trial

                %%%% SEGMENT PRE-PROCESSED DATA INTO TRIALS
                baseline_preprocdata = ft_redefinetrial(cfg,gfsECG_preprocdata); 
                
                %%%% SAVE BASELINE DATA
                bs_preproc_name = [save_path, '\', datafile.name(1:17), '_ECGpreproc.mat'];
                save(bs_preproc_name, 'baseline_preprocdata');
                
            else


                %%%% DEFINE TRIALS FOR PREPROCESSING
                cfg = [];
                cfg.dataset = sprintf('%s\\%s',curdir, datafile.name);
                cfg.channel = final_chan; 
                cfg.trialdef.eventtype  = 'Stimulus';
                cfg.trialfun = 'trialfun_GFSC_trials_4sPreandPost'; % Segment into trials

                cfg = ft_definetrial(cfg);  % define trial

                cd '' % current directory where behavioural data is stored

                behavfile = dir([sprintf('GFS_C_Subj%s_Day2_Run%s_Type%s', subjects(sub_idx, :), alldatafiles(file_idx).name(17), runtypes(run_idx)), '*.mat']);

                load(behavfile.name);

                curvalues = [];

                %%%% CODE FOR TRIAL TYPES %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                %%%% Three preceptual conditions (X):                                               %%%%
                %%%% 0 (zero-surround)                                                              %%%%
                %%%% 1 (GFS)                                                                        %%%%
                %%%% 3 (catch)                                                                      %%%%
                %%%%                                                                                %%%%
                %%%% Five perceptual responses (Y):                                                 %%%%
                %%%% 0 (disappears)                                                                 %%%%                                    
                %%%% 01 (disappears then reappears)                                                 %%%%
                %%%% 111 (remains visible)                                                          %%%%
                %%%% 2 (reappears only)                                                             %%%%
                %%%% 3 (reappears then disappears)                                                  %%%%
                %%%%                                                                                %%%%
                %%%% Code = X.Y                                                                     %%%%
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


                for ind = 1:length(cfg.trl)
                    if run_summary_table.condition(ind) == 1 && run_summary_table.numdots(ind) == 20000 % GFS trials
                        if run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues = [curvalues; 1];
                        elseif run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues = [curvalues; 1.01];
                        elseif run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues = [curvalues; 1.111];
                        elseif run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues = [curvalues; 1.2];
                        elseif run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues = [curvalues; 1.3];
                        end;

                    elseif run_summary_table.condition(ind) == 3 && run_summary_table.numdots(ind) == 20000 % catch trials
                        if run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues = [curvalues; 3];
                        elseif run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues = [curvalues; 3.01];
                        elseif run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues = [curvalues; 3.111];
                        elseif run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues = [curvalues; 3.2];
                        elseif run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues = [curvalues; 3.3];
                        end;

                    elseif run_summary_table.condition(ind) == 1 && run_summary_table.numdots(ind) == 0
                        if run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues = [curvalues; 0];
                        elseif run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues = [curvalues; 0.01];
                        elseif run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues = [curvalues; 0.111];
                        elseif run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues = [curvalues; 0.2];
                        elseif run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues = [curvalues; 0.3];
                        end;   
                    end; 
                end;

                cfg.trl(:,4) = curvalues;

                %%%% SEGMENT PRE-PROCESSED DATA INTO TRIALS
                trials_preprocdata = ft_redefinetrial(cfg,gfsECG_preprocdata); 

                %%%% SAVE PRE-PROCESSED DATA
                preproc_name = [save_path, '\', datafile.name(1:20), '_ECGpreproc_4sPreandPost.mat'];
                save(preproc_name, 'trials_preprocdata');
                
                cd(cd_path);
            end;
             
        end;
    end;
end;
