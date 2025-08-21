%% Preprocessing
% Step 1 - Visual inspection
% Step 2 - Apply band-pass and band-stop filter to continuous EEG data, detrend and band-stop filter ECG data, band-stop filter BB data
% Step 3 - Segment data (does not apply to baseline data), then demean and detrend EEG data 

%%
% [FieldTrip] Questions on High pass and DFT filtering: https://mailman.science.ru.nl/pipermail/fieldtrip/2012-June/031236.html

% Notes on demeaning and detrending: 
% https://mailman.science.ru.nl/pipermail/fieldtrip/2013-January/031920.html

%%
clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Save path
wheretosave = '';

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H']; 

%%

for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
            datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx)];
            
            % Data path
            cd_path = 'S:\KNEU\KNEUR-Projects\Projects\Ash- Backup\GFS_Cycling\GFS_Cycling\rawData\Day 2\256 Hz\Concatenated\';
            
            cd(cd_path);
        
        alldatafiles = dir([datafilenames '*.eeg']); % load all .eeg files corresponding to current subject and run type 
        allhdrfiles = dir([datafilenames '*.vhdr']); % load all .vhdr files corresponding to current subject and run type
        
        for file_idx = 1:size(alldatafiles, 1) % file number **************
            datafile = dir(alldatafiles(file_idx).name); % load appropriate .eeg file
            hdrfile = dir(allhdrfiles(file_idx).name); % load appropriate .vhdr file
            
            curdir = pwd;
            
           
               % Step 1 - Visual inspection of GFS_C data ***************************************************************************************** 
               cfg              = [];
               cfg.dataset      = sprintf('%s\\%s',curdir, datafile.name);
               cfg.continuous   = 'yes';
               cfg.channel      = 'all';
               cfg.viewmode     = 'vertical';
               ft_databrowser(cfg)

               % Step 2 - Apply band-pass and band-stop filter to continuous GFS_C EEG data, detrend ECG data *****************************************               
                %%%% Pre-processing GFS_C data
                %%%%%%%% Select GFS_C EEG channels
                cfg              = [];
                cfg.dataset      = hdrfile.name;
                GFSC_cont_data   = ft_preprocessing(cfg); % open continuous dataset

                cfg              = [];
                cfg.channel      = 'EEG';
                gfsEEGchannels   = ft_selectdata(cfg, GFSC_cont_data);

                %%%%%%%% Select GFS_C ECG channels 
                cfg              = [];
                cfg.channel      = {'ECG1' 'ECG2'};
                gfsECGchannels   = ft_selectdata(cfg, GFSC_cont_data);

                %%%%%%%% Select GFS_C BB channels 
                cfg              = [];
                cfg.channel      = {'BB'};
                gfsBBchannels    = ft_selectdata(cfg, GFSC_cont_data);
                
                %%%%%%%% Apply band-pass and band-stop filter continuous baseline EEG data
                cfg                 = [];
                cfg.continuous      = 'yes';
                cfg.bpfilter        = 'yes'; % band-pass filter
                cfg.bpfreq          = [0.5 110]; % some issues with freq. upper lim / filter order (similar: https://mailman.science.ru.nl/pipermail/fieldtrip/2012-June/031236.html)
                                                 % tried other combinations of upper lim and filter order as suggested but this did not fix the issue 
                cfg.bpfiltord       = 4;
                cfg.bsfilter  = 'yes'; % band-stop method for removing 50 Hz line noise
                cfg.bsfreq    = [48 52; 98 102]; % +/-2 Hz around 50 Hz and harmonics; for 256 Hz data

                gfsEEG_preprocdata = ft_preprocessing(cfg, gfsEEGchannels); % pre-process GFS_C EEG

                %%%%%%%% Detrend continuous GFS_C ECG data and apply band-stop filter
                cfg                 = [];
                cfg.continuous      = 'yes';
                cfg.preproc.demean  = 'no'; % whether to apply baseline correction 
                cfg.preproc.detrend = 'yes';
                cfg.bsfilter  = 'yes'; % band-stop method for removing 50 Hz line noise
                cfg.bsfreq    = [48 52; 98 102]; % +/-2 Hz around 50 Hz and harmonics; for 256 Hz data

                gfsECG_preprocdata = ft_preprocessing(cfg, gfsECGchannels); % pre-process GFS_C ECG

                %%%%%%%% Apply band-stop filter to continuous GFS_C BB data
                cfg                 = [];
                cfg.continuous      = 'yes';
                cfg.bsfilter  = 'yes'; % band-stop method for removing 50 Hz line noise
                cfg.bsfreq    = [48 52; 98 102]; % +/-2 Hz around 50 Hz and harmonics; for 256 Hz data

                gfsBB_preprocdata = ft_preprocessing(cfg, gfsBBchannels); % pre-process GFS_C BB

                %%%%%%%% Concatenate GFS_C EEG, ECG, BB data
                cfg                 = [];
                cfg.keepsampleinfo  = 'yes';

                GFSC_cont_preprocdata = ft_appenddata(cfg, gfsEEG_preprocdata, gfsECG_preprocdata, gfsBB_preprocdata); % concatenate

                % Step 3 - Segment data, then demean and detrend EEG data ************************************************************************
                %%%% Define trials
                cfg                     = [];
                cfg.dataset             = sprintf('%s\\%s',curdir, datafile.name);
                cfg.trialdef.eventtype  = 'Stimulus';
                cfg.trialfun            = 'trialfun_GFSC_trials'; 

                cfg = ft_definetrial(cfg);  % define trials

                %%%% Add code for trial types in trialinfo
                behavfile = dir([datafilenames '*.mat']);
                
                load(behavfile.name);

                curvalues = zeros(length(cfg.trl),1);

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
                    if grand_run_summary_table.condition(ind) == 1 && grand_run_summary_table.numdots(ind) == 20000 % GFS trials
                        if grand_run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues(ind) = 1;
                        elseif grand_run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues(ind) = 1.01;
                        elseif grand_run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues(ind) = 1.111;
                        elseif grand_run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues(ind) = 1.2;
                        elseif grand_run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues(ind) = 1.3;
                        end;

                    elseif grand_run_summary_table.condition(ind) == 3 && grand_run_summary_table.numdots(ind) == 20000 % catch trials
                        if grand_run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues(ind) = 3;
                        elseif grand_run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues(ind) = 3.01;
                        elseif grand_run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues(ind) = 3.111;
                        elseif grand_run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues(ind) = 3.2;
                        elseif grand_run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues(ind) = 3.3;
                        end;

                    elseif grand_run_summary_table.condition(ind) == 1 && grand_run_summary_table.numdots(ind) == 0
                        if grand_run_summary_table.whichfirst(ind) == 0 % disappears
                            curvalues(ind) = 0;
                        elseif grand_run_summary_table.whichfirst(ind) == 0.1 % disappears then reappears
                            curvalues(ind) = 0.01;
                        elseif grand_run_summary_table.whichfirst(ind) == 111 % remains visible
                            curvalues(ind) = 0.111;
                        elseif grand_run_summary_table.whichfirst(ind) == 1 % reappears only
                            curvalues(ind) = 0.2;
                        elseif grand_run_summary_table.whichfirst(ind) == 10 % reappears then disappears
                            curvalues(ind) = 0.3;
                        end;   
                    end; 
                end;

                cfg.trl(:,4) = curvalues;

                cur_GFSC_seg_preprocdata = ft_redefinetrial(cfg,GFSC_cont_preprocdata); % segment pre-processed data into trials

                clear GFSC_cont_data gfsEEGchannels gfsECGchannels gfsBBchannels gfsEEG_preprocdata gfsECG_preprocdata gfsBB_preprocdata GFSC_cont_preprocdata behavfile % clear unwanted structs for memory efficiency

                %%%%%%%% Select GFS_C EEG channels 
                cfg                 = [];
                cfg.channel         = 'EEG';
                gfssegEEGchannels   = ft_selectdata(cfg, cur_GFSC_seg_preprocdata);

                %%%%%%%% Select GFS_C ECG channels 
                cfg                    = [];
                cfg.channel            = {'ECG1' 'ECG2'};
                gfssegECGchannels      = ft_selectdata(cfg, cur_GFSC_seg_preprocdata);

                %%%%%%%% Select GFS_C BB channels 
                cfg                 = [];
                cfg.channel         = {'BB'};
                gfssegBBchannels    = ft_selectdata(cfg, cur_GFSC_seg_preprocdata);

                %%%%%%%% Demean and detrend GFS_C EEG data
                cfg                 = [];
                cfg.preproc.demean  = 'yes'; % whether to apply baseline correction; Removes / reduces DC offset (small offsets or drifts 
                                             % in the baseline voltage due to various factors such as electrode impedance chances, movements, 
                                             % or slow physiological changes) by centering data around zero, which in turn facilitates identification
                                             % and correction of artifacts, as it helps ensure artifacts are not confounded with baseline shifts.
                                             % Improves SNR by reducing the impact of low-frequency noise and slow drifts.
                                             % Facilitates comparison across trials and conditions by aligning to common baseline period.
                cfg.preproc.detrend = 'yes'; % mitigates impact of slow trends or drifts 
                % % % %                 cfg.polyremoval     = 'yes';
                % % % %                 cfg.polyorder       = 1; % with cfg.polyorder = 1 is equivalent to cfg.detrend = 'yes'

                gfsEEGseg_preprocdata = ft_preprocessing(cfg, gfssegEEGchannels); % demean and detrend GFS_C ECG

                %%%%%%%% Concatenate GFS_C EEG, ECG, BB data
                cfg                 = [];
                cfg.keepsampleinfo  = 'yes';

                trials_preprocdata = ft_appenddata(cfg, gfsEEGseg_preprocdata, gfssegECGchannels, gfssegBBchannels); % concatenate

                % SAVE GFS_C PRE-PROCESSED DATA ****************************************************************************************************
                preproc_name = [wheretosave, datafile.name(1:17), '_EEGpreproc.mat'];
                save(preproc_name, 'trials_preprocdata','-v7.3');

                clear preproc_name gfssegEEGchannels gfssegECGchannels gfssegBBchannels gfsEEGseg_preprocdata cur_GFSC_seg_preprocdata cfg % clear unwanted structs for memory efficiency
            end;            
        end;
    end;
end;
