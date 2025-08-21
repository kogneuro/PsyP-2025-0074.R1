clear all
close all
clc

%%
% This script extracts the ECG for the trials retained after EEG artifact
% correction. 

%%

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path
preprocdata_path = ''; % preprocessed EEG data folder

postACdata_path = ''; % artifact corrected EEG data folder

ECGdata_path = ''; % preprocessed ECG data folder

% Save path - Where to save ECG data
ECG_save_path = '';

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H']; 

%%

for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
        
        datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx)];
        
        % Load preproc data
        cd(preprocdata_path); % Path where the relevant preproc AC data is stored 
        curdatafile = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type
        preprocdata = load(curdatafile.name);
        
        % Load AC data
        cd(postACdata_path); 
        postAC_datafilenames = ['*S' subjects(sub_idx, :) '*D2_T' runtypes(run_idx) '*_preICA'];
        postAC_curdatafile = dir([postAC_datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type 
        postAC = load(postAC_curdatafile.name);

        % No. of rejected trials
        num_rejected_trials = size(preprocdata.trials_preprocdata.sampleinfo, 1) - size(postAC.cur_data.sampleinfo, 1);

        % Reject the same trials from the preproc data        
        cfg = [];
        cfg.artfctdef = postAC.artifacts_def;
        cur_data = ft_rejectartifact(cfg, preprocdata.trials_preprocdata); % reject affected trials 

        % Find the index of the kept trials
        ind_kept = dsearchn(preprocdata.trials_preprocdata.sampleinfo(:,1), cur_data.sampleinfo(:,1)); 
      
        
        % Concatenate preprocessed ECG data for comparison
        cd(ECGdata_path);
        ECGdatafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx) '*ECGpreproc_4sPreandPost'];
        allECGdatafiles = dir([ECGdatafilenames '*.mat']); % load all .mat files corresponding to current subject and run type
        
        if strcmp(runtypes(run_idx), 'R')
            preprocECG1 = load(allECGdatafiles(1).name);
            preprocECG2 = load(allECGdatafiles(2).name);
            preprocECG3 = load(allECGdatafiles(3).name);

            trials_preprocdata.fsample = preprocECG1.trials_preprocdata.fsample; % assumed same for all files
            alltrials_preprocdata.trialinfo = cat(1, preprocECG1.trials_preprocdata.trialinfo, preprocECG2.trials_preprocdata.trialinfo, preprocECG3.trials_preprocdata.trialinfo);
            alltrials_preprocdata.trial = cat(2, preprocECG1.trials_preprocdata.trial, preprocECG2.trials_preprocdata.trial, preprocECG3.trials_preprocdata.trial);
            alltrials_preprocdata.time = cat(2, preprocECG1.trials_preprocdata.time, preprocECG2.trials_preprocdata.time, preprocECG3.trials_preprocdata.time);
        else
            preprocECG1 = load(allECGdatafiles(1).name);
            preprocECG2 = load(allECGdatafiles(2).name);

            trials_preprocdata.fsample = preprocECG1.trials_preprocdata.fsample; % assumed same for all files
            alltrials_preprocdata.trialinfo = cat(1, preprocECG1.trials_preprocdata.trialinfo, preprocECG2.trials_preprocdata.trialinfo);
            alltrials_preprocdata.trial = cat(2, preprocECG1.trials_preprocdata.trial, preprocECG2.trials_preprocdata.trial);
            alltrials_preprocdata.time = cat(2, preprocECG1.trials_preprocdata.time, preprocECG2.trials_preprocdata.time);
        end;
        
        % Find kept trials in the concatenated ECG data
        trials_preprocdata.trialinfo = alltrials_preprocdata.trialinfo(ind_kept);
        trials_preprocdata.trial = alltrials_preprocdata.trial(ind_kept);
        trials_preprocdata.time = alltrials_preprocdata.time(ind_kept);
        
        newECG_name = [ECG_save_path, allECGdatafiles(1).name(1:15), allECGdatafiles(1).name(19:44), '_Hilbert.mat'];
        save(newECG_name, 'trials_preprocdata');
     
    end;
end;


