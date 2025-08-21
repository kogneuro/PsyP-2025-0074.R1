%% IBI analysis 
clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% BPM save path
bpm_save_path = [''];


% Data path - 4 s pre and post RDM ECG trials
cd_path = [''];

% save path
indi_bpm_save_path = [''];

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs
runtypes = ['R','L','H'];


cd(cd_path); % Path where the relevant preproc AC data is stored

%%
for sub_idx = 1:size(subjects,1) % subjects ******************************************************************************************************************************

    % Create empty structs for storing processed data for individual subject
    indi_IBI = {}; % new data struct

    datafilenames = ['*S' subjects(sub_idx, :) '*indi_avgHeart'];

    datafile = dir([datafilenames '*.mat']); % load relevant .mat file corresponding to current subject and run type

    load(datafile.name); % load appropriate file for current subject and run type and run number

    indi_IBI.Subject = indi_avgHeart.Subject; % Subject number
    indi_IBI.fs      = indi_avgHeart.fs; % Sampling frequency


    indi_IBI.R.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.R.PreRDM.rri_series);
    
    indi_IBI.L.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.L.PreRDM.rri_series);
    
    indi_IBI.vis.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.vis.PreRDM.rri_series);
    
    indi_IBI.inv.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.inv.PreRDM.rri_series);

    indi_IBI.Rvis.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Rvis.PreRDM.rri_series);

    indi_IBI.Rinv.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Rinv.PreRDM.rri_series);

    indi_IBI.Lvis.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Lvis.PreRDM.rri_series);

    indi_IBI.Linv.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Linv.PreRDM.rri_series);


        indi_IBI.R.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.R.PostRDM.rri_series);
        indi_IBI.L.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.L.PostRDM.rri_series);
        indi_IBI.vis.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.vis.PostRDM.rri_series);
        indi_IBI.inv.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.inv.PostRDM.rri_series);
        indi_IBI.Rvis.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Rvis.PostRDM.rri_series);
        indi_IBI.Rinv.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Rinv.PostRDM.rri_series);
        indi_IBI.Lvis.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Lvis.PostRDM.rri_series);
        indi_IBI.Linv.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Linv.PostRDM.rri_series);

        indi_IBI.H.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.H.PreRDM.rri_series);
        indi_IBI.H.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.H.PostRDM.rri_series);

        indi_IBI.Hvis.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Hvis.PreRDM.rri_series);
        indi_IBI.Hvis.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Hvis.PostRDM.rri_series);

        indi_IBI.Hinv.PreRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Hinv.PreRDM.rri_series);
        indi_IBI.Hinv.PostRDM.IBI = 60./cellfun(@(c) c(end), indi_avgHeart.Hinv.PostRDM.rri_series);

    %%%% Save subject data %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    indi_bpm_hrv_name = [indi_bpm_save_path,  datafile.name(1:15) 'indi_IBI.mat'];

    %%%% Start saving in group tables %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    temp_group.preRDM.BPM(sub_idx, :) = {subjects(sub_idx, :)  mean(indi_IBI.R.PreRDM.IBI) mean(indi_IBI.L.PreRDM.IBI) mean(indi_IBI.H.PreRDM.IBI) mean(indi_IBI.vis.PreRDM.IBI) mean(indi_IBI.inv.PreRDM.IBI) mean(indi_IBI.Rvis.PreRDM.IBI) mean(indi_IBI.Rinv.PreRDM.IBI) mean(indi_IBI.Lvis.PreRDM.IBI) mean(indi_IBI.Linv.PreRDM.IBI) mean(indi_IBI.Hvis.PreRDM.IBI) mean(indi_IBI.Hinv.PreRDM.IBI)};
    temp_group.preRDM.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(indi_IBI.R.PreRDM.IBI) std(indi_IBI.L.PreRDM.IBI) std(indi_IBI.H.PreRDM.IBI) std(indi_IBI.vis.PreRDM.IBI) std(indi_IBI.inv.PreRDM.IBI) std(indi_IBI.Rvis.PreRDM.IBI) std(indi_IBI.Rinv.PreRDM.IBI) std(indi_IBI.Lvis.PreRDM.IBI) std(indi_IBI.Linv.PreRDM.IBI) std(indi_IBI.Hvis.PreRDM.IBI) std(indi_IBI.Hinv.PreRDM.IBI)};
    temp_group.postRDM.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(indi_IBI.R.PostRDM.IBI) mean(indi_IBI.L.PostRDM.IBI) mean(indi_IBI.H.PostRDM.IBI) mean(indi_IBI.vis.PostRDM.IBI) mean(indi_IBI.inv.PostRDM.IBI) mean(indi_IBI.Rvis.PostRDM.IBI) mean(indi_IBI.Rinv.PostRDM.IBI) mean(indi_IBI.Lvis.PostRDM.IBI) mean(indi_IBI.Linv.PostRDM.IBI) mean(indi_IBI.Hvis.PostRDM.IBI) mean(indi_IBI.Hinv.PostRDM.IBI)};
    temp_group.postRDM.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(indi_IBI.R.PostRDM.IBI) std(indi_IBI.L.PostRDM.IBI) std(indi_IBI.H.PostRDM.IBI) std(indi_IBI.vis.PostRDM.IBI) std(indi_IBI.inv.PostRDM.IBI) std(indi_IBI.Rvis.PostRDM.IBI) std(indi_IBI.Rinv.PostRDM.IBI) std(indi_IBI.Lvis.PostRDM.IBI) std(indi_IBI.Linv.PostRDM.IBI) std(indi_IBI.Hvis.PostRDM.IBI) std(indi_IBI.Hinv.PostRDM.IBI)};

end;

varNames = ["Subj", "R", "L", "H", "vis", "inv", "Rvis", "Rinv", "Lvis", "Linv", "Hvis", "Hinv"];
group_avgIBI.preRDM.BPM = cell2table(temp_group.preRDM.BPM,'VariableNames',varNames);
group_avgIBI.preRDM.IBIvar = cell2table(temp_group.preRDM.IBIvar,'VariableNames',varNames);
group_avgIBI.postRDM.BPM = cell2table(temp_group.postRDM.BPM,'VariableNames',varNames);
group_avgIBI.postRDM.IBIvar = cell2table(temp_group.postRDM.IBIvar,'VariableNames',varNames);


% % %%%% Save group data %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
grouptable_name = [bpm_save_path, sprintf('GFS_C_Group_avgIBI_%dsubj_%s-%s.mat', length(subjects), subjects(1,:), subjects(end,:))];

save(grouptable_name, 'group_avgIBI');
