%% Event-related HR 

clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder where the relevant preprocessed ECG data is stored 
cd_path = [''];
cd(cd_path); % 

% Artifact correct and R peak detection save path
ac_pd_save_path = [''];

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs
runtypes = ['R','L','H']; 


%%
gr = 0; % graphical display from pt_rpeaks.m

for sub_idx = 1:size(subjects,1) % subjects ******************************************************************************************************************************
    for run_idx = 1:length(runtypes) % run type **************************************************************************************************************************
        datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx) '*ECGpreproc_4sPreandPost'];

        alldatafiles = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type

        % Create empty structs for storing processed data
        ECGfid_data_event              = {}; % new data struct
        ECGfid_data_event.Type         = []; % Run type
        ECGfid_data_event.Subject      = []; % Subject number
        ECGfid_data_event.fs           = []; % Sampling frequency

        % Invisible / target disappeared
        ECGfid_data_event.inv          = {}; % sub struct for invisible / target disappeared trials

        % Target Visible
        ECGfid_data_event.vis          = {}; % sub struct for target visible trials

        for file_idx = 1:size(alldatafiles, 1) % file (run) number *****************************************************************************************************
            datafile = dir(alldatafiles(file_idx).name);
            load(datafile.name); % load appropriate file for current subject and run type and run number

            data = trials_preprocdata;
            fs = data.fsample; % sampling frequency

            ECGfid_data_event.Type    = runtypes(run_idx);
            ECGfid_data_event.Subject = subjects(sub_idx, :);
            ECGfid_data_event.fs      = fs;

            GFS_inv_trials = find(data.trialinfo == 1 | data.trialinfo == 1.01);
            GFS_vis_trials = find(data.trialinfo == 1.111);

            for k = 1:numel(GFS_inv_trials) % loop for processing trials where target disappeared *******************************************************************

                ecg_inv = data.trial{GFS_inv_trials(k)};

                %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % Pan & Tompkins, 1985

                [Rpeak_amp_raw_inv, Rpeak_i_raw_inv, ECGfid_data_event.inv{end+1}.Rpeak_delay, ECGfid_data_event.inv{end+1}.ecg_h] = pt_rpeaks(ecg_inv, fs, gr);

                % R-peak indices in seconds
                Rpeak_i_secs_inv  = Rpeak_i_raw_inv/fs; % pre-RDM onset

                ECGfid_data_event.inv{end}.runnum   = str2double(datafile.name(17));  % run number from which this trial comes from
                ECGfid_data_event.inv{end}.trialnum = GFS_inv_trials(k);              % trial number

                event_inds = [1, 2, 4, 6]; % indices of fixation, target, RDM, and end of trial (2 s post RDM onset) onset

                % Initialize arrays to store the results
                before = zeros(1, length(event_inds));
                after = zeros(1, length(event_inds));

                % Loop through each specific number to find the before and after values
                for i = 1:length(event_inds)
                    currentEvent = event_inds(i);

                    % Find the indices of all numbers less than the current number
                    beforeIndices = find(Rpeak_i_secs_inv < currentEvent);

                    % Find the indices of all numbers greater than the current number
                    afterIndices = find(Rpeak_i_secs_inv > currentEvent);

                    % Find the last value before the current number (handle edge cases)
                    if ~isempty(beforeIndices)
                        before(i) = Rpeak_i_secs_inv(beforeIndices(end));
                    else
                        before(i) = NaN; % or some indication that there is no before value
                    end

                    % Find the first value after the current number (handle edge cases)
                    if ~isempty(afterIndices)
                        after(i) = Rpeak_i_secs_inv(afterIndices(1));
                    else
                        after(i) = NaN; % or some indication that there is no after value
                    end
                end;

                ECGfid_data_event.inv{end}.RRintervals = after-before;
                ECGfid_data_event.inv{end}.InstantHR = 60./ECGfid_data_event.inv{end}.RRintervals;

            end;

            for k = 1:numel(GFS_vis_trials) % loop for processing trials where target remained visible **************************************************************

                ecg_vis = data.trial{GFS_vis_trials(k)};

                %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % Pan & Tompkins, 1985

                [Rpeak_amp_raw_vis, Rpeak_i_raw_vis, ECGfid_data_event.vis{end+1}.Rpeak_delay, ECGfid_data_event.vis{end+1}.ecg_h] = pt_rpeaks(ecg_vis, fs, gr);


                % R-peak indices in seconds
                Rpeak_i_secs_vis  = Rpeak_i_raw_vis/fs; % pre-RDM onset

                ECGfid_data_event.vis{end}.runnum   = str2double(datafile.name(17));  % run number from which this trial comes from
                ECGfid_data_event.vis{end}.trialnum = GFS_vis_trials(k);              % trial number

                event_inds = [1, 2, 4, 6]; % indices of fixation, target, RDM, and end of trial (2 s post RDM onset) onset

                % Initialize arrays to store the results
                before = zeros(1, length(event_inds));
                after = zeros(1, length(event_inds));

                % Loop through each specific number to find the before and after values
                for i = 1:length(event_inds)
                    currentEvent = event_inds(i);

                    % Find the indices of all numbers less than the current number
                    beforeIndices = find(Rpeak_i_secs_vis < currentEvent);

                    % Find the indices of all numbers greater than the current number
                    afterIndices = find(Rpeak_i_secs_vis > currentEvent);

                    % Find the last value before the current number (handle edge cases)
                    if ~isempty(beforeIndices)
                        before(i) = Rpeak_i_secs_vis(beforeIndices(end));
                    else
                        before(i) = NaN; % or some indication that there is no before value
                    end

                    % Find the first value after the current number (handle edge cases)
                    if ~isempty(afterIndices)
                        after(i) = Rpeak_i_secs_vis(afterIndices(1));
                    else
                        after(i) = NaN; % or some indication that there is no after value
                    end
                end;

                ECGfid_data_event.vis{end}.RRintervals = after-before;
                ECGfid_data_event.vis{end}.InstantHR = 60./ECGfid_data_event.vis{end}.RRintervals;

            end;

        end;

        % Save subject data
        rpeak_name = [ac_pd_save_path,  datafile.name(1:15), datafile.name(19:20), '_ECGevent_trialdata.mat'];
        save(rpeak_name, 'ECGfid_data_event');

    end;
end; 

%% Group analysis

clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder where the relevant individual ECG peak detection data is stored 
cd_path = [''];
cd(cd_path); % Path where the relevant preproc AC data is stored 

% Artifact correct and R peak detection save path
save_path = [''];

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs
runtypes = ['R','L','H']; 

%%
for sub_idx = 1:size(subjects,1) % subjects ******************************************************************************************************************************
    temp_vis = [];
    temp_inv = [];

    for run_idx = 1:length(runtypes) % run type **************************************************************************************************************************
        datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx) '*ECGevent_trialdata'];

        datafile = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type

        load(datafile.name); % load appropriate file for current subject and run type

        % Use arrayfun to apply the function to each cell in the array
        inv_instantHR_values = arrayfun(@(x) x.InstantHR, [ECGfid_data_event.inv{:}], 'UniformOutput', false);
        vis_instantHR_values = arrayfun(@(x) x.InstantHR, [ECGfid_data_event.vis{:}], 'UniformOutput', false);
        vis_inv_instantHR_values = [vis_instantHR_values inv_instantHR_values];

        % Convert to matrices for easier calculation
        inv_instantHR_matrix = cell2mat(inv_instantHR_values');
        vis_instantHR_matrix = cell2mat(vis_instantHR_values');
        visinv_instantHR_matrix = cell2mat(vis_inv_instantHR_values');

        temp_vis = [temp_vis; vis_instantHR_matrix];
        temp_inv = [temp_inv; inv_instantHR_matrix];


        if strcmp(runtypes(run_idx), 'R')
            temp_group_eventHR.R.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(visinv_instantHR_matrix(:,1), 'omitnan') mean(visinv_instantHR_matrix(:,2), 'omitnan') mean(visinv_instantHR_matrix(:,3), 'omitnan') mean(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Rvis.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(vis_instantHR_matrix(:,1), 'omitnan') mean(vis_instantHR_matrix(:,2), 'omitnan') mean(vis_instantHR_matrix(:,3), 'omitnan') mean(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Rinv.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(inv_instantHR_matrix(:,1), 'omitnan') mean(inv_instantHR_matrix(:,2), 'omitnan') mean(inv_instantHR_matrix(:,3), 'omitnan') mean(inv_instantHR_matrix(:,4), 'omitnan')};

            temp_group_eventHR.R.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(visinv_instantHR_matrix(:,1), 'omitnan') std(visinv_instantHR_matrix(:,2), 'omitnan') std(visinv_instantHR_matrix(:,3), 'omitnan') std(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Rvis.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(vis_instantHR_matrix(:,1), 'omitnan') std(vis_instantHR_matrix(:,2), 'omitnan') std(vis_instantHR_matrix(:,3), 'omitnan') std(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Rinv.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(inv_instantHR_matrix(:,1), 'omitnan') std(inv_instantHR_matrix(:,2), 'omitnan') std(inv_instantHR_matrix(:,3), 'omitnan') std(inv_instantHR_matrix(:,4), 'omitnan')};
        elseif strcmp(runtypes(run_idx), 'L')
            temp_group_eventHR.L.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(visinv_instantHR_matrix(:,1), 'omitnan') mean(visinv_instantHR_matrix(:,2), 'omitnan') mean(visinv_instantHR_matrix(:,3), 'omitnan') mean(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Lvis.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(vis_instantHR_matrix(:,1), 'omitnan') mean(vis_instantHR_matrix(:,2), 'omitnan') mean(vis_instantHR_matrix(:,3), 'omitnan') mean(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Linv.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(inv_instantHR_matrix(:,1), 'omitnan') mean(inv_instantHR_matrix(:,2), 'omitnan') mean(inv_instantHR_matrix(:,3), 'omitnan') mean(inv_instantHR_matrix(:,4), 'omitnan')};

            temp_group_eventHR.L.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(visinv_instantHR_matrix(:,1), 'omitnan') std(visinv_instantHR_matrix(:,2), 'omitnan') std(visinv_instantHR_matrix(:,3), 'omitnan') std(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Lvis.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(vis_instantHR_matrix(:,1), 'omitnan') std(vis_instantHR_matrix(:,2), 'omitnan') std(vis_instantHR_matrix(:,3), 'omitnan') std(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Linv.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(inv_instantHR_matrix(:,1), 'omitnan') std(inv_instantHR_matrix(:,2), 'omitnan') std(inv_instantHR_matrix(:,3), 'omitnan') std(inv_instantHR_matrix(:,4), 'omitnan')};
        elseif strcmp(runtypes(run_idx), 'H')
            temp_group_eventHR.H.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(visinv_instantHR_matrix(:,1), 'omitnan') mean(visinv_instantHR_matrix(:,2), 'omitnan') mean(visinv_instantHR_matrix(:,3), 'omitnan') mean(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Hvis.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(vis_instantHR_matrix(:,1), 'omitnan') mean(vis_instantHR_matrix(:,2), 'omitnan') mean(vis_instantHR_matrix(:,3), 'omitnan') mean(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Hinv.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(inv_instantHR_matrix(:,1), 'omitnan') mean(inv_instantHR_matrix(:,2), 'omitnan') mean(inv_instantHR_matrix(:,3), 'omitnan') mean(inv_instantHR_matrix(:,4), 'omitnan')};

            temp_group_eventHR.H.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(visinv_instantHR_matrix(:,1), 'omitnan') std(visinv_instantHR_matrix(:,2), 'omitnan') std(visinv_instantHR_matrix(:,3), 'omitnan') std(visinv_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Hvis.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(vis_instantHR_matrix(:,1), 'omitnan') std(vis_instantHR_matrix(:,2), 'omitnan') std(vis_instantHR_matrix(:,3), 'omitnan') std(vis_instantHR_matrix(:,4), 'omitnan')};
            temp_group_eventHR.Hinv.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(inv_instantHR_matrix(:,1), 'omitnan') std(inv_instantHR_matrix(:,2), 'omitnan') std(inv_instantHR_matrix(:,3), 'omitnan') std(inv_instantHR_matrix(:,4), 'omitnan')};
        end;

    end;

    temp_group_eventHR.vis.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(temp_vis(:,1), 'omitnan') mean(temp_vis(:,2), 'omitnan') mean(temp_vis(:,3), 'omitnan') mean(temp_vis(:,4), 'omitnan')};
    temp_group_eventHR.inv.BPM(sub_idx, :) = {subjects(sub_idx, :) mean(temp_inv(:,1), 'omitnan') mean(temp_inv(:,2), 'omitnan') mean(temp_inv(:,3), 'omitnan') mean(temp_inv(:,4), 'omitnan')};

    temp_group_eventHR.vis.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(temp_vis(:,1), 'omitnan') std(temp_vis(:,2), 'omitnan') std(temp_vis(:,3), 'omitnan') std(temp_vis(:,4), 'omitnan')};
    temp_group_eventHR.inv.IBIvar(sub_idx, :) = {subjects(sub_idx, :) std(temp_inv(:,1), 'omitnan') std(temp_inv(:,2), 'omitnan') std(temp_inv(:,3), 'omitnan') std(temp_inv(:,4), 'omitnan')};
end;

varNames = ["Subj", "Fixation", "Target", "RDM", "EndTrial"];
group_eventHR.R.BPM = cell2table(temp_group_eventHR.R.BPM,'VariableNames',varNames);
group_eventHR.L.BPM = cell2table(temp_group_eventHR.L.BPM,'VariableNames',varNames);
group_eventHR.H.BPM = cell2table(temp_group_eventHR.H.BPM,'VariableNames',varNames);
group_eventHR.vis.BPM = cell2table(temp_group_eventHR.vis.BPM,'VariableNames',varNames);
group_eventHR.inv.BPM = cell2table(temp_group_eventHR.inv.BPM,'VariableNames',varNames);
group_eventHR.Rvis.BPM = cell2table(temp_group_eventHR.Rvis.BPM,'VariableNames',varNames);
group_eventHR.Rinv.BPM = cell2table(temp_group_eventHR.Rinv.BPM,'VariableNames',varNames);
group_eventHR.Lvis.BPM = cell2table(temp_group_eventHR.Lvis.BPM,'VariableNames',varNames);
group_eventHR.Linv.BPM = cell2table(temp_group_eventHR.Linv.BPM,'VariableNames',varNames);
group_eventHR.Hvis.BPM = cell2table(temp_group_eventHR.Hvis.BPM,'VariableNames',varNames);
group_eventHR.Hinv.BPM = cell2table(temp_group_eventHR.Hinv.BPM,'VariableNames',varNames);
group_eventHR.R.IBIvar = cell2table(temp_group_eventHR.R.IBIvar,'VariableNames',varNames);
group_eventHR.L.IBIvar = cell2table(temp_group_eventHR.L.IBIvar,'VariableNames',varNames);
group_eventHR.H.IBIvar = cell2table(temp_group_eventHR.H.IBIvar,'VariableNames',varNames);

group_eventHR.vis.IBIvar = cell2table(temp_group_eventHR.vis.IBIvar,'VariableNames',varNames);
group_eventHR.inv.IBIvar = cell2table(temp_group_eventHR.inv.IBIvar,'VariableNames',varNames);
group_eventHR.Rvis.IBIvar = cell2table(temp_group_eventHR.Rvis.IBIvar,'VariableNames',varNames);
group_eventHR.Rinv.IBIvar = cell2table(temp_group_eventHR.Rinv.IBIvar,'VariableNames',varNames);
group_eventHR.Lvis.IBIvar = cell2table(temp_group_eventHR.Lvis.IBIvar,'VariableNames',varNames);
group_eventHR.Linv.IBIvar = cell2table(temp_group_eventHR.Linv.IBIvar,'VariableNames',varNames);
group_eventHR.Hvis.IBIvar = cell2table(temp_group_eventHR.Hvis.IBIvar,'VariableNames',varNames);
group_eventHR.Hinv.IBIvar = cell2table(temp_group_eventHR.Hinv.IBIvar,'VariableNames',varNames);

grouptable_name = [save_path, sprintf('GFS_C_Group_eventrelatedHR_%dsubj_%s-%s.mat', length(subjects), subjects(1,:), subjects(end,:))];
save(grouptable_name, 'group_eventHR');
