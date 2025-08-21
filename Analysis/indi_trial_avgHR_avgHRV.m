function [RpeakDiffs_preRDM, instantaneous_heartRates_preRDM, RpeakDiffs_postRDM, instantaneous_heartRates_postRDM, average_heartRate_pertrial_table, hrv_pertrial_table, overallAverageHeartRate_preRDM, overallAverageHRV_preRDM, overallAverageHeartRate_postRDM, overallAverageHRV_postRDM] = indi_trial_avgHR_avgHRV(dataStruct)
% Calculate the trial by trial average HR and RMSSD HRV for an individual subject

%% Inputs
% dataStruct - the ECGfid_data.vis or ECGfid_data.inv data struct for an individual subject after fiducial points analysis

%% Outputs
% RpeakDiffs_preRDM                - RRi series preRDM
% instantaneous_heartRates_preRDM  - Instantaneous heart rate series preRDM
% RpeakDiffs_postRDM               - RRi series postRDM
% instantaneous_heartRates_postRDM - Instantaneous heart rate series postRDM
% average_heartRate_pertrial_table - average heart rate table for every pre and post RDM trial
% hrv_pertrial_table               - HRV table for every pre and post RDM trial
% overallAverageHeartRate_preRDM   - Average heart rate for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition 
% overallAverageHRV_preRDM         - Average RMSSD HRV for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition
% overallAverageHeartRate_postRDM  - Average heart rate for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition 
% overallAverageHRV_postRDM        - Average RMSSD HRV for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition

%% Reference
% Shaffer, F., & Ginsberg, J. P. (2017). 
% An Overview of Heart Rate Variability Metrics and Norms. 
% Frontiers in Public Health, 5, 258. 
% https://doi.org/10.3389/fpubh.2017.00258

%%

numEntries = length(dataStruct);


% Pre-allocate a cell array to store the results for preRDM
RpeakValues_preRDM               = cell(1, numEntries); % R peak indices in seconds
RpeakDiffs_preRDM                = cell(1, numEntries); % RRi series for calculating heart rate, i.e. difference between subsequent R-peaks
instantaneous_heartRates_preRDM  = cell(1, numEntries); % Instantaneous heart rates series
average_heartRate_preRDM         = zeros(1, numEntries); % Average heart rate
hrv_preRDM                       = zeros(1, numEntries); % RMSSD HRV

% Pre-allocate a cell array to store the results for postRDM
RpeakValues_postRDM               = cell(1, numEntries); % R peak indices in seconds
RpeakDiffs_postRDM                = cell(1, numEntries); % RRi series for calculating heart rate, i.e. difference between subsequent R-peaks
instantaneous_heartRates_postRDM  = cell(1, numEntries); % Instantaneous heart rates series
average_heartRate_postRDM         = zeros(1, numEntries); % Average heart rate
hrv_postRDM                       = zeros(1, numEntries); % RMSSD HRV


% Loop through each of the structs in dataStruct
for i = 1:numEntries
    %%%% Pre-RDM %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Access the preRDM struct within the current struct
    preRDMStruct = dataStruct{i}.preRDM;

    % Access the fiducial_summary_i_secs table within preRDM
    fiducialTable_preRDM = preRDMStruct.fiducial_summary_i_secs;

    % Extract the Rpeak_i_secs_inv_preRDM column
    if any("Rpeak_i_secs_inv_preRDM" == fiducialTable_preRDM.Properties.VariableNames)
        RpeakValues_preRDM{i} = fiducialTable_preRDM.Rpeak_i_secs_inv_preRDM;
    elseif any("Rpeak_i_secs_vis_preRDM" == fiducialTable_preRDM.Properties.VariableNames)
        RpeakValues_preRDM{i} = fiducialTable_preRDM.Rpeak_i_secs_vis_preRDM;
    end;

    % 1. Starting to calculate the heart rate %%%%%%%%%%%%%%%%%%%%%

    % 1.1 Calculate the difference between each subsequent value
    RpeakDiffs_preRDM{i} = diff(RpeakValues_preRDM{i}); % RRi series ****

    % 1.2 Calculate the instantaneous heart rate series
    instantaneous_heartRates_preRDM{i} = 60./RpeakDiffs_preRDM{i}; % Instantaneous heart rate series ****

    % 1.3 Calculate the average heart rate
    mean_RpeakDiff_preRDM = mean(RpeakDiffs_preRDM{i});
    average_heartRate_preRDM(i) = 60 / mean_RpeakDiff_preRDM; % Average heart rate ****


    % 2. Starting to calculate RMSSD HRV %%%%%%%%%%%%%%%%%%%%%%%%%%

    % 2.1 Convert RpeakDiffs to milliseconds
    RpeakDiffs_preRDM_ms = RpeakDiffs_preRDM{i} .* 1000;

    % 2.2 Calculate the difference between each subsequent value of RpeakDiffs_ms
    diff_RpeakDiffs_preRDM_ms = diff(RpeakDiffs_preRDM_ms);

    % 2.3 Square the resulting values
    squared_diffs_preRDM = diff_RpeakDiffs_preRDM_ms .^ 2;

    % 2.4 Calculate the mean of the squared values
    mean_squared_diffs_preRDM = mean(squared_diffs_preRDM);

    % 2.5 Calculate the RMSSD HRV
    hrv_preRDM(i) = sqrt(mean_squared_diffs_preRDM); % RMSSD HRV ****

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%% Post-RDM %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Access the postRDM struct within the current struct
    postRDMStruct = dataStruct{i}.postRDM;

    % Access the fiducial_summary_i_secs table within postRDM
    fiducialTable_postRDM = postRDMStruct.fiducial_summary_i_secs;

    % Extract the Rpeak_i_secs_inv_postRDM column
    if any("Rpeak_i_secs_inv_postRDM" == fiducialTable_postRDM.Properties.VariableNames)
        RpeakValues_postRDM{i} = fiducialTable_postRDM.Rpeak_i_secs_inv_postRDM;
    elseif any("Rpeak_i_secs_vis_postRDM" == fiducialTable_postRDM.Properties.VariableNames)
        RpeakValues_postRDM{i} = fiducialTable_postRDM.Rpeak_i_secs_vis_postRDM;
    end;

    % 1. Starting to calculate the heart rate %%%%%%%%%%%%%%%%%%%%%

    % 1.1 Calculate the difference between each subsequent value
    RpeakDiffs_postRDM{i} = diff(RpeakValues_postRDM{i}); % RRi series ****

    % 1.2 Calculate the instantaneous heart rate series
    instantaneous_heartRates_postRDM{i} = 60./RpeakDiffs_postRDM{i}; % Instantaneous heart rate series ****

    % 1.3 Calculate the average heart rate
    mean_RpeakDiff_postRDM = mean(RpeakDiffs_postRDM{i});
    average_heartRate_postRDM(i) = 60 / mean_RpeakDiff_postRDM; % Average heart rate ****


    % 2. Starting to calculate RMSSD HRV %%%%%%%%%%%%%%%%%%%%%%%%%%

    % 2.1 Convert RpeakDiffs to milliseconds
    RpeakDiffs_postRDM_ms = RpeakDiffs_postRDM{i} .* 1000;

    % 2.2 Calculate the difference between each subsequent value of RpeakDiffs_ms
    diff_RpeakDiffs_postRDM_ms = diff(RpeakDiffs_postRDM_ms);

    % 2.3 Square the resulting values
    squared_diffs_postRDM = diff_RpeakDiffs_postRDM_ms .^ 2;

    % 2.4 Calculate the mean of the squared values
    mean_squared_diffs_postRDM = mean(squared_diffs_postRDM);

    % 2.5 Calculate the RMSSD HRV
    hrv_postRDM(i) = sqrt(mean_squared_diffs_postRDM); % RMSSD HRV ****
end;

average_heartRate_pertrial_table = table(average_heartRate_preRDM', average_heartRate_postRDM', 'VariableNames', ["preRDM", "postRDM"]);
hrv_pertrial_table = table(hrv_preRDM', hrv_postRDM', 'VariableNames', ["preRDM", "postRDM"]);


% Calculate the overall average of the average heart rate and HRV calculated for each trial
% Pre-RDM
overallAverageHeartRate_preRDM = mean(average_heartRate_preRDM, 'omitnan'); % ****
overallAverageHRV_preRDM = mean(hrv_preRDM, 'omitnan'); % ****

% Post-RDM
overallAverageHeartRate_postRDM = mean(average_heartRate_postRDM, 'omitnan'); % ****
overallAverageHRV_postRDM = mean(hrv_postRDM, 'omitnan'); % ****


end
