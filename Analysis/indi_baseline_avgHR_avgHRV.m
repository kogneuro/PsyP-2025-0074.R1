function [RpeakDiffs, instantaneous_heartRates, average_heartRate, hrv] = indi_baseline_avgHR_avgHRV(dataStruct)
% Calculate the average HR and RMSSD HRV at basline for an individual subject

%% Inputs
% dataStruct - the baseline ECGfid_data data struct for an individual subject after fiducial points analysis

%% Outputs
% RpeakDiffs                - RRi series preRDM
% instantaneous_heartRates  - Instantaneous heart rate series preRDM
% average_heartRate         - Average heart rate for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition 
% hrv                       - Average RMSSD HRV for preRDM trials for this subject observing a given perceptual condition and performing a given cycling condition

%% Reference
% Shaffer, F., & Ginsberg, J. P. (2017). 
% An Overview of Heart Rate Variability Metrics and Norms. 
% Frontiers in Public Health, 5, 258. 
% https://doi.org/10.3389/fpubh.2017.00258

%%

% Access the fiducial_summary_i_secs table in baseline data struct
fiducialTable = dataStruct.fiducial_summary_i_secs;

% Extract the Rpeak_i_secs column
RpeakValues = fiducialTable.Rpeak_i_secs;

% 1. Starting to calculate the heart rate %%%%%%%%%%%%%%%%%%%%%

% 1.1 Calculate the difference between each subsequent value
RpeakDiffs = diff(RpeakValues); % RRi series ****

% 1.2 Calculate the instantaneous heart rate series
instantaneous_heartRates = 60./RpeakDiffs; % Instantaneous heart rate series ****

% 1.3 Calculate the average heart rate
mean_RpeakDiff = mean(RpeakDiffs);
average_heartRate = 60 / mean_RpeakDiff; % Average heart rate ****


% 2. Starting to calculate RMSSD HRV %%%%%%%%%%%%%%%%%%%%%%%%%%

% 2.1 Convert RpeakDiffs to milliseconds
RpeakDiffs_ms = RpeakDiffs .* 1000;

% 2.2 Calculate the difference between each subsequent value of RpeakDiffs_ms
diff_RpeakDiffs_ms = diff(RpeakDiffs_ms);

% 2.3 Square the resulting values
squared_diffs = diff_RpeakDiffs_ms .^ 2;

% 2.4 Calculate the mean of the squared values
mean_squared_diffs = mean(squared_diffs);

% 2.5 Calculate the RMSSD HRV
hrv = sqrt(mean_squared_diffs); % RMSSD HRV ****


end
