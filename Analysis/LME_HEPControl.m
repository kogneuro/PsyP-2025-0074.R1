%% LME %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Data preparation - long format

% Load heart rate data and subject IDs
bpmdata = group_avgIBI.preRDM.BPM;
bpmdata(19, :) = [];

heart_rate_data = bpmdata; % Replace with your heart rate table
HR_R = heart_rate_data.R; % Rest HR
HR_L = heart_rate_data.L; % Low-resistance HR

% Check alignment
if length(mean_R_sigHEP) ~= length(HR_R) || length(mean_L_sigHEP) ~= length(HR_L)
    error('Mismatch in the number of subjects between HEP and HR data.');
end

% Combine into long format
num_subjects = length(HR_R);
Subject = repelem((1:num_subjects)', 2); % Repeat each subject ID for both conditions
Condition = repmat({'Rest'; 'LowRes'}, num_subjects, 1); % Alternate between Rest and Low-resistance
HEP_Amplitude = reshape([mean_R_sigHEP'; mean_L_sigHEP'], [], 1); % Interleave HEP amplitudes
Heart_Rate = reshape([HR_R'; HR_L'], [], 1); % Interleave heart rates

% Create final long-format table
data = table(Subject, Condition, HEP_Amplitude, Heart_Rate);

%%
data.Condition = categorical(data.Condition);
data.Subject = categorical(data.Subject);

disp(categories(data.Condition));  % Displays the levels of Condition
disp(categories(data.Subject));    % Displays the unique subjects

%% Pre-requisites check

% 1 - Linearity
% Scatter plot of HeartRate vs. HEP_amplitude, colored by Condition
gscatter(data.Heart_Rate, data.HEP_Amplitude, data.Condition);
xlabel('Heart Rate');
ylabel('HEP Amplitude');
title('Heart Rate vs. HEP Amplitude by Condition');

% 2 - Normality of residues
% Fit a preliminary linear model (ignoring random effects for now)
mdl = fitlm(data, 'HEP_Amplitude ~ Condition + Heart_Rate');

% Residuals plot
histogram(mdl.Residuals.Raw, 'Normalization', 'pdf');
xlabel('Residuals');
ylabel('Density');
title('Histogram of Residuals');

% 3 - Homogeneity of Variance (Homoscedasticity)
% Boxplot of HEP_amplitude by Condition
boxplot(data.HEP_Amplitude, data.Condition);
ylabel('HEP Amplitude');
title('HEP Amplitude by Condition');

% Residuals vs. fitted values (from the linear model)
figure;
plot(mdl.Fitted, mdl.Residuals.Raw, 'o');
xlabel('Fitted Values');
ylabel('Residuals');
title('Residuals vs. Fitted Values');

% Levene's test for equality of variances
[p, data_stats] = vartestn(data.HEP_Amplitude, data.Condition, 'TestType', 'LeveneAbsolute', 'Display', 'off');

% Display results
fprintf('Levene''s Test p-value: %.4f\n', p);


% 4 - No Multicollinearity
% Calculate correlation between HeartRate and Condition (encoded as numeric)
% Convert Condition to numeric (1 for Rest, 2 for Cycling)
data.ConditionNumeric = double(data.Condition);

% Correlation
corrValue = corr(data.Heart_Rate, data.ConditionNumeric);
fprintf('Correlation between Heart Rate and Condition: %.2f\n', corrValue);

%% LME
% Fit the LME model
lme = fitlme(data, 'HEP_Amplitude ~ Condition + Heart_Rate + (1|Subject)');

% Display the model results
disp(lme);

%%
% Fit the LME model with interaction
lme_interaction = fitlme(data, 'HEP_Amplitude ~ Condition * Heart_Rate + (1|Subject)');

% Display results
disp(lme_interaction);
