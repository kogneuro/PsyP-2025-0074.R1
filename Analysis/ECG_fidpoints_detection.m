%% R peak detection (and all other fiducial points) and artefact detection - for 8 second trials (4 seconds pre to 4 seconds post RDM)
% Normal ECG intervals: https://emedicine.medscape.com/article/2172196-overview?form=fpf
% T-wave and it's abnormalities: https://litfl.com/t-wave-ecg-library/

% RMSSD HRV equation: 
% https://www.kubios.com/blog/hrv-analysis-methods/
% https://www.biopac.com/application/ecg-cardiology/advanced-feature/rmssd-for-hrv-analysis/

% HRV (esp. RMSSD) ranges: https://welltory.com/rmssd-and-other-hrv-measurements/


clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder where the relevant preprocessed data is stored 
cd_path = [''];
cd(cd_path); % Path where the relevant preproc AC data is stored 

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
        if strcmp(runtypes(run_idx), '1')
            datafilenames = ['*S' subjects(sub_idx, :) '*B1'];
        elseif strcmp(runtypes(run_idx), '2')
            datafilenames = ['*S' subjects(sub_idx, :) '*B2'];
        else
            datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx) '*ECGpreproc_4sPreandPost'];
        end;

        alldatafiles = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type

        % Create empty structs for storing processed data
        ECGfid_data              = {}; % new data struct
        ECGfid_data.Type         = []; % Run type
        ECGfid_data.Subject      = []; % Subject number
        ECGfid_data.fs           = []; % Sampling frequency

        if strcmp(runtypes(run_idx), 'R') | strcmp(runtypes(run_idx), 'L') | strcmp(runtypes(run_idx), 'H')
            % Invisible / target disappeared
            ECGfid_data.inv          = {}; % sub struct for invisible / target disappeared trials

            % Target Visible
            ECGfid_data.vis          = {}; % sub struct for target visible trials

        end;


        for file_idx = 1:size(alldatafiles, 1) % file (run) number *****************************************************************************************************
            datafile = dir(alldatafiles(file_idx).name);
            load(datafile.name); % load appropriate file for current subject and run type and run number

            if strcmp(runtypes(run_idx), 'R') | strcmp(runtypes(run_idx), 'L') | strcmp(runtypes(run_idx), 'H')
                data = trials_preprocdata;
            elseif strcmp(runtypes(run_idx), '1') | strcmp(runtypes(run_idx), '2')
                data = baseline_preprocdata;
            end;
            fs = data.fsample; % sampling frequency

            if strcmp(runtypes(run_idx), 'R') | strcmp(runtypes(run_idx), 'L') | strcmp(runtypes(run_idx), 'H') % loop for processing RLH data **************************
                ECGfid_data.Type    = runtypes(run_idx);
                ECGfid_data.Subject = subjects(sub_idx, :);
                ECGfid_data.fs      = fs;

                GFS_inv_trials = find(data.trialinfo == 1 | data.trialinfo == 1.01);
                GFS_vis_trials = find(data.trialinfo == 1.111);

                for k = 1:numel(GFS_inv_trials) % loop for processing trials where target disappeared *******************************************************************
                    
                    ecg_inv = data.trial{GFS_inv_trials(k)};

                    %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Pan & Tompkins, 1985
             
                    [Rpeak_amp_raw_inv, Rpeak_i_raw_inv, ECGfid_data.inv{end+1}.Rpeak_delay, ECGfid_data.inv{end+1}.ecg_h] = pt_rpeaks(ecg_inv, fs, gr);
                    
% %                     % Test: R-peak detection
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Rpeak_i_raw_inv, Rpeak_amp_raw_inv, 'c.', 'MarkerSize', 20)
% %                     legend('ECG', 'R')
% %                     title(sprintf('R-peak detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

                    % R-peak indices in seconds
                    Rpeak_i_secs_inv  = Rpeak_i_raw_inv/fs; % pre-RDM onset

                    ECGfid_data.inv{end}.runnum   = str2double(datafile.name(17));  % run number from which this trial comes from
                    ECGfid_data.inv{end}.trialnum = GFS_inv_trials(k);              % trial number

                    RDMonset_ind = dsearchn(data.time{1,GFS_inv_trials(k)}', 4); % index of RDM onset
                    ECGfid_data.inv{end}.RDMonset_ind = RDMonset_ind;
                    
                    % Pre-RDM
                    preRDM_inds = find(Rpeak_i_secs_inv < 4);     % pre-RDM R-peaks indices in Rpeak_i_secs_inv
                    ECGfid_data.inv{end}.preRDM_inds = preRDM_inds;
                    
                    ECGfid_data.inv{end}.preRDM.ecg_h = ECGfid_data.inv{end}.ecg_h(1:RDMonset_ind); % pre-RDM ECG
                    
                    % Post-RDM
                    postRDM_inds = find(Rpeak_i_secs_inv > 4);    % post-RDM R-peaks indices in Rpeak_i_secs_inv
                    ECGfid_data.inv{end}.postRDM_inds = postRDM_inds;

                    ECGfid_data.inv{end}.postRDM.ecg_h = ECGfid_data.inv{end}.ecg_h((RDMonset_ind+1):end); % post-RDM ECG
                    
% %                     % Test: Plot pre and post RDM ECG over whole trial ECG
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'o', 'MarkerSize', 10); % whole trial ECG
% %                     hold on
% %                     plot(1:RDMonset_ind, ECGfid_data.inv{end}.preRDM.ecg_h, 'o'); % pre-RDM ECG
% %                     plot(RDMonset_ind+1:length(ECGfid_data.inv{end}.ecg_h), ECGfid_data.inv{end}.postRDM.ecg_h, 'o'); % post-RDM ECG
% %                     legend('ECG', 'Pre', 'Post')
% %                     title(sprintf('Pre and Post RDM on whole trial ECG - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);
                                      
                  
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
 
% %                     % Test: PQRST peaks detection
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Ppeak_i_raw_inv, Ppeak_amp_raw_inv, 'g.', 'MarkerSize', 20)
% %                     plot(Qpeak_i_raw_inv, Qpeak_amp_raw_inv, 'b.', 'MarkerSize', 20)
% %                     plot(Rpeak_i_raw_inv, Rpeak_amp_raw_inv, 'c.', 'MarkerSize', 20)
% %                     plot(Speak_i_raw_inv, Speak_amp_raw_inv, 'm.', 'MarkerSize', 20)
% %                     plot(Tpeak_i_raw_inv, Tpeak_amp_raw_inv, 'y.', 'MarkerSize', 20)
% %                     legend('ECG', 'P', 'Q', 'R', 'S', 'T')
% %                     title(sprintf('PQRST detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);


                    %%%%%%%% Tend and Pbegin detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Vázquez-Seisdedos et al., 2011

                    [Tend_i_raw_inv, Tend_i_secs_inv, Tend_amp_raw_inv]       = WaveendDetection('T', outPQST_inv.T_i_raw, outPQST_inv.T_i_sec, outPQST_inv.T_amp_raw, fs, ECGfid_data.inv{end}.ecg_h, 0, 0);
                    
                    [Pbegin_i_raw_inv, Pbegin_i_secs_inv, Pbegin_amp_raw_inv] = WaveendDetection('P', outPQST_inv.P_i_raw, outPQST_inv.P_i_sec, outPQST_inv.P_amp_raw, fs, ECGfid_data.inv{end}.ecg_h, 0, 0);
                    
% %                     % Test: PbeginPQRSTTend points detection
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Pbegin_i_raw_inv, Pbegin_amp_raw_inv, 'r.', 'MarkerSize', 20)
% %                     plot(Ppeak_i_raw_inv, Ppeak_amp_raw_inv, 'g.', 'MarkerSize', 20)
% %                     plot(Qpeak_i_raw_inv, Qpeak_amp_raw_inv, 'b.', 'MarkerSize', 20)
% %                     plot(Rpeak_i_raw_inv, Rpeak_amp_raw_inv, 'c.', 'MarkerSize', 20)
% %                     plot(Speak_i_raw_inv, Speak_amp_raw_inv, 'm.', 'MarkerSize', 20)
% %                     plot(Tpeak_i_raw_inv, Tpeak_amp_raw_inv, 'y.', 'MarkerSize', 20)
% %                     plot(Tend_i_raw_inv, Tend_amp_raw_inv, 'k.', 'MarkerSize', 20)
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('All fiducial points detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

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
                     
% %                     % Test: Whole trial fiducial points detection
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Pbegin_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Pbegin_amp_raw_inv], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Ppeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Ppeak_amp_raw_inv], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Qpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Qpeak_amp_raw_inv], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Rpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Rpeak_amp_raw_inv], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Speak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Speak_amp_raw_inv], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Tpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Tpeak_amp_raw_inv], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Tend_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Tend_amp_raw_inv], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Whole trial all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);
% % 
% %                     % Test: Pre-RDM ECG for good measure
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.preRDM.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Pbegin_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Pbegin_amp_raw_inv_preRDM], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Ppeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Ppeak_amp_raw_inv_preRDM], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Qpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Qpeak_amp_raw_inv_preRDM], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Rpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Rpeak_amp_raw_inv_preRDM], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Speak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Speak_amp_raw_inv_preRDM], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Tpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Tpeak_amp_raw_inv_preRDM], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Tend_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Tend_amp_raw_inv_preRDM], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Pre-RDM all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);
% %                     
% %                     % Test: Plot post-RDM ECG to see if all fiducial points are aligned (i.e. has adjusting the indices worked)
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.postRDM.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Pbegin_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Pbegin_amp_raw_inv_postRDM], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Ppeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Ppeak_amp_raw_inv_postRDM], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Qpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Qpeak_amp_raw_inv_postRDM], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Rpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Rpeak_amp_raw_inv_postRDM], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Speak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Speak_amp_raw_inv_postRDM], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Tpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Tpeak_amp_raw_inv_postRDM], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Tend_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Tend_amp_raw_inv_postRDM], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Post-RDM all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

                end;

                for k = 1:numel(GFS_vis_trials) % loop for processing trials where target remained visible **************************************************************

                    ecg_vis = data.trial{GFS_vis_trials(k)};

                    %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Pan & Tompkins, 1985

                    [Rpeak_amp_raw_vis, Rpeak_i_raw_vis, ECGfid_data.vis{end+1}.Rpeak_delay, ECGfid_data.vis{end+1}.ecg_h] = pt_rpeaks(ecg_vis, fs, gr);
                    
% %                     % Test: R-peak detection
% %                     figure;
% %                     plot(ECGfid_data.vis{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Rpeak_i_raw_vis, Rpeak_amp_raw_vis, 'c.', 'MarkerSize', 20)
% %                     legend('ECG', 'R')
% %                     title(sprintf('R-peak detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

                    % R-peak indices in seconds
                    Rpeak_i_secs_vis  = Rpeak_i_raw_vis/fs; % pre-RDM onset

                    ECGfid_data.vis{end}.runnum   = str2double(datafile.name(17));  % run number from which this trial comes from
                    ECGfid_data.vis{end}.trialnum = GFS_vis_trials(k);              % trial number

                    RDMonset_ind = dsearchn(data.time{1,GFS_vis_trials(k)}', 4); % index of RDM onset
                    ECGfid_data.vis{end}.RDMonset_ind = RDMonset_ind;

                    % Pre-RDM
                    preRDM_inds = find(Rpeak_i_secs_vis < 4);     % pre-RDM R-peaks indices in Rpeak_i_secs_vis
                    ECGfid_data.vis{end}.preRDM_inds = preRDM_inds;

                    ECGfid_data.vis{end}.preRDM.ecg_h = ECGfid_data.vis{end}.ecg_h(1:RDMonset_ind); % pre-RDM ECG

                    % Post-RDM
                    postRDM_inds = find(Rpeak_i_secs_vis > 4);    % post-RDM R-peaks indices in Rpeak_i_secs_vis
                    ECGfid_data.vis{end}.postRDM_inds = postRDM_inds;

                    ECGfid_data.vis{end}.postRDM.ecg_h = ECGfid_data.vis{end}.ecg_h((RDMonset_ind+1):end); % post-RDM ECG

% %                     % Test: Plot pre and post RDM ECG over whole trial ECG
% %                     figure;
% %                     plot(ECGfid_data.vis{end}.ecg_h, 'o', 'MarkerSize', 10); % whole trial ECG
% %                     hold on
% %                     plot(1:RDMonset_ind, ECGfid_data.vis{end}.preRDM.ecg_h, 'o'); % pre-RDM ECG
% %                     plot(RDMonset_ind+1:length(ECGfid_data.vis{end}.ecg_h), ECGfid_data.vis{end}.postRDM.ecg_h, 'o'); % post-RDM ECG
% %                     legend('ECG', 'Pre', 'Post')
% %                     title(sprintf('Pre and Post RDM on whole trial ECG - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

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

% %                     % Test: PQRST peaks detection
% %                     figure;
% %                     plot(ECGfid_data.vis{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Ppeak_i_raw_vis, Ppeak_amp_raw_vis, 'g.', 'MarkerSize', 20)
% %                     plot(Qpeak_i_raw_vis, Qpeak_amp_raw_vis, 'b.', 'MarkerSize', 20)
% %                     plot(Rpeak_i_raw_vis, Rpeak_amp_raw_vis, 'c.', 'MarkerSize', 20)
% %                     plot(Speak_i_raw_vis, Speak_amp_raw_vis, 'm.', 'MarkerSize', 20)
% %                     plot(Tpeak_i_raw_vis, Tpeak_amp_raw_vis, 'y.', 'MarkerSize', 20)
% %                     legend('ECG', 'P', 'Q', 'R', 'S', 'T')
% %                     title(sprintf('PQRST detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);


                    %%%%%%%% Tend and Pbegin detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Vázquez-Seisdedos et al., 2011

                    [Tend_i_raw_vis, Tend_i_secs_vis, Tend_amp_raw_vis]       = WaveendDetection('T', outPQST_vis.T_i_raw, outPQST_vis.T_i_sec, outPQST_vis.T_amp_raw, fs, ECGfid_data.vis{end}.ecg_h, 0, 0);

                    [Pbegin_i_raw_vis, Pbegin_i_secs_vis, Pbegin_amp_raw_vis] = WaveendDetection('P', outPQST_vis.P_i_raw, outPQST_vis.P_i_sec, outPQST_vis.P_amp_raw, fs, ECGfid_data.vis{end}.ecg_h, 0, 0);

% %                     % Test: PbeginPQRSTTend points detection
% %                     figure;
% %                     plot(ECGfid_data.vis{end}.ecg_h, 'LineWidth', 2); % whole trial ECG
% %                     hold on
% %                     plot(Pbegin_i_raw_vis, Pbegin_amp_raw_vis, 'r.', 'MarkerSize', 20)
% %                     plot(Ppeak_i_raw_vis, Ppeak_amp_raw_vis, 'g.', 'MarkerSize', 20)
% %                     plot(Qpeak_i_raw_vis, Qpeak_amp_raw_vis, 'b.', 'MarkerSize', 20)
% %                     plot(Rpeak_i_raw_vis, Rpeak_amp_raw_vis, 'c.', 'MarkerSize', 20)
% %                     plot(Speak_i_raw_vis, Speak_amp_raw_vis, 'm.', 'MarkerSize', 20)
% %                     plot(Tpeak_i_raw_vis, Tpeak_amp_raw_vis, 'y.', 'MarkerSize', 20)
% %                     plot(Tend_i_raw_vis, Tend_amp_raw_vis, 'k.', 'MarkerSize', 20)
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('All fiducial points detection in whole trial - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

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
                    
% %                     % Test: Whole trial fiducial points detection
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Pbegin_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Pbegin_amp_raw_inv], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Ppeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Ppeak_amp_raw_inv], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Qpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Qpeak_amp_raw_inv], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Rpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Rpeak_amp_raw_inv], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Speak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Speak_amp_raw_inv], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Tpeak_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Tpeak_amp_raw_inv], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.fiducial_summary_i_raw.Tend_i_raw_inv], [ECGfid_data.inv{end}.fiducial_summary_amp_raw.Tend_amp_raw_inv], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Whole trial all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);
% % 
% %                     % Test: Pre-RDM ECG for good measure
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.preRDM.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Pbegin_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Pbegin_amp_raw_inv_preRDM], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Ppeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Ppeak_amp_raw_inv_preRDM], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Qpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Qpeak_amp_raw_inv_preRDM], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Rpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Rpeak_amp_raw_inv_preRDM], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Speak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Speak_amp_raw_inv_preRDM], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Tpeak_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Tpeak_amp_raw_inv_preRDM], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.preRDM.fiducial_summary_i_raw.Tend_i_raw_inv_preRDM], [ECGfid_data.inv{end}.preRDM.fiducial_summary_amp_raw.Tend_amp_raw_inv_preRDM], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Pre-RDM all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);
% % 
% %                     % Test: Plot post-RDM ECG to see if all fiducial points are aligned (i.e. has adjusting the indices worked)
% %                     figure;
% %                     plot(ECGfid_data.inv{end}.postRDM.ecg_h, 'LineWidth', 2);
% %                     hold on
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Pbegin_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Pbegin_amp_raw_inv_postRDM], 'r.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Ppeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Ppeak_amp_raw_inv_postRDM], 'g.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Qpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Qpeak_amp_raw_inv_postRDM], 'b.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Rpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Rpeak_amp_raw_inv_postRDM], 'c.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Speak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Speak_amp_raw_inv_postRDM], 'm.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Tpeak_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Tpeak_amp_raw_inv_postRDM], 'y.', 'MarkerSize', 20);
% %                     plot([ECGfid_data.inv{end}.postRDM.fiducial_summary_i_raw.Tend_i_raw_inv_postRDM], [ECGfid_data.inv{end}.postRDM.fiducial_summary_amp_raw.Tend_amp_raw_inv_postRDM], 'k.', 'MarkerSize', 20);
% %                     legend('ECG', 'Pbegin', 'P', 'Q', 'R', 'S', 'T', 'Tend')
% %                     title(sprintf('Post-RDM all fiducial points - Trial %d', k))
% %                     box off
% %                     hold off
% %                     set(gca,'FontSize',20);
% %                     set(gca, 'FontName', 'Arial');
% %                     set(gca, 'LineWidth',2);

                end;


            elseif strcmp(runtypes(run_idx), '1') | strcmp(runtypes(run_idx), '2') % loop for processing baseline data ****************************************************
                ECGfid_data.Type    = datafile.name(16:17);
                ECGfid_data.Subject = subjects(sub_idx, :);
                ECGfid_data.fs      = fs;

                for k = 1:numel(data.trial)
                    ecg = data.trial{k}(1, :); % ECG data

                    %%%%%%%% PAN-TOMPKINS ALGORITHM - R-PEAK DETECTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Pan & Tompkins, 1985

                    [Rpeak_amp_raw, Rpeak_i_raw, ECGfid_data.Rpeak_delay, ECGfid_data.ecg_h] = pt_rpeaks(ecg, fs, gr); 
                    
                    % R-peak indices in seconds
                    Rpeak_i_secs  = Rpeak_i_raw/fs; 

                    %%%%%%%% QPST fiducial points detection %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Leutheuser et al., 2016

                    outPQST_baseline  = PQSTdetection(Rpeak_i_secs, Rpeak_i_raw, fs, ECGfid_data.ecg_h);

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

                    [Tend_i_raw, Tend_i_secs, Tend_amp_raw]       = WaveendDetection('T', outPQST_baseline.T_i_raw, outPQST_baseline.T_i_sec, outPQST_baseline.T_amp_raw, fs, ECGfid_data.ecg_h, 0);
                 
                    [Pbegin_i_raw, Pbegin_i_secs, Pbegin_amp_raw] = WaveendDetection('P', outPQST_baseline.P_i_raw, outPQST_baseline.P_i_sec, outPQST_baseline.P_amp_raw, fs, ECGfid_data.ecg_h, 0);
                   
                    %%%%%%%% Fiducial points summary %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    % Table containing amplitudes of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)

                    varNames = ["Pbegin_amp_raw", "Ppeak_amp_raw", "Qpeak_amp_raw", "Rpeak_amp_raw", "Speak_amp_raw", "Tpeak_amp_raw", "Tend_amp_raw"];
                    ECGfid_data.fiducial_summary_amp_raw  = table(Pbegin_amp_raw', Ppeak_amp_raw', Qpeak_amp_raw', Rpeak_amp_raw', Speak_amp_raw', Tpeak_amp_raw', Tend_amp_raw','VariableNames',varNames);

                    % Table containing indices of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)
                    
                    varNames = ["Pbegin_i_raw", "Ppeak_i_raw", "Qpeak_i_raw", "Rpeak_i_raw", "Speak_i_raw", "Tpeak_i_raw", "Tend_i_raw"];
                    ECGfid_data.fiducial_summary_i_raw  = table(Pbegin_i_raw', Ppeak_i_raw', Qpeak_i_raw', Rpeak_i_raw', Speak_i_raw', Tpeak_i_raw', Tend_i_raw','VariableNames',varNames);

                    % Table containing indices in seconds of all fiducial points in this trial (Pbegin, P, Q, R, S, T, Tend)
                    
                    varNames = ["Pbegin_i_secs", "Ppeak_i_secs", "Qpeak_i_secs", "Rpeak_i_secs", "Speak_i_secs", "Tpeak_i_secs", "Tend_i_secs"];
                    ECGfid_data.fiducial_summary_i_secs  = table(Pbegin_i_secs', Ppeak_i_secs', Qpeak_i_secs', Rpeak_i_secs', Speak_i_secs', Tpeak_i_secs', Tend_i_secs','VariableNames',varNames);


                end;

            end;

        end;
        
        rpeak_name = []; % '_ECG_PQRST.mat'
        save(rpeak_name, 'ECGfid_data');

    end;
end;
