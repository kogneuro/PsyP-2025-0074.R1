function [outPQST] = PQSTdetection(Rpeak_i_sec, Rpeak_i_raw, samp_freq, ecg_bpfilt)
% PQST detection
% Note: With the Leutheuser method, Q and S positions are not accurate, 
% only estimations for further P and T peak detection. 
% 
% The Bhonsle method takes Q and S positions from the Leutheuser method (+-
% 0.06 s) as the one of the ends of the search windows for the Q and S
% peaks, with the current R peak being the other end of the
% search window, and defines the Q and S peaks as the minimum values in the
% search window. The 0.06 s window was thought to be adequate based on
% observed ECG data for a range of heart rates (50 - 130 bpm; heart rates
% outside of this range might also work but were not tested).
% 
% Accurate identification of Q and S not necessary for further
% analyses so using the Leutheusen method is also ok.

%% Inputs
% Rpeak_i_sec - indices of R peaks in seconds
% Rpeak_i_raw - indices of R peaks
% samp_freq   - sampling frequency
% ecg_bpfilt  - band pass filtered ECG of relevant section

%% Outputs
% outPQST           - output struct
% outPQST.P_i_sec   - P peaks' indices in seconds
% outPQST.P_i_raw   - P peaks' indices
% outPQST.P_amp_raw - P peaks' amplitude
% outPQST.Q_i_sec   - Q peaks' indices in seconds
% outPQST.Q_i_raw   - Q peaks' indices
% outPQST.Q_amp_raw - Q peaks' amplitude
% outPQST.S_i_sec   - S peaks' indices in seconds
% outPQST.S_i_raw   - S peaks' indices
% outPQST.S_amp_raw - S peaks' amplitude
% outPQST.T_i_sec   - T peaks' indices in seconds
% outPQST.T_i_raw   - T peaks' indices
% outPQST.T_amp_raw - T peaks' amplitude

%% Reference
% Leutheuser, H., Gradl, S., Anneken, L., Arnold, M., Lang, N., Achenbach, S., & Eskofier, B. M. (2016, July 21). 
% Instantaneous P- and T-Wave Detection: Assessment of Three ECG Fiducial Points Detection Algorithms. 
% 2016 IEEE 13th International Conference on Wearable and Implantable Body Sensor Networks (BSN), 
% San Francisco, CA, USA. https://doi.org/10.1109/BSN.2016.7516283

%%
outPQST = {};
outPQST.P_i_sec = zeros(size(Rpeak_i_sec));
outPQST.P_i_raw = zeros(size(Rpeak_i_sec));
outPQST.P_amp_raw = zeros(size(Rpeak_i_sec));
outPQST.Q_i_sec = zeros(size(Rpeak_i_sec));
outPQST.Q_i_raw = zeros(size(Rpeak_i_sec));
outPQST.Q_amp_raw = zeros(size(Rpeak_i_sec));
outPQST.S_i_sec = zeros(size(Rpeak_i_sec));
outPQST.S_i_raw = zeros(size(Rpeak_i_sec));
outPQST.S_amp_raw = zeros(size(Rpeak_i_sec));
outPQST.T_i_sec = zeros(size(Rpeak_i_sec));
outPQST.T_i_raw = zeros(size(Rpeak_i_sec));
outPQST.T_amp_raw = zeros(size(Rpeak_i_sec));

for Rind = 1:numel(Rpeak_i_sec)
    if Rpeak_i_sec(Rind) > 0.06 % there needs to be a certain amount of buffer before the R-peak (only affects some cases and only the first R-peak)
% %         % Leutheuser method for Q peak detection
% %         % Q index (0.06 s left of current R-peak), also the index of the end of the P-peak search window
% %         Q_i_sec = Rpeak_i_sec(Rind) - 0.06;
% %         Q_i_raw = round(Q_i_sec*samp_freq);
% %         % Q amplitude
% %         Q_amp_raw = ecg_bpfilt(Q_i_raw);

        % Bhonsle method for more accurate Q peak detection
        % Index of beginning of Q-peak search window (left of current R-peak)
        Qsearch_begin_i_sec = Rpeak_i_sec(Rind) - 0.06;
        Qsearch_begin_i_raw = round(Qsearch_begin_i_sec*samp_freq);

        % Find Q-peak by finding the minimum peak in each search window (fast naïve wave event detection algorithm)
        [Q_amp_raw, Q_ind_insearchwindow] = min(ecg_bpfilt(Qsearch_begin_i_raw:Rpeak_i_raw(Rind)));
        Q_i_raw = Qsearch_begin_i_raw + Q_ind_insearchwindow - 1;
        Q_i_sec = Q_i_raw/samp_freq;
 
    else
        Q_i_sec   = NaN;
        Q_i_raw   = NaN;
        Q_amp_raw = NaN;

    end;
    
% %     % Leutheuser method for S peak detection
% %     % S index (0.06 s right of current R-peak), also the index of the beginning of the T-peak search window
% %     S_i_sec = Rpeak_i_sec(Rind) + 0.06;
% %     S_i_raw = round(S_i_sec*samp_freq);
% % 
% %     if S_i_raw > length(ecg_bpfilt) % if the index of the S-peak exceeds the length of the current ECG section (only affects some cases and only the last R-peak)
% %         S_i_sec   = NaN;
% %         S_i_raw   = NaN;
% %         S_amp_raw = NaN;
% %     else
% %         % S amplitude
% %         S_amp_raw = ecg_bpfilt(S_i_raw);
% %     end;

    % Bhonsle method for more accurate S peak detection 
    % Index of end of S-peak search window (right of current R-peak)
    Ssearch_end_i_sec = Rpeak_i_sec(Rind) + 0.06;
    Ssearch_end_i_raw = round(Ssearch_end_i_sec*samp_freq);

    if Ssearch_end_i_raw > length(ecg_bpfilt) % if the search window for the S-peak exceeds the length of the current ECG section (only affects some cases and only the last R-peak)
        S_i_sec   = NaN;
        S_i_raw   = NaN;
        S_amp_raw = NaN;

    else
        % Find S-peak by finding the minimum peak in each search window (fast naïve wave event detection algorithm)
        [S_amp_raw, S_ind_insearchwindow] = min(ecg_bpfilt(Rpeak_i_raw(Rind):Ssearch_end_i_raw));
        S_i_raw = Rpeak_i_raw(Rind) + S_ind_insearchwindow - 1;
        S_i_sec = S_i_raw/samp_freq;

    end;
    
    if Rind ~= 1 % No P or T wave detection is possible for the first R peak in trial (calculating these fiducial points requires three consecutive R-peaks, current R-peak, 1 before and 1 after)
        % Calculate current RR interval
        RRc = Rpeak_i_sec(Rind) - Rpeak_i_sec(Rind-1);

        % P-peak search window duration
        Pwin_dur = 0.4*RRc;

        % Index of beginning of P-peak search window (left of current R-peak)
        Psearch_begin_i_sec = Rpeak_i_sec(Rind) - Pwin_dur;
        Psearch_begin_i_raw = round(Psearch_begin_i_sec*samp_freq);

        % Find P-peak by finding the maximum peak in each search window (fast naïve wave event detection algorithm)
        [P_amp_raw, P_ind_insearchwindow] = max(ecg_bpfilt(Psearch_begin_i_raw:Q_i_raw));
        P_i_raw = Psearch_begin_i_raw + P_ind_insearchwindow - 1;
        P_i_sec = P_i_raw/samp_freq;

        outPQST.P_i_sec(Rind) = P_i_sec;
        outPQST.P_i_raw(Rind) = P_i_raw;
        outPQST.P_amp_raw(Rind) = P_amp_raw;

        if Rind ~= numel(Rpeak_i_sec) % No T wave detection for last R peak in trial for the same reason as above (calculating these fiducial points requires three consecutive R-peaks, current R-peak, 1 before and 1 after)
            % Calculate subsequent RR interval
            RRs = Rpeak_i_sec(Rind+1) - Rpeak_i_sec(Rind);

            % T-peak search window duration
            Twin_dur = 0.6*RRs;

            % Index of end of T-peak search window (right of current R-peak)
            Tsearch_end_i_sec = Rpeak_i_sec(Rind) + Twin_dur;
            Tsearch_end_i_raw = round(Tsearch_end_i_sec*samp_freq);

            % Find T-peak by finding the maximum peak in each search window (fast naïve wave event detection algorithm)
            [T_amp_raw, T_ind_insearchwindow] = max(ecg_bpfilt(S_i_raw:Tsearch_end_i_raw));
            T_i_raw = S_i_raw + T_ind_insearchwindow - 1;
            T_i_sec = T_i_raw/samp_freq;

            outPQST.T_i_sec(Rind) = T_i_sec;
            outPQST.T_i_raw(Rind) = T_i_raw;
            outPQST.T_amp_raw(Rind) = T_amp_raw;

        elseif Rind == numel(Rpeak_i_sec)
            outPQST.T_i_sec(Rind) = NaN;
            outPQST.T_i_raw(Rind) = NaN;
            outPQST.T_amp_raw(Rind) = NaN;
        end;

    elseif Rind == 1
        outPQST.P_i_sec(Rind) = NaN;
        outPQST.P_i_raw(Rind) = NaN;
        outPQST.P_amp_raw(Rind) = NaN;

        outPQST.T_i_sec(Rind) = NaN;
        outPQST.T_i_raw(Rind) = NaN;
        outPQST.T_amp_raw(Rind) = NaN;

    end;
    outPQST.Q_i_sec(Rind) = Q_i_sec;
    outPQST.Q_i_raw(Rind) = Q_i_raw;
    outPQST.Q_amp_raw(Rind) = Q_amp_raw;
    outPQST.S_i_sec(Rind) = S_i_sec;
    outPQST.S_i_raw(Rind) = S_i_raw;
    outPQST.S_amp_raw(Rind) = S_amp_raw;

end;

%%% For testing only the function (outside of script)
% % Rpeak_i_sec = qrs_i_secs_preRDM_inv;
% % samp_freq   = fs;
% % ecg_bpfilt  = ecg_h_preRDM_inv;

end