function [qrs_amp_raw, qrs_i_raw, delay, ecg_h] = pt_rpeaks(ecg, fs, gr)
% Pan-Tompkins algorithm
% Aishwarya 'Ash' Bhonsle (AB)

%% Inputs
% ecg: raw 1d ECG vector signal
% fs: sampling frequency, in our case 1000 Hz
% gr: set to 1 for graphical output, 0 for no graphical output; if
% unspecified, default is 1.

%% Outputs
% qrs_amp_raw: amplitudes of R peaks 
% qrs_i_raw: indices of R peaks
% delay: number of samples by which the signal is delayed due to the filtering
% ecg_h: bandpass filtered ECG data %%AB

%% References:
% Adapted by AB from:
%[1] Sedghamiz. H, "Matlab Implementation of Pan Tompkins ECG QRS
%detector.",2014. (See researchgate)
% Based on:
%[2] PAN.J, TOMPKINS. W.J,"A Real-Time QRS Detection Algorithm" IEEE
%TRANSACTIONS ON BIOMEDICAL ENGINEERING, VOL. BME-32, NO. 3, MARCH 1985.

% Also: https://www.youtube.com/watch?v=ofDHz77hm1c

%%
if ~isvector(ecg)
    error('ECG must be a row or column vector');
end;

if nargin < 3
    gr = 1; % Function always plots by default
end;

ecg = -ecg(:); % Vectorise

%% INITIALISE VARIABLES
delay = 0; % number of samples by which the signal is delayed due to the filtering
skip = 0; % becomes one when a T wave is detected
m_selected_RR = 0; % ???
mean_RR = 0; % mean RR interval
ser_back = 0; % ???
ax = zeros(1,6); % figure axes

%% FILTERING / NOISE CANCELLATION - 5-15 Hz (desirable passband to maximise QRS energy)
% Bandpass filter reduces the influence of muscle noise, 60 Hz
% interference, baseline wander, and T-wave interference. 
if fs == 200 % bandpass filter for noise cancellation of 200 Hz sampling frequency
    ecg = ecg - mean(ecg); % remove mean of signal
    
    % SECOND-ORDER LOW-PASS FILTER, transfer function: H(z) = ((1 - z^(-6))^2)/(1 - z^(-1))^2
    Wn = 12*2/fs;
    N = 3; % third order Butterworth filter
    [a,b] = butter(N, Wn, 'low'); % Bandpass filtering
    ecg_l = filtfilt(a, b, ecg);
    ecg_l = ecg_l/max(abs(ecg_l)); % Low-pass filtered signal
    
    % Start figure
    if gr
        figure;
        ax(1) = subplot(321); plot(ecg); axis tight; title('Raw signal');
        ax(2) = subplot(322); plot(ecg_l); axis tight; title('Low-pass filtered');
    end;
    
    % HIGH-PASS FILTER, transfer function: H(z) = (-1+32z^(-16)+z^(-32))/(1+z^(-1)) 
    % Design of high-pass filter is based on subtracting the output of a
    % fist-order low-pass filter from an all-pass filter (i.e. the samples
    % in the original signal). 
    Wn = 5*2/fs;
    N = 3; % order of 3 less processing
    [a, b] = butter(N, Wn, 'high'); % Bandpass filtering
    ecg_h = filtfilt(a,b, ecg_l);
    ecg_h = ecg_h/max(abs(ecg_h)); % High-pass filtered signal
    
    % Add to figure
    if gr
     ax(3) = subplot(323); plot(ecg_h); axis tight; title('High-pass filtered');
    end;
else % bandpass filter for noise cancellation of sampling frequencies other than 200 Hz
    f1 = 5; % Low frequency cut-off to get rid of baseline wander
    f2 = 15; % Cut-off frequency to discard high-frequency noise
    Wn = [f1 f2]*2/fs; % Cut-off frequencies based on sampling frequency, fs
    N = 3; % third order Butterworth filter
    [a, b] = butter(N, Wn); % bandpass filtering; a and b are transfer function coefficients for this filter with above cutoff frequency
    ecg_h = filtfilt(a, b, ecg); % forward and reverse filter signal to correct for phase distortion introduced by one-pass filter (not perfect in practice). 
    ecg_h = ecg_h/max(abs(ecg_h)); % Final bandpass filtered signal
    
    % Figure 
    if gr
        ax(1) = subplot(3, 2, [1 2]); plot(ecg); axis tight; title('Raw signal');
        ax(3) = subplot(323); plot(ecg_h); axis tight; title('Bandpass filtered');
    end;
end;

%% DERIVATIVE
% Transfer function: H(z) = (1/8T)(-z^(-2) - 2z^(-1) + 2z + z^(2))
% After filtering, signal is differentiated to provide the QRS-complex
% slope information. Use a five-point derivative with the above transfer
% function.
if fs ~= 200
 int_c = (5-1)/(fs*1/40);
 b = interp1(1:5,[1 2 0 -2 -1].*(1/8)*fs, 1:int_c:5);
else
 b = [1 2 0 -2 -1].*(1/8)*fs;   
end;

ecg_d = filtfilt(b,1,ecg_h);
ecg_d = ecg_d/max(ecg_d); % Final derivative filtered signal

% Figure
if gr
    ax(4) = subplot(324); plot(ecg_d); axis tight; title('Derivative');
end;

%% SQUARING FUNCTION
% Y(nT) = [x(nT)]^2, where T is the sampling period
% After differentiation, signal is squared point by point. This makes all
% data points positive and does nonlinear amplification of the output of
% the derivative emphasising the higher frequencies (i.e. predominantly the
% ECG frequencies). I.e. Squaring nonlinearly enhances the dominant peaks. 
ecg_s = ecg_d.^2; % Squared signal

% Figure
if gr
    ax(5)=subplot(325); plot(ecg_s); axis tight; title('Squaring function');
end;

%% MOVING-WINDOW INTEGRATION / MOVING AVERAGE
% Y(nt) = (1/N)[x(nT-(N - 1)T)+ x(nT - (N - 2)T)+...+x(nT)], where N is the
% number of samples in the width of the integration window
% The purpose of moving-window integration is to obtain wave-form feature
% feature information in addition to the slope of the R wave. 

ecg_m = conv(ecg_s, ones(1, round(0.150*fs))/round(0.150*fs)); % in our case, window is 150 samples wide or 150 ms (as sampling frequency is 1000 Hz)
% 150 ms seems to be a good window size, as normal QRS is supposed to be 80-100 ms, and anything above 120 ms is "abnormal".

delay = delay + round(0.150*fs)/2; % number of samples by which the signal is delayed due to the filtering

% Figure 
if gr
    ax(6) = subplot(326); plot(ecg_m); axis tight;
    title('Moving-window integration: averaged with 30 samples wide window'); 
    axis tight;
end

%% FIDUCIAL MARKS
% The QRS complex corresponds to the rising edge of the integration
% waveform. The time duration of the rising edge is equal to the width of
% the QRS complex. A fiducial mark for the temporal location QRS complex
% can be determined from the rising edge according to the desired waveform
% feature to be marked such as the maximal slope of the peak of the R wave.
% NOTE: a minimum distance of 200 samples is considered between each R wave
% as there is a 200 ms refractory period before the next one can be
% detected since QRS complexes cannot occur more closely than this physiologically. 

[pks,locs] = findpeaks(ecg_m,'MINPEAKDISTANCE',round(0.2*fs)); % identifies ALL peaks in data

%% INITIALISE SOME PARAMETERS
LLp = length(pks); % number of peaks detected 

% Stores QRS with respect to signal and filtered signal
qrs_c = zeros(1,LLp); % amplitudes of R peaks
qrs_i = zeros(1,LLp); % indices of R peaks
qrs_i_raw = zeros(1,LLp); % amplitudes of R peaks
qrs_amp_raw= zeros(1,LLp); % indices of R peaks

% Noise buffers
nois_c = zeros(1,LLp);
nois_i = zeros(1,LLp);

% Buffers for signal and noise
SIGL_buf = zeros(1,LLp);
NOISL_buf = zeros(1,LLp);
SIGL_buf1 = zeros(1,LLp);
NOISL_buf1 = zeros(1,LLp);
THRS_buf1 = zeros(1,LLp);
THRS_buf = zeros(1,LLp);

%% INITIALISE LEARNING PHASE 
% Requires 2 seconds to initialise detection thresholds based upon MWI signal
% (THR_SIG) and noise (THR_NOISE) peaks
THR_SIG = max(ecg_m(1:2*fs))*1/4; % 0.25 of the max amplitude %%AB changed 1/3 to 1/4
THR_NOISE = mean(ecg_m(1:2*fs))*1/2; % 0.5 of the mean signal is considered to be noise
SIG_LEV = THR_SIG;
NOISE_LEV = THR_NOISE;

%% INITIALISE BANDPASS FILTER THRESHOLD (2 seconds of the bandpass singal)
THR_SIG1 = max(ecg_h(1:2*fs))*1/4; % 0.25 of the max amplitude %%AB changed 1/3 to 1/4
THR_NOISE1 = mean(ecg_h(1:2*fs))*1/2; 
SIG_LEV1 = THR_SIG1; % Signal level in Bandpass filtered signal
NOISE_LEV1 = THR_NOISE1; % Noise level in Bandpass filtered signal

%% THRESHOLDING AND DECISION RULES
Beat_C = 0; % Raw Beats
Beat_C1 = 0; % Filtered Beats
Noise_Count = 0; % Noise Counter

for i = 1 : LLp  
    % Locate the corresponding peak in the bandpass filtered signal
    if locs(i)-round(0.150*fs)>= 1 && locs(i)<= length(ecg_h) 
          [y_i,x_i] = max(ecg_h(locs(i)-round(0.150*fs):locs(i)));
    else
      if i == 1
        [y_i,x_i] = max(ecg_h(1:locs(i)));
        ser_back = 1;
      elseif locs(i)>= length(ecg_h)
        [y_i,x_i] = max(ecg_h(locs(i)-round(0.150*fs):end)); 
      end;       
    end;
    
    % Update the heart rate
    if Beat_C >= 9        
        diffRR = diff(qrs_i(Beat_C-8:Beat_C)); % calculate RR interval
        mean_RR = mean(diffRR); % calculate mean of 8 previous R waves interval
        comp = qrs_i(Beat_C)-qrs_i(Beat_C-1); % latest RR interval
    
        if comp <= 0.92*mean_RR || comp >= 1.16*mean_RR
            % lower thresholds to detect better in MWI
            THR_SIG = 0.5*(THR_SIG);
            THR_SIG1 = 0.5*(THR_SIG1);               
        else
            m_selected_RR = mean_RR; % latest regular beats mean
        end;     
    end;
    
    % Calculate the mean of the last 8 R waves to ensure QRS is not outside
    % the acceptable range
    if m_selected_RR
       test_m = m_selected_RR; % if the regular RR available, use it   
    elseif mean_RR && m_selected_RR == 0
       test_m = mean_RR;   
    else
       test_m = 0;
    end;

    if test_m
      if (locs(i) - qrs_i(Beat_C)) >= round(1.66*test_m) % missed QRS 
          [pks_temp, locs_temp] = max(ecg_m(qrs_i(Beat_C)+ round(0.200*fs):locs(i)-round(0.200*fs))); % search back and locate the max in this interval
          locs_temp = qrs_i(Beat_C)+ round(0.200*fs) + locs_temp -1; % location of QRS

          if pks_temp > THR_NOISE
           Beat_C = Beat_C + 1;
           qrs_c(Beat_C) = pks_temp;
           qrs_i(Beat_C) = locs_temp; 
           
           % Locate in filtered signal
           if locs_temp <= length(ecg_h)
              [y_i_t,x_i_t] = max(ecg_h(locs_temp-round(0.150*fs):locs_temp)); %%%%
           else
              [y_i_t,x_i_t] = max(ecg_h(locs_temp-round(0.150*fs):end)); %%%%
           end;
           
           % Bandpass signal threshold
           if y_i_t > THR_NOISE1 
              Beat_C1 = Beat_C1 + 1;
              qrs_i_raw(Beat_C1) = locs_temp-round(0.150*fs)+ (x_i_t - 1); %%%% save index of QRS in bandpass signal 
              qrs_amp_raw(Beat_C1) = y_i_t; % save amplitude of QRS in bandpass signal 
              SIG_LEV1 = 0.25*y_i_t + 0.75*SIG_LEV1; % second threshold 
           end;
           
           not_nois = 1;
           SIG_LEV = 0.25*pks_temp + 0.75*SIG_LEV; % second threshold             
          end;             
      else
          not_nois = 0;         
      end;
    end;
    
    % Find noise and QRS peaks
    if pks(i) >= THR_SIG   
       % If no QRS 360 ms after the previous QRS, check if it's a T wave
       % When RR interval is less than 360 ms (it must be greater than the
       % 200 ms latency), a judgment is made to determine whether the
       % current QRS complex has been correctly identified or whether it is
       % really a T wave. If the maximal slope that occurs during the
       % waveform is less than half that of the QRS waveform that preceded
       % it, it is identified to be T wave; otherwise it is called a QRS
       % complex. 
       if Beat_C >= 3
          if (locs(i)-qrs_i(Beat_C)) <= round(0.3600*fs)
              Slope1 = mean(diff(ecg_m(locs(i)-round(0.075*fs):locs(i)))); % mean slope of the waveform at that position
              Slope2 = mean(diff(ecg_m(qrs_i(Beat_C)-round(0.075*fs):qrs_i(Beat_C)))); % mean slope of previous R wave
              if abs(Slope1) <= abs(0.5*(Slope2)) % slope less then 0.5 of previous R
                 Noise_Count = Noise_Count + 1;
                 nois_c(Noise_Count) = pks(i);
                 nois_i(Noise_Count) = locs(i);
                 skip = 1; % skip is 1 when T wave is identified
                 % Adjust noise levels
                 NOISE_LEV1 = 0.125*y_i + 0.875*NOISE_LEV1;
                 NOISE_LEV = 0.125*pks(i) + 0.875*NOISE_LEV; 
              else
                 skip = 0;
              end;
          end;
       end;
       
       if skip == 0  % if not a T wave but a QRS   
          Beat_C = Beat_C + 1;
          qrs_c(Beat_C) = pks(i);
          qrs_i(Beat_C) = locs(i);

          % Bandpass filter check threshold 
          if y_i >= THR_SIG1  
              Beat_C1 = Beat_C1 + 1;
              if ser_back 
                 qrs_i_raw(Beat_C1) = x_i; % save index of QRS in bandpass signal 
              else
                 qrs_i_raw(Beat_C1)= locs(i)-round(0.150*fs)+ (x_i - 1); %%%% save index of QRS in bandpass signal 
              end;
              qrs_amp_raw(Beat_C1) =  y_i; % save amplitude of QRS in bandpass signal
              SIG_LEV1 = 0.125*y_i + 0.875*SIG_LEV1; % adjust threshold for bandpass filtered signal
          end;
         SIG_LEV = 0.125*pks(i) + 0.875*SIG_LEV; % adjust signal level
       end;
              
    elseif (THR_NOISE <= pks(i)) && (pks(i) < THR_SIG)
         NOISE_LEV1 = 0.125*y_i + 0.875*NOISE_LEV1; % adjust noise level in filtered signal
         NOISE_LEV = 0.125*pks(i) + 0.875*NOISE_LEV; % adjust noise level in MWI   
         
    elseif pks(i) < THR_NOISE
        Noise_Count = Noise_Count + 1;
        nois_c(Noise_Count) = pks(i);
        nois_i(Noise_Count) = locs(i);    
        NOISE_LEV1 = 0.125*y_i + 0.875*NOISE_LEV1; % noise level in filtered signal    
        NOISE_LEV = 0.125*pks(i) + 0.875*NOISE_LEV; % adjust noise level in MWI   
    end;
               
    % Adjust the threshold with SNR
    if NOISE_LEV ~= 0 || SIG_LEV ~= 0
        THR_SIG = NOISE_LEV + 0.25*(abs(SIG_LEV - NOISE_LEV));
        THR_NOISE = 0.5*(THR_SIG);
    end;
    
    % Adjust the threshold with SNR for bandpass filtered signal 
    if NOISE_LEV1 ~= 0 || SIG_LEV1 ~= 0
        THR_SIG1 = NOISE_LEV1 + 0.25*(abs(SIG_LEV1 - NOISE_LEV1));
        THR_NOISE1 = 0.5*(THR_SIG1);
    end;
    
    % Keep track of thresholds of smoothed signal
    SIGL_buf(i) = SIG_LEV;
    NOISL_buf(i) = NOISE_LEV;
    THRS_buf(i) = THR_SIG;

    % Keep track of thresholds of filtered signal 
    SIGL_buf1(i) = SIG_LEV1;
    NOISL_buf1(i) = NOISE_LEV1;
    THRS_buf1(i) = THR_SIG1;
    
    % Reset parameters 
    skip = 0;                                                   
    not_nois = 0; 
    ser_back = 0;    
end;

%% Adjust lengths
qrs_i_raw = qrs_i_raw(1:Beat_C1);
qrs_amp_raw = qrs_amp_raw(1:Beat_C1);
qrs_c = qrs_c(1:Beat_C);
qrs_i = qrs_i(1:Beat_C);

%% Plot results
if gr
    % black = noise, green = adaptive threshold, red = signal level, red circles = QRS adaptive threshold
    hold on,scatter(qrs_i,qrs_c,'m');
    hold on,plot(locs,NOISL_buf,'--k','LineWidth',2);
    hold on,plot(locs,SIGL_buf,'--r','LineWidth',2);
    hold on,plot(locs,THRS_buf,'--g','LineWidth',2);
    hold on, legend('ECG singal', 'QRS', 'Noise', 'Adaptive threshold', 'Signal level'); %%AB
    if any(ax)
        ax(~ax) = []; 
        linkaxes(ax,'x');
        zoom on;
    end;
end;

% Overlay on signals 
if gr
   figure;
   az(1)=subplot(311);
   plot(ecg_h);
   title('QRS on Filtered Signal');
   axis tight;
   hold on,scatter(qrs_i_raw,qrs_amp_raw,'m');
   hold on,plot(locs,NOISL_buf1,'LineWidth',2,'Linestyle','--','color','k');
   hold on,plot(locs,SIGL_buf1,'LineWidth',2,'Linestyle','-.','color','r');
   hold on,plot(locs,THRS_buf1,'LineWidth',2,'Linestyle','-.','color','g');
   hold on, legend('ECG signal', 'QRS', 'Noise', 'Adaptive threshold', 'Signal level'); %%AB
   az(2)=subplot(312);plot(ecg_m);
   title('QRS on MWI signal');axis tight; %%AB
   hold on,scatter(qrs_i,qrs_c,'m');
   hold on,plot(locs,NOISL_buf,'LineWidth',2,'Linestyle','--','color','k');
   hold on,plot(locs,SIGL_buf,'LineWidth',2,'Linestyle','-.','color','r');
   hold on,plot(locs,THRS_buf,'LineWidth',2,'Linestyle','-.','color','g');
   hold on, legend('ECG signal', 'QRS', 'Noise', 'Adaptive threshold', 'Signal level'); %%AB
   az(3)=subplot(313);
   plot(ecg-mean(ecg));
   title('Pulse train of the found QRS on ECG signal');
   axis tight;
   line(repmat(qrs_i_raw,[2 1]),...
       repmat([min(ecg-mean(ecg))/2; max(ecg-mean(ecg))/2],size(qrs_i_raw)),...
       'LineWidth',2.5,'LineStyle','-.','Color','r');
   linkaxes(az,'x');
   zoom on;
end;

% %%AB
% for i = 2:size(qrs_i_raw, 2)
%     rri_pt(i-1) = qrs_i_raw(i) - qrs_i_raw(i-1); % RR intervals over the whole course of the trial
% end;
% 
% rri_pt = rri_pt';
% rri_pt = [rri_pt(1); rri_pt];
% 
% rri_pt_secs = rri_pt/1000;
% 
% bpm_pt = 60./rri_pt_secs;
% time_bpm = qrs_i_raw'/1000;
% 
% time_ecg_h = 1:length(ecg_h);
% time_ecg_h = time_ecg_h/1000;
% 
% qrs_i_ms = qrs_i_raw/1000;
% 
% figure;
% subplot(2,1,1);
% plot(time_ecg_h, ecg_h);
% axis tight;
% title('QRS on Filtered Signal');
% hold on,scatter(qrs_i_ms,qrs_amp_raw,'m');
% hold on, legend('ECG signal', 'QRS'); 
% hold on
% subplot(2,1,2);
% plot(time_bpm, bpm_pt);
% xlim([0 time_bpm(end)]);
% title('Heart rate over time');

end
