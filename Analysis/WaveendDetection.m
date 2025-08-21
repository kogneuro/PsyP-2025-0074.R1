function [FidPoint_end_i_raw, FidPoint_end_i_sec, FidPoint_end_amp] = WaveendDetection(FidPoint, FidPoint_i_raw, FidPoint_i_sec, FidPoint_amp_raw, samp_freq, ecg_bpfilt, figout, plot_der)
% Wave end detection
% Can detect P beginning (Pbegin) and T end (Tend) points

% Note: For heart rates in the 90 - 110 bpm range, there is not a lot of
% gap between Tend and subsequent Pbegin - HEP window might be compromised
% in some trials, which will likely be rejected in HEP analysis.
% For heart rates in the 120 - 130 bpm range (presumably beyond), Tend 
% detection breaks down (usually because Tend and subsequent Pbegin are the
% same). These trials will be rejected in HEP analysis.

%% Inputs:
% FidPoint         - string indicating P or T
% FidPoint_i_raw   - indices of fiducial points of interest 
% FidPoint_i_sec   - indices of fiducial points of interest in seconds
% FidPoint_amp_raw - amplitude of fiducial points of interest
% samp_freq        - sampling frequency 
% ecg_bpfilt       - band pass filtered ECG of relevant section
% figout           - graphic output (1 = yes, 0 = no)
% plot_der           - plot derivative in graphic output (1 = yes, 0 = no)

%% Output: 
% FidPoint_end_i_raw   - indices of end points of fiducial waves of interest
% FidPoint_end_i_sec - indices of end points of fiducial waves of interest in seconds
% FidPoint_end_amp   - amplitude at end point of fiducial wave of interest

%% Reference
% Vázquez-Seisdedos, C. R., Neto, J. E., Marañón Reyes, E. J., Klautau, A., & Limão de Oliveira, R. C. (2011). 
% New Approach for T-Wave End Detection on Electrocardiogram: Performance in Noisy Conditions. 
% BioMedical Engineering OnLine, 10(1), 77. https://doi.org/10.1186/1475-925X-10-77

%%

FidPoint_end_i_raw = zeros(size(FidPoint_i_sec));
FidPoint_end_i_sec = zeros(size(FidPoint_i_sec));
FidPoint_end_amp   = zeros(size(FidPoint_i_sec));

xm_all = zeros(size(FidPoint_i_sec));
ym_all = zeros(size(FidPoint_i_sec));
xr_all = zeros(size(FidPoint_i_sec));
yr_all = zeros(size(FidPoint_i_sec));

for Fidind = 1:numel(FidPoint_i_sec)
    if Fidind == 1 % No Fidend detection for first R-peak in trial
        FidPoint_end_i_raw(Fidind) = NaN;
        FidPoint_end_i_sec(Fidind) = NaN;
        FidPoint_end_amp(Fidind)   = NaN;

        % only for graphic output
        xm_all(Fidind) = NaN;
        ym_all(Fidind) = NaN;
        xr_all(Fidind) = NaN;
        yr_all(Fidind) = NaN;

    elseif Fidind == numel(FidPoint_i_sec) % No Tend detection for last R-peak in trial
        if strcmp(FidPoint, 'T')
            FidPoint_end_i_raw(Fidind) = NaN;
            FidPoint_end_i_sec(Fidind) = NaN;
            FidPoint_end_amp(Fidind)   = NaN;

            % only for graphic output
            xm_all(Fidind) = NaN;
            ym_all(Fidind) = NaN;
            xr_all(Fidind) = NaN;
            yr_all(Fidind) = NaN;

        elseif strcmp(FidPoint, 'P')
            xm_searchwin_start_sec = FidPoint_i_sec(Fidind) - 0.05; % 50 ms before P-peak
            xm_searchwin_start = round(xm_searchwin_start_sec*samp_freq);
            xm_searchwin_end = FidPoint_i_raw(Fidind); % P-peak

            if FidPoint_amp_raw(Fidind) < 0 % if Fid-peak is negative
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = min(firstderiv_ecg_xm); % xm is point with minimum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            elseif FidPoint_amp_raw(Fidind) > 0 % if Fid-peak is positive
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = max(firstderiv_ecg_xm); % xm is point with maximum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            else % if Fid-peak is neither negative nor positive (i.e. zero)
                xm = NaN;
                ym = NaN;

            end;

            xr_searchwin_start_sec = FidPoint_i_sec(Fidind) - 0.2; % 200 ms before P-peak
            xr_searchwin_end_sec = FidPoint_i_sec(Fidind) - 0.1; % 100 ms before P-peak

            xr_searchwin_start = round(xr_searchwin_start_sec*samp_freq);
            xr_searchwin_end = round(xr_searchwin_end_sec*samp_freq);

            firstderiv_ecg_xr = diff(ecg_bpfilt(xr_searchwin_start:xr_searchwin_end));

            xr_rel = dsearchn(firstderiv_ecg_xr,0); % xr is point where 1st derivative is close to 0. Exact location of this point is not very important as long as it is beyond the Fidend point

            xr = xr_searchwin_start + xr_rel;
            yr = ecg_bpfilt(xr);

            xi_all = [xr:xm];
            yi_all = ecg_bpfilt(xi_all);

            % Calculate area of trapeziums
            A = zeros(1, length(xi_all));

            for area_ind = 1:length(xi_all)
                A(area_ind) = 0.5*(ym - yi_all(area_ind))*((2*xr)-xi_all(area_ind)-xm);
            end;

            % Decision rule
            [~,FidPoint_end_ind_rel] = min(A);
            FidPoint_end_i_raw(Fidind) = [xi_all(FidPoint_end_ind_rel)];
            FidPoint_end_i_sec(Fidind) = [FidPoint_end_i_raw(Fidind)/256];
            FidPoint_end_amp(Fidind) = [yi_all(FidPoint_end_ind_rel)];

            % only for graphic output
            xm_all(Fidind) = xm;
            ym_all(Fidind) = ym;
            xr_all(Fidind) = xr;
            yr_all(Fidind) = yr;

        end;

    elseif Fidind ~= 1 | Fidind ~= numel(FidPoint_i_sec)
        if strcmp(FidPoint, 'T')
            xm_searchwin_start = FidPoint_i_raw(Fidind); % T-peak
            xm_searchwin_end_sec = FidPoint_i_sec(Fidind) + 0.2; % 200 ms after T-peak
            xm_searchwin_end = round(xm_searchwin_end_sec*samp_freq);
        elseif strcmp(FidPoint, 'P')
            xm_searchwin_start_sec = FidPoint_i_sec(Fidind) - 0.05; % 50 ms before P-peak
            xm_searchwin_start = round(xm_searchwin_start_sec*samp_freq);
            xm_searchwin_end = FidPoint_i_raw(Fidind); % P-peak
        end;

        if strcmp(FidPoint, 'T')
            if FidPoint_amp_raw(Fidind) < 0 % if Fid-peak is negative
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = max(firstderiv_ecg_xm); % xm is point with maximum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            elseif FidPoint_amp_raw(Fidind) > 0 % if Fid-peak is positive
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = min(firstderiv_ecg_xm); % xm is point with minimum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            else % if Fid-peak is neither negative nor positive (i.e. zero)
                xm = NaN;
                ym = NaN;

            end;
        elseif strcmp(FidPoint, 'P')
            if FidPoint_amp_raw(Fidind) < 0 % if Fid-peak is negative
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = min(firstderiv_ecg_xm); % xm is point with maximum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            elseif FidPoint_amp_raw(Fidind) > 0 % if Fid-peak is positive
                firstderiv_ecg_xm = diff(ecg_bpfilt(xm_searchwin_start:xm_searchwin_end));
                [~, xm_rel] = max(firstderiv_ecg_xm); % xm is point with minimum value in 1st derivative
                xm = xm_searchwin_start + xm_rel;
                ym = ecg_bpfilt(xm);

            else % if Fid-peak is neither negative nor positive (i.e. zero)
                xm = NaN;
                ym = NaN;

            end;
        end;


        if strcmp(FidPoint, 'T')
            xr_searchwin_start_sec = FidPoint_i_sec(Fidind) + 0.2; % 200 ms after T-peak
            xr_searchwin_end_sec = FidPoint_i_sec(Fidind) + 0.4; % 400 ms after T-peak

        elseif strcmp(FidPoint, 'P')
            xr_searchwin_start_sec = FidPoint_i_sec(Fidind) - 0.2; % 200 ms before P-peak
            xr_searchwin_end_sec = FidPoint_i_sec(Fidind) - 0.1; % 100 ms before P-peak

        end;

        xr_searchwin_start = round(xr_searchwin_start_sec*samp_freq);
        xr_searchwin_end = round(xr_searchwin_end_sec*samp_freq);

        if xr_searchwin_start > length(ecg_bpfilt) | xr_searchwin_end > length(ecg_bpfilt) 
            % if search window start or end point happens to be outside the
            % range of ECG segment (can happen for last Tend detection)

            FidPoint_end_i_raw(Fidind) = NaN;
            FidPoint_end_i_sec(Fidind) = NaN;
            FidPoint_end_amp(Fidind) = NaN;
    
            % only for graphic output
            xm_all(Fidind) = xm;
            ym_all(Fidind) = ym;
            xr_all(Fidind) = xr;
            yr_all(Fidind) = yr;

        else
           
            firstderiv_ecg_xr = diff(ecg_bpfilt(xr_searchwin_start:xr_searchwin_end));
    
            xr_rel = dsearchn(firstderiv_ecg_xr,0); % xr is point where 1st derivative is close to 0. Exact location of this point is not very important as long as it is beyond the Fidend point
    
            xr = xr_searchwin_start + xr_rel;
            yr = ecg_bpfilt(xr);
    
            if strcmp(FidPoint, 'T')
                xi_all = [xm:xr];
                yi_all = ecg_bpfilt(xi_all);
    
            elseif strcmp(FidPoint, 'P')
                xi_all = [xr:xm];
                yi_all = ecg_bpfilt(xi_all);
    
            end;
    
            % Calculate area of trapeziums
            A = zeros(1, length(xi_all));
    
            for area_ind = 1:length(xi_all)
                A(area_ind) = 0.5*(ym - yi_all(area_ind))*((2*xr)-xi_all(area_ind)-xm);
            end;
    
            % Decision rule
            if strcmp(FidPoint, 'T')
                [~,FidPoint_end_ind_rel] = max(A);
    
            elseif strcmp(FidPoint, 'P')
                [~,FidPoint_end_ind_rel] = min(A);
    
            end;
    
            FidPoint_end_i_raw(Fidind) = [xi_all(FidPoint_end_ind_rel)];
            FidPoint_end_i_sec(Fidind) = [FidPoint_end_i_raw(Fidind)/256];
            FidPoint_end_amp(Fidind) = [yi_all(FidPoint_end_ind_rel)];
    
            % only for graphic output
            xm_all(Fidind) = xm;
            ym_all(Fidind) = ym;
            xr_all(Fidind) = xr;
            yr_all(Fidind) = yr;
        end;

    end;

end;

if figout == 1 % graphic output
    full_first_der = diff(ecg_bpfilt);

    figure;
    plot(ecg_bpfilt, 'LineWidth', 2); % ECG
    hold on
    if plot_der == 1
       plot(full_first_der, 'LineWidth', 2); % First derivative
       plot(xm_all(~isnan(xm_all)),full_first_der(xm_all(~isnan(xm_all))), 'gx','MarkerSize',20); % xm on first derivative
       plot(xr_all(~isnan(xr_all)),full_first_der(xr_all(~isnan(xr_all))), 'r+','MarkerSize',20); % xr on first derivative
    end;
    
    if strcmp(FidPoint, 'T')
       plot(FidPoint_i_raw, FidPoint_amp_raw, 'y.', 'MarkerSize',20); % T-Peak 
       plot(FidPoint_end_i_raw, FidPoint_end_amp, 'k.','MarkerSize',20); % T-end
    elseif strcmp(FidPoint, 'P')
       plot(FidPoint_i_raw, FidPoint_amp_raw, 'g.', 'MarkerSize',20); % P-Peak
       plot(FidPoint_end_i_raw, FidPoint_end_amp, 'r.','MarkerSize',20); % P-begin
    end;

    plot(xm_all,ym_all, 'bx','MarkerSize',20); % xm on ECG
    plot(xr_all,yr_all, 'm+','MarkerSize',20); % xr on ECG
    
    if strcmp(FidPoint, 'T')
        if plot_der == 1
            legend('ECG', 'ECG 1st der', '(xm, ym)', '(xr, yr)', 'T-peak', 'T-end')
        else
            legend('ECG', 'T-peak', 'T-end', '(xm, ym)', '(xr, yr)')
        end;
        
        title('Tend detection');

    elseif strcmp(FidPoint, 'P')
        if plot_der == 1
            legend('ECG', 'ECG 1st der', '(xm, ym)', '(xr, yr)', 'P-peak', 'P-begin')
        else
            legend('ECG', 'P-peak', 'P-begin', '(xm, ym)', '(xr, yr)')
        end;

        title('Pbegin detection');

    end;

    box off
    hold off
    set(gca,'FontSize',20);
    set(gca, 'FontName', 'Arial');
    set(gca, 'LineWidth',2);

end;

%%% For testing only the function (outside of script)
% % FidPoint         = 'P';
% % FidPoint_i_raw   = outPQST_inv.P_i_raw;
% % FidPoint_i_sec   = outPQST_inv.P_i_sec;
% % FidPoint_amp_raw = outPQST_inv.P_amp_raw;
% % samp_freq        = fs;
% % ecg_bpfilt       = ECGfid_data.inv{end}.ecg_h;
% % figout           = 1;
 
% % FidPoint         = 'T';
% % FidPoint_i_raw   = outPQST_inv.T_i_raw;
% % FidPoint_i_sec   = outPQST_inv.T_i_sec;
% % FidPoint_amp_raw = outPQST_inv.T_amp_raw;
% % samp_freq        = fs;
% % ecg_bpfilt       = ECGfid_data.inv{end}.ecg_h;
% % figout           = 1;


end