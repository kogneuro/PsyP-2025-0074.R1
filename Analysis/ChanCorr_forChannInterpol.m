function badchanscorr = ChanCorr_forChannInterpol(cur_data)
%% Channel interpolation decisions
% If channel shows less than 85% correlation with its reconstructed activity
% from other channels, the remove and interpolate using neighbouring channels.
% 
% Three methods of testing similarity between time-series:
% (for more options read Kljun et al. ERK 2020 review)
% 
% 1. Pearson correlation ***** selected for this function
% R = corrcoef(A) (columns of A = random vars., rows = observations)
% 
% 2. Euclidean distance
% D = pdist2(X,Y,'euclidean')
% 
% 3. Dynamic time warping
% dist = dtw(x,y)
% 
% Inputs (1):
% cur_data (struct) - current data from artifact correction script, in step 4.7 (after initial ICA)
% 
% Outputs (1 definite, 1 conditional):
% badchanscorr (struct):
%            .id_bad_chans (cell array) - labels of identified bad channels
%            .id_bad_chans_coeff (array) - correlation coefficients of identified bad channels
%            .badchanscorr.corr_coeff_allchans - correlation coefficients of all channels
% 
% If id_bad_chans is not empty, i.e. there are identified bad channels / channels 
% below the correlation cutoff, then an figure with the cap layout is
% produced, with the bad channels drawn in red and labelled with their 
% names and correlation coefficient. 

%%
% Select EEG channels  
cfg              = [];
cfg.channel      = {'EEG'}; 
EEGchannels_forCorrtest = ft_selectdata(cfg, cur_data);

% Load neighbours definition
load actiCapSnap-64ch-standard_neighb.mat

% Create empty matrix to store corr coefs for all channels
corr_coeffs_allchans = zeros(length(EEGchannels_forCorrtest.label), 1);

% Create empty list of bad channels to interpolate
id_bad_chans = {};
id_bad_chans_coeff = [];

for idx = 1:length(EEGchannels_forCorrtest.label) % loop through every EEG channel
    % Select channel for interpolation
    channeldef = EEGchannels_forCorrtest.label{idx}; 

    % Interpolate selected channel
    cfg                = [];
    cfg.badchannel     = channeldef;
    cfg.method         = 'weighted';
    cfg.neighbours     = neighbours;
    cfg.layout         = 'actiCapSnap-64ch-standard';
    cfg.senstype       = 'eeg';
    
    data_fixed         = ft_channelrepair(cfg,EEGchannels_forCorrtest); % interpolate selected channel

    % Select the real channel data
    cfg              = [];
    cfg.channel      = channeldef; 
    real_chan        = ft_selectdata(cfg, EEGchannels_forCorrtest);

    % Select the interpolated channel data
    cfg              = [];
    cfg.channel      = channeldef; 
    interpol_chan    = ft_selectdata(cfg, data_fixed);
    
    % Create a matrix of the real and interpolated channel data
    % concatenate channel data across trials and transpose (so that columns of = random vars./channels, rows = observations/values)
    corr_mat = [cat(2, real_chan.trial{:})' cat(2, interpol_chan.trial{:})']; 

    % Calculate Pearson correlation
    R = corrcoef(corr_mat);

    % Store Pearson correlation for this channel
    corr_coeffs_allchans(idx) = R(2,1);

    % Check if channel shows less than 85% correlation with its reconstructed activity
    if R(2,1)<0.85 % if yes, then add channel to bad channel list
       id_bad_chans{end+1} = channeldef;
       id_bad_chans_coeff = [id_bad_chans_coeff R(2,1)];
    end;
end;

% Save relevant information in output struct
badchanscorr.id_bad_chans = id_bad_chans';
badchanscorr.id_bad_chans_coeff = id_bad_chans_coeff';
badchanscorr.corr_coeff_allchans = corr_coeffs_allchans;

% Produce plot of identified bad channels if they have been identified
if ~isempty(id_bad_chans)
load actiCapSnap-64ch-standard.mat

[C,ia,ib] = intersect(id_bad_chans', lay.label, 'stable');

figure;
% set(gca,'FontSize',24)
plot(lay.pos(:,1), lay.pos(:,2), 'ko', 'MarkerSize',20)
hold on
text(lay.pos(:,1), lay.pos(:,2), lay.label, 'VerticalAlignment','top','HorizontalAlignment','left', 'FontSize', 20)
plot(lay.pos(ib,1), lay.pos(ib,2), 'ro', 'MarkerSize',20)
text(lay.pos(ib,1), lay.pos(ib,2), lay.label(ib), 'VerticalAlignment','top','HorizontalAlignment','left', 'FontSize', 20, 'Color', 'r' )
text(lay.pos(ib,1), lay.pos(ib,2), num2cell(round(id_bad_chans_coeff',3)),'VerticalAlignment','bottom','HorizontalAlignment','right', 'FontSize',20, 'Color', 'r')
hold off
end;

end










