%% Artifact correction - ArtifactCorrection.m
% Step 1 - Visual inspection of trial and channel summary using ft_rejectvisual; Make note of bad channels
% Step 2 - Identify jump artifacts (using ft_artifact_zvalue)
% Step 3 - Identify clipping artifacts (using ft_artifact_zvalue)
% Step 4 - Identify muscle artifacts (using ft_artifact_zvalue)
% Step 5 - Visualise data and manually mark trials for (complete) rejection (using ft_databrowser); Check 1/f shape of power spectrum of each trial kept; Make note of bad channels (incl. ECG and BB)
% Step 6 - Reject affected trials from further analysis using ft_rejectartifact
% Save pre ICA data at this stage (EEGac_pre_ICA) 
% Step 7 - Perform ICA using ft_componentanalysis - 'runica' a.k.a. Extended Infomax method; If planning to interpolate bad channels, leave them out from ICA
% Step 8 - Reject ICs that represent some identifiable source of noise using ft_rejectcomponent
% Save at this stage if data needs intepolation and is not in final version (EEGac_preinterpolation)
% Step 9a - Re-reference to the average of all sites if bad channel interpolation not necessary
% Save at this stage if data does not need interpolation and is the final version (EEGac_postICA_nointerpol_final)
% Step 9b - Bad channel interpolation if necessary (see links below)
% Step 10 - Re-reference to the average of all sites after bad channel interpolation
% Step 11 - Visual inspection of data after artifact correction / rejection
% Save interpolated final artifact corrected data at this stage (EEGac_interpolated_final)
% Step 12 - Check number of trials left per condition per subject. Reject subject if this number is below 20.

%%
% Note: most values for artifact detection from https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/
% unless otherwise specified. The link also has visualisations of various artifacts.

% https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/
% https://www.fieldtriptoolbox.org/tutorial/visual_artifact_rejection/
% https://www.fieldtriptoolbox.org/tutorial/ica_artifact_cleaning/

% https://www.fieldtriptoolbox.org/example/ica_ecg/
% https://www.fieldtriptoolbox.org/example/use_denoising_source_separation_dss_to_remove_ecg_artifacts/

%%
% Notes on rereferencing: 
% https://www.fieldtriptoolbox.org/example/rereference/
% https://eeglab.org/tutorials/ConceptsGuide/rereferencing_background.html

%%
% Note on why not downsampling here (keeping srate = 1000 Hz even though this is less computationally efficient): 
% Downsampling potentially affects some data features and artifacts. 
% For example, high frequency muscle artifacts will be less well captured. 
% The consequence is that the removal of those artifacts might also be less optimal.

%%
% Artifacts are typically problematic for one of three reasons: 
% (https://socialsci.libretexts.org/Bookshelves/Psychology/Biological_Psychology/Applied_Event-Related_Potential_Data_Analysis_(Luck)/08%3A_Artifact_Detection_and_Rejection/8.19%3A_Key_Takeaways_and_References)
% 1) they are a large source of noise and therefore reduce your statistical power
% 2) they differ systematically across groups or conditions, creating a confound
% 3) they indicate a problem with the sensory input (e.g., closed eyes during the presentation of a visual stimulus). 
% In most cases, you are rejecting trials with artifacts to address one or more of these issues.

% Notes on how to identify channels for interpolation:
% 1. Make a note of the EEG channels with the highest var in Step 1

% 2. Make a note of the EEG channels that appear noisy here in Step 5

% 3. If the voltage drifts around or there are many sudden changes in
% voltage, that channel should be interpolated.
% (https://socialsci.libretexts.org/Bookshelves/Psychology/Biological_Psychology/Applied_Event-Related_Potential_Data_Analysis_(Luck)/14%3A_Appendix_3%3A_Example_Processing_Pipeline)

% 4. If a channel is fine for most of the session but shows occasional periods of large deflections, this channel can 
% be interpolated after epoching but limited to epochs in which the large
% deflections occur (as determined with the artifact detection procedures).
% (https://socialsci.libretexts.org/Bookshelves/Psychology/Biological_Psychology/Applied_Event-Related_Potential_Data_Analysis_(Luck)/14%3A_Appendix_3%3A_Example_Processing_Pipeline)

% 4. Check ICA with bad channels, if there appear to be components that
% seem to exclusively reflect the activity of these bad channels then
% definitely consider them for interpolation since they are clearly making
% a significant contribution to the data. 

% 5. Check (with ChanCorr_forChannInterpol) if channel shows less than 85% correlation 
% with its reconstructed activity from other channels (Al et al., 2020), then, combined 
% with all of the criteria above, decide whether to remove and interpolate using neighbouring channels.

% 6. Interpolation is a low-risk procedure when the channel being interpolated will not be used for your main analyses. 
% But if the channel will be used in your main analyses, you need to think carefully about whether to interpolate the channel 
% or exclude the participants from analysis.
% (https://socialsci.libretexts.org/Bookshelves/Psychology/Biological_Psychology/Applied_Event-Related_Potential_Data_Analysis_(Luck)/07%3A_Inspecting_the_EEG_and_Interpolating_Bad_Channels/7.08%3A_Key_Takeaways_and_References)

% 7. Interpolation should be avoided if recordings are to be used for
% estimating brain sources. Adding artificial data with any type of
% interpolation will not add any information to the inverse model, it adds
% only noise and errors due to the interpolation.
% (https://neuroimage.usc.edu/forums/t/fieldtrip-plugin-for-interpolating-bad-electrodes/1600)

% 8. Also, might want to consider if the neighbours of a given channel are
% noisy then interpolating that channel or even that set of channels is
% pointless.

% 9. Ensure rate of interpolation across the group low. If the same channel
% is bad in many different subjects across the group, consider leaving it
% out from the whole group instead of interpolation. If a subject has many
% bad consistently bad channels, consider excluding them from the analysis.
% If the noise pattern of the channel is not too bad (i.e. doesn't overpower 
% data, and the channel does not consistently appear to be bad in many different 
% subjects then you can get away with doing nothing because any noise will
% likely get averaged out.

% Fieldtrip's tutorial on channel interpolation: https://www.fieldtriptoolbox.org/workshop/madrid2019/tutorial_cleaning/#interpolating-bad-channels

%%
clear 
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path - folder where preprocessed EEG data is stored
cd_path = '';
cd(cd_path); 

% Save path
wheretosave = '';

% Subjects you want to analyse HERE
subjects = '000X'; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ''; % e.g. one of 'R','L', or 'H' 

%% Load data
sub_idx = 1;
run_idx = 1;

datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx)];

curdatafile = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type 
load(curdatafile.name);

fprintf('\n\n\n %s DATA LOADED \n\n\n', datafilenames)

%% Step 1 - Visual inspection of trial and channel summary using ft_rejectvisual; Make note of bad channels
% Don't remove channels (or for that matter, trials) at this stage because we want all channels to be included in further analysis, 
% especially ICA because the number of components we can reconstruct is equal to the number of channels (a.k.a. sources) in the data.

% Notes on this step here: https://www.fieldtriptoolbox.org/tutorial/visual_artifact_rejection/

cfg = [];

cfg.dataset = trials_preprocdata; % Pre-processed data struct name. Called baseline_preprocdata for baseline recordings
cfg.method  = 'summary'; % play around with 'summary', 'channel', or 'trial' for a closer look
cfg.channel = 'all';
cfg.layout  = 'actiCapSnap-64ch-standard';

cur_data = ft_rejectvisual(cfg, trials_preprocdata); % visualise

fprintf('\n\n\n %s STEP 1 DONE \n\n\n', datafilenames)

%% Step 2 - Identify jump artifacts (using ft_artifact_zvalue)
% Doesn't remove jumps, merely identifies them and keeps them in variable called
% 'overlap_jumps' so that they can be displayed later in step 5.

cfg = [];    

% Channel selection, cut-off, padding
cfg.artfctdef.zvalue.channel        = trials_preprocdata.label; % select all channels
cfg.artfctdef.zvalue.cutoff         = 30; % FT 20 (https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/)
cfg.artfctdef.zvalue.trlpadding     = 0;
cfg.artfctdef.zvalue.artpadding     = 0;
cfg.artfctdef.zvalue.fltpadding     = 0;

% Algorithmic parameters
cfg.artfctdef.zvalue.cumulative     = 'yes';
cfg.artfctdef.zvalue.medianfilter   = 'yes';
cfg.artfctdef.zvalue.medianfiltord  = 9;
cfg.artfctdef.zvalue.absdiff        = 'yes';  

% Make the process interactive
cfg.artfctdef.zvalue.interactive    = 'yes';

[~, jumps] = ft_artifact_zvalue(cfg, cur_data); % visualise; only proceed once this window is closed or 'stop' pressed

% Following code to deal with jumps is from Iris Steinmann's pipeline
if jumps(1,1) < 5
   jumps(1,:) = [];
end;

if jumps(end,2) > length(cur_data.trial{1})-5
    jumps(end,:) = [];
end;

numvalsoverthr = [];
jumpoverlap = [];
no_overlap_jumps = [];
overlap_jumps = [];

maxjumpsamples = 1;

% Find overlapping jumps
for j = 1:size(jumps,1)-1
   if jumps(j,2)-jumps(j,1)>=maxjumpsamples
       numvalsoverthr(j) = 1;
   else
       numvalsoverthr(j) = 0;
   end;
   if jumps(j+1,1)<=jumps(j,2)+5
      jumpoverlap(j)= 1;
   else
       jumpoverlap(j)= 0;
   end;
   if j > 1 && jumps(j-1,2)>=jumps(j,2)-5
      jumpoverlap(j)= 1;
   else
       jumpoverlap(j)= 0;
   end;
end;

% Interpolate non-overlapping jumps
no_overlap_jumps = jumps(jumpoverlap==0&numvalsoverthr==0,:);

cfg = [];

cfg.artfctdef.jump.artifact = no_overlap_jumps;
cfg.artfctdef.reject        = 'nan';

data_nan = ft_rejectartifact(cfg, cur_data);

cfg = [];
cfg.method      = 'linear';
cfg.prewindow   = 4 * (1/cur_data.fsample);
cfg.postwindow  = 4 * (1/cur_data.fsample);
cur_data = ft_interpolatenan(cfg, data_nan);

% Keep overlapping jumps that are problematic to interpolate
overlap_jumps = jumps(jumpoverlap==1|numvalsoverthr==1,:);

clear jumps data_nan jumpoverlap maxjumpsamples no_overlap_jumps numvalsoverthr j

fprintf('\n\n\n %s STEP 2 DONE \n\n\n', datafilenames)

%% Step 3 - Identify clipping artifacts (using ft_artifact_zvalue)
% Values from Iris Steinmann's pipeline
% Doesn't remove clips, merely identifies them and keeps them in variable called
% 'clips' so that they can be displayed later in step 5.

cfg = [];

% Channel selection, thresholds
cfg.artfctdef.clip.channel       = trials_preprocdata.label; % select all channels
cfg.artfctdef.clip.pretim        = 0.25;        
cfg.artfctdef.clip.psttim        = 0.25;        
cfg.artfctdef.clip.timethreshold = 0.02; 
cfg.artfctdef.clip.amplthreshold = 0;                                                
cfg.continuous                   = 'no';

[~, clips] = ft_artifact_clip(cfg, cur_data); % automatic identification

fprintf('\n\n\n %s STEP 3 DONE \n\n\n', datafilenames)

%% Step 4 - Identify muscle artifacts (using ft_artifact_zvalue)
% Doesn't remove muscle artifacts, merely identifies them and keeps them in 
% variable called 'muscle' so that they can be displayed later in step 5.

cfg = [];

% Channel selection, cut-off, padding
cfg.artfctdef.zvalue.channel     = trials_preprocdata.label; % select all channels
cfg.artfctdef.zvalue.cutoff      = 5; % FT 4 (https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/)
cfg.artfctdef.zvalue.trlpadding  = 0;
cfg.artfctdef.zvalue.fltpadding  = 0;
cfg.artfctdef.zvalue.artpadding  = 0.1; % 

% Algorithmic parameters
cfg.artfctdef.zvalue.bpfilter    = 'yes'; % band-pass filter   
% cfg.artfctdef.zvalue.bpfreq      = [110 140];  % recommended by FieldTrip as muscle EMG is mostly expressed in higher frequencies (https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/)
cfg.artfctdef.zvalue.bpfreq      = [110 120]; 
cfg.artfctdef.zvalue.bpfiltord   = 5;  % Iris/Eva 8 or FT 9  
cfg.artfctdef.zvalue.bpfilttype  = 'but'; % Butterworth
cfg.artfctdef.zvalue.hilbert     = 'yes';
cfg.artfctdef.zvalue.boxcar      = 0.2;

% Make the process interactive 
cfg.artfctdef.zvalue.interactive = 'yes';  

[~, muscle] = ft_artifact_zvalue(cfg, cur_data); % visualise; only proceed once this window is closed or 'stop' pressed

fprintf('\n\n\n %s STEP 4 DONE \n\n\n', datafilenames)

%% Step 5 - Visualise data and manually mark trials for (complete) rejection (using ft_databrowser); Check 1/f shape of power spectrum of each trial kept; Make note of bad channels (incl. ECG and BB)
% My procedure: on first pass in databrowser, select only EEG channels and mark trials for rejection or save trials from rejection.
% On second pass, select and vet only identified bad channels and/or channels that had the highest var in step 1. Also check their power spectra if necessary.
% On third pass, check 1/f shape of power spectrum of each trial kept. Also check the power spectra of specific bad channels if necessary.
% On fourth pass, select only ECG and BB channels and take note of quality.

% Note: No need to mark eye blink artifacts at this stage, these will be dealt with during ICA in steps 7 and 8

% Steven J Luck's video on scrolling through a continuous dataset to assess bad channels and artifacts: https://www.youtube.com/watch?v=MG1E36hlcyE

% Best characterisations of types of artifacts:
% https://www.learningeeg.com/
% https://www.bitbrain.com/blog/eeg-artifacts ***************************
% https://pressrelease.brainproducts.com/eeg-artifacts-handling-in-analyzer/
% https://www.gotostage.com/channel/a26a09b972b84c52a391a16dfb4298e9/recording/d1ec7d100c124d0bb239b878cc213fcc/watch?source=CHANNEL
% Typical SQUID jump: https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/

% https://www.fieldtriptoolbox.org/tutorial/automatic_artifact_rejection/ ***************************
% https://www.fieldtriptoolbox.org/tutorial/visual_artifact_rejection/ ***************************
% https://www.fieldtriptoolbox.org/tutorial/ica_artifact_cleaning/ ***************************

cfg = [];

cfg.trl                       = 'all'; % visualise all trials
cfg.continuous                = 'no';
cfg.channel                   = 'all';
cfg.viewmode                  = 'vertical'; % 'butterfly', 'vertical', 'component' for visualizing ICA/PCA components (default is 'butterfly')  
cfg.layout                    = 'actiCapSnap-64ch-standard'; % cap layout to use for topographic visualisation 

% Previously identified artifacts add for visualisation
cfg.artfctdef.jump.artifact   = overlap_jumps;
cfg.artfctdef.clip.artifact   = clips;
cfg.artfctdef.muscle.artifact = muscle;

preRejection_data = cur_data; % save pre-rejection data for comparing spectra in Step 6
cfg = ft_databrowser(cfg, cur_data); % visualise and mark trials 

fprintf('\n\n\n %s STEP 5 DONE \n\n\n', datafilenames)

%% Step 6 - Reject affected trials from further analysis using ft_rejectartifact
cfg.artfctdef.reject = 'complete'; % set to completely reject trials
artifacts_def = cfg.artfctdef;

cur_data = ft_rejectartifact(cfg, cur_data); % reject affected trials

% OPTIONAL: CHECK OVERALL POWER SPECTRUM
cfg2 = [];

cfg2.output  = 'pow';
cfg2.channel = 'all';
cfg2.method  = 'mtmfft';
cfg2.taper   = 'boxcar';
cfg2.foi     = 0.5:0.5:100; % 1/cfg1.length  = 2;

base_freq_beforeAR   = ft_freqanalysis(cfg2, preRejection_data); % before artifact rejection
base_freq_afterAR    = ft_freqanalysis(cfg2, cur_data); % after artifact rejection

figure;
hold on;
set(gca,'FontSize', 30);
plot(base_freq_beforeAR.freq, base_freq_beforeAR.powspctrm(64,:), 'Linewidth',3) % plotting spectra of EEG channels only
plot(base_freq_afterAR.freq, base_freq_afterAR.powspctrm(64,:), 'Linewidth',3) % plotting spectra of EEG channels only
legend('2 sec window - before AR', '2 sec window - after AR')
xlabel('Frequency (Hz)');
ylabel('Absolute power (uV^2)');
title('Power spectrum for', datafilenames)

fprintf('\n\n\n %s STEP 6 DONE \n\n\n', datafilenames)

%% Save pre-ICA data
cur_data.cfg = [];

preICAdata_name = [curdatafile.name(1:18), 'EEGac_hp0.5Hz_fs256Hz_preICA.mat']; % filename for saving data (pre ICA, not final)
save([wheretosave preICAdata_name], 'cur_data', 'artifacts_def', '-v7.3'); % not final data therefore saved as cur_data

fprintf('\n\n\n %s pre-ICA DATA SAVED \n\n\n', datafilenames)

%% Step 7 - Perform ICA using ft_componentanalysis - 'runica' a.k.a. Extended Infomax method; If planning to interpolate bad channels, leave them out from ICA
% Especially correct blinks via ICA 
% Guiding principles: 
% 1. Remove the ICs that correspond to clear, well-understood artifacts, have been well isolated by ICA, and are actually problematic (e.g., reduce your data quality)
% 2. Leave out channels you plan to interpolate from the ICA decomposition and then interpolating them after ICA, that way, the interpolated channels will reflect the corrected data 

clear cfg2 base_freq_beforeAR base_freq_afterAR preRejection_data % clear because not needed for further analyses (better cleared for memory efficiency)

%%%%%%%% Select ECG, BB and keep aside (i.e. don't apply ICA decomposition)
cfg              = [];
cfg.channel      = {'ECG1' 'ECG2' 'BB'}; 
curECGBBchannels = ft_selectdata(cfg, cur_data);

fprintf('\n\n\n %s ECG and BB data separated from EEG data prior to ICA \n\n\n', datafilenames)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Check ICA components with all channels to see if bad channels show up as components
cfg = [];

cfg.method       = 'runica'; % Extended Infomax algorithm from EEGLAB
cfg.channel      = {'eeg'}; 
cfg.trials       = 'all'; % all remaning trials
cfg.numcomponent = 20; % visualise first 20 components for ease of viewing and computational efficiency
cfg.demean       = 'yes'; 
cfg.updatesens   = 'yes'; % ? default is yes

cur_comp = ft_componentanalysis(cfg, cur_data); % perform ICA

cfg = [];

cfg.component = 1 : 20; % visualise first 20 components for ease of viewing and computational efficiency          
cfg.layout    = 'actiCapSnap-64ch-standard'; % cap layout to use for topographic visualisation 
cfg.viewmode  = 'component';
cfg.marker    = 'on';             
cfg.colorbar  = 'no';           
cfg.comment   = 'no';     		
cfg.title     = 'auto'; 

figure; % Visualise
ft_topoplotIC(cfg, cur_comp); % topographic visualisation of ICs

ft_databrowser(cfg, cur_comp); % time series visualisation of ICs

badchanscorr = ChanCorr_forChannInterpol(cur_data);

% % % % fprintf('\n\n\n %s STEP 7 DONE \n\n\n', datafilenames)

%% Separate out bad channels if planning to interpolate and then perform ICA again without these channels 
% if more than 10 channels (15% of channels) need interpolation then exclude subject

clear cur_comp

% Separate out bad channels
badchanneldef    = input('Choose which bad channels(s) to remove (e.g. {''T7'';''Cz''}): '); 

% {'FT9'}
% e.g. {'AFz'; 'F3'; 'AF3'; 'AF4'; 'T8'; 'Fp1'; 'F8'; 'T7'; 'TP10'; 'AF7'}

cfg            = [];
cfg.channel    = badchanneldef;   
curbadchannels = ft_selectdata(cfg, cur_data);

fprintf('\n\n\n %s Bad channels separated from EEG data prior to ICA \n\n\n', datafilenames)

%% Perform ICA again
cfg = [];

cfg.method       = 'runica'; % Extended Infomax algorithm from EEGLAB
cfg.channel      = {'eeg', '-AFz', '-F3', '-AF3', '-AF4', '-T8', '-Fp1', '-F8', '-T7', '-TP10', '-AF7'}; % 'eeg' - only EEG channels but if planning to interpolate bad channels, leave them out here e.g. {'eeg', '-P7', '-T8'} ******* automate
cfg.trials       = 'all'; % all remaning trials
cfg.numcomponent = 20; % visualise first 20 components for ease of viewing and computational efficiency
cfg.demean       = 'yes'; 
cfg.updatesens   = 'yes'; % ? default is yes

cur_comp = ft_componentanalysis(cfg, cur_data); % perform ICA

cfg = [];

cfg.component = 1 : 20; % visualise first 20 components for ease of viewing and computational efficiency          
cfg.layout    = 'actiCapSnap-64ch-standard'; % cap layout to use for topographic visualisation 
cfg.viewmode  = 'component';
cfg.marker    = 'on';             
cfg.colorbar  = 'no';           
cfg.comment   = 'no';     		
cfg.title     = 'auto'; 

figure; % Visualise
ft_topoplotIC(cfg, cur_comp); % topographic visualisation of ICs

ft_databrowser(cfg, cur_comp); % time series visualisation of ICs

fprintf('\n\n\n %s STEP 7 DONE \n\n\n', datafilenames)

%% Step 8 - Reject ICs that represent some identifiable source of noise using ft_rejectcomponent
% if not interpolating then skip straight here
cfg = [];

% Asks for list of components to remove
prompt        = {'Choose which component(s) to remove (e.g. 7;8;9):'};
dlgtitle      = 'Choose ICs';
fieldsize     = [1 45];
badcomponents = inputdlg(prompt,dlgtitle,fieldsize)

cfg.component = str2num(badcomponents{1});
% cfg.component  = input('Choose which component to remove:  ');	% input component to remove; Multiple component example [5; 10]
cfg.demean     = 'yes'; 
cfg.updatesens = 'yes';

cur_data = ft_rejectcomponent(cfg, cur_comp); 

clear cur_comp % huge struct, memory efficient to clear at this stage since it's no longer necessasry

fprintf('\n\n\n %s STEP 8 DONE \n\n\n', datafilenames)

%%
% OPTIONAL
% VISUAL INSPECTION
cfg = [];

cfg.continuous  = 'no';
cfg.viewmode    = 'vertical'; % 'butterfly', 'vertical', 'component' for visualizing ICA/PCA components (default is 'butterfly')   
cfg.layout    = 'actiCapSnap-64ch-standard'; % cap layout to use for topographic visualisation if using 'component' viewmode

ft_databrowser(cfg, cur_data); % visualise, not allocated to a variable so any changes (such as channel or trial exclusions will not be carried out)

cfg = [];

cfg.dataset = cur_data; % Pre-processed data struct name. Called baseline_preprocdata for baseline recordings
cfg.method  = 'summary'; % play around with 'summary', 'channel', or 'trial' for a closer look
cfg.channel = 'all';
cfg.layout  = 'actiCapSnap-64ch-standard'; 

ft_rejectvisual(cfg, cur_data); % visualise, not allocated to a variable so any changes (such as channel or trial exclusions will not be carried out)
                                

%% Concatenate ECG and BB data with EEG data, also bad channels if any identified
if exist("curbadchannels",'var')
    %%%%%%%% Concatenate artifact corrected EEG data with ECG, BB, and bad channels data data
    cfg                 = [];
    cfg.keepsampleinfo  = 'yes';
    
    cur_data = ft_appenddata(cfg, cur_data, curbadchannels, curECGBBchannels); % concatenate
    
    clear curECGBBchannels curbadchannels
    
    fprintf('\n\n\n %s Artifact corrected EEG data concatenated with ECG, BB, bad channels data \n\n\n', datafilenames)
else
    %%%%%%%% Concatenate artifact corrected EEG data with ECG, BB data
    cfg                 = [];
    cfg.keepsampleinfo  = 'yes';
    
    cur_data = ft_appenddata(cfg, cur_data, curECGBBchannels); % concatenate
    
    clear curECGBBchannels
    
    fprintf('\n\n\n %s Artifact corrected EEG data concatenated with ECG, BB data \n\n\n', datafilenames)
end;


%% Step 9a - Re-reference to the average of all sites if bad channel interpolation not necessary
cfg = [];

cfg.reref      = 'yes';
cfg.refchannel = 'all';
cfg.refmethod  = 'avg';

ac_data = ft_preprocessing(cfg, cur_data); % Re-reference

ac_data.cfg = [];

fprintf('\n\n\n %s STEP 9a DONE \n\n\n', datafilenames)

% Save
acdata_name = [curdatafile.name(1:18), 'EEGac_hp0.5Hz_fs256Hz_postica_nointerpol_final.mat']; % filename for saving data (all channels included in ICA - FINAL)
save([wheretosave acdata_name], 'ac_data', 'badchanscorr', '-v7.3'); % final data therefore saved as ac_data

fprintf('\n\n\n %s FINAL DATA SAVED \n\n\n', datafilenames)

%% Save at this stage and come back to the next steps for interpolation after group data is artifact corrected
cur_data.cfg = [];

preInterpoldata_name = [curdatafile.name(1:18), 'EEGac_hp0.5Hz_fs256Hz_preinterpolation.mat']; % filename for saving data (bad channels not included in ICA - NOT FINAL, NEEDS INTERPOLATION)
% preInterpoldata_name = ['GFS_C_S0047_D2_TH_EEGac_hp0.5Hz_fs256Hz_preinterpolation.mat'];
save([wheretosave preInterpoldata_name], 'cur_data', 'badchanneldef', 'badchanscorr', '-v7.3'); % not final data therefore saved as cur_data

fprintf('\n\n\n %s PRE INTERPOLATION DATA SAVED \n\n\n', datafilenames)




%% Step 9b - Bad channel interpolation if necessary (see links below)
% % % Notes on interpolating channels: 
% % % https://www.fieldtriptoolbox.org/workshop/madrid2019/tutorial_cleaning/#interpolating-bad-channels
% % % https://github.com/fieldtrip/fieldtrip/blob/master/ft_channelrepair.m
% % % https://mailman.science.ru.nl/pipermail/fieldtrip/2012-February/017630.html
clear
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data directory
cd ''

curdatafile = dir('');
load(curdatafile.name);

load actiCapSnap-64ch-standard_neighb.mat

%% Check if some bad channels are neighbours of other bad channels and remove them from the neighbours list
for idx = 1:length(badchanneldef) % run through list of all bad channels
    chan_num = find(strcmp({neighbours.label},badchanneldef(idx))); % find current bad channel number

    curr_chan_neigbs = neighbours(chan_num).neighblabel; % find current bad channel's neighbours

    [~,bad_neighbs_idx,~] = intersect(curr_chan_neigbs,badchanneldef); % find current bad channel's neighbours that are also on the bad channel list

    if ~isempty(bad_neighbs_idx) % if current channel has bad neighbours
        neighbours(chan_num).neighblabel(bad_neighbs_idx) = []; % remove the bad neighbours from the interpolation list
    end;

    if length(neighbours(chan_num).neighblabel) < 2 % if there are fewer than two channels for interpolating current bad channel
        all_bad_neighb_neighbs = [];
        for newidx = 1:length(bad_neighbs_idx) % go through list of bad neighbours
            bad_neighb = curr_chan_neigbs(bad_neighbs_idx(newidx)); % find current bad neighbour

            bad_neighb_num = find(strcmp({neighbours.label},bad_neighb)); % find current bad neighbour number

            all_bad_neighb_neighbs = [all_bad_neighb_neighbs; neighbours(bad_neighb_num).neighblabel]; % find current bad channel's neighbours and add to list
        end;

        unique_bad_neighb_neighbs = unique(all_bad_neighb_neighbs); % reduce bad channels' neighbours list to unique elements

        [~,bad_neighb_neighbs_idx,~] = intersect(unique_bad_neighb_neighbs,badchanneldef); % find other bad channels from bad channels' neighbours list 

        if ~isempty(bad_neighb_neighbs_idx) % if there are other bad channels in bad channels' neighbours list
            unique_bad_neighb_neighbs(bad_neighb_neighbs_idx) = []; % remove the bad neighbours from the interpolation list
        end;

        neighbours(chan_num).neighblabel = [neighbours(chan_num).neighblabel; unique_bad_neighb_neighbs]; % update current bad channel's interpolation list by adding on the list identified above
    end;
end;

% Channel repair
cfg = [];

cfg.badchannel     = badchanneldef;
cfg.method         = 'weighted';
cfg.neighbours     = neighbours; % ******* automate redefining neighbours if they are also bad 
cfg.layout         = 'actiCapSnap-64ch-standard';
cfg.senstype       = 'eeg';

data_fixed = ft_channelrepair(cfg,cur_data);

fprintf('\n\n\n %s %s - STEP 9b DONE \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))

%% Step 10 - Re-reference to the average of all sites after bad channel interpolation
%%%%%%%% Separate ECG, BB from EEG channels and keep aside (i.e. don't re-reference ECG and BB)
cfg              = [];
cfg.channel      = {'ECG1' 'ECG2' 'BB'}; 
curECGBBchannels = ft_selectdata(cfg, data_fixed);

cfg              = [];
cfg.channel      = {'eeg'}; 
curEEGchannels = ft_selectdata(cfg, data_fixed);

fprintf('\n\n\n %s %s - ECG and BB data separated from EEG data prior to ICA \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cfg = [];

cfg.reref      = 'yes';
cfg.refchannel = 'all';

ac_data = ft_preprocessing(cfg, curEEGchannels); % Re-reference

%%%%%%%% Concatenate artifact corrected EEG data with ECG, BB data
cfg                 = [];
cfg.keepsampleinfo  = 'yes';

ac_data = ft_appenddata(cfg, ac_data, curECGBBchannels); % concatenate

clear curECGBBchannels

fprintf('\n\n\n %s %s Artifact corrected EEG data concatenated with ECG, BB data \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))

ac_data.cfg = [];

fprintf('\n\n\n %s %s - STEP 10 DONE \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))

%% Step 11 - Visual inspection of data after artifact correction / rejection
cfg = [];

cfg.continuous  = 'no';
cfg.viewmode    = 'vertical'; % 'butterfly', 'vertical', 'component' for visualizing ICA/PCA components (default is 'butterfly')   

ft_databrowser(cfg, ac_data); % visualise

fprintf('\n\n\n %s %s - STEP 11 DONE \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))

%% Save
acdata_name = [curdatafile.name(1:18), 'EEGac_hp0.5Hz_fs256Hz_interpolated_final.mat']; % filename for saving data (with interpolation - FINAL)
save(acdata_name, 'ac_data', 'badchanneldef', 'badchanscorr', '-v7.3'); % final data therefore saved as ac_data

fprintf('\n\n\n %s %s - FINAL DATA SAVED \n\n\n', curdatafile.name(7:11), curdatafile.name(16:17))

%% Done!