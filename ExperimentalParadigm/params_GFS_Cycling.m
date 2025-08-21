function [params] = params_GFS_Cycling(params)
% Parameters function for MAIN_GFS_Cycling.m

% Aishwarya (Ash) Bhonsle
% 22 July 2021


%%
params.cycledur = 180; % default 180 (3 mins)

% Folder in which the data are saved 
params.savepath = 'C:\Users\sheumue\Desktop\Ash\GFS_Cycling\Data';


%%
Screen('Preference', 'SkipSyncTests', 0);

%% Psychtoolbox parameters
AssertOpenGL;

PsychImaging('PrepareConfiguration');

% % % Screen numbers
% % params.screens = Screen('Screens');
% % 
% % % Set display screen 
% % params.screenNumber = max(params.screens);

% Define black and white 
params.black = BlackIndex(params.screenNumber);
params.white = WhiteIndex(params.screenNumber);

% Open black window
[params.window, params.resolution] = PsychImaging('OpenWindow', params.screenNumber, params.black)

% Enable alpha blending for anti-aliasing (smooth edges / lines)
Screen('BlendFunction', params.window, 'GL_SRC_ALPHA', 'GL_ONE_MINUS_SRC_ALPHA');

% Size of the on screen window in pixels
[params.screenXpixels, params.screenYpixels] = Screen('WindowSize', params.window);

% Centre of screen in pixels
[params.screenXcentre, params.screenYcentre] = RectCenter(params.resolution);
params.centrecoords = [params.screenXcentre params.screenYcentre];

Screen('TextFont',params.window,'Arial');
Screen('TextSize',params.window, 20);

% Frame duration / flip duration
params.flipinterval = Screen('GetFlipInterval', params.window);

% Screen refresh rate in Hz
params.refreshrate = round(1/params.flipinterval);

% Flip to black screen
Screen('Flip', params.window);


%% Experiment parameters

% EEG triggers on or off (binary)
params.EEG = 1; % 1 = on

% Total number of trials 
if strcmp(params.runtype, 'L') | strcmp(params.runtype, 'H') | (params.day == 1 & strcmp(params.runtype, 'R')) 
    params.numtrials = 90; %default GFS_C: 90
    
elseif params.day == 2 & strcmp(params.runtype, 'R')
    params.numtrials = 61;
else
    params.numtrials = 10; %default 10
end;

% Fixation duration in seconds
params.fixdur = 2;

% Duration of the target stimulus presentation / SOA in seconds
params.SOAdur = 2; % default 2

% Duration of the RDM stimulus in seconds
params.RDMdur = 2; % default 2

% Duration of buffer time between trials
params.trlbufferdur = 3; % default 3 

% Estimated duration of a given trial
params.trialdur = params.fixdur + params.SOAdur + params.RDMdur +1;

% Conditions: 1 = GFS left, 3 = Catch left
if strcmp(params.runtype, 'L') | strcmp(params.runtype, 'H') | (params.day == 1 & strcmp(params.runtype, 'R'))  
    params.conditions = Shuffle([ones(1,75) repmat(3,1,15)]); % Default GFS_C: 75 GFS test trials (65 with RDM, 10 without RDM) and 15 catch trials

elseif params.day == 2 & strcmp(params.runtype, 'R')
    params.conditions = Shuffle([ones(1,51) repmat(3,1,10)]);
else
    params.conditions = Shuffle([ones(1,8) repmat(3,1,2)]); % Default 8 GFS test trials and 2 catch trials 
end;

% Current experiment date and time
params.exptime = datestr(now);

% Data filename for this run
params.filename = sprintf('GFS_C_Subj%s_Day%d_Run%d_Type%s_%s.mat',params.subject, params.day, params.runnumber, params.runtype, datestr(params.exptime,30));

%% Parameters of physical setup

% Distance to screen in cm
params.dist2screen = 70;

% Screen params.screenxres in cm 
params.screenxsize = 60;

% Screen params.screenyres in cm
params.screenysize = 34;

% X and y resolution of the screen in pixel
params.screenxres = params.resolution(3);
params.screenyres = params.resolution(4);

% Calculate number of pixels per degree
params.pixperdeg = round((params.dist2screen/params.screenxsize) * ...
        (sin((pi * 1)/180) / sin((pi * (90 - 1))/180)) * params.screenxres);
    
% Center of the screen in pixel
params.xcenter = params.resolution(3)/2;
params.ycenter = params.resolution(4)/2;

%% Stimulus parameters

% TARGETS

% Target stimulus size in degrees of visual angle
params.targetsize = 3; % Default GFS_C (3)
% % % % % params.targetsize = 1; % Wilke et al, 2003 

% Horizontal target distance from center in degrees of visual angle
params.targethordist = 7; % Default 2
% % % % % params.targethordist = 1; % Wilke et al, 2003

% Vertical target distance from center in degrees of visual angle
params.targetverdist = 3; % Default 2
% % % % % params.targetverdist = 2; % Wilke et al, 2003

% Target eccentricity in degrees of visual angle
params.targeteccentricity = sqrt(params.targethordist^2+params.targetverdist^2);

% Target size in pixel for drawing
params.targethordist_pix = params.targethordist*params.pixperdeg;
params.targetverdist_pix = params.targetverdist*params.pixperdeg;
params.targetsize_pix = params.targetsize*params.pixperdeg;

% Target position in screen coordinates for drawing
params.targetleftpos = [params.xcenter-params.targethordist_pix params.ycenter-params.targetverdist_pix];
params.targetrightpos = [params.xcenter+params.targethordist_pix params.ycenter-params.targetverdist_pix];
targetrect = [0 0 params.targetsize_pix params.targetsize_pix];
params.targetlocation_left = CenterRectOnPoint(targetrect,params.targetleftpos(1),params.targetleftpos(2));
params.targetlocation_right = CenterRectOnPoint(targetrect,params.targetrightpos(1),params.targetrightpos(2));


% BLANKS

% Size of blank (params.bgcolor) disk around target positions in degrees of visual angle
params.blanksize = 3.5; % Default GFS_C
% % % % % params.blanksize = 1.5; % Wilke et al, 2003

% Blank disk size and positions in pixel for drawing
params.blanksize_pix = params.blanksize*params.pixperdeg;

% Blank position in screen coordinates for drawing
blankrect = [0 0 params.blanksize_pix params.blanksize_pix];
params.blanklocation_left = CenterRectOnPoint(blankrect,params.targetleftpos(1),params.targetleftpos(2));
params.blanklocation_right = CenterRectOnPoint(blankrect,params.targetrightpos(1),params.targetrightpos(2));


% RANDOM DOT MOTION 

if strcmp(params.runtype, 'L') | strcmp(params.runtype, 'H') | (params.day == 1 & strcmp(params.runtype, 'R'))  
% % % % %     GFS_C default  
    params.surr_dens_GFS = Shuffle([repmat(20000, 1, 65) repmat(0, 1, 10)]); % default 1250 = 1.0 dots/deg2
    params.surr_dens_catch = Shuffle([repmat(20000, 1, 15)]);

elseif params.day == 2 & strcmp(params.runtype, 'R')
    params.surr_dens_GFS = Shuffle([repmat(20000, 1, 44) repmat(0, 1, 7)]); % default 1250 = 1.0 dots/deg2
    params.surr_dens_catch = Shuffle([repmat(20000, 1, 10)]);

end;

% Dot speed in degrees per second
params.dotspeed = 10; % default 5.4 from Wilke et al., 2003

% Dot size in pixel
params.dotsize = 3; % Wilke et al, 2003


% FIXATION CROSS

% Size of the fixation cross in pixel
params.fixsize = 20;


%% Color scheme

% Background color
params.bgcolor = [0 0 0]; % black, default

% Target stimulus color in RGB
params.targetcolor = [100 0 0]; % red [100 0 0], default

% Dot color in RGB
params.dotcolor = [0 100 0]; % blue [0 0 100], default

% Fixation cross color in RGB
params.fixcolor = [255 255 255]; % white, default

% Text color in RGB
params.textcolor = [0 100 0]; % green, default

% Time it takes for the target stimuli to fade to black in the physical removal condition
params.fadeouttime = 0;

% Factor which is subtracted from the target color value to fade to black 
params.fadeout = round(max(params.targetcolor)/(params.fadeouttime/params.flipinterval));


%% EEG triggers

% Time after trigger signal trigger can be reset to zero (seconds)
params.triggerofftime = 0.1;

% Triggers key
% 1 = Fixation
% 2 = Target onset
% 3 = RDM onset

 
end