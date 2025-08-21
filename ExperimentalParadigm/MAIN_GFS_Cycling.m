%% GFS Cycling Main
% Aishwarya (Ash) Bhonsle
% 22 July 2021

% DAY 1: 
% 1. Fill forms (if they haven't filled them out at home)

% 2. Record 8 min baseline and measure blood pressure 

% 3. GFS (and cycling) training 

% 4. Record 8 min baseline and measure blood pressure 


% DAY 2:
% 1. Record 8 min baseline and measure blood pressure

% 2. Do 7 runs (90 trials each - 65 GFS, 15 catch, 10 0-dot surround): 
% 2 with low-resistance cycling (L), 2 with high-resistance cycling (H), 3 rest (R). 
% In pseudo-random order: LRHRLRH or HRLRHRL.

% 3. Record 8 min baseline and measure blood pressure

%% FUNCTIONS CALLED IN THIS SCRIPT / RELEVANT FILES
% params_GFS_Cycling.m - all parameters
% SendSignal.m - triggers to sync with EEG
% display_cycle_clock.m - clock for cycling warmup
% trials_GFS_Cycling.m - trial stucture


%%
clear all;
close all;
clc; 

par.screenNumber = input('Screen number (test using ScreenTest before starting experiment) '); % almost always 2

try
%% USER INPUT
% Anonymous subject number (e.g. 0001, 0020, 0457, 1974)
par.subject = input('Subject (e.g. 0001, 0020, 0457, 1947) ', 's');

% Day 1 (HPT and Training) or Day 2 (Actual experimental)
par.day = input('Day (e.g. Day 1 (HPT and Training) or Day 2 (Actual experimental)) ');  

% Number of the current run (e.g. 1-7)
par.runnumber = input('Run number (e.g. between 1-7) ');

fprintf('GFS_Cycling \n\nRun type options: \nLow-resistance cycling (L) \nHigh-resistance cycling (H) \nRest (R) \nTest with cycling (TC) \nTest with rest (TR) \n\n');

% Low-resistance cycling (L), High-resistance cycling (H), Rest (R), or test
par.runtype = input('Run type (e.g. R = Rest, L = Low-resistance cycling, H = High-resistance cycling) ', 's');


%% RUN EXPERIMENT

% Get params
par = params_GFS_Cycling(par);

% Main trial function
[out, key_events, par] = trials_GFS_Cycling(par);

% Close open PTB windows
Screen('CloseAll')
return;

catch ERR
   % Show mouse cursor again
    ShowCursor;
    
    KbQueueRelease;
    ListenChar(0);
    
    rethrow(ERR) % where ERR is the variable name under which the error is stored
    
    % Close open PTB windows
    Screen('CloseAll')
    return;
end;
