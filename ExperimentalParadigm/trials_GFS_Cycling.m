function [output, keyboard_events, params] = trials_GFS_Cycling(params)
% Trials function for MAIN_GFS_Cycling.m

% Aishwarya (Ash) Bhonsle
% 22 July 2021


%% FUNCTIONS CALLED IN THIS SCRIPT / RELEVANT FILES
% params_GFS_Cycling.m
% SendSignal.m
% display_cycle_clock.m



%% Cycling warm up
if strcmp(strcmp(params.runtype, 'L') | strcmp(params.runtype, 'H')
    display_cycle_clock(params);
end;


%% Ouput struct
output = struct('condition', [], 'numdots', [], 'fixationonset', [], 'targetonset', [], 'motiononset', []);

%%
triggertime = NaN;
triggerout = 0;
cursample = 0; 

GFStrials = 0;
catchtrials = 0;

%% Keyboard set up
% Enable unified mode of KbName, so KbName accepts identical key names on
% all operating systems:
KbName('UnifyKeyNames');

% Prevent spilling of keystrokes into console:
ListenChar(-1); % suppress keyboard input

% Define key list
keylist = zeros(1,256); % create mask for keys
% set keylist / mask to 1 for all the keys you want to monitor
keylist(KbName('1!')) = 1; 

% create and start a restricted KbQueue
KbQueueCreate(-1, keylist); %'-1' uses default keyboard, this is a restricted KbQueue, used for detecting button presses
KbQueueStart;

keyboard_events = struct([]);

%%

for trial = 1:params.numtrials
           
   output(trial).condition = params.conditions(trial);
   
   if params.conditions(trial) == 1
      GFStrials = GFStrials + 1;
      
      numdots = params.surr_dens_GFS(GFStrials);
      output(trial).numdots = numdots;
      
      if params.surr_dens_GFS(GFStrials) == 0
          rdm_status = 0;
      else
          rdm_status = 1;
      end;
      
   elseif params.conditions(trial) == 3
       catchtrials = catchtrials + 1;
       
       numdots = params.surr_dens_catch(catchtrials);
       output(trial).numdots = numdots;
       
       rdm_status = 1;
      
   end;
   
   xcords = [];
   ycords = [];
   th = [];
   
   % Define random initial dot positions
    xcords(1,:) = params.resolution(3) * rand(1, numdots);  
    ycords(1,:) = params.resolution(3) * rand(1, numdots);

    % Define random  dot direction of motion
    th = floor(360 * rand(1,numdots));
 

   fadeout = 0;

   HideCursor(params.window);
       
       
%% STATE 1 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
        while 1

            fprintf('\n\n\n\n\n\n Pre-task fixation - %s Run %d, Trial %d of %d - catch (3) or GFS (1): %d, RDM: %d \n\n\n\n\n\n', params.runtype, params.runnumber, trial, params.numtrials, params.conditions(trial), rdm_status);
            
            % Central fixation cross
            Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
            Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
                        
            Screen('DrawingFinished', params.window);
            Screen(params.window,'Flip');  
            
            output(trial).fixationonset = GetSecs;
            state = 1;
            
             % Send EEG trigger code 1
               if params.EEG == 1
                 SendSignal(1);
                 triggerout = 1;
                 triggertime = GetSecs;
               else
               end
            
            while state == 1

              % EEG trigger off
                if triggerout == 1 && GetSecs >= triggertime + params.triggerofftime
                    SendSignal(0);
                    triggerout = 0;
                    triggertime = NaN;
                else
                end
                
               % Timeout after [params.fixdur] seconds
               if GetSecs>=output(trial).fixationonset+params.fixdur(trial)
                  state = 2;
               else
               end
               
            end


%% STATE 2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
            fprintf('\n\n\n\n\n\n Showing target stimuli - %s Run %d, Trial %d of %d - catch (3) or GFS (1): %d, RDM: %d \n\n\n\n\n\n', params.runtype, params.runnumber, trial, params.numtrials, params.conditions(trial), rdm_status);
            
            % Show target stimuli
            
            switch output(trial).condition
                % TARGETS
                case 1 % Generalized Flash Suppression (GFS) left
                    Screen('FillOval', params.window, params.targetcolor, params.targetlocation_left);
                case 2 % Generalized Flash Suppression (GFS) right
                    Screen('FillOval', params.window, params.targetcolor, params.targetlocation_right);
                case 3 % Catch trials physical removal of the left target
                    Screen('FillOval', params.window, params.targetcolor, params.targetlocation_left);
                case 4 % Catch trials physical removal of the right target
                    Screen('FillOval', params.window, params.targetcolor, params.targetlocation_right);
            end; 
            Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
            Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
            
            Screen('DrawingFinished', params.window);
            Screen('Flip', params.window);
            
            % Get stimulus onset time
            output(trial).targetonset = GetSecs;
            
            % Send trigger code 2
                if params.EEG == 1 
                     SendSignal(2);
                     triggerout = 1;
                     triggertime = GetSecs;
                else
                end
           
            while state == 2

                % EEG trigger off
                if triggerout == 1 && GetSecs >= triggertime + params.triggerofftime
                    SendSignal(0);
                    triggerout = 0;
                    triggertime = NaN;
                else
                end

               % Timeout after [params.SOAdur] seconds
               if GetSecs>=output(trial).targetonset+params.SOAdur
                  state = 3;
                  break;
               else
               end
               
            end
            
            [~, firstPress]=KbQueueCheck;
            
            if firstPress(49)
                break;
            end;
            
            
        end;


           
%% STATE 3 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        fprintf('\n\n\n\n\n\n Motion onset - %s Run %d, Trial %d of %d - catch (3) or GFS (1): %d, RDM: %d \n\n\n\n\n\n', params.runtype, params.runnumber, trial, params.numtrials, params.conditions(trial), rdm_status);
            
        % Get stimulus onset time
        output(trial).motiononset = GetSecs;
        
        % Send trigger code 3
        if params.EEG == 1
             SendSignal(3);
             triggerout = 1;
             triggertime = GetSecs;
        else
        end
        
%         disp(output.condition(trial))
           
            
           while state == 3

         % Show RDM and target stimuli depending on current perceptual condition

               switch output(trial).condition

                   case 1 % Generalized Flash Suppression (GFS) left
                        if rdm_status == 1
                            % RANDOM DOT MOTION
                            Screen('DrawDots',params.window,[xcords;ycords], params.dotsize, params.dotcolor,[0 0],1);
                        end;
                        
                        % BLANKS
                        Screen('FillOval', params.window, params.bgcolor, params.blanklocation_left);
%                         Screen('FillOval', params.window, params.bgcolor, params.blanklocation_right);
                        
                        % TARGETS
                        Screen('FillOval', params.window, params.targetcolor, params.targetlocation_left);
%                         Screen('FillOval', params.window, params.targetcolor, params.targetlocation_right);

                        % Central fixation cross
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);

                        Screen('DrawingFinished', params.window);
                        Screen('Flip', params.window);
                        
                        if rdm_status == 1
                            % Update dot positions               
                            dx = params.dotspeed * cos(th*pi/180); 
                            dy = params.dotspeed * sin(th*pi/180); 
                            xcords(1,:) = mod(xcords(1,:)+dx,params.resolution(3)); 
                            ycords(1,:) = mod(ycords(1,:)+dy,params.resolution(3));
                        end;
                       
                                        

                   case 2 % Generalized Flash Suppression (GFS) right
                        if rdm_status == 1
                            % RANDOM DOT MOTION
                            Screen('DrawDots',params.window,[xcords;ycords], params.dotsize, params.dotcolor,[0 0],1);
                        end;

                        % BLANKS
%                         Screen('FillOval', params.window, params.bgcolor, params.blanklocation_left);
                        Screen('FillOval', params.window, params.bgcolor, params.blanklocation_right);
                        
                        % TARGETS
%                         Screen('FillOval', params.window, params.targetcolor-fadeout, params.targetlocation_left);
                        Screen('FillOval', params.window, params.targetcolor-fadeout, params.targetlocation_right);
                        
                        % FIXATION
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
                        
                        Screen('DrawingFinished', params.window);
                        Screen('Flip', params.window);
                  
                        if rdm_status == 1
                            % Update dot positions
                            dx = params.dotspeed * cos(th*pi/180); 
                            dy = params.dotspeed * sin(th*pi/180); 
                            xcords(1,:) = mod(xcords(1,:)+dx,params.resolution(3)); 
                            ycords(1,:) = mod(ycords(1,:)+dy,params.resolution(3));
                        end;
                        

                   case 3 % Catch trials physical removal of the left target
                        if rdm_status == 1
                            % RANDOM DOT MOTION
                            Screen('DrawDots',params.window,[xcords;ycords], params.dotsize, params.dotcolor,[0 0],1);
                        end;
                        
                        % BLANKS
                        Screen('FillOval', params.window, params.bgcolor, params.blanklocation_left);
%                         Screen('FillOval', params.window, params.bgcolor, params.blanklocation_right); 
                        
                        % TARGETS
                        Screen('FillOval', params.window, params.targetcolor-fadeout, params.targetlocation_left);
%                         Screen('FillOval', params.window, params.targetcolor, params.targetlocation_right);

                        % Central fixation cross
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
                        
                        Screen('DrawingFinished', params.window);
                        Screen('Flip', params.window);

                        if rdm_status == 1
                            % Update dot positions
                            dx = params.dotspeed * cos(th*pi/180); 
                            dy = params.dotspeed * sin(th*pi/180); 
                            xcords(1,:) = mod(xcords(1,:)+dx,params.resolution(3)); 
                            ycords(1,:) = mod(ycords(1,:)+dy,params.resolution(3));
                        end;

                        % Fade out target stimuli
                        fadeout = fadeout+params.fadeout;
                        
                        
                    case 4 % Catch trials physical removal of the right target
                        if rdm_status == 1
                            % RANDOM DOT MOTION
                            Screen('DrawDots',params.window,[xcords;ycords], params.dotsize, params.dotcolor,[0 0],1);
                        end;
                        
                        % BLANKS
%                         Screen('FillOval', params.window, params.bgcolor, params.blanklocation_left);
                        Screen('FillOval', params.window, params.bgcolor, params.blanklocation_right); 
                        
                        % TARGETS
%                         Screen('FillOval', params.window, params.targetcolor, params.targetlocation_left);
                        Screen('FillOval', params.window, params.targetcolor-fadeout, params.targetlocation_right);
                        
                        % FIXATION
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
                        Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
 
                        Screen('DrawingFinished', params.window);
                        Screen('Flip', params.window);

                        if rdm_status == 1
                            % Update dot positions
                            dx = params.dotspeed * cos(th*pi/180); 
                            dy = params.dotspeed * sin(th*pi/180); 
                            xcords(1,:) = mod(xcords(1,:)+dx,params.resolution(3)); 
                            ycords(1,:) = mod(ycords(1,:)+dy,params.resolution(3));
                        end;

                        % Fade out target stimuli
                        fadeout = fadeout+params.fadeout;

               end % condition loop
               
                 
                % EEG trigger off
                if triggerout == 1 && GetSecs >= triggertime + params.triggerofftime
                    SendSignal(0);
                    triggerout = 0;
                    triggertime = NaN;
                else
                end
                  
               % Timeout after [params.RDMdur] seconds  
               if GetSecs>=output(trial).motiononset+params.RDMdur
                  state = 4;
                  break;
               else
               end

            end 
          

 %% STATE 4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%          
% %         Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2-params.fixsize), (params.screenyres/2), (params.screenxres/2+params.fixsize), (params.screenyres/2), 3);
% %         Screen('DrawLine',  params.window, params.fixcolor, (params.screenxres/2), (params.screenyres/2-params.fixsize), (params.screenxres/2), (params.screenyres/2+params.fixsize), 3);
% %         Screen(params.window,'Flip');  
    Screen(params.window, 'Flip');
    WaitSecs(params.trlbufferdur);
     
end % end of trial loop

WaitSecs(2);  
KbQueueStop;	% Stop delivering events to the queue
  
[pressed, firstPress, firstRelease, lastPress, lastRelease] = KbQueueCheck;

% Create key presses struct
for i = 1:KbEventAvail
    [evt, n] = KbEventGet;
    if i == 1
        keyboard_events = evt;
    else
        keyboard_events(end+1) = evt;
    end;
end; 

%% Close properly

% Show end message for the subject
Screen('DrawText', params.window, 'Done - Thank you!', (params.screenxres/2)-100, (params.screenyres/2), params.textcolor);
Screen('Flip', params.window);
WaitSecs(1); 

% Show mouse cursor again
ShowCursor;

% Save data to .mat file
cd(params.savepath);
save(params.filename,'params','output','keyboard_events','-v7.3');
disp('Data saved');

KbQueueRelease;
ListenChar(0);

end