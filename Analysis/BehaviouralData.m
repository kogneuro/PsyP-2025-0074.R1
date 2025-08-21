%% Behavioural Results
% Check behavioural results and exclude subjects with overall (averaged over cycling conditions) 
% disappearance probability < 0.25 or overall disappearance probability > 0.75.

clear all
close all
clc

% MANUALLY INPUT
% Current directory - behavioural data folder
cd_path = [];
cd(cd_path);

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R'; 'L'; 'H'];


% R (rest), Low-resistance cycling (L), High-resistance cycling (H)
% GFS (1) and catch (3) trials
% Different surround densities (0, 1250)

% Trial types (Trial-Surrounddensity (No. of trials)): Zero-surround 1-0 (10), GFS 1-1250 (65), Catch 3-1250 (15)


%%
for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
        behavfilenames = ['*Subj' subjects(sub_idx, :) '*Type' runtypes(run_idx) '*.mat']; % name for all behavioural files for this run type for this subject
        
        allbehavfiles = dir(behavfilenames); % load all files corresponding to current subject and run type 
        
        for file_idx = 1:size(allbehavfiles, 1) % go through each file corresponding to current subject and run type **************
            behavfile = load(allbehavfiles(file_idx).name); % load appropriate file
            
            all_keyTime = [behavfile.keyboard_events(:).Time]; % timing of all keyboard events
            all_keyPressed = [behavfile.keyboard_events(:).Pressed]; % all keyboard events 

            keyPresses_ind = find(all_keyPressed == 1); % indexes of all button presses
            keyPresses_time = all_keyTime(keyPresses_ind); % timing of all button presses

            keyReleases_ind = find(all_keyPressed == 0); % indexes of all button releases
            keyReleases_time = all_keyTime(keyReleases_ind); % timing of all button releases
            
            
            react_time = []; % array for reaction times for catch trials
            disapp_latency_GFS = []; % disappearance latencies for GFS trials
            disapp_latency_zero_surr = []; % disappearance latencies for 0-surround trials
            
            run_summary = []; % summary of total number of button presses and releases for ALL trials (regardless of condition)
            
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SUMMARY OF ALL TRIALS IRRESPECTIVE OF CONDITION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    for aidx = 1:length([behavfile.output(:).condition]) % classification of all trials
                        trial = aidx; % trial number
                        condition = behavfile.output(aidx).condition; % trial condition (GFS or catch)
                        numdots = behavfile.output(aidx).numdots; % trial RDM condition (RDM or zero surround)

                        correspondKeyPresses_reappearances = find(keyPresses_time > behavfile.output(aidx).motiononset & keyPresses_time <= behavfile.output(aidx).motiononset+2); % indexes of key presses up to 2 seconds after RDM onset; equal to number of reappearances
                        correspondKeyReleases_disappearances = find(keyReleases_time > behavfile.output(aidx).motiononset & keyReleases_time <= behavfile.output(aidx).motiononset+2); % indexes of key releases up to 2 seconds after RDM onset; equal to number of disappearances 
                        
                        if condition == 3 % if catch trial
                            if ~isempty(correspondKeyReleases_disappearances) % if catch trial and target disappears
                                react_time = [react_time keyReleases_time(correspondKeyReleases_disappearances(1))-behavfile.output(aidx).motiononset];
                            else % if catch trial and target does not disappear
                                react_time = [react_time NaN];
                            end;
                        end;
                        
                        numPresses_reappearances = numel(correspondKeyPresses_reappearances); % total number of key presses up to 2 seconds after motion onset; equal to number of reappearances
                        numReleases_disappearances = numel(correspondKeyReleases_disappearances); % total number of key releases up to 2 seconds after motion onset; equal to the number of disappearances

                        if ~isempty(correspondKeyPresses_reappearances) && ~isempty(correspondKeyReleases_disappearances)
                            first_reapp_ind = correspondKeyPresses_reappearances(1);
                            first_disapp_ind = correspondKeyReleases_disappearances(1);

                            % Check if first disappearance was before or after first reappearance
                            if keyPresses_time(first_reapp_ind) > keyReleases_time(first_disapp_ind)
                               whichfirst = 0.1; % disappears first
                            elseif keyPresses_time(first_reapp_ind) < keyReleases_time(first_disapp_ind)
                                whichfirst = 10; % reappears first - either something went wrong OR target initially disappeared BEFORE RDM onset
                            end;
                            
                        elseif isempty(correspondKeyPresses_reappearances) && ~isempty(correspondKeyReleases_disappearances)
                            whichfirst = 0; % disappear only
                        elseif ~isempty(correspondKeyPresses_reappearances) && isempty(correspondKeyReleases_disappearances)
                            whichfirst = 1; % reappear only - either something went wrong OR target initially disappeared BEFORE RDM onset
                        elseif isempty(correspondKeyPresses_reappearances) && isempty(correspondKeyReleases_disappearances)
                            whichfirst = 111; % did not disappear or reappear i.e. stayed visible
                        end;
                        
                        % Calculate disappearance latency
                        if condition == 1 && (whichfirst == 0 || whichfirst == 0.1) % considering 0-surr and GFS trials where target first disappeared after RDM onset (irrespective of reappearance and further disappearances)
                            if numdots == 20000 % GFS trials
                                disapp_latency_GFS = [disapp_latency_GFS (keyReleases_time(correspondKeyReleases_disappearances(1))-behavfile.output(aidx).motiononset)]; % time of button release - RDM onset
                            elseif numdots == 0 % 0-surr trials
                                disapp_latency_zero_surr = [disapp_latency_zero_surr (keyReleases_time(correspondKeyReleases_disappearances(1))-behavfile.output(aidx).motiononset)]; % time of button release - RDM onset
                            end;
                        end;

                        run_summary = [run_summary; trial, condition,  numdots, numPresses_reappearances, numReleases_disappearances, whichfirst];
                    end;
                    
                    % If there were no GFS trials where the target disappeared
                    if isempty(disapp_latency_GFS)
                        disapp_latency_GFS = NaN;
                    end;

                    % If there were no 0-surr trials where the target disappeared
                    if isempty(disapp_latency_zero_surr)
                        disapp_latency_zero_surr = NaN;
                    end;

                    run_summary_table = array2table(run_summary, 'VariableNames', {'trial', 'condition', 'numdots', 'numPresses_reappearances', 'numReleases_disappearances', 'whichfirst'});
                    
                    disapp_reapp_summary = [numel(find(run_summary(:,6)==0)) numel(find(run_summary(:,6)==0.1)) numel(find(run_summary(:,6)==111)) numel(find(run_summary(:,6)==1)) numel(find(run_summary(:,6)==10))];
                    disapp_reapp_summary_table = array2table(disapp_reapp_summary, 'variableNames', {'DisappearOnly', 'DisappearFirst', 'RemainVisible', 'ReappearOnly', 'ReappearFirst'});
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    
                   
            gfs_1250_inds = find([run_summary_table.condition] == 1 & [run_summary_table.numdots] == 20000); % indexes of GFS trials with 1250 RDM
            catch_inds = find(([run_summary_table.condition] == 3 & [run_summary_table.numdots] == 20000)); % indexes of catch trials
            zero_surr_inds = find([run_summary_table.condition] == 1 & [run_summary_table.numdots] == 0); % indexes of zero-surround trials 
            
            
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SUMMARY OF GFS TRIALS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%           
            gfs_1250_summary = []; % summary of total number of button presses and releases for GFS trials 

                    for bidx = gfs_1250_inds
                        trial = run_summary_table.trial(bidx); % trial number
                        condition = run_summary_table.condition(bidx); % trial condition; should always be 1 in this case
                        numdots = run_summary_table.numdots(bidx); % number of dots during RDM; should always be 166 in this case
                        numPresses_reappearances = run_summary_table.numPresses_reappearances(bidx); % total number of key presses up to 2 seconds after motion onset; equal to number of reappearances
                        numReleases_disappearances = run_summary_table.numReleases_disappearances(bidx); % total number of key releases up to 2 seconds after motion onset; equal to the number of disappearances
                        whichfirst = run_summary_table.whichfirst(bidx); % disappears first (1) or reappears first (0)

                        gfs_1250_summary = [gfs_1250_summary; trial, condition,  numdots, numPresses_reappearances, numReleases_disappearances, whichfirst];
                    end;

                    gfs_1250_summary_table = array2table(gfs_1250_summary, 'VariableNames', {'trial', 'condition', 'numdots', 'numPresses_reappearances', 'numReleases_disappearances', 'whichfirst'});
                    
                    gfs_1250_disapp_reapp_summary = [numel(find(gfs_1250_summary(:,6)==0)) numel(find(gfs_1250_summary(:,6)==0.1)) numel(find(gfs_1250_summary(:,6)==111)) numel(find(gfs_1250_summary(:,6)==1)) numel(find(run_summary(:,6)==10))];
                    gfs_1250_disapp_reapp_summary_table = array2table(gfs_1250_disapp_reapp_summary, 'variableNames', {'DisappearOnly', 'DisappearFirst', 'RemainVisible', 'ReappearOnly', 'ReappearFirst'});
  
                    gfs_1250_disapp_prob = numel(find([gfs_1250_summary_table.whichfirst] == 0 | [gfs_1250_summary_table.whichfirst] == 0.1))/numel([gfs_1250_summary_table.numReleases_disappearances]); % disappearance probability for GFS trials (irrespective of whether it reappeared)
                    gfs_1250_reapp_prob = numel(find([gfs_1250_summary_table.whichfirst] == 0.1))/numel([gfs_1250_summary_table.numReleases_disappearances]); % reappearance probability for GFS trials 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SUMMARY OF CATCH TRIALS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            catch_summary = []; % summary of total number of button presses and releases for catch trials 
            
                    for cidx = catch_inds
                        trial = run_summary_table.trial(cidx); % trial number
                        condition = run_summary_table.condition(cidx); % trial condition; should always be 3 in this case
                        numdots = run_summary_table.numdots(cidx); % number of dots during RDM; should always be 166 in this case
                        numPresses_reappearances = run_summary_table.numPresses_reappearances(cidx); % total number of key presses up to 2 seconds after motion onset; equal to number of reappearances
                        numReleases_disappearances = run_summary_table.numReleases_disappearances(cidx); % total number of key releases up to 2 seconds after motion onset; equal to the number of disappearances
                        whichfirst = run_summary_table.whichfirst(cidx); % disappears first (1) or reappears first (0)

                        catch_summary = [catch_summary; trial, condition,  numdots, numPresses_reappearances, numReleases_disappearances, whichfirst];
                    end;
                    
                    catch_summary_table = array2table(catch_summary, 'VariableNames', {'trial', 'condition', 'numdots', 'numPresses_reappearances', 'numReleases_disappearances', 'whichfirst'});
                    
                    catch_disapp_reapp_summary = [numel(find(catch_summary(:,6)==0)) numel(find(catch_summary(:,6)==0.1)) numel(find(catch_summary(:,6)==111)) numel(find(catch_summary(:,6)==1)) numel(find(run_summary(:,6)==10))];
                    catch_disapp_reapp_summary_table = array2table(catch_disapp_reapp_summary, 'variableNames', {'DisappearOnly', 'DisappearFirst', 'RemainVisible', 'ReappearOnly', 'ReappearFirst'});
  
                    catch_disapp_prob = numel(find([catch_summary_table.whichfirst] == 0 | [catch_summary_table.whichfirst] == 0.1))/numel([catch_summary_table.numReleases_disappearances]); % disappearance probability for catch trials (irrespective of whether it reappeared)
                    catch_reapp_prob = numel(find([catch_summary_table.whichfirst] == 0.1))/numel([catch_summary_table.numReleases_disappearances]); % reappearance probability for catch trials 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%                    
                    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% SUMMARY OF ZERO SURR TRIALS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%                    
            zero_surr_summary = []; % summary of total number of button presses and releases for catch trials 
            
                    for didx = zero_surr_inds
                        trial = run_summary_table.trial(didx); % trial number
                        condition = run_summary_table.condition(didx); % trial condition; should always be 1 in this case
                        numdots = run_summary_table.numdots(didx); % number of dots during RDM; should always be 0 in this case
                        numPresses_reappearances = run_summary_table.numPresses_reappearances(didx); % total number of key presses up to 2 seconds after motion onset; equal to number of reappearances
                        numReleases_disappearances = run_summary_table.numReleases_disappearances(didx); % total number of key releases up to 2 seconds after motion onset; equal to the number of disappearances
                        whichfirst = run_summary_table.whichfirst(didx); % disappears first (1) or reappears first (0)

                        zero_surr_summary = [zero_surr_summary; trial, condition,  numdots, numPresses_reappearances, numReleases_disappearances, whichfirst];
                    end;
                    
                    zero_surr_summary_table = array2table(zero_surr_summary, 'VariableNames', {'trial', 'condition', 'numdots', 'numPresses_reappearances', 'numReleases_disappearances', 'whichfirst'});
            
                    zero_surr_disapp_reapp_summary = [numel(find(zero_surr_summary(:,6)==0)) numel(find(zero_surr_summary(:,6)==0.1)) numel(find(zero_surr_summary(:,6)==111)) numel(find(zero_surr_summary(:,6)==1)) numel(find(run_summary(:,6)==10))];
                    zero_surr_disapp_reapp_summary_table = array2table(zero_surr_disapp_reapp_summary, 'variableNames', {'DisappearOnly', 'DisappearFirst', 'RemainVisible', 'ReappearOnly', 'ReappearFirst'});
  
                    zero_surr_disapp_prob = numel(find([zero_surr_summary_table.whichfirst] == 0 | [zero_surr_summary_table.whichfirst] == 0.1))/numel([zero_surr_summary_table.numReleases_disappearances]); % disappearance probability for zero surr trials (irrespective of whether it reappeared)
                    zero_surr_reapp_prob = numel(find([zero_surr_summary_table.whichfirst] == 0.1))/numel([zero_surr_summary_table.numReleases_disappearances]); % reappearance probability for zero surr trials 
                    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%          
             
%%%% SAVE INDIVIDUAL SUBJECT'S SINGLE RUN DATA %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            run_name = []; % filename for saving data (_behavioural.mat)

            run_disapp_probabilities = table(zero_surr_disapp_prob, gfs_1250_disapp_prob, catch_disapp_prob);
            run_reapp_probabilities = table(zero_surr_reapp_prob, gfs_1250_reapp_prob, catch_reapp_prob);

            save(run_name, 'react_time', 'disapp_latency_GFS', 'disapp_latency_zero_surr', 'run_summary_table', 'disapp_reapp_summary_table', 'gfs_1250_summary_table', 'gfs_1250_disapp_reapp_summary_table', 'catch_summary_table', 'catch_disapp_reapp_summary_table', 'zero_surr_summary_table', 'zero_surr_disapp_reapp_summary_table',  'run_disapp_probabilities', '-v7.3');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            
%%%%%%%%%%%%%%%% INDIVIDUAL SUBJECTS'S ALL RUNS SUMMARY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            if runtypes(run_idx) == 'R'
                if file_idx == 1
                   subj_summary_R_gfs_1250 = [];
                   subj_summary_R_catch = [];
                   subj_summary_R_zero_surr = [];
                   
                   subj_summary_disapp_reapp_R_gfs_1250 = [0 0 0 0 0];
                   subj_summary_disapp_reapp_R_catch = [0 0 0 0 0];
                   subj_summary_disapp_reapp_R_zero_surr = [0 0 0 0 0];
                   
                   subj_summary_R_react_time = [];
                   subj_summary_R_disapp_latency_GFS = [];
                   subj_summary_R_disapp_latency_zero_surr = [];
                end;
                
               subj_summary_R_gfs_1250 = [subj_summary_R_gfs_1250; gfs_1250_summary_table];
               subj_summary_R_catch = [subj_summary_R_catch; catch_summary_table];
               subj_summary_R_zero_surr = [subj_summary_R_zero_surr; zero_surr_summary_table];
               
               subj_summary_disapp_reapp_R_gfs_1250 = [subj_summary_disapp_reapp_R_gfs_1250 + gfs_1250_disapp_reapp_summary];
               subj_summary_disapp_reapp_R_catch = [subj_summary_disapp_reapp_R_catch + catch_disapp_reapp_summary];
               subj_summary_disapp_reapp_R_zero_surr = [subj_summary_disapp_reapp_R_zero_surr + zero_surr_disapp_reapp_summary];
               
               subj_summary_R_react_time = [subj_summary_R_react_time react_time];
               subj_summary_R_disapp_latency_GFS = [subj_summary_R_disapp_latency_GFS disapp_latency_GFS];
               subj_summary_R_disapp_latency_zero_surr = [subj_summary_R_disapp_latency_zero_surr disapp_latency_zero_surr];
               
           elseif runtypes(run_idx) == 'L'
                if file_idx == 1
                   subj_summary_L_gfs_1250 = [];
                   subj_summary_L_catch = [];
                   subj_summary_L_zero_surr = [];

                   subj_summary_disapp_reapp_L_gfs_1250 = [0 0 0 0 0];
                   subj_summary_disapp_reapp_L_catch = [0 0 0 0 0];
                   subj_summary_disapp_reapp_L_zero_surr = [0 0 0 0 0];  

                   subj_summary_L_react_time = [];
                   subj_summary_L_disapp_latency_GFS = [];
                   subj_summary_L_disapp_latency_zero_surr = [];
                end;

               subj_summary_L_gfs_1250 = [subj_summary_L_gfs_1250; gfs_1250_summary_table];
               subj_summary_L_catch = [subj_summary_L_catch; catch_summary_table];
               subj_summary_L_zero_surr = [subj_summary_L_zero_surr; zero_surr_summary_table];

               subj_summary_disapp_reapp_L_gfs_1250 = [subj_summary_disapp_reapp_L_gfs_1250 + gfs_1250_disapp_reapp_summary];
               subj_summary_disapp_reapp_L_catch = [subj_summary_disapp_reapp_L_catch + catch_disapp_reapp_summary];
               subj_summary_disapp_reapp_L_zero_surr = [subj_summary_disapp_reapp_L_zero_surr + zero_surr_disapp_reapp_summary];

               subj_summary_L_react_time = [subj_summary_L_react_time react_time];
               subj_summary_L_disapp_latency_GFS = [subj_summary_L_disapp_latency_GFS disapp_latency_GFS];
               subj_summary_L_disapp_latency_zero_surr = [subj_summary_L_disapp_latency_zero_surr disapp_latency_zero_surr];
               
            elseif runtypes(run_idx) == 'H'
                if file_idx == 1
                   subj_summary_H_gfs_1250 = [];
                   subj_summary_H_catch = [];
                   subj_summary_H_zero_surr = [];
                   
                   subj_summary_disapp_reapp_H_gfs_1250 = [0 0 0 0 0];
                   subj_summary_disapp_reapp_H_catch = [0 0 0 0 0];
                   subj_summary_disapp_reapp_H_zero_surr = [0 0 0 0 0];  
                   
                   subj_summary_H_react_time = [];
                   subj_summary_H_disapp_latency_GFS = [];
                   subj_summary_H_disapp_latency_zero_surr = [];
                end;
                
               subj_summary_H_gfs_1250 = [subj_summary_H_gfs_1250; gfs_1250_summary_table];
               subj_summary_H_catch = [subj_summary_H_catch; catch_summary_table];
               subj_summary_H_zero_surr = [subj_summary_H_zero_surr; zero_surr_summary_table];
               
               subj_summary_disapp_reapp_H_gfs_1250 = [subj_summary_disapp_reapp_H_gfs_1250 + gfs_1250_disapp_reapp_summary];
               subj_summary_disapp_reapp_H_catch = [subj_summary_disapp_reapp_H_catch + catch_disapp_reapp_summary];
               subj_summary_disapp_reapp_H_zero_surr = [subj_summary_disapp_reapp_H_zero_surr + zero_surr_disapp_reapp_summary];
               
               subj_summary_H_react_time = [subj_summary_H_react_time react_time];
               subj_summary_H_disapp_latency_GFS = [subj_summary_H_disapp_latency_GFS disapp_latency_GFS];
               subj_summary_H_disapp_latency_zero_surr = [subj_summary_H_disapp_latency_zero_surr disapp_latency_zero_surr];
            end;
       
        end; %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        
%%%%%%%%%%%% INDIVIDUAL SUBJECTS'S ALL RUNS PROBABILITIES %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            if runtypes(run_idx) == 'R'               
                subj_R_gfs_1250_disapp_prob = (subj_summary_disapp_reapp_R_gfs_1250(1)+subj_summary_disapp_reapp_R_gfs_1250(2))/sum(subj_summary_disapp_reapp_R_gfs_1250);
                subj_R_gfs_1250_reapp_prob = (subj_summary_disapp_reapp_R_gfs_1250(2))/(subj_summary_disapp_reapp_R_gfs_1250(1)+subj_summary_disapp_reapp_R_gfs_1250(2));
                
                subj_R_catch_disapp_prob = (subj_summary_disapp_reapp_R_catch(1)+subj_summary_disapp_reapp_R_catch(2))/sum(subj_summary_disapp_reapp_R_catch);
                subj_R_catch_reapp_prob = (subj_summary_disapp_reapp_R_catch(2))/(subj_summary_disapp_reapp_R_catch(1)+subj_summary_disapp_reapp_R_catch(2));
                
                subj_R_zero_surr_disapp_prob = (subj_summary_disapp_reapp_R_zero_surr(1)+subj_summary_disapp_reapp_R_zero_surr(2))/sum(subj_summary_disapp_reapp_R_zero_surr);
                subj_R_zero_surr_reapp_prob = (subj_summary_disapp_reapp_R_zero_surr(2))/(subj_summary_disapp_reapp_R_zero_surr(1)+subj_summary_disapp_reapp_R_zero_surr(2));
                 
                
                if isnan(subj_R_gfs_1250_reapp_prob)
                    subj_R_gfs_1250_reapp_prob = 0;
                end;
                
                if isnan(subj_R_catch_reapp_prob)
                    subj_R_catch_reapp_prob = 0;
                end;
                
                if isnan(subj_R_zero_surr_reapp_prob)
                    subj_R_zero_surr_reapp_prob = 0;
                end;
                
            elseif runtypes(run_idx) == 'L'
                subj_L_gfs_1250_disapp_prob = (subj_summary_disapp_reapp_L_gfs_1250(1)+subj_summary_disapp_reapp_L_gfs_1250(2))/sum(subj_summary_disapp_reapp_L_gfs_1250);
                subj_L_gfs_1250_reapp_prob = (subj_summary_disapp_reapp_L_gfs_1250(2))/(subj_summary_disapp_reapp_L_gfs_1250(1)+subj_summary_disapp_reapp_L_gfs_1250(2));

                subj_L_catch_disapp_prob = (subj_summary_disapp_reapp_L_catch(1)+subj_summary_disapp_reapp_L_catch(2))/sum(subj_summary_disapp_reapp_L_catch);
                subj_L_catch_reapp_prob = (subj_summary_disapp_reapp_L_catch(2))/(subj_summary_disapp_reapp_L_catch(1)+subj_summary_disapp_reapp_L_catch(2));

                subj_L_zero_surr_disapp_prob = (subj_summary_disapp_reapp_L_zero_surr(1)+subj_summary_disapp_reapp_L_zero_surr(2))/sum(subj_summary_disapp_reapp_L_zero_surr);
                subj_L_zero_surr_reapp_prob = (subj_summary_disapp_reapp_L_zero_surr(2))/(subj_summary_disapp_reapp_L_zero_surr(1)+subj_summary_disapp_reapp_L_zero_surr(2));
                
                
                if isnan(subj_L_gfs_1250_reapp_prob)
                    subj_L_gfs_1250_reapp_prob = 0;
                end;
                
                if isnan(subj_L_catch_reapp_prob)
                    subj_L_catch_reapp_prob = 0;
                end;
                
                if isnan(subj_L_zero_surr_reapp_prob)
                    subj_L_zero_surr_reapp_prob = 0;
                end;
                
            elseif runtypes(run_idx) == 'H'
                subj_H_gfs_1250_disapp_prob = (subj_summary_disapp_reapp_H_gfs_1250(1)+subj_summary_disapp_reapp_H_gfs_1250(2))/sum(subj_summary_disapp_reapp_H_gfs_1250);
                subj_H_gfs_1250_reapp_prob = (subj_summary_disapp_reapp_H_gfs_1250(2))/(subj_summary_disapp_reapp_H_gfs_1250(1)+subj_summary_disapp_reapp_H_gfs_1250(2));

                subj_H_catch_disapp_prob = (subj_summary_disapp_reapp_H_catch(1)+subj_summary_disapp_reapp_H_catch(2))/sum(subj_summary_disapp_reapp_H_catch);
                subj_H_catch_reapp_prob = (subj_summary_disapp_reapp_H_catch(2))/(subj_summary_disapp_reapp_H_catch(1)+subj_summary_disapp_reapp_H_catch(2));

                subj_H_zero_surr_disapp_prob = (subj_summary_disapp_reapp_H_zero_surr(1)+subj_summary_disapp_reapp_H_zero_surr(2))/sum(subj_summary_disapp_reapp_H_zero_surr);
                subj_H_zero_surr_reapp_prob = (subj_summary_disapp_reapp_H_zero_surr(2))/(subj_summary_disapp_reapp_H_zero_surr(1)+subj_summary_disapp_reapp_H_zero_surr(2));
                
                
                if isnan(subj_H_gfs_1250_reapp_prob)
                    subj_H_gfs_1250_reapp_prob = 0;
                end;
                
                if isnan(subj_H_catch_reapp_prob)
                    subj_H_catch_reapp_prob = 0;
                end;
                
                if isnan(subj_H_zero_surr_reapp_prob)
                    subj_H_zero_surr_reapp_prob = 0;
                end;

            end;
        
    end; %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
%%%%%%%%%%%% SAVE INDIVIDUAL SUBJECT'S BEHAVIOURAL DATA SUMMARY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        data_name = []; % filename for saving data (_behavioural_summary.mat)

            Type = {'R'; 'L'; 'H'};
            gfs_1250_disapp = [subj_R_gfs_1250_disapp_prob; subj_L_gfs_1250_disapp_prob; subj_H_gfs_1250_disapp_prob];
            catch_disapp = [subj_R_catch_disapp_prob; subj_L_catch_disapp_prob; subj_H_catch_disapp_prob];
            zero_surr_disapp = [subj_R_zero_surr_disapp_prob; subj_L_zero_surr_disapp_prob; subj_H_zero_surr_disapp_prob];
            
            subj_summary_disapp_prob_table = table(Type, gfs_1250_disapp, catch_disapp, zero_surr_disapp);

            gfs_1250_reapp = [subj_R_gfs_1250_reapp_prob; subj_L_gfs_1250_reapp_prob; subj_H_gfs_1250_reapp_prob];
            catch_reapp = [subj_R_catch_reapp_prob; subj_L_catch_reapp_prob; subj_H_catch_reapp_prob];
            zero_surr_reapp = [subj_R_zero_surr_reapp_prob; subj_L_zero_surr_reapp_prob; subj_H_zero_surr_reapp_prob];
            
            subj_summary_reapp_prob_table = table(Type, gfs_1250_reapp, catch_reapp, zero_surr_reapp);
            
            subj_avg_react_time_R = mean(subj_summary_R_react_time, 'omitnan');
            subj_avg_react_time_L = mean(subj_summary_L_react_time, 'omitnan');
            subj_avg_react_time_H = mean(subj_summary_H_react_time, 'omitnan');
            
            subj_avg_disapp_latency_GFS_R = mean(subj_summary_R_disapp_latency_GFS, 'omitnan')-subj_avg_react_time_R;
            subj_avg_disapp_latency_zero_surr_R = mean(subj_summary_R_disapp_latency_zero_surr, 'omitnan')-subj_avg_react_time_R;
            subj_avg_disapp_latency_GFS_L = mean(subj_summary_L_disapp_latency_GFS, 'omitnan')-subj_avg_react_time_L;
            subj_avg_disapp_latency_zero_surr_L = mean(subj_summary_L_disapp_latency_zero_surr, 'omitnan')-subj_avg_react_time_L;
            subj_avg_disapp_latency_GFS_H = mean(subj_summary_H_disapp_latency_GFS, 'omitnan')-subj_avg_react_time_H;
            subj_avg_disapp_latency_zero_surr_H = mean(subj_summary_H_disapp_latency_zero_surr, 'omitnan')-subj_avg_react_time_H;
             
            subj_summary_react_time_table = table(subj_avg_react_time_R, subj_avg_react_time_L, subj_avg_react_time_H);
            subj_summary_disapp_latency_GFS_table = table(subj_avg_disapp_latency_GFS_R, subj_avg_disapp_latency_GFS_L, subj_avg_disapp_latency_GFS_H);
            subj_summary_disapp_latency_zero_surr_table = table(subj_avg_disapp_latency_zero_surr_R, subj_avg_disapp_latency_zero_surr_L, subj_avg_disapp_latency_zero_surr_H);
            
            save(data_name, 'subj_summary_disapp_prob_table', 'subj_summary_reapp_prob_table', 'subj_summary_react_time_table', 'subj_summary_disapp_latency_GFS_table', 'subj_summary_disapp_latency_zero_surr_table', 'subj_summary_R_react_time', 'subj_summary_L_react_time', 'subj_summary_H_react_time', 'subj_summary_R_disapp_latency_GFS', 'subj_summary_R_disapp_latency_zero_surr', 'subj_summary_L_disapp_latency_GFS', 'subj_summary_L_disapp_latency_zero_surr', 'subj_summary_H_disapp_latency_GFS', 'subj_summary_H_disapp_latency_zero_surr', 'subj_summary_R_gfs_1250', 'subj_summary_R_catch', 'subj_summary_R_zero_surr', 'subj_summary_disapp_reapp_R_gfs_1250', 'subj_summary_disapp_reapp_R_catch', 'subj_summary_disapp_reapp_R_zero_surr', 'subj_summary_L_gfs_1250', 'subj_summary_L_catch', 'subj_summary_L_zero_surr', 'subj_summary_disapp_reapp_L_gfs_1250', 'subj_summary_disapp_reapp_L_catch', 'subj_summary_disapp_reapp_L_zero_surr', 'subj_summary_H_gfs_1250', 'subj_summary_H_catch', 'subj_summary_H_zero_surr', 'subj_summary_disapp_reapp_H_gfs_1250', 'subj_summary_disapp_reapp_H_catch', 'subj_summary_disapp_reapp_H_zero_surr', '-v7.3');

%%%%%% GROUP DATA %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if sub_idx == 1
            subj_num = [];
            group_gfs_1250_disapp_table = [];
            group_catch_disapp_table = [];
            group_zero_surr_disapp_table = [];
            
            group_gfs_1250_reapp_table = [];
            group_catch_reapp_table = [];
            group_zero_surr_reapp_table = [];
            
            group_react_time = [];
            group_disapp_latency_GFS = [];
            group_disapp_latency_zero_surr = [];
        end;
        
        group_gfs_1250_disapp_table = [group_gfs_1250_disapp_table; gfs_1250_disapp'];
        group_catch_disapp_table = [group_catch_disapp_table; catch_disapp'];
        group_zero_surr_disapp_table = [group_zero_surr_disapp_table; zero_surr_disapp']; 
        
        group_gfs_1250_reapp_table = [group_gfs_1250_reapp_table; gfs_1250_reapp'];
        group_catch_reapp_table = [group_catch_reapp_table; catch_reapp'];
        group_zero_surr_reapp_table = [group_zero_surr_reapp_table; zero_surr_reapp'];
        
        group_react_time = [group_react_time; subj_avg_react_time_R subj_avg_react_time_L subj_avg_react_time_H];
        group_disapp_latency_GFS = [group_disapp_latency_GFS; subj_avg_disapp_latency_GFS_R subj_avg_disapp_latency_GFS_L subj_avg_disapp_latency_GFS_H];
        group_disapp_latency_zero_surr = [group_disapp_latency_zero_surr; subj_avg_disapp_latency_zero_surr_R subj_avg_disapp_latency_zero_surr_R subj_avg_disapp_latency_zero_surr_R];
                  
end; %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%% SAVE GROUP BEHAVIOURAL DATA SUMMARY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% DISAPPEARANCE PROBABILITIES %%%
group_gfs_1250_disapp_table = table(subjects, group_gfs_1250_disapp_table(:, 1), group_gfs_1250_disapp_table(:, 2), group_gfs_1250_disapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_catch_disapp_table = table(subjects, group_catch_disapp_table(:, 1), group_catch_disapp_table(:, 2), group_catch_disapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_zero_surr_disapp_table = table(subjects, group_zero_surr_disapp_table(:, 1), group_zero_surr_disapp_table(:, 2), group_zero_surr_disapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%

RunType = {'R'; 'L'; 'H'};
groupavg_gfs_1250_disapp_prob = [mean(group_gfs_1250_disapp_table.R); mean(group_gfs_1250_disapp_table.L); mean(group_gfs_1250_disapp_table.H)];
groupavg_catch_disapp_prob = [mean(group_catch_disapp_table.R); mean(group_catch_disapp_table.L); mean(group_catch_disapp_table.H)];
groupavg_zero_surr_disapp_prob = [mean(group_zero_surr_disapp_table.R); mean(group_zero_surr_disapp_table.L); mean(group_zero_surr_disapp_table.H)];

groupse_gfs_1250 = [std(group_gfs_1250_disapp_table.R)/sqrt(numel(group_gfs_1250_disapp_table.R)); std(group_gfs_1250_disapp_table.L)/sqrt(numel(group_gfs_1250_disapp_table.L)); std(group_gfs_1250_disapp_table.H)/sqrt(numel(group_gfs_1250_disapp_table.H))];
groupse_catch = [std(group_catch_disapp_table.R)/sqrt(numel(group_catch_disapp_table.R)); std(group_catch_disapp_table.L)/sqrt(numel(group_catch_disapp_table.L)); std(group_catch_disapp_table.H)/sqrt(numel(group_catch_disapp_table.H))];
groupse_zero_surr = [std(group_zero_surr_disapp_table.R)/sqrt(numel(group_zero_surr_disapp_table.R)); std(group_zero_surr_disapp_table.L)/sqrt(numel(group_zero_surr_disapp_table.L)); std(group_zero_surr_disapp_table.H)/sqrt(numel(group_zero_surr_disapp_table.H))];

summary_groupavg_disapp_prob_table = table(RunType, groupavg_gfs_1250_disapp_prob, groupavg_catch_disapp_prob, groupavg_zero_surr_disapp_prob); %%%%%%
summary_group_disapp_se_table = table(RunType, groupse_gfs_1250, groupse_catch, groupse_zero_surr); %%%%%%

%%% REAPPEARANCE PROBABILITIES %%%
group_gfs_1250_reapp_table = table(subjects, group_gfs_1250_reapp_table(:, 1), group_gfs_1250_reapp_table(:, 2), group_gfs_1250_reapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_catch_reapp_table = table(subjects, group_catch_reapp_table(:, 1), group_catch_reapp_table(:, 2), group_catch_reapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_zero_surr_reapp_table = table(subjects, group_zero_surr_reapp_table(:, 1), group_zero_surr_reapp_table(:, 2), group_zero_surr_reapp_table(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%

groupavg_gfs_1250_reapp_prob = [mean(group_gfs_1250_reapp_table.R); mean(group_gfs_1250_reapp_table.L); mean(group_gfs_1250_reapp_table.H)];
groupavg_catch_reapp_prob = [mean(group_catch_reapp_table.R); mean(group_catch_reapp_table.L); mean(group_catch_reapp_table.H)];
groupavg_zero_surr_reapp_prob = [mean(group_zero_surr_reapp_table.R); mean(group_zero_surr_reapp_table.L); mean(group_zero_surr_reapp_table.H)];

groupse_gfs_1250_reapp = [std(group_gfs_1250_reapp_table.R)/sqrt(numel(group_gfs_1250_reapp_table.R)); std(group_gfs_1250_reapp_table.L)/sqrt(numel(group_gfs_1250_reapp_table.L)); std(group_gfs_1250_reapp_table.H)/sqrt(numel(group_gfs_1250_reapp_table.H))];
groupse_catch_reapp = [std(group_catch_reapp_table.R)/sqrt(numel(group_catch_reapp_table.R)); std(group_catch_reapp_table.L)/sqrt(numel(group_catch_reapp_table.L)); std(group_catch_reapp_table.H)/sqrt(numel(group_catch_reapp_table.H))];
groupse_zero_surr_reapp = [std(group_zero_surr_reapp_table.R)/sqrt(numel(group_zero_surr_reapp_table.R)); std(group_zero_surr_reapp_table.L)/sqrt(numel(group_zero_surr_reapp_table.L)); std(group_zero_surr_reapp_table.H)/sqrt(numel(group_zero_surr_reapp_table.H))];

summary_groupavg_reapp_prob_table = table(RunType, groupavg_gfs_1250_reapp_prob, groupavg_catch_reapp_prob, groupavg_zero_surr_reapp_prob); %%%%%%
summary_group_reapp_se_table = table(RunType, groupse_gfs_1250_reapp, groupse_catch_reapp, groupse_zero_surr_reapp); %%%%%%

%%% REACTION TIMES & DISAPPEARANCE LATENCIES %%%
group_react_time_table = table(subjects, group_react_time(:, 1), group_react_time(:, 2), group_react_time(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_disapp_latency_GFS_table = table(subjects, group_disapp_latency_GFS(:, 1), group_disapp_latency_GFS(:, 2), group_disapp_latency_GFS(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%
group_disapp_latency_zero_surr_table = table(subjects, group_disapp_latency_zero_surr(:, 1), group_disapp_latency_zero_surr(:, 2), group_disapp_latency_zero_surr(:, 3), 'VariableNames', {'Subject', 'R', 'L', 'H'}); %%%%%%

groupavg_react_time = [mean(group_react_time_table.R); mean(group_react_time_table.L); mean(group_react_time_table.H)];
groupavg_disapp_latency_GFS = [mean(group_disapp_latency_GFS_table.R); mean(group_disapp_latency_GFS_table.L); mean(group_disapp_latency_GFS_table.H)];
groupavg_disapp_latency_zero_surr = [mean(group_disapp_latency_zero_surr_table.R); mean(group_disapp_latency_zero_surr_table.L); mean(group_disapp_latency_zero_surr_table.H)];

groupse_react_time = [std(group_react_time_table.R)/sqrt(numel(group_react_time_table.R)); std(group_react_time_table.L)/sqrt(numel(group_react_time_table.L)); std(group_react_time_table.H)/sqrt(numel(group_react_time_table.H))];
groupse_disapp_latency_GFS = [std(group_disapp_latency_GFS_table.R)/sqrt(numel(group_disapp_latency_GFS_table.R)); std(group_disapp_latency_GFS_table.L)/sqrt(numel(group_disapp_latency_GFS_table.L)); std(group_disapp_latency_GFS_table.H)/sqrt(numel(group_disapp_latency_GFS_table.H))];
groupse_disapp_latency_zero_surr = [std(group_disapp_latency_zero_surr_table.R)/sqrt(numel(group_disapp_latency_zero_surr_table.R)); std(group_disapp_latency_zero_surr_table.L)/sqrt(numel(group_disapp_latency_zero_surr_table.L)); std(group_disapp_latency_zero_surr_table.H)/sqrt(numel(group_disapp_latency_zero_surr_table.H))];

summary_groupavg_react_time_table = table(RunType, groupavg_react_time); %%%%%%
summary_groupavg_disapp_latency_GFS_table = table(RunType, groupavg_disapp_latency_GFS); %%%%%%
summary_groupavg_disapp_latency_zero_surr_table = table(RunType, groupavg_disapp_latency_zero_surr); %%%%%%

summary_groupse_react_time_table = table(RunType, groupse_react_time); %%%%%%
summary_groupse_disapp_latency_GFS_table = table(RunType, groupse_disapp_latency_GFS); %%%%%%
summary_groupse_disapp_latency_zero_surr_table = table(RunType, groupse_disapp_latency_zero_surr); %%%%%%

%%% PERCENT CHANGE IN DISAPPEARANCE PROBABILITIES %%%
perc_change_L = ((group_gfs_1250_disapp_table{:, 3}-group_gfs_1250_disapp_table{:, 2})./group_gfs_1250_disapp_table{:, 2})*100;
perc_change_H = ((group_gfs_1250_disapp_table{:, 4}-group_gfs_1250_disapp_table{:, 2})./group_gfs_1250_disapp_table{:, 2})*100;
perc_change_HfromL = ((group_gfs_1250_disapp_table{:, 4}-group_gfs_1250_disapp_table{:, 3})./group_gfs_1250_disapp_table{:, 3})*100;
group_perc_change_table = table(subjects, perc_change_L, perc_change_H, perc_change_HfromL); %%%%%%

perc_change_avg_L = mean(perc_change_L);
perc_change_avg_H = mean(perc_change_H);
perc_change_avg_HfromL = mean(perc_change_HfromL);
summary_groupavg_perc_change_table = table(perc_change_avg_L, perc_change_avg_H, perc_change_avg_HfromL); %%%%%%

perc_change_SE_L = std(perc_change_L)/sqrt(numel(perc_change_L));
perc_change_SE_H = std(perc_change_H)/sqrt(numel(perc_change_H));
perc_change_SE_HfromL = std(perc_change_HfromL)/sqrt(numel(perc_change_HfromL));
summary_groupse_perc_change_table = table(perc_change_SE_L, perc_change_SE_H, perc_change_SE_HfromL); %%%%%%

%%% NORMALISED DISAPPEARANCE PROBABILITIES %%%
normed_disapp_prob_L = (group_gfs_1250_disapp_table{:, 3}-group_gfs_1250_disapp_table{:, 2})./(group_gfs_1250_disapp_table{:, 3}+group_gfs_1250_disapp_table{:, 2});
normed_disapp_prob_H = (group_gfs_1250_disapp_table{:, 4}-group_gfs_1250_disapp_table{:, 2})./(group_gfs_1250_disapp_table{:, 4}+group_gfs_1250_disapp_table{:, 2});
group_normed_disapp_prob_table = table(subjects, normed_disapp_prob_L, normed_disapp_prob_H); %%%%%%

groupavg_normed_disapp_prob_L = mean(normed_disapp_prob_L);
groupavg_normed_disapp_prob_H = mean(normed_disapp_prob_H);
summary_groupavg_normed_disapp_prob_table = table(groupavg_normed_disapp_prob_L, groupavg_normed_disapp_prob_H); %%%%%%

groupse_normed_disapp_prob_L = std(normed_disapp_prob_L)/sqrt(numel(normed_disapp_prob_L));
groupse_normed_disapp_prob_H = std(normed_disapp_prob_H)/sqrt(numel(normed_disapp_prob_H));
summary_groupse_normed_disapp_prob_table = table(groupse_normed_disapp_prob_L, groupse_normed_disapp_prob_H); %%%%%%


group_name = []; % filename for saving data (GFS_C_group_Xsubjs_000X-000Y_behavioural_summary.mat)

save(group_name, 'subjects', 'group_gfs_1250_disapp_table', 'group_catch_disapp_table', 'group_zero_surr_disapp_table', 'summary_groupavg_disapp_prob_table', 'summary_group_disapp_se_table', 'group_gfs_1250_reapp_table', 'group_catch_reapp_table', 'group_zero_surr_reapp_table', 'summary_groupavg_reapp_prob_table', 'summary_group_reapp_se_table', 'group_react_time_table', 'group_disapp_latency_GFS_table', 'group_disapp_latency_zero_surr_table', 'summary_groupavg_react_time_table', 'summary_groupse_react_time_table', 'summary_groupavg_disapp_latency_GFS_table', 'summary_groupse_disapp_latency_GFS_table', 'summary_groupavg_disapp_latency_zero_surr_table', 'summary_groupse_disapp_latency_zero_surr_table', 'group_perc_change_table', 'summary_groupavg_perc_change_table', 'summary_groupse_perc_change_table', 'group_normed_disapp_prob_table', 'summary_groupavg_normed_disapp_prob_table', 'summary_groupse_normed_disapp_prob_table', '-v7.3');

