%% CONCATENATING
% Concatenate all files for a given condition for each subject

clear all
close all
clc

% Fieldtrip path
addpath('');
ft_defaults; 

% Analysis scripts and functions path
addpath('');

% Data path for folder containing raw EEG files
cd_path = '';
cd(cd_path);

% Save path
wheretosave = '';

% Subjects you want to analyse - '000X'; '000Y' etc.
subjects = []; 

% Rest (R), Low resistance cycling (L), High resistance cycling (H) runs 
runtypes = ['R','L','H'];

% https://www.fieldtriptoolbox.org/faq/append_files/

%%
for sub_idx = 1:size(subjects, 1) % subjects **************
    for run_idx = 1:length(runtypes) % run type **************
        datafilenames = ['*S' subjects(sub_idx, :) '*T' runtypes(run_idx)];
        
        alldatafiles = dir([datafilenames '*.eeg']); % load all .eeg files corresponding to current subject and run type 
        allhdrfiles = dir([datafilenames '*.vhdr']); % load all .vhdr files corresponding to current subject and run type
        
        if strcmp(runtypes(run_idx), 'R')
            hdr1 = ft_read_header(allhdrfiles(1).name);
            dat1 = ft_read_data(alldatafiles(1).name);
            evt1 = ft_read_event(alldatafiles(1).name);

            hdr2 = ft_read_header(allhdrfiles(2).name);
            dat2 = ft_read_data(alldatafiles(2).name);
            evt2 = ft_read_event(alldatafiles(2).name);
            
            hdr3 = ft_read_header(allhdrfiles(3).name);
            dat3 = ft_read_data(alldatafiles(3).name);
            evt3 = ft_read_event(alldatafiles(3).name);          
            
            hdr = hdr1;  % the headers are assumed to be the same wrt samping rate and channel names  
            
            dat = cat(2, dat1, dat2, dat3);  % concatenate the data along the 2nd dimension
            
            % shift the sample of the events or triggers in the second block
            for i=1:length(evt2)
              evt2(i).sample = evt2(i).sample + evt1(end).sample;
            end;
            
            for i=1:length(evt3)
              evt3(i).sample = evt3(i).sample + evt2(end).sample;
            end;
            
            evt = cat(2, evt1, evt2, evt3); % concatenate the events
            
        else
            hdr1 = ft_read_header(allhdrfiles(1).name);
            dat1 = ft_read_data(alldatafiles(1).name);
            evt1 = ft_read_event(alldatafiles(1).name);

            hdr2 = ft_read_header(allhdrfiles(2).name);
            dat2 = ft_read_data(alldatafiles(2).name);
            evt2 = ft_read_event(alldatafiles(2).name);
            
            hdr = hdr1;  % the headers are assumed to be the same wrt samping rate and channel names  
            
            dat = cat(2, dat1, dat2);  % concatenate the data along the 2nd dimension
            
            % shift the sample of the events or triggers in the second block
            for i=1:length(evt2)
              evt2(i).sample = evt2(i).sample + evt1(end).sample;
            end;
            
            evt = cat(2, evt1, evt2); % concatenate the events
            
        end;
        
        new_name = [alldatafiles(1).name(1:15) alldatafiles(1).name(19:20) '.vhdr'];
        ft_write_data([wheretosave new_name], dat, 'header', hdr, 'event', evt);
    end;
end;

% Concatenate behavioural data
% % cd ''
% % 
% % for sub_idx = 1:size(subjects, 1) % subjects **************
% %     sub_idx
% %     for run_idx = 1:length(runtypes) % run type **************
% %         datafilenames = ['*Subj' subjects(sub_idx, :) '*Type' runtypes(run_idx)];
% %         
% %         allmatfiles = dir([datafilenames '*.mat']); % load all .mat files corresponding to current subject and run type
% %         
% %         if strcmp(runtypes(run_idx), 'R')
% %             matfile1 = load(allmatfiles(1).name);
% %             matfile2 = load(allmatfiles(2).name);
% %             matfile3 = load(allmatfiles(3).name);
% %             
% %             table1 = matfile1.run_summary_table;
% %             table2 = matfile2.run_summary_table;
% %             table3 = matfile3.run_summary_table;
% %             
% %             grand_run_summary_table = cat(1, table1, table2, table3);
% %         else
% %             matfile1 = load(allmatfiles(1).name);
% %             matfile2 = load(allmatfiles(2).name);
% %             
% %             table1 = matfile1.run_summary_table;
% %             table2 = matfile2.run_summary_table;
% %             
% %             grand_run_summary_table = cat(1, table1, table2);
% %         end;
% %         
% %         new_mat_name = [allmatfiles(1).name(1:7) allmatfiles(1).name(11:16) allmatfiles(1).name(19:20) allmatfiles(1).name(26) allmatfiles(1).name(30:36) '.mat'];
% %         save([wheretosave new_mat_name], 'grand_run_summary_table', '-v7.3');
% %     end;   
% % end;