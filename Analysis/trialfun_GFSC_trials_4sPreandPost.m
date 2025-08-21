function [trl, event] = trialfun_GFSC_trials_4sPreandPost(cfg)

hdr   = ft_read_header(cfg.dataset);
event = ft_read_event(cfg.dataset);

% all triggers
triggers = find(strcmp({'Stimulus'}, {event.type}));

sample  = [event(triggers).sample]';
eventnames = cell(length(triggers),1);
eventnames(:,1) = {event(triggers).value};

trl = [];

start_trig = find(strcmp(eventnames, 'S  2'));
end_trig = find(strcmp(eventnames, 'S  3'));

if length(start_trig) == length(end_trig)
    for trig_ind = 1:length(start_trig)
        trlbegin = sample(start_trig(trig_ind))-2*hdr.Fs; % start 2 second before target onset
        trlend = sample(end_trig(trig_ind))+4*hdr.Fs; % end 4 seconds after RDM onset
        curvalue = 0;

        newtrl = [trlbegin trlend 0 curvalue];
        trl = [trl; newtrl];
    end; 
else
% % % %     for trig_ind = 1:length(end_trig)
% % % %         if end_trig(trig_ind) ~= start_trig(trig_ind)+1
% % % %            start_trig(trig_ind) = [];
% % % %         end;
% % % %     end;

    start_trig = end_trig-1; % this ensures only start triggers that are followed by an end trigger are considered (i.e. no triggers following which the trial was restarted are considered)
        
    for trig_ind = 1:length(start_trig)
        trlbegin = sample(start_trig(trig_ind))-2*hdr.Fs; % start 2 second before target onset
        trlend = sample(end_trig(trig_ind))+4*hdr.Fs; % end 4 seconds after RDM onset
        curvalue = 0;

        newtrl = [trlbegin trlend 0 curvalue];
        trl = [trl; newtrl];   
    end; 
end;

end
