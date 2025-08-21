function display_cycle_clock(params)
% Display clock for cycling for MAIN_GFS_Cycling.m

% Aishwarya (Ash) Bhonsle
% 22 July 2021


%%
fprintf('\n\n\n\n\n\n Cycling warm up \n\n\n\n\n\n');

sec_deg = 0:6:354;

f = fliplr(0:1:15);
h = fliplr(16:1:59);

sec_ord = cat(2, f, h);
sec_mat = cat(1, sec_ord, sec_deg);

secondlen = 300;

Screen('TextSize', params.window, 40);
DrawFormattedText(params.window,'Please pedal at a rate of 1 lap per second.',50,70, params.textcolor);

Screen('FrameOval', params.window, params.white, [params.centrecoords(1)-400, params.centrecoords(2)-400, params.centrecoords(1)+400, params.centrecoords(2)+400], 3, 3);

cyclestart = Screen('Flip', params.window);

while GetSecs - cyclestart <= params.cycledur  
    time = now;
    second = str2double(datestr(time, 'SS'));

    sec_psi = sec_mat(2, find(sec_mat(1,:) == second));        

    sec_x = secondlen * cosd(sec_psi);
    sec_y = secondlen * sind(sec_psi);

    DrawFormattedText(params.window,'Please pedal at a rate of 1 lap per second.',50,70, params.textcolor);

    % Draw clock frame
    Screen('FrameOval', params.window, params.white, [params.centrecoords(1)-400, params.centrecoords(2)-400, params.centrecoords(1)+400, params.centrecoords(2)+400], 3, 3);

    Screen('DrawLine', params.window, params.white, params.centrecoords(1), params.centrecoords(2), params.centrecoords(1) + sec_x, params.centrecoords(2) - sec_y, 5); % Seconds hand

    Screen('Flip', params.window);
end;   

end