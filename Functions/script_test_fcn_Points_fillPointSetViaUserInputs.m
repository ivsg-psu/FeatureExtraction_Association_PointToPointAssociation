% script_test_fcn_Points_fillPointSetViaUserInputs
% This is a script to exercise the function:
% fcn_Path_fillPointSetViaUserInputs.m
% This function was adapted on 2022_01_28 by C. Beal from S. Brennan's
% script_test_fcn_Path_fillPathViaUserInputs.m
% Questions or comments? sbrennan@psu.edu 

%% Revisions History
% 2022_01_28
% -- First write of the code
% 2022_07_1
% -- cleaned up comments and organized sections
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% -- says so and stops when no one can click (matlab -batch)
% - the check for that is now in the section that needs the clicks
% - added a case that needs no person: a timer sends made-up clicks

close all;
%% BASIC example
% Shows step by step instructions about using function

if batchStartupOptionUsed % for automatic testing only: nobody can click
    fprintf(1,'SKIPPED: script_test_fcn_Points_fillPointSetViaUserInputs needs a person to click.\n');
    return
end

fig_num = 1;
h = figure(fig_num);
hold on;

num_iterations = input('How many point sets do you want to create? [Hit enter for default of 3]:','s');
if isempty(num_iterations)
    num_iterations = 3;
else
    num_iterations = str2double(num_iterations);
end
fprintf(1,'\n Filling in %.0d point sets.\n',num_iterations);
fprintf(1,'Instructions: \n');
fprintf(1,'Left click on the plot to create points. \n');
fprintf(1,'Right click on the plot to remove points \n');
fprintf(1,'Double click on the plot to end the set creation. \n');
fprintf(1,'When the last set is completed, another plot will be created to show results. \n');

    
% Initialize the paths_array
clear point_array
point_array{num_iterations} = [0 0];
for i_set = 1:num_iterations
    
    % Set the title header
    UserData.title_header = sprintf('Set %.0d of %.0d',i_set,num_iterations);
    
    % Save the results
    set(gcf,'UserData',UserData);
    
    pointsXY = fcn_Points_fillPointSetViaUserInputs(fig_num);
    point_array{i_set} = pointsXY;
end

clear data, close;
% Plot the results
fig_num = 13;
fcn_Points_plotSetsXY(point_array,fig_num);

%% TEST: made-up clicks, so that no person is needed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% While the function waits, a timer sends it clicks: three points, one of
% them removed again by a right-click, then a double-click to end
fh = figure(20001);
axes(fh);
clickTimer = timer('StartDelay',1,'TimerFcn',@(~,~) fcn_INTERNAL_sendClicks(fh,{'normal','normal','alt','normal','open'}));
start(clickTimer);
clickedXY = fcn_Points_fillPointSetViaUserInputs(20001);
delete(clickTimer);
assert(isequal(size(clickedXY),[2 2]));
assert(~any(isnan(clickedXY),'all'));

%% Functions follow
function fcn_INTERNAL_sendClicks(fh, clickTypes)
% Calls the function the way MATLAB does when the mouse moves, then clicks
set(groot,'CurrentFigure',fh);
fcn_Points_fillPointSetViaUserInputs(fh,struct('EventName','WindowMouseMotion','Source',fh));
for ith_click = 1:numel(clickTypes)
    set(fh,'SelectionType',clickTypes{ith_click}); % left: normal, right: alt, double: open
    fcn_Points_fillPointSetViaUserInputs(fh,struct('EventName','WindowMousePress','Source',fh));
end
end % Ends fcn_INTERNAL_sendClicks
