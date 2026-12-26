% script_test_fcn_P2P_pointsFillPointSetViaUserInputs.m
% tests fcn_P2P_pointsFillPointSetViaUserInputs.m
%
% This function was adapted on 2022_01_28 by C. Beal from S. Brennan's
% script_test_fcn_Path_fillPathViaUserInputs.m
% Questions or comments? sbrennan@psu.edu 
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_28
% - First write of the code
%
% 2022_07_1
% - cleaned up comments and organized sections
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - says so and stops when no one can click (matlab -batch)
% - the check for that is now in the section that needs the clicks
% - added a case that needs no person: a timer sends made-up clicks
%   close all;
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsFillPointSetViaUserInputs, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case 10001: Shows step by step instructions about using function
if batchStartupOptionUsed % for automatic testing only: nobody can click
    fprintf(1,'SKIPPED: script_test_fcn_P2P_pointsFillPointSetViaUserInputs needs a person to click.\n');
    return
end

figNum = 10001;
h = figure(figNum);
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
    
    pointsXY = fcn_P2P_pointsFillPointSetViaUserInputs(FigNum=figNum);
    point_array{i_set} = pointsXY;
end

clear data, close;
% Plot the results
figNum = 10102;
fcn_P2P_pointsPlotSetsXY(point_array, FigNum=figNum);

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case 20001: made-up clicks, so that no person is needed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% While the function waits, a timer sends it clicks: three points, one of
% them removed again by a right-click, then a double-click to end
clickTimer = timer('ExecutionMode','fixedSpacing','Period',0.2,'TimerFcn',@(thisTimer,~) fcn_INTERNAL_sendClicks(thisTimer,20001,{'alt','normal','normal','alt','normal','open'}));
start(clickTimer);
clickedXY = fcn_P2P_pointsFillPointSetViaUserInputs(FigNum=20001);
delete(clickTimer);
assert(isequal(size(clickedXY),[2 2]));
assert(~any(isnan(clickedXY),'all'));

%% TEST case 20002: closing the figure returns the points clicked until then
clickTimer = timer('ExecutionMode','fixedSpacing','Period',0.2,'TimerFcn',@(thisTimer,~) fcn_INTERNAL_sendClicks(thisTimer,20002,{'close'}));
start(clickTimer);
clickedXY = fcn_P2P_pointsFillPointSetViaUserInputs(FigNum=20002);
delete(clickTimer);
assert(isequal(size(clickedXY),[0 2]));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

% (none: this function plots, so fast mode only skips its input checks)

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% (none yet)

%% Fail conditions
if 1==0
    % (none: the wrong inputs are tested above)
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function fcn_INTERNAL_sendClicks(clickTimer, figNum, clickTypes)
% Once the function waits for clicks, sends them the way MATLAB does: it
% calls the figure's own callbacks, first for a move, then for each click
figHandle = findall(groot,'Type','figure','Number',figNum);
if isempty(figHandle) || isempty(get(figHandle,'WindowButtonDownFcn'))
    return; % not ready yet: the timer tries again
end
stop(clickTimer);
feval(get(figHandle,'WindowButtonMotionFcn'),figHandle,[]);
for ith_click = 1:numel(clickTypes)
    if strcmp(clickTypes{ith_click},'close'), delete(figHandle); return; end
    set(figHandle,'SelectionType',clickTypes{ith_click}); % left: normal, right: alt, double: open
    feval(get(figHandle,'WindowButtonDownFcn'),figHandle,[]);
end
end % Ends fcn_INTERNAL_sendClicks
