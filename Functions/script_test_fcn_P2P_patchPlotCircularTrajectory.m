% script_test_fcn_P2P_patchPlotCircularTrajectory.m
% tests fcn_P2P_patchPlotCircularTrajectory.m
%
% This script was written on 2026_12_24 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchPlotCircularTrajectory
%   % * First write of the script, after the function was found not to run
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchPlotCircularTrajectory
%   % * Each section can be run on its own
%   % * Added case B022
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchPlotCircularTrajectory, and brought to the form of the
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

%% DEMO case 10001: a left turn (positive radius)
figNum = 10001;

vehicleState = [10; -5; pi/2; 5*pi/180; 20; 20]; % x (m), y (m), course (rad), body slip (rad), speed (m/s), radius (m, + is a left turn)
vehicle.df = 3.5;    % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;    % distance from the CG to the rear bumper (m)
vehicle.w  = 2.3;    % body width (m)
timeHorizon = 2;     % how long to draw the path (s)

fcn_P2P_patchPlotCircularTrajectory(timeHorizon, vehicleState, vehicle, FigNum=figNum)
title('DEMO 10001: a left turn');

[pathX, pathY] = fcn_INTERNAL_getPlottedPath(figNum);
% One point every 0.01 s, starting at the vehicle's position
assert(numel(pathX)==201);
assert(max(abs([pathX(1) pathY(1)] - [10 -5]))<1e-9);
% A left turn of radius 20 from (10,-5), heading up, circles around (-10,-5)
assert(all(abs(hypot(pathX+10, pathY+5) - 20)<1e-9));
assert(pathY(2)>pathY(1));

%% DEMO case 10002: a right turn (negative radius)
figNum = 10002;

vehicleState = [10; -5; pi/2; 5*pi/180; 20; -10]; % radius is negative: a right turn
vehicle.df = 3.5;    % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;    % distance from the CG to the rear bumper (m)
vehicle.w  = 2.3;    % body width (m)
timeHorizon = 1;     % how long to draw the path (s)

fcn_P2P_patchPlotCircularTrajectory(timeHorizon, vehicleState, vehicle, FigNum=figNum)
title('DEMO 10002: a right turn');

[pathX, pathY] = fcn_INTERNAL_getPlottedPath(figNum);
assert(numel(pathX)==101);
assert(max(abs([pathX(1) pathY(1)] - [10 -5]))<1e-9);
% A right turn of radius 10 from (10,-5), heading up, circles around (20,-5)
assert(all(abs(hypot(pathX-20, pathY+5) - 10)<1e-9));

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

%% TEST case 20001: no figure number opens one new figure
timeHorizon = 1;
vehicleState = [10; -5; pi/2; 5*pi/180; 20; -10];
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_P2P_patchPlotCircularTrajectory(timeHorizon, vehicleState, vehicle)
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchPlotCircularTrajectory(-1, [20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2)), 'P2P:patchPlotCircularTrajectory:badTime'
    @() fcn_P2P_patchPlotCircularTrajectory(1, [1; 2], struct('df',3.5,'dr',1.8,'w',2)), 'P2P:patchPlotCircularTrajectory:badState'
    @() fcn_P2P_patchPlotCircularTrajectory(1, [20;0;pi/2;0;10;20], struct('df',3.5)), 'P2P:patchPlotCircularTrajectory:badVehicle'
    };
for ith_case = 1:size(badCases,1)
    errorID = '';
    try
        badCases{ith_case,1}();
    catch caughtError
        errorID = caughtError.identifier;
    end
    assert(strcmp(errorID,badCases{ith_case,2}));
end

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

%% FAST case 80001: fast mode still plots, in a new figure
% Plotting is what this function is for, so fast mode only skips the checks
figuresBefore = findall(groot,'Type','figure');
fcn_P2P_patchPlotCircularTrajectory(1, [20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), FigNum=-1);
newFigure = setdiff(findall(groot,'Type','figure'),figuresBefore);
assert(isscalar(newFigure));
assert(~isempty([findall(newFigure,'Type','line'); findall(newFigure,'Type','patch')]));
close(newFigure);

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

%% BUG B001: the file's first word was "xfunction", so no call could run
% DEMO 10001 and 10002 fail if this comes back.

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_P2P_patchFillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_P2P_patchPlotCircularTrajectory(1,[20;0;pi/2;0;10;20],vehicle, FigNum=[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: too few inputs
    fcn_P2P_patchPlotCircularTrajectory(timeHorizon, vehicleState)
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

function [pathX, pathY] = fcn_INTERNAL_getPlottedPath(figNum)
% Finds the figure by its number, then the black dash-dot line in it, which
% is the path of the vehicle's CG
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
pathLine = findall(fh,'Type','line','LineStyle','-.','Color',[0 0 0]);
assert(isscalar(pathLine));
pathX = pathLine.XData;
pathY = pathLine.YData;
end % Ends fcn_INTERNAL_getPlottedPath
