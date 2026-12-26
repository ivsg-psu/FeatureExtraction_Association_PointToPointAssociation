% script_test_fcn_P2P_patchPlotStraightCollisions.m
% tests fcn_P2P_patchPlotStraightCollisions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchPlotStraightCollisions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B022
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchPlotStraightCollisions, and brought to the form of the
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

%% DEMO case 10001: a vehicle that hits one square and misses another
figNum = 10001;

vehicleState = [0; 0; 0; 10];   % x (m), y (m), heading (rad), speed (m/s)
vehicle.df = 3.5;               % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;               % distance from the CG to the rear bumper (m)
vehicle.w  = 2;                 % body width (m)
twoSquares = fcn_P2P_patchFillSquareAtPoint([20 0; 30 8], [0; 0]); % 4 m squares

[collFlags, collTime, collLoc, clearance, bodyCollLoc] = ...
    fcn_P2P_patchCheckStraightCollisions(vehicleState, vehicle, twoSquares);

fcn_P2P_patchPlotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, vehicleState(3), FigNum=figNum)

% The first square's near side is at x = 18, so the front bumper gets there
% after (18 - 3.5)/10 s. The second is 6 - 1 = 5 m to the side.
assert(isequal(collFlags(:),[1;0]));
assert(abs(collTime(1)-1.45)<1e-9);
assert(abs(clearance(2)-5)<1e-9);
% The vehicle is drawn where it is at that moment: x from 12.7 to 18
assert(fcn_INTERNAL_hasBox(figNum, [12.7 18 -1 1]));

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

%% TEST case 20001: at a miss, the vehicle is drawn on its own path
figNum = 20001;
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
twoSquares = fcn_P2P_patchFillSquareAtPoint([20 0; 30 8], [0; 0]);
[collFlags, ~, collLoc, clearance, bodyCollLoc] = ...
    fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, twoSquares);
fcn_P2P_patchPlotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle, 0, FigNum=figNum)
% Its front is level with the closest corner of the second square, x = 28
% or x = 32, and it stays between y = -1 and y = 1
assert(fcn_INTERNAL_hasBox(figNum, [28-5.3 28 -1 1]) || fcn_INTERNAL_hasBox(figNum, [32-5.3 32 -1 1]));

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchPlotStraightCollisions([1; 0], [0 0], 0, [0 0], struct('df',3.5,'dr',1.8,'w',2), 0), 'P2P:patchPlotStraightCollisions:badCollisions'
    @() fcn_P2P_patchPlotStraightCollisions(1, [0 0], 0, [0 0], struct('df',3.5), 0), 'P2P:patchPlotStraightCollisions:badVehicle'
    @() fcn_P2P_patchPlotStraightCollisions(1, [0 0], 0, [0 0], struct('df',3.5,'dr',1.8,'w',2), [1 2]), 'P2P:patchPlotStraightCollisions:badHeading'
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
fcn_P2P_patchPlotStraightCollisions(1, [18 0], 0, [3.5 0], struct('df',3.5,'dr',1.8,'w',2), 0, FigNum=-1);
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

%% BUG B006: flags given as a column, as the header says
% This stopped with an index error when there was more than one object
figNum = 90001;
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
twoSquares = fcn_P2P_patchFillSquareAtPoint([20 0; 30 8], [0; 0]);
[collFlags, ~, collLoc, clearance, bodyCollLoc] = ...
    fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, twoSquares);
fcn_P2P_patchPlotStraightCollisions(collFlags(:), collLoc, clearance(:), bodyCollLoc, vehicle, 0, FigNum=figNum)
assert(fcn_INTERNAL_hasBox(figNum, [12.7 18 -1 1]));

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_P2P_patchFillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
[collFlags,~,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions([0;0;0;10],vehicle,onePatch); fcn_P2P_patchPlotStraightCollisions(collFlags,collLoc,clearance,bodyCollLoc,vehicle,0, FigNum=[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: no heading
    fcn_P2P_patchPlotStraightCollisions(collFlags, collLoc, clearance, bodyCollLoc, vehicle)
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

function isThere = fcn_INTERNAL_hasBox(figNum, expectedLimits)
% True if a blue outline in the figure has these limits: [xMin xMax yMin yMax]
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
allLines = findall(fh,'Type','line','LineStyle','-','Color',[0 0 1]);
isThere = false;
for ith_line = 1:numel(allLines)
    lineX = allLines(ith_line).XData;
    lineY = allLines(ith_line).YData;
    if max(abs([min(lineX) max(lineX) min(lineY) max(lineY)] - expectedLimits))<1e-6
        isThere = true;
    end
end
end % Ends fcn_INTERNAL_hasBox
