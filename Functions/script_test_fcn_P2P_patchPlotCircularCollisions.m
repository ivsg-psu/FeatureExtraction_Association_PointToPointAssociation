% script_test_fcn_P2P_patchPlotCircularCollisions.m
% tests fcn_P2P_patchPlotCircularCollisions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchPlotCircularCollisions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B022
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchPlotCircularCollisions, and brought to the form of the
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

%% DEMO case 10001: a left turn into two squares
figNum = 10001;

vehicleState = [20; 0; pi/2; 0; 10; 20]; % x (m), y (m), course (rad), body slip (rad), speed (m/s), radius (m, + is a left turn)
vehicle.df = 3.5;                        % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;                        % distance from the CG to the rear bumper (m)
vehicle.w  = 2;                          % body width (m)
timeHorizon = 3;                         % the time the path is drawn for (s)
twoSquares = fcn_P2P_patchFillSquareAtPoint([0 20; -20 0], [0; 0]); % both on the circle

[collFlags, ~, collAngle, collLoc] = fcn_P2P_patchCheckCollisions(vehicleState, vehicle, twoSquares);

fcn_P2P_patchPlotCircularCollisions(vehicleState, vehicle, twoSquares, collAngle, collLoc, FigNum=figNum)

assert(isequal(collFlags(:),[1;1]));
% The vehicle is drawn at each collision, so each collision point is on the
% edge of one of the two outlines
assert(fcn_INTERNAL_countOutlines(figNum)==2);
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc(1,:))<1e-6);
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc(2,:))<1e-6);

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

%% TEST case 20001: a right turn, with some body slip
figNum = 20001;
vehicleState = [-20; 0; pi/2; 5*pi/180; 10; -20];
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
timeHorizon = 3;
oneSquare = fcn_P2P_patchFillSquareAtPoint([0 20], 0);
[collFlags, ~, collAngle, collLoc] = fcn_P2P_patchCheckCollisions(vehicleState, vehicle, oneSquare);
fcn_P2P_patchPlotCircularCollisions(vehicleState, vehicle, oneSquare, collAngle, collLoc, FigNum=figNum)
assert(isequal(collFlags,1));
assert(fcn_INTERNAL_distanceToOutlines(figNum, collLoc)<1e-6);

%% TEST case 20002: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchPlotCircularCollisions([1; 2], struct('df',3.5,'dr',1.8,'w',2), struct, 0, [0 0]), 'P2P:patchPlotCircularCollisions:badState'
    @() fcn_P2P_patchPlotCircularCollisions([20;0;pi/2;0;10;20], struct('df',3.5), struct, 0, [0 0]), 'P2P:patchPlotCircularCollisions:badVehicle'
    @() fcn_P2P_patchPlotCircularCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), struct('pointsX',1), [1 2], [0 0]), 'P2P:patchPlotCircularCollisions:badCollisions'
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
fcn_P2P_patchPlotCircularCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20],0), pi/2, [0 18], FigNum=-1);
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

%% BUG B007: patches given as a column
% Only the first object's collision was drawn, with no error message
figNum = 90001;
vehicleState = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
timeHorizon = 3;
twoSquares = fcn_P2P_patchFillSquareAtPoint([0 20; -20 0], [0; 0]);
[~, ~, collAngle, collLoc] = fcn_P2P_patchCheckCollisions(vehicleState, vehicle, twoSquares(:));
fcn_P2P_patchPlotCircularCollisions(vehicleState, vehicle, twoSquares(:), collAngle, collLoc, FigNum=figNum)
assert(fcn_INTERNAL_countOutlines(figNum)==2);

%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_P2P_patchFillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
[~,~,collAngle,collLoc] = fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20],vehicle,onePatch); fcn_P2P_patchPlotCircularCollisions([20;0;pi/2;0;10;20],vehicle,onePatch,collAngle,collLoc, FigNum=[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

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

function outlines = fcn_INTERNAL_getOutlines(figNum)
% The blue outlines of the vehicle in a figure
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
outlines = findall(fh,'Type','line','LineStyle','-','Color',[0 0 1]);
end % Ends fcn_INTERNAL_getOutlines

function numOutlines = fcn_INTERNAL_countOutlines(figNum)
numOutlines = numel(fcn_INTERNAL_getOutlines(figNum));
end % Ends fcn_INTERNAL_countOutlines

function smallestDistance = fcn_INTERNAL_distanceToOutlines(figNum, pointXY)
% How far a point is from the nearest edge of any outline
outlines = fcn_INTERNAL_getOutlines(figNum);
smallestDistance = inf;
for ith_outline = 1:numel(outlines)
    cornersXY = [outlines(ith_outline).XData(:) outlines(ith_outline).YData(:)];
    for ith_edge = 1:size(cornersXY,1)-1
        edgeStart = cornersXY(ith_edge,:);
        edgeVector = cornersXY(ith_edge+1,:) - edgeStart;
        fraction = min(max(dot(pointXY-edgeStart,edgeVector)/dot(edgeVector,edgeVector),0),1);
        smallestDistance = min(smallestDistance, norm(pointXY - edgeStart - fraction*edgeVector));
    end
end
end % Ends fcn_INTERNAL_distanceToOutlines
