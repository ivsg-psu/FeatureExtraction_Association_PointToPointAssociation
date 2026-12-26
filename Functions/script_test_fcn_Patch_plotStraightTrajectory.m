% script_test_fcn_Patch_plotStraightTrajectory.m
% This is a script to exercise the function:
% fcn_Patch_plotStraightTrajectory.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_plotStraightTrajectory
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B022

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: a vehicle driving along the X axis
figNum = 10001;

timeHorizon = 2;                % how long to draw the path (s)
vehicleState = [5; 3; 0; 10];   % x (m), y (m), heading (rad), speed (m/s)
vehicle.df = 3.5;               % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;               % distance from the CG to the rear bumper (m)
vehicle.w  = 2;                 % body width (m)

fcn_Patch_plotStraightTrajectory(timeHorizon, vehicleState, vehicle, figNum)

% The CG goes from (5,3) to (25,3): 10 m/s for 2 s
assert(fcn_INTERNAL_hasEnds(figNum, '-.', [5 3], [25 3]));
% The two sides are 1 m to the left and right, and start at the rear bumper
assert(fcn_INTERNAL_hasEnds(figNum, '-', [3.2 4], [23.2 4]));
assert(fcn_INTERNAL_hasEnds(figNum, '-', [3.2 2], [23.2 2]));

%% TEST cases: figures start with 2

%% TEST 20001: a vehicle driving along the Y axis
figNum = 20001;
vehicle = struct('df',3.5,'dr',1.8,'w',2); % CG to front bumper, CG to rear bumper, width (m)
fcn_Patch_plotStraightTrajectory(1, [0; 0; pi/2; 10], vehicle, figNum)
assert(fcn_INTERNAL_hasEnds(figNum, '-.', [0 0], [0 10]));
assert(fcn_INTERNAL_hasEnds(figNum, '-', [-1 -1.8], [-1 8.2]));
assert(fcn_INTERNAL_hasEnds(figNum, '-', [1 -1.8], [1 8.2]));

%% FAST cases: figures start with 8
% None: this function only plots, so it has no fast mode.

%% BUG cases
% (none)


%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_Patch_plotStraightTrajectory(1,[0;0;0;10],vehicle,[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: no vehicle
    fcn_Patch_plotStraightTrajectory(timeHorizon, vehicleState)
end

%% Functions follow
function isThere = fcn_INTERNAL_hasEnds(figNum, lineStyle, startXY, endXY)
% True if the figure holds a line of this style from the start to the end
fh = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(fh));
allLines = findall(fh,'Type','line','LineStyle',lineStyle);
isThere = false;
for ith_line = 1:numel(allLines)
    lineX = allLines(ith_line).XData;
    lineY = allLines(ith_line).YData;
    if max(abs([lineX(1) lineY(1) lineX(end) lineY(end)] - [startXY endXY]))<1e-6
        isThere = true;
    end
end
end % Ends fcn_INTERNAL_hasEnds
