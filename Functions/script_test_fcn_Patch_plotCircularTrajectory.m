% script_test_fcn_Patch_plotCircularTrajectory.m
% This is a script to exercise the function:
% fcn_Patch_plotCircularTrajectory.m
%
% This script was written on 2026_12_24 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_plotCircularTrajectory
%   % * First write of the script, after the function was found not to run
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_plotCircularTrajectory
%   % * Each section can be run on its own
%   % * Added case B022

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: a left turn (positive radius)
figNum = 10001;

vehicleState = [10; -5; pi/2; 5*pi/180; 20; 20]; % x (m), y (m), course (rad), body slip (rad), speed (m/s), radius (m, + is a left turn)
vehicle.df = 3.5;    % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;    % distance from the CG to the rear bumper (m)
vehicle.w  = 2.3;    % body width (m)
timeHorizon = 2;     % how long to draw the path (s)

fcn_Patch_plotCircularTrajectory(timeHorizon, vehicleState, vehicle, figNum)
title('DEMO 10001: a left turn');

[pathX, pathY] = fcn_INTERNAL_getPlottedPath(figNum);
% One point every 0.01 s, starting at the vehicle's position
assert(numel(pathX)==201);
assert(max(abs([pathX(1) pathY(1)] - [10 -5]))<1e-9);
% A left turn of radius 20 from (10,-5), heading up, circles around (-10,-5)
assert(all(abs(hypot(pathX+10, pathY+5) - 20)<1e-9));
assert(pathY(2)>pathY(1));

%% DEMO 10002: a right turn (negative radius)
figNum = 10002;

vehicleState = [10; -5; pi/2; 5*pi/180; 20; -10]; % radius is negative: a right turn
vehicle.df = 3.5;    % distance from the CG to the front bumper (m)
vehicle.dr = 1.8;    % distance from the CG to the rear bumper (m)
vehicle.w  = 2.3;    % body width (m)
timeHorizon = 1;     % how long to draw the path (s)

fcn_Patch_plotCircularTrajectory(timeHorizon, vehicleState, vehicle, figNum)
title('DEMO 10002: a right turn');

[pathX, pathY] = fcn_INTERNAL_getPlottedPath(figNum);
assert(numel(pathX)==101);
assert(max(abs([pathX(1) pathY(1)] - [10 -5]))<1e-9);
% A right turn of radius 10 from (10,-5), heading up, circles around (20,-5)
assert(all(abs(hypot(pathX-20, pathY+5) - 10)<1e-9));

%% TEST cases: figures start with 2

%% TEST 20001: no figure number opens one new figure
timeHorizon = 1;
vehicleState = [10; -5; pi/2; 5*pi/180; 20; -10];
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_Patch_plotCircularTrajectory(timeHorizon, vehicleState, vehicle)
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% FAST cases: figures start with 8
% None: this function only plots, so it has no fast mode.

%% BUG cases

%% BUG B001: the file's first word was "xfunction", so no call could run
% DEMO 10001 and 10002 fail if this comes back.


%% BUG B022: an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as
% leaving the figure number out
vehicle = struct('df',3.5,'dr',1.8,'w',2);
onePatch = fcn_Patch_fillSquareAtPoint([20 0],0);
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_Patch_plotCircularTrajectory(1,[20;0;pi/2;0;10;20],vehicle,[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);

%% Fail conditions
if 1==0
    %% FAIL 1: too few inputs
    fcn_Patch_plotCircularTrajectory(timeHorizon, vehicleState)
end

%% Functions follow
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
