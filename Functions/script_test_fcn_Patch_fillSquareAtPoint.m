% script_test_fcn_Patch_fillSquareAtPoint.m
% This is a script to exercise the function:
% fcn_Patch_fillSquareAtPoint.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_fillSquareAtPoint
%   % * First write of the script

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: one square, not turned
figNum = 10001;

squareCenter = [10 20]; % the square's center, [X Y] (m)
squareAngle = 0;        % how far it is turned (rad)

squarePatch = fcn_Patch_fillSquareAtPoint(squareCenter, squareAngle);

fcn_Patch_plotPatch(squarePatch, figNum);
% The sides are 4 m long, so the corners are 2 m from the center in X and Y
assert(max(abs([squarePatch.pointsX squarePatch.pointsY] - [8 22; 8 18; 12 18; 12 22]),[],'all')<1e-9);

%% TEST cases: figures start with 2

%% TEST 20001: two squares, the second turned by 45 degrees
squarePatches = fcn_Patch_fillSquareAtPoint([0 0; 10 0], [0; pi/4]);
assert(numel(squarePatches)==2);
% Turned by 45 degrees, the corners are straight left, down, right and up
% from the center, at half the diagonal
halfDiagonal = 2*sqrt(2);
expectedCorners = [10-halfDiagonal 0; 10 -halfDiagonal; 10+halfDiagonal 0; 10 halfDiagonal];
assert(max(abs([squarePatches(2).pointsX squarePatches(2).pointsY] - expectedCorners),[],'all')<1e-9);

%% FAST cases: figures start with 8
% None: this function has no fast mode.

%% BUG cases

%% BUG B023: the function printed its working values
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
printedText = evalc('fcn_Patch_fillSquareAtPoint([0 0],0);');
assert(isempty(printedText));

%% Fail conditions
if 1==0
    %% FAIL 1: no angle
    fcn_Patch_fillSquareAtPoint([0 0]);
end

%% Functions follow
% (none)
