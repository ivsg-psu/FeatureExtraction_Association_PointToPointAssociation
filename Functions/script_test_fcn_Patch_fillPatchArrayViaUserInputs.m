% script_test_fcn_Patch_fillPatchArrayViaUserInputs.m
% This is a script to exercise the function:
% fcn_Patch_fillPatchArrayViaUserInputs.m
%
% It needs a person: the function asks for a color, then for mouse clicks.
% Started with matlab -batch, the script says so and skips that case.
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_fillPatchArrayViaUserInputs
%   % * First write of the script. It has not been run with a person yet.
%   % * The case that needs clicks skips itself, so that the other sections
%   %   % can run without a person

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: make one patch by clicking
if batchStartupOptionUsed % for automatic testing only: nobody can click
    fprintf(1,'SKIPPED: script_test_fcn_Patch_fillPatchArrayViaUserInputs needs a person to click.\n');
else
    figNum = 10001;

    fprintf(1,'Choose a color. Then left-click at least three points, right-click to remove one, and double-click to end.\n');
    userPatch = fcn_Patch_fillPatchArrayViaUserInputs(figNum);

    assert(isscalar(userPatch));
    assert(numel(userPatch.color)==3);
    assert(isequal(size(userPatch.pointsX),size(userPatch.pointsY)));
end

%% TEST cases: figures start with 2
% (none)

%% FAST cases: figures start with 8
% None: this function has no fast mode.

%% BUG cases
% (none)

%% Fail conditions
if 1==0
    %% FAIL 1: too many inputs
    fcn_Patch_fillPatchArrayViaUserInputs(1,2,3);
end

%% Functions follow
% (none)
