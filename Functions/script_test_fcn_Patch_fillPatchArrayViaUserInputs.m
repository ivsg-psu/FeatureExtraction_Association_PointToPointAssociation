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
%   % * Added a case with made-up clicks, and B024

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

%% TEST 20001: made-up clicks, so that no person is needed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The color window cannot be opened without a person, so this starts from
% the figure as the function leaves it after that window. BUG B024: a
% right-click before there are any points stopped with an error
fh = figure(20001);
axes(fh);
startPatch = struct('id','clicked','color',[1 0 0],'primitive','irregular','primparams',[],'aabb',[],'pointsX',[],'pointsY',[]);
set(fh,'UserData',struct('patch',startPatch,'h_patch',patch([],[],[1 0 0]),'flag_is_done',0,'title_header','Test'));
clickTypes = {'alt','normal','normal','normal','alt','open'}; % left: normal, right: alt, double: open
expectedPoints = [0 1 2 3 2 2];
for ith_click = 1:numel(clickTypes)
    set(groot,'CurrentFigure',fh);
    set(fh,'SelectionType',clickTypes{ith_click});
    fcn_Patch_fillPatchArrayViaUserInputs(fh,struct('EventName','WindowMousePress','Source',fh));
    userData = get(fh,'UserData');
    assert(numel(userData.patch.pointsX)==expectedPoints(ith_click));
end
assert(userData.flag_is_done==1);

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
