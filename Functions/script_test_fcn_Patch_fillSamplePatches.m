% script_test_fcn_Patch_fillSamplePatches.m
% This is a script to exercise the function:
% fcn_Patch_fillSamplePatches.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Patch_fillSamplePatches
%   % * First write of the script: the file was empty

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: the sample patches that are built in
figNum = 10001;

samplePatches = fcn_Patch_fillSamplePatches; % no input: the built-in patches

fcn_Patch_plotPatch(samplePatches,figNum);

assert(numel(samplePatches)==2);
assert(isequal({samplePatches.id},{'bafded','cefdab'})); % the orange one, then the gray one
assert(isequal(size(samplePatches(1).pointsX),[5 1]) && isequal(size(samplePatches(1).pointsY),[5 1]));
assert(isequal(size(samplePatches(2).pointsX),[6 1]) && isequal(size(samplePatches(2).pointsY),[6 1]));

%% TEST cases: figures start with 2

%% TEST 20001: patches loaded from a file
savedPatches = struct('id','fromFile','color',[0 0 1],'pointsX',[0; 1; 1],'pointsY',[0; 0; 2]);
fileName = [tempname '.mat'];
save(fileName,'savedPatches');
removeFile = onCleanup(@() delete(fileName)); % the temporary file goes when the section ends
loadedPatches = fcn_Patch_fillSamplePatches(fileName);
assert(isequal(loadedPatches,savedPatches));
clear removeFile

%% TEST 20002: a file that does not exist is refused
errorText = '';
try
    fcn_Patch_fillSamplePatches('there_is_no_such_file.mat');
catch caughtError
    errorText = caughtError.message;
end
assert(contains(errorText,'No file exists'));

%% FAST cases: figures start with 8
% None: this function has no fast mode.

%% BUG cases
% (none)

%% Fail conditions
if 1==0
    %% FAIL 1: too many inputs
    fcn_Patch_fillSamplePatches('one.mat','two.mat');
end

%% Functions follow
% (none)
