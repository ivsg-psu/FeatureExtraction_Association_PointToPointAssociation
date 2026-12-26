% script_test_fcn_P2P_patchFillSamplePatches.m
% tests fcn_P2P_patchFillSamplePatches.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchFillSamplePatches
%   % * First write of the script: the file was empty
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchFillSamplePatches, and brought to the form of the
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

%% DEMO case 10001: the sample patches that are built in
figNum = 10001;

samplePatches = fcn_P2P_patchFillSamplePatches; % no input: the built-in patches

fcn_P2P_patchPlotPatch(samplePatches, FigNum=figNum);

assert(numel(samplePatches)==2);
assert(isequal({samplePatches.id},{'bafded','cefdab'})); % the orange one, then the gray one
assert(isequal(size(samplePatches(1).pointsX),[5 1]) && isequal(size(samplePatches(1).pointsY),[5 1]));
assert(isequal(size(samplePatches(2).pointsX),[6 1]) && isequal(size(samplePatches(2).pointsY),[6 1]));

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

%% TEST case 20001: patches loaded from a file
savedPatches = struct('id','fromFile','color',[0 0 1],'pointsX',[0; 1; 1],'pointsY',[0; 0; 2]);
fileName = [tempname '.mat'];
save(fileName,'savedPatches');
removeFile = onCleanup(@() delete(fileName)); % the temporary file goes when the section ends
loadedPatches = fcn_P2P_patchFillSamplePatches(FileName=fileName);
assert(isequal(loadedPatches,savedPatches));
clear removeFile

%% TEST case 20002: a file that does not exist is refused
errorText = '';
try
    fcn_P2P_patchFillSamplePatches(FileName='there_is_no_such_file.mat');
catch caughtError
    errorText = caughtError.message;
end
assert(contains(errorText,'No file exists'));

%% TEST case 20003: with a figure number, the results are plotted
figNum = 20003;
rng(1);
fcn_P2P_patchFillSamplePatches(FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20004: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchFillSamplePatches(FileName=5), 'P2P:patchFillSamplePatches:badOption'
    @() fcn_P2P_patchFillSamplePatches(FileName='there_is_no_such_file.mat'), 'P2P:patchFillSamplePatches:noFile'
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

%% FAST case 80001: fast mode gives the same answers, and no figure
figuresBefore = numel(findall(groot,'Type','figure'));
normalAnswers = cell(1,1);
fastAnswers = cell(1,1);
rng(1);
[normalAnswers{:}] = fcn_P2P_patchFillSamplePatches(FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchFillSamplePatches(FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillSamplePatches(FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillSamplePatches(FigNum=-1);
end
fastTime = toc(fastTimer);
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',1000*normalTime/numCalls,1000*fastTime/numCalls);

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
    %% FAIL 1: too many inputs
    fcn_P2P_patchFillSamplePatches('one.mat','two.mat');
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
% (none)
