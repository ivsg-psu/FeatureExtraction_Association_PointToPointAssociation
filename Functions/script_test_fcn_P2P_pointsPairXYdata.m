% script_test_fcn_P2P_pointsPairXYdata.m
% tests fcn_P2P_pointsPairXYdata.m
%
% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_21
% - first write of script
%
% 2026_12_26 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases B003 (2026_12_24) and B025, and unusual inputs
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsPairXYdata, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Shared by the sections below: MATLAB runs the code before the first
% section again for every section that is run on its own
close all
% Load up some data (simple xy points for now)
% %xyData = fcn_P2P_pointsFillSampleSets;
%load testDataset1.mat
load testDatasetVehicle.mat

% Call the pairing function to obtain the matrix of paired XY data without
% a limiting radius
%[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2});

% Define a maximum radius within which to consider data points as pairs
pairRadius = 1.0;

% Call the pairing function to obtain the matrix of paired XY data
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2}, MaxDistance=pairRadius);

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

%% DEMO case 10001: Run some statistics on the paired data
[errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(pairedXYdata(1:numMatches,:));

shiftDist = norm(meanShift,2);
shiftAngle = atan2(meanShift(2),meanShift(1));

%% DEMO case 10002: Now plot the matches with stars in various colors (to identify the pairs)
figure(10002);
clf
hold on
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)
for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'*')
end
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o')
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesB
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'d')
end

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

%% TEST case 20001: a missing point, the same point twice, and wrong sizes
% 2026_12_26 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
xyData2 = [1 1; 2 2];
[~, numMatches, nonMatchesA] = fcn_P2P_pointsPairXYdata([1 1; NaN NaN; 2 2],xyData2);
assert(isequal([numMatches nonMatchesA],[2 1])); % the missing point has no partner
[~, numMatches, nonMatchesA] = fcn_P2P_pointsPairXYdata([1 1; 1 1],[1 1]);
assert(isequal([numMatches nonMatchesA],[1 1])); % a point has one partner at most
for wrongInputs = {{[1 2 3],xyData2},{xyData2,[1 2 3]}}
    errorText = '';
    try
        fcn_P2P_pointsPairXYdata(wrongInputs{1}{:});
    catch caughtError
        errorText = caughtError.message;
    end
    assert(contains(errorText,'two coordinates'));
end

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_pointsPairXYdata([0 0; 10 0], [0.1 0; 50 50; 60 60], MaxDistance=1, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsPairXYdata([1 2 3], [1 2]), 'P2P:pointsPairXYdata:badDataA'
    @() fcn_P2P_pointsPairXYdata([1 2], [1 2 3]), 'P2P:pointsPairXYdata:badDataB'
    @() fcn_P2P_pointsPairXYdata([1 2], [1 2], MaxDistance=-1), 'P2P:pointsPairXYdata:badOption'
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
normalAnswers = cell(1,4);
fastAnswers = cell(1,4);
rng(1);
[normalAnswers{:}] = fcn_P2P_pointsPairXYdata([0 0; 10 0], [0.1 0; 50 50; 60 60], MaxDistance=1, FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_pointsPairXYdata([0 0; 10 0], [0.1 0; 50 50; 60 60], MaxDistance=1, FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsPairXYdata([0 0; 10 0], [0.1 0; 50 50; 60 60], MaxDistance=1, FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsPairXYdata([0 0; 10 0], [0.1 0; 50 50; 60 60], MaxDistance=1, FigNum=-1);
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

%% BUG B003: more points in data set B than in data set A
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an index error.

% Every point in A has a match, and one point in B is left over
xyDataA = [0 0; 10 0];
xyDataB = [0.1 0; 10.1 0; 50 50];
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataA,xyDataB);
assert(isequal([numMatches nonMatchesA nonMatchesB],[2 0 1]));
assert(isequaln(pairedXYdata,[0 0 0.1 0; 10 0 10.1 0; NaN NaN 50 50]));

% Points are left over in both data sets
xyDataA = [0 0; 10 0];
xyDataB = [0.1 0; 50 50; 60 60];
maxDist = 1; % reject matches that are farther apart than this
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataA,xyDataB, MaxDistance=maxDist);
assert(isequal([numMatches nonMatchesA nonMatchesB],[1 1 2]));
assert(isequaln(pairedXYdata,[0 0 0.1 0; 10 0 NaN NaN; NaN NaN 50 50; NaN NaN 60 60]));

% The other way round, with more points in A, always worked and still does
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataB,xyDataA, MaxDistance=maxDist);
assert(isequal([numMatches nonMatchesA nonMatchesB],[1 2 1]));
assert(isequaln(pairedXYdata,[0.1 0 0 0; 50 50 NaN NaN; 60 60 NaN NaN; NaN NaN 10 0]));

%% BUG B025: with one empty set, the points of the other were lost
% 2026_12_26 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
xyData2 = [1 1; 2 2];
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData2,zeros(0,2));
assert(isequal([numMatches nonMatchesA nonMatchesB],[0 2 0]));
assert(isequaln(pairedXYdata,[1 1 NaN NaN; 2 2 NaN NaN]));
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(zeros(0,2),xyData2);
assert(isequal([numMatches nonMatchesA nonMatchesB],[0 0 2]));
assert(isequaln(pairedXYdata,[NaN NaN 1 1; NaN NaN 2 2]));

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
% (none)
