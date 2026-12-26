% script_test_fcn_P2P_pointsCalcPairStatistics.m
% tests fcn_P2P_pointsCalcPairStatistics.m
%
% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_21
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases with known answers
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsCalcPairStatistics, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Shared by the sections below: MATLAB runs the code before the first
% section again for every section that is run on its own
close all
% Static test data for testing
pairedXYdata = [5.93317972350230,88.8321167883212,6.51881720430108,88.6921965317919;10.5414746543779,91.7518248175182,10.3718637992832,90.8598265895954;8.00691244239631,85.0364963503650,8.40053763440860,85.0794797687861;11.9239631336406,86.7883211678832,11.6263440860215,86.2355491329480;9.61981566820277,80.6569343065693,10.1030465949821,81.0332369942196;14.4585253456221,82.1167883211679,13.9560931899642,81.6112716763006;11.6935483870968,75.4014598540146,12.2535842293907,75.5419075144509;16.5322580645161,76.8613138686131,16.0170250896057,76.9869942196532;14.2281105990783,70.4379562043796,14.6729390681004,71.2066473988439;18.8364055299539,73.0656934306569,18.4363799283154,72.5072254335260;16.7626728110599,65.4744525547445,17.1818996415771,66.2933526011560;21.6013824884793,68.1021897810219,21.3037634408602,67.1604046242775;19.0668202764977,61.3868613138686,19.6908602150538,61.9580924855491;21.6013824884793,57.2992700729927,21.9310035842294,57.9118497109826;26.9009216589862,59.0510948905109,26.3216845878136,58.4898843930636;29.4354838709677,56.1313868613139,29.0098566308244,55.5997109826590;28.0529953917051,50.0000000000000,28.6514336917563,49.8193641618497;32.4308755760369,53.5036496350365,31.6980286738351,53.1430635838150;36.1175115207373,51.7518248175182,35.8198924731183,50.9754335260115;34.9654377880184,46.7883211678832,34.5654121863799,47.3627167630058;52.9377880184332,50.2919708029197,52.3073476702509,50.8309248554913;53.1682027649770,57.8832116788321,52.9345878136201,57.0447976878613;55.7027649769585,52.6277372262774,55.1747311827957,52.5650289017341;55.7027649769585,60.8029197080292,55.6227598566308,59.9349710982659;58.9285714285714,55.8394160583942,58.2213261648746,56.4667630057803;58.9285714285714,63.4306569343066,58.6693548387097,62.6806358381503;62.1543778801843,57.8832116788321,61.5367383512545,57.7673410404624;65.3801843317972,58.4671532846715,64.6729390681004,58.6343930635838;72.0622119815668,55.2554744525547,71.8413978494624,55.7442196531792;77.3617511520737,60.5109489051095,76.6801075268817,59.9349710982659;80.3571428571429,56.7153284671533,79.9059139784946,56.0332369942196;83.3525345622120,48.2481751824817,82.6836917562724,48.5187861271676;88.4216589861751,52.6277372262774,87.8808243727599,51.8424855491329;87.0391705069124,45.9124087591241,86.6263440860215,46.0621387283237;91.6474654377880,50.0000000000000,91.1066308243728,49.5303468208092;91.4170506912442,44.7445255474453,90.8378136200717,44.6170520231214;95.5645161290323,48.2481751824817,95.0492831541219,47.6517341040462;95.1036866359447,42.9927007299270,94.6012544802867,43.3164739884393];

% Run the statistics on the paired data
[errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(pairedXYdata);

% Post-process the shift to extract a distance and an angle for easy visual
% checking of the data
shiftDist = norm(meanShift,2);
shiftAngle = atan2(meanShift(2),meanShift(1));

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

%% DEMO case 10001: Plot and check
figure(10001);
clf
hold on
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdata,1)
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'*')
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

%% TEST case 20001: two pairs, 5 m and 0 m apart
% The RMS distance is sqrt((25 + 0)/2). The distances 5 and 0 are both 2.5
% from their mean, so their variance is (2.5^2 + 2.5^2)/(2 - 1) = 12.5
[knownRMS,knownVar,knownShift] = fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1]);
assert(abs(knownRMS - sqrt(12.5))<1e-12);
assert(abs(knownVar - 12.5)<1e-12);
assert(max(abs(knownShift - [1.5 2]))<1e-12);

%% TEST case 20002: every point moved by the same amount
% All distances are 5, so they do not vary, and the shift is the move itself
pointsXY = [0 0; 10 -3; 7 22; -4 8];
[knownRMS,knownVar,knownShift] = fcn_P2P_pointsCalcPairStatistics([pointsXY pointsXY+[-3 4]]);
assert(abs(knownRMS - 5)<1e-12);
assert(knownVar<1e-12);
assert(max(abs(knownShift - [-3 4]))<1e-12);

%% TEST case 20003: with a figure number, the results are plotted
figNum = 20003;
rng(1);
fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20004: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsCalcPairStatistics([1 2 3]), 'P2P:pointsCalcPairStatistics:badPairs'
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
normalAnswers = cell(1,3);
fastAnswers = cell(1,3);
rng(1);
[normalAnswers{:}] = fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsCalcPairStatistics([0 0 3 4; 1 1 1 1], FigNum=-1);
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
