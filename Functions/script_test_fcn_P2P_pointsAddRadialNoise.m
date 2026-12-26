% script_test_fcn_P2P_pointsAddRadialNoise.m
% tests fcn_P2P_pointsAddRadialNoise.m
%
% This script was written on 2022_07_18 by Shashank Garikipati
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_07_18
% - wrote the code
%
% 2023_05_29 - sbrennan@psu.edu
% - minor rewrite, fixed header on function to actually reference this
%   script!
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases with known answers
% - added case B020
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsAddRadialNoise, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Shared by the sections below: MATLAB runs the code before the first
% section again for every section that is run on its own
close all
% Load some test data sets
origXYdatasets = fcn_P2P_pointsFillPointSampleSets;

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

%% DEMO case 10001: shows addition of radial noise
new_set1 = {[0.0 0.0]};
fcn_P2P_pointsPlotSetsXY(new_set1, FigNum=10001);
axis([-1 1 -1 1])
axis square

for i =  1:100
    datasets_out = fcn_P2P_pointsAddRadialNoise(new_set1,0.5);
    fcn_P2P_pointsPlotSetsXY(datasets_out, FigNum=10001);
end

%% DEMO case 10002: Addition of radial noise for one data set
new_set2 = {origXYdatasets{1}}; %#ok<CCAT1> 
datasets_out2 = fcn_P2P_pointsAddRadialNoise(new_set2,1);
fcn_P2P_pointsPlotSetsXY(new_set2, FigNum=10002);
fcn_P2P_pointsPlotSetsXY(datasets_out2, FigNum=10002);

%% DEMO case 10003: Addition of radial noise for one data set
new_set3 = origXYdatasets;
datasets_out3 = fcn_P2P_pointsAddRadialNoise(new_set3,1);
fcn_P2P_pointsPlotSetsXY(new_set3, FigNum=10003);
fcn_P2P_pointsPlotSetsXY(datasets_out3, FigNum=10003);

%% DEMO case 10004: association of cone after adding radial noise
cone_location = {[1,1]};
datasets_out4 = fcn_P2P_pointsAddRadialNoise(cone_location,1);
[pairedXYdata, numMatches, nonMatchesA]  = fcn_P2P_pointsPairXYdata(cone_location{1},datasets_out4{1}, MaxDistance=1);

figure(10004);
clf
hold on
grid on 
for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'o','MarkerSize',10,'MarkerFaceColor',[1 .647 .25])
end
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o','MarkerSize',10,'MarkerFaceColor',[1 .647 .25])
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesA
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'o','MarkerSize',10,'MarkerFaceColor',[1 .647 .25])
end

%% DEMO case 10005: association of cone after adding radial noise, the cone may or may not be
% paired depending on its location. random noise of upto 2 units, but
% max association of only 1 unit

cone_location = {[1,1]};
datasets_out4 = fcn_P2P_pointsAddRadialNoise(cone_location,2);
[pairedXYdata, numMatches, nonMatchesA,]  = fcn_P2P_pointsPairXYdata(cone_location{1},datasets_out4{1}, MaxDistance=1);

figure(10005);
clf
hold on
grid on
for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'o','MarkerSize',10,'MarkerFaceColor',[0 1 0])
end
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o','MarkerSize',10,'MarkerFaceColor',[0 0 1])
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesA
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'o','MarkerSize',10,'MarkerFaceColor',[1 0 0])
end

%% DEMO case 10006: association of cone after adding radial noise, the cone may or may not be
% paired depending on its location. random noise of upto 2 units, but
% max association of only 1 unit

cone_location = {[1,1;0,0;1,2; 4,3; 5,7;3,3;3,5; 5, 4;1,5]};
datasets_out4 = fcn_P2P_pointsAddRadialNoise(cone_location,1.5);

[pairedXYdata, numMatches, nonMatchesA, nonMatchesB]  = fcn_P2P_pointsPairXYdata(cone_location{1},datasets_out4{1}, MaxDistance=1);

figure(10006);
clf
hold on
grid on

for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'o','MarkerSize',10,'MarkerFaceColor',[0 1 0])
end
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o','MarkerSize',10,'MarkerFaceColor',[1 0 0])
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesA
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'o','MarkerSize',10,'MarkerFaceColor',[0 0 1])
end

%% DEMO case 10007: Addition of normal radial noise for one data set
figNum = 10007;
figure(figNum);
clf
hold on
grid on

new_set2 = {origXYdatasets{1}}; %#ok<CCAT1> 
flag_noise_type = 2;
datasets_out2 = fcn_P2P_pointsAddRadialNoise(new_set2,1, NoiseType=flag_noise_type);
fcn_P2P_pointsPlotSetsXY(new_set2, FigNum=figNum);
fcn_P2P_pointsPlotSetsXY(datasets_out2, FigNum=figNum);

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

%% TEST case 20001: uniform noise stays within the radius
% The distance moved is spread evenly from 0 to R, so its mean is R/2, and
% all directions are equally likely, so the mean move is 0. With 10000
% points, 0.1 is far more than chance
rng(1);
startSets = {repmat([3 -4],10000,1),[1 2; 5 6]};
noisySets = fcn_P2P_pointsAddRadialNoise(startSets,2);
assert(isequal(cellfun(@numel,noisySets),cellfun(@numel,startSets)));
movedBy = noisySets{1} - startSets{1};
distanceMoved = vecnorm(movedBy,2,2);
assert(max(distanceMoved)<=2 && max(distanceMoved)>1.9);
assert(abs(mean(distanceMoved) - 1)<0.1);
assert(max(abs(mean(movedBy)))<0.1);
assert(max(vecnorm(noisySets{2} - startSets{2},2,2))<=2);

%% TEST case 20002: normal noise has R as its standard deviation
rng(1);
startSet = {repmat([3 -4],10000,1)};
noisySet = fcn_P2P_pointsAddRadialNoise(startSet,2, NoiseType=2);
distanceMoved = vecnorm(noisySet{1} - startSet{1},2,2);
assert(abs(sqrt(mean(distanceMoved.^2)) - 2)<0.1);
assert(max(distanceMoved)>2); % unlike uniform noise, it can go beyond R

%% TEST case 20003: a noise type that does not exist is refused
errorText = '';
try
    fcn_P2P_pointsAddRadialNoise({[0 0]},1, NoiseType=3);
catch caughtError
    errorText = caughtError.message;
end
assert(contains(errorText,'Unknown noise type'));

%% TEST case 20004: with a figure number, the results are plotted
figNum = 20004;
rng(1);
fcn_P2P_pointsAddRadialNoise({[0 0; 1 2],[3 4]}, 0.5, FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20005: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsAddRadialNoise([0 0], 1), 'P2P:pointsAddRadialNoise:badDatasets'
    @() fcn_P2P_pointsAddRadialNoise({[0 0]}, [1 2]), 'P2P:pointsAddRadialNoise:badRadius'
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
[normalAnswers{:}] = fcn_P2P_pointsAddRadialNoise({[0 0; 1 2],[3 4]}, 0.5, FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_pointsAddRadialNoise({[0 0; 1 2],[3 4]}, 0.5, FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsAddRadialNoise({[0 0; 1 2],[3 4]}, 0.5, FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsAddRadialNoise({[0 0; 1 2],[3 4]}, 0.5, FigNum=-1);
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

%% BUG B020: sets given as a column, and a figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% Only the first set came back; and the figure stayed empty
columnOfSets = {[0 0]; [5 5]; [9 9; 8 8]};
noisySets = fcn_P2P_pointsAddRadialNoise(columnOfSets,1, FigNum=90020);
assert(isequal(size(noisySets),[3 1]));
assert(isequal(cellfun(@numel,noisySets),[2; 2; 4]));
fh = findall(groot,'Type','figure','Number',90020);
assert(numel(findall(fh,'Type','line'))==6); % each set as it was, and with the noise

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
