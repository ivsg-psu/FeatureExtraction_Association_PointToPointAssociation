% script_test_fcn_P2P_pointsAdjustPointSetStatistics.m
% tests fcn_P2P_pointsAdjustPointSetStatistics.m
%
% This script was written on 2022_01_28 by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_28
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases with known answers
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsAdjustPointSetStatistics, and brought to the form of the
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

%% DEMO case 10001: Corrupt one set of test data with only a systematic bias (for each)
biasedXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(origXYdatasets(1),[-0.1 0.1],zeros(1,2),zeros(1,2));

fh(1) = figure;
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(1) = fcn_P2P_pointsPlotSetsXY(origXYdatasets(1), FigNum=fh(1));
set(horig(1),'color','blue');
hcorr(1) = fcn_P2P_pointsPlotSetsXY(biasedXYdataset, FigNum=fh(1));
set(hcorr(1),'marker','*')
set(hcorr(1),'color','blue');
legend([horig(1) hcorr(1)],{'Original data','Biased data'})

% Call the pairing function to obtain pair the original data with the
% biased data
[pairedXYdataBias, numMatchesBias, ~, ~] = fcn_P2P_pointsPairXYdata(origXYdatasets{1},biasedXYdataset{:});

% Calculate the statistics for the biased data set relative to the original
[~,~,~] = fcn_P2P_pointsCalcPairStatistics(pairedXYdataBias(1:numMatchesBias,:));

% Plot to provide a visual inspection of the bias
figure(10001);
clf
hold on
quiver(pairedXYdataBias(:,1),pairedXYdataBias(:,2),pairedXYdataBias(:,3)-pairedXYdataBias(:,1),pairedXYdataBias(:,4)-pairedXYdataBias(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdataBias,1)
    plot([pairedXYdataBias(i,1) pairedXYdataBias(i,3)],[pairedXYdataBias(i,2) pairedXYdataBias(i,4)],'*')
end

%% DEMO case 10002: Corrupt one set of test data with Gaussian noise in one direction (x-axis here)
noise1DXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(origXYdatasets(2),zeros(1,2),zeros(1,2),[0.5 0]);

fh(2) = figure;
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(2) = fcn_P2P_pointsPlotSetsXY(origXYdatasets(2), FigNum=fh(2));
set(horig(2),'color','blue');
hcorr(2) = fcn_P2P_pointsPlotSetsXY(noise1DXYdataset, FigNum=fh(2));
set(hcorr(2),'marker','*')
set(hcorr(2),'color','blue');
legend([horig(2) hcorr(2)],{'Original data','Data with 1D (x) noise'})

% Call the pairing function to obtain pair the original data with the
% biased data
[pairedXYdataNoise1D, numMatchesNoise1D, nonMatchesANoise1D, nonMatchesBNoise1D] = fcn_P2P_pointsPairXYdata(origXYdatasets{2},noise1DXYdataset{:});

% Calculate the statistics for the biased data set relative to the original
[errRMSNoise1D,errVarNoise1D,meanShiftNoise1D] = fcn_P2P_pointsCalcPairStatistics(pairedXYdataNoise1D(1:numMatchesNoise1D,:));

% Plot to provide a visual inspection of the 1D noise
figure(10002);
clf
hold on
quiver(pairedXYdataNoise1D(:,1),pairedXYdataNoise1D(:,2),pairedXYdataNoise1D(:,3)-pairedXYdataNoise1D(:,1),pairedXYdataNoise1D(:,4)-pairedXYdataNoise1D(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdataNoise1D,1)
    plot([pairedXYdataNoise1D(i,1) pairedXYdataNoise1D(i,3)],[pairedXYdataNoise1D(i,2) pairedXYdataNoise1D(i,4)],'*')
end

%% DEMO case 10003: Corrupt one set of test data with 2-dimensional Gaussian noise
noise2DXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(origXYdatasets(2),zeros(1,2),zeros(1,2),[0.1 0.2]);

fh(3) = figure;
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(3) = fcn_P2P_pointsPlotSetsXY(origXYdatasets(2), FigNum=fh(3));
set(horig(3),'color','blue');
hcorr(3) = fcn_P2P_pointsPlotSetsXY(noise2DXYdataset, FigNum=fh(3));
set(hcorr(3),'marker','*')
set(hcorr(3),'color','blue');
legend([horig(3) hcorr(3)],{'Original data','Data with 2D (x) noise'})

% Call the pairing function to obtain pair the original data with the
% biased data
[pairedXYdataNoise2D, numMatchesNoise2D, nonMatchesANoise2D, nonMatchesBNoise2D] = fcn_P2P_pointsPairXYdata(origXYdatasets{2},noise2DXYdataset{:});

% Calculate the statistics for the biased data set relative to the original
[errRMSNoise2D,errVarNoise2D,meanShiftNoise2D] = fcn_P2P_pointsCalcPairStatistics(pairedXYdataNoise2D(1:numMatchesNoise2D,:));

% Plot to provide a visual inspection of the 2D noise
figure(10003);
clf
hold on
quiver(pairedXYdataNoise2D(:,1),pairedXYdataNoise2D(:,2),pairedXYdataNoise2D(:,3)-pairedXYdataNoise2D(:,1),pairedXYdataNoise2D(:,4)-pairedXYdataNoise2D(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdataNoise2D,1)
    plot([pairedXYdataNoise2D(i,1) pairedXYdataNoise2D(i,3)],[pairedXYdataNoise2D(i,2) pairedXYdataNoise2D(i,4)],'*')
end

%% DEMO case 10004: Corrupt one set of test data with only a systematic bias (for each)
clear datasets

set1 = [0 0];
datasets{1} = set1;
bias = [-0.1 0.1];
noiseMean = zeros(1,2);
noiseVariance = zeros(1,2);
biasedXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(datasets,bias,noiseMean,noiseVariance);

fh(1) = figure;
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(1) = fcn_P2P_pointsPlotSetsXY(datasets, FigNum=fh(1));
set(horig(1),'color','blue');
hcorr(1) = fcn_P2P_pointsPlotSetsXY(biasedXYdataset, FigNum=fh(1));
set(hcorr(1),'marker','*')
set(hcorr(1),'color','blue');
legend([horig(1) hcorr(1)],{'Original data','Biased data'})

% Call the pairing function to obtain pair the original data with the
% biased data
[pairedXYdataBias, numMatchesBias, nonMatchesABias, nonMatchesBBias] = fcn_P2P_pointsPairXYdata(datasets{1},biasedXYdataset{1});

% Calculate the statistics for the biased data set relative to the original
[errRMSBias,errVarBias,meanShiftBias] = fcn_P2P_pointsCalcPairStatistics(pairedXYdataBias(1:numMatchesBias,:));
assert(max(abs(meanShiftBias - bias))<1e-12); % the shift found is the bias put in

% Plot to provide a visual inspection of the bias
figure(10004);
clf
hold on
quiver(pairedXYdataBias(:,1),pairedXYdataBias(:,2),pairedXYdataBias(:,3)-pairedXYdataBias(:,1),pairedXYdataBias(:,4)-pairedXYdataBias(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdataBias,1)
    plot([pairedXYdataBias(i,1) pairedXYdataBias(i,3)],[pairedXYdataBias(i,2) pairedXYdataBias(i,4)],'*')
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

%% TEST case 20001: each set gets its own bias
twoSets = {[0 0; 1 2; 3 4],[5 6; 7 8]};
movedSets = fcn_P2P_pointsAdjustPointSetStatistics(twoSets,[1 -1; 10 20],zeros(2,2),zeros(2,2));
assert(max(abs(movedSets{1} - [1 -1; 2 1; 4 3]),[],'all')<1e-12);
assert(max(abs(movedSets{2} - [15 26; 17 28]),[],'all')<1e-12);

%% TEST case 20002: inputs of the wrong size are refused
% Each of the three needs one row per set, and two columns
rightInputs = {[0 0],[0 0],[0 0]};
for ith_input = 1:3
    for wrongInput = {zeros(2,2), 0}
        theseInputs = rightInputs;
        theseInputs{ith_input} = wrongInput{1};
        errorText = '';
        try
            fcn_P2P_pointsAdjustPointSetStatistics({[1 2; 3 4]},theseInputs{:});
        catch caughtError
            errorText = caughtError.message;
        end
        assert(contains(errorText,'vector should have'));
    end
end

%% TEST case 20003: the noise has the mean and the variance asked for
% With 10000 points, the mean and the variance are known to about 0.01, so
% a difference of 0.04 is not chance
rng(1);
noisySet = fcn_P2P_pointsAdjustPointSetStatistics({zeros(10000,2)},[0 0],[1 -2],[0.5 0.1]);
assert(max(abs(mean(noisySet{1}) - [1 -2]))<0.04);
assert(max(abs(var(noisySet{1}) - [0.5 0.1]))<0.04);

%% TEST case 20004: with a figure number, the results are plotted
figNum = 20004;
rng(1);
fcn_P2P_pointsAdjustPointSetStatistics({[0 0; 1 2]}, [1 1], [0 0], [0.1 0.1], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20005: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsAdjustPointSetStatistics([0 0], [1 1], [0 0], [0 0]), 'P2P:pointsAdjustPointSetStatistics:badDatasets'
    @() fcn_P2P_pointsAdjustPointSetStatistics({[0 0]}, 1, [0 0], [0 0]), 'P2P:pointsAdjustPointSetStatistics:badBias'
    @() fcn_P2P_pointsAdjustPointSetStatistics({[0 0]}, [1 1], 0, [0 0]), 'P2P:pointsAdjustPointSetStatistics:badNoiseMean'
    @() fcn_P2P_pointsAdjustPointSetStatistics({[0 0]}, [1 1], [0 0], [-1 0]), 'P2P:pointsAdjustPointSetStatistics:badNoiseVariance'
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
[normalAnswers{:}] = fcn_P2P_pointsAdjustPointSetStatistics({[0 0; 1 2]}, [1 1], [0 0], [0.1 0.1], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_pointsAdjustPointSetStatistics({[0 0; 1 2]}, [1 1], [0 0], [0.1 0.1], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsAdjustPointSetStatistics({[0 0; 1 2]}, [1 1], [0 0], [0.1 0.1], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsAdjustPointSetStatistics({[0 0; 1 2]}, [1 1], [0 0], [0.1 0.1], FigNum=-1);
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
