% script_test_fcn_Points_pairXYdata.m
% This is a script to exercise the function:
% fcn_Points_pairXYdata.m

% This script was written on 2022_01_21 by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history
%     2022_01_21
%     -- first write of script
%     2026_12_26 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     - added cases B003 (2026_12_24) and B025, and unusual inputs

% Clear out the workspace
clearvars

% Load up some data (simple xy points for now)
% %xyData = fcn_Points_fillSampleSets;
%load testDataset1.mat
load testDatasetVehicle.mat

% Call the pairing function to obtain the matrix of paired XY data without
% a limiting radius
%[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyData{1},xyData{2});

% Define a maximum radius within which to consider data points as pairs
pairRadius = 1.0;

% Call the pairing function to obtain the matrix of paired XY data
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyData{1},xyData{2},pairRadius);

%% Run some statistics on the paired data
[errRMS,errVar,meanShift] = fcn_Points_calcPairStatistics(pairedXYdata(1:numMatches,:));

shiftDist = norm(meanShift,2);
shiftAngle = atan2(meanShift(2),meanShift(1));

%% Now plot the matches with stars in various colors (to identify the pairs)
figure(17);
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

%% BUG B003: more points in data set B than in data set A
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an index error.

% Every point in A has a match, and one point in B is left over
xyDataA = [0 0; 10 0];
xyDataB = [0.1 0; 10.1 0; 50 50];
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyDataA,xyDataB);
assert(isequal([numMatches nonMatchesA nonMatchesB],[2 0 1]));
assert(isequaln(pairedXYdata,[0 0 0.1 0; 10 0 10.1 0; NaN NaN 50 50]));

% Points are left over in both data sets
xyDataA = [0 0; 10 0];
xyDataB = [0.1 0; 50 50; 60 60];
maxDist = 1; % reject matches that are farther apart than this
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyDataA,xyDataB,maxDist);
assert(isequal([numMatches nonMatchesA nonMatchesB],[1 1 2]));
assert(isequaln(pairedXYdata,[0 0 0.1 0; 10 0 NaN NaN; NaN NaN 50 50; NaN NaN 60 60]));

% The other way round, with more points in A, always worked and still does
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyDataB,xyDataA,maxDist);
assert(isequal([numMatches nonMatchesA nonMatchesB],[1 2 1]));
assert(isequaln(pairedXYdata,[0.1 0 0 0; 50 50 NaN NaN; 60 60 NaN NaN; NaN NaN 10 0]));

%% BUG B025: with one empty set, the points of the other were lost
% 2026_12_26 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
xyData2 = [1 1; 2 2];
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(xyData2,zeros(0,2));
assert(isequal([numMatches nonMatchesA nonMatchesB],[0 2 0]));
assert(isequaln(pairedXYdata,[1 1 NaN NaN; 2 2 NaN NaN]));
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_Points_pairXYdata(zeros(0,2),xyData2);
assert(isequal([numMatches nonMatchesA nonMatchesB],[0 0 2]));
assert(isequaln(pairedXYdata,[NaN NaN 1 1; NaN NaN 2 2]));

%% TEST: a missing point, the same point twice, and wrong sizes
% 2026_12_26 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
xyData2 = [1 1; 2 2];
[~, numMatches, nonMatchesA] = fcn_Points_pairXYdata([1 1; NaN NaN; 2 2],xyData2);
assert(isequal([numMatches nonMatchesA],[2 1])); % the missing point has no partner
[~, numMatches, nonMatchesA] = fcn_Points_pairXYdata([1 1; 1 1],[1 1]);
assert(isequal([numMatches nonMatchesA],[1 1])); % a point has one partner at most
for wrongInputs = {{[1 2 3],xyData2},{xyData2,[1 2 3]}}
    errorText = '';
    try
        fcn_Points_pairXYdata(wrongInputs{1}{:});
    catch caughtError
        errorText = caughtError.message;
    end
    assert(contains(errorText,'two coordinates'));
end