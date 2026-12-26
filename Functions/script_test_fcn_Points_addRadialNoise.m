% script_test_fcn_points_addRadialNoise
% This is a script to exercise the function:
% fcn_points_addRadialNoise.m

% This script was written on 2022_07_18 by Shashank Garikipati
% Questions or comments?

% Revision history
% 2022_07_18
% -- wrote the code
% 2023_05_29 - sbrennan@psu.edu
% -- minor rewrite, fixed header on function to actually reference this
% script!
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added cases with known answers
% - added case B020


% Clear out the workspace
close all
clearvars

% Load some test data sets
origXYdatasets = fcn_Points_fillPointSampleSets;

%% Example 1
% shows addition of radial noise

new_set1 = {[0.0 0.0]};
fcn_Points_plotSetsXY(new_set1,1);
axis([-1 1 -1 1])
axis square

for i =  1:100
    datasets_out = fcn_Points_addRadialNoise(new_set1,0.5);
    fcn_Points_plotSetsXY(datasets_out,1);
end

%% Example 2
% Addition of radial noise for one data set

new_set2 = {origXYdatasets{1}}; %#ok<CCAT1> 
datasets_out2 = fcn_Points_addRadialNoise(new_set2,1);
fcn_Points_plotSetsXY(new_set2,2);
fcn_Points_plotSetsXY(datasets_out2,2);


%% Example 3
% Addition of radial noise for one data set

new_set3 = origXYdatasets;
datasets_out3 = fcn_Points_addRadialNoise(new_set3,1);
fcn_Points_plotSetsXY(new_set3,2);
fcn_Points_plotSetsXY(datasets_out3,2);

%% Example 4
% association of cone after adding radial noise

cone_location = {[1,1]};
datasets_out4 = fcn_Points_addRadialNoise(cone_location,1);
[pairedXYdata, numMatches, nonMatchesA]  = fcn_Points_pairXYdata(cone_location{1},datasets_out4{1},1);

figure(4);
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

%% Example 5
% association of cone after adding radial noise, the cone may or may not be
% paired depending on its location. random noise of upto 2 units, but
% max association of only 1 unit

cone_location = {[1,1]};
datasets_out4 = fcn_Points_addRadialNoise(cone_location,2);
[pairedXYdata, numMatches, nonMatchesA,]  = fcn_Points_pairXYdata(cone_location{1},datasets_out4{1},1);

figure(5);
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

%% Example 6
% association of cone after adding radial noise, the cone may or may not be
% paired depending on its location. random noise of upto 2 units, but
% max association of only 1 unit

cone_location = {[1,1;0,0;1,2; 4,3; 5,7;3,3;3,5; 5, 4;1,5]};
datasets_out4 = fcn_Points_addRadialNoise(cone_location,1.5);

[pairedXYdata, numMatches, nonMatchesA, nonMatchesB]  = fcn_Points_pairXYdata(cone_location{1},datasets_out4{1},1);

figure(6);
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

%% Example 7
% Addition of normal radial noise for one data set
fig_num = 7;
figure(fig_num);
clf
hold on
grid on

new_set2 = {origXYdatasets{1}}; %#ok<CCAT1> 
flag_noise_type = 2;
datasets_out2 = fcn_Points_addRadialNoise(new_set2,1,flag_noise_type);
fcn_Points_plotSetsXY(new_set2,fig_num);
fcn_Points_plotSetsXY(datasets_out2,fig_num);

%% TEST: uniform noise stays within the radius
% The distance moved is spread evenly from 0 to R, so its mean is R/2, and
% all directions are equally likely, so the mean move is 0. With 10000
% points, 0.1 is far more than chance
rng(1);
startSets = {repmat([3 -4],10000,1),[1 2; 5 6]};
noisySets = fcn_Points_addRadialNoise(startSets,2);
assert(isequal(cellfun(@numel,noisySets),cellfun(@numel,startSets)));
movedBy = noisySets{1} - startSets{1};
distanceMoved = vecnorm(movedBy,2,2);
assert(max(distanceMoved)<=2 && max(distanceMoved)>1.9);
assert(abs(mean(distanceMoved) - 1)<0.1);
assert(max(abs(mean(movedBy)))<0.1);
assert(max(vecnorm(noisySets{2} - startSets{2},2,2))<=2);

%% TEST: normal noise has R as its standard deviation
rng(1);
startSet = {repmat([3 -4],10000,1)};
noisySet = fcn_Points_addRadialNoise(startSet,2,2);
distanceMoved = vecnorm(noisySet{1} - startSet{1},2,2);
assert(abs(sqrt(mean(distanceMoved.^2)) - 2)<0.1);
assert(max(distanceMoved)>2); % unlike uniform noise, it can go beyond R

%% TEST: a noise type that does not exist is refused
errorText = '';
try
    fcn_Points_addRadialNoise({[0 0]},1,3);
catch caughtError
    errorText = caughtError.message;
end
assert(contains(errorText,'Unknown noise type'));

%% BUG B020: sets given as a column, and a figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% Only the first set came back; and the figure stayed empty
columnOfSets = {[0 0]; [5 5]; [9 9; 8 8]};
noisySets = fcn_Points_addRadialNoise(columnOfSets,1,[],90020);
assert(isequal(size(noisySets),[3 1]));
assert(isequal(cellfun(@numel,noisySets),[2; 2; 4]));
fh = findall(groot,'Type','figure','Number',90020);
assert(numel(findall(fh,'Type','line'))==6); % each set as it was, and with the noise
