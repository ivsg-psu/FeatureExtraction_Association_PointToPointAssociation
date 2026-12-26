% script_test_fcn_Points_plotSetsXY.m
% This is a script to exercise the function:
% fcn_Points_plotSetsXY.m
% This script was written on 2022_7_1 by Shashank Garikipati

%% Revision 
% -- Shashank Garikipati
% -- First write of code
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - added case B004 (2026_12_24); each section can be run on its own

close all
%% Example 1
% Plots XY positions of one dataset
fig_num = 1;

dataset = {};

dataset{1} = [1,21;
              2,2;
              3,3;
              4,1;
              5,4;
              6,32;
              7,0.5];

fcn_Points_plotSetsXY(dataset,fig_num)

%% Example 2
% Plots XY positions of three datasets

dataset2 = {};
dataset2{1} = [1,21;
              2,2;
              3,3;
              4,1;
              5,4;
              6,32;
              7,0.5];

dataset2{2} = dataset2{1}*1.8+0.3;

dataset2{3} = [9,2;
              8,0;
              2,5;
              1,1;
              6,4;
              10,31;
              2,1];

fcn_Points_plotSetsXY(dataset2,2)

%% Example 3
% Plots from a sample data set inside fcn_Points_fillPointSampleSets

fig_num = 3;
datasets3 = fcn_Points_fillPointSampleSets;

fcn_Points_plotSetsXY(datasets3,fig_num);

for i_set = 1:length(datasets3)
    text(datasets3{i_set}(1,1),datasets3{i_set}(1,2),'Start');
end

%% BUG B004: an empty figure number
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% This stopped with an error. It now opens a new figure, the same as leaving
% the figure number out.
dataset = {[1 21; 2 2; 3 3]};
figuresBefore = numel(findall(groot,'Type','figure'));
h = fcn_Points_plotSetsXY(dataset,[]);
assert(numel(findall(groot,'Type','figure'))==figuresBefore+1);
plottedLine = handle(h);
assert(isequal([plottedLine.XData' plottedLine.YData'],dataset{1}));

