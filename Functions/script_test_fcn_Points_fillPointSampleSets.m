% script_test_fcn_Points_fillPointSampleSets.m
% This is a script to exercise the function:
% fcn_Points_fillPointSampleSets.m

% This function was adapted on 2022_01_12 by C. Beal from S. Brennan's
% script_test_fcn_Path_fillSamplePaths
% Questions or comments? sbrennan@psu.edu

%% Revision history
% 2022_01_12
% -- adapted for XY datasets without path ordering
% 2022_07_01
% -- added sections and two test examples
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% -- named after its function (it was script_test_fcn_Points_fillSampleSets)
% -- checks the size of each set
% - each section can be run on its own
% - added a case with files

close all
%% Setup

% Call the function to fill in an array of "dataset" type
datasets_array = fcn_Points_fillPointSampleSets;
assert(isequal(cellfun(@numel,datasets_array),2*[56 56 51]));
assert(all(cellfun(@(oneSet) size(oneSet,2)==2, datasets_array)));


%% Example 1
% We can save one of these as a single "dataset"

datasets_array = fcn_Points_fillPointSampleSets;
single_path = {datasets_array{1}};

fcn_Points_plotSetsXY(single_path,1);
text(single_path{1}(1,1),single_path{1}(1,2),'Start');


%% Example 2
% illustrating the different XY points on different plots

datasets_array = fcn_Points_fillPointSampleSets;
for i_set = 1:length(datasets_array)
    fcn_Points_plotSetsXY(datasets_array(i_set),(i_set+1));
    text(datasets_array{i_set}(1,1),datasets_array{i_set}(1,2),'Start');
end

%% Example 3
% All plots on the same graph

datasets_array = fcn_Points_fillPointSampleSets;
fcn_Points_plotSetsXY(datasets_array,5);

%% TEST: sets loaded from a file, and files that are refused
savedSets = {[1 2; 3 4],[5 6]};
fileName = [tempname '.mat'];
save(fileName,'savedSets');
removeFile = onCleanup(@() delete(fileName)); % the temporary file goes when the section ends
assert(isequal(fcn_Points_fillPointSampleSets(fileName),savedSets));

secondVariable = 1;
save(fileName,'savedSets','secondVariable'); % two variables: which one is meant?
for wrongFile = {fileName,'there_is_no_such_file.mat'}
    errorText = '';
    try
        fcn_Points_fillPointSampleSets(wrongFile{1});
    catch caughtError
        errorText = caughtError.message;
    end
    assert(~isempty(errorText));
end
clear removeFile


