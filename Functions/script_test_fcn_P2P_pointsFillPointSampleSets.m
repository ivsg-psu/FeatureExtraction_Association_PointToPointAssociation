% script_test_fcn_P2P_pointsFillPointSampleSets.m
% tests fcn_P2P_pointsFillPointSampleSets.m
%
% This function was adapted on 2022_01_12 by C. Beal from S. Brennan's
% script_test_fcn_Path_fillSamplePaths
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_01_12
% - adapted for XY datasets without path ordering
%
% 2022_07_01
% - added sections and two test examples
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - named after its function (it was script_test_fcn_P2P_pointsFillSampleSets)
% - checks the size of each set
% - each section can be run on its own
% - added a case with files
%   close all
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsFillPointSampleSets, and brought to the form of the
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

%% DEMO case 10001: The built-in sets
% Call the function to fill in an array of "dataset" type
datasets_array = fcn_P2P_pointsFillPointSampleSets;
assert(isequal(cellfun(@numel,datasets_array),2*[56 56 51]));
assert(all(cellfun(@(oneSet) size(oneSet,2)==2, datasets_array)));

%% DEMO case 10002: We can save one of these as a single "dataset"
datasets_array = fcn_P2P_pointsFillPointSampleSets;
single_path = {datasets_array{1}};

fcn_P2P_pointsPlotSetsXY(single_path, FigNum=10002);
text(single_path{1}(1,1),single_path{1}(1,2),'Start');

%% DEMO case 10003: illustrating the different XY points on different plots
datasets_array = fcn_P2P_pointsFillPointSampleSets;
for i_set = 1:length(datasets_array)
    fcn_P2P_pointsPlotSetsXY(datasets_array(i_set), FigNum=(i_set+10300));
    text(datasets_array{i_set}(1,1),datasets_array{i_set}(1,2),'Start');
end

%% DEMO case 10004: All plots on the same graph
datasets_array = fcn_P2P_pointsFillPointSampleSets;
fcn_P2P_pointsPlotSetsXY(datasets_array, FigNum=10004);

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

%% TEST case 20001: sets loaded from a file, and files that are refused
savedSets = {[1 2; 3 4],[5 6]};
fileName = [tempname '.mat'];
save(fileName,'savedSets');
removeFile = onCleanup(@() delete(fileName)); % the temporary file goes when the section ends
assert(isequal(fcn_P2P_pointsFillPointSampleSets(FileName=fileName),savedSets));

secondVariable = 1;
save(fileName,'savedSets','secondVariable'); % two variables: which one is meant?
for wrongFile = {fileName,'there_is_no_such_file.mat'}
    errorText = '';
    try
        fcn_P2P_pointsFillPointSampleSets(FileName=wrongFile{1});
    catch caughtError
        errorText = caughtError.message;
    end
    assert(~isempty(errorText));
end
clear removeFile

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_pointsFillPointSampleSets(FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsFillPointSampleSets(FileName=5), 'P2P:pointsFillPointSampleSets:badOption'
    @() fcn_P2P_pointsFillPointSampleSets(FileName='there_is_no_such_file.mat'), 'P2P:pointsFillPointSampleSets:noFile'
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
[normalAnswers{:}] = fcn_P2P_pointsFillPointSampleSets(FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_pointsFillPointSampleSets(FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsFillPointSampleSets(FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_pointsFillPointSampleSets(FigNum=-1);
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
