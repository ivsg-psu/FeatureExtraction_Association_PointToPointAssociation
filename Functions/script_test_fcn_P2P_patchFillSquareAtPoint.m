% script_test_fcn_P2P_patchFillSquareAtPoint.m
% tests fcn_P2P_patchFillSquareAtPoint.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_patchFillSquareAtPoint
%   % * First write of the script
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchFillSquareAtPoint, and brought to the form of the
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

%% DEMO case 10001: one square, not turned
figNum = 10001;

squareCenter = [10 20]; % the square's center, [X Y] (m)
squareAngle = 0;        % how far it is turned (rad)

squarePatch = fcn_P2P_patchFillSquareAtPoint(squareCenter, squareAngle);

fcn_P2P_patchPlotPatch(squarePatch, FigNum=figNum);
% The sides are 4 m long, so the corners are 2 m from the center in X and Y
assert(max(abs([squarePatch.pointsX squarePatch.pointsY] - [8 22; 8 18; 12 18; 12 22]),[],'all')<1e-9);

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

%% TEST case 20001: two squares, the second turned by 45 degrees
squarePatches = fcn_P2P_patchFillSquareAtPoint([0 0; 10 0], [0; pi/4]);
assert(numel(squarePatches)==2);
% Turned by 45 degrees, the corners are straight left, down, right and up
% from the center, at half the diagonal
halfDiagonal = 2*sqrt(2);
expectedCorners = [10-halfDiagonal 0; 10 -halfDiagonal; 10+halfDiagonal 0; 10 halfDiagonal];
assert(max(abs([squarePatches(2).pointsX squarePatches(2).pointsY] - expectedCorners),[],'all')<1e-9);

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_patchFillSquareAtPoint([0 0; 1 1], [0; pi/8], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchFillSquareAtPoint([1 2 3], 0), 'P2P:patchFillSquareAtPoint:badLocation'
    @() fcn_P2P_patchFillSquareAtPoint([1 2; 3 4], 0), 'P2P:patchFillSquareAtPoint:badOrientation'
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
[normalAnswers{:}] = fcn_P2P_patchFillSquareAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchFillSquareAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillSquareAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillSquareAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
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

%% BUG B023: the function printed its working values
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
printedText = evalc('fcn_P2P_patchFillSquareAtPoint([0 0],0);');
assert(isempty(printedText));

%% Fail conditions
if 1==0
    %% FAIL 1: no angle
    fcn_P2P_patchFillSquareAtPoint([0 0]);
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
