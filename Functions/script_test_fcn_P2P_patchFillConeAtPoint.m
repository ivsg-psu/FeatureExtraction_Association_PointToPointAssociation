% script_test_fcn_P2P_patchFillConeAtPoint.m
% tests fcn_P2P_patchFillConeAtPoint.m
%
% This script was written on 2022_07_18 by Shashank Garikipati
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2022_07_18 - Shashank Garikipati
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - no longer clears the command window: the lab's release check refuses that
% - added a case with known answers
% - added case B023
%   Clean up the workspace
%   close all
%   script_test_fcn_P2P_patchFillConeAtPoint.m
%   This is a script to exercise the function:
%   fcn_P2P_patchFillConeAtPoint.m
%   This script was written on 2022_07_05 by Shashank Garikipati
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchFillConeAtPoint, and brought to the form of the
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

%% DEMO case 10001: Create and plot a cone patch at [0,0] that is oriented at pi/8 angle
cone1 = fcn_P2P_patchFillConeAtPoint([0 0],[0]);
grid on
fcn_P2P_patchPlotPatch(cone1, FigNum=10001);      % Plot orange patch with figure number 1
axis([-2 2 -2 2]);
axis square

%% DEMO case 10002: Create and plot a cone patch at [0,0] that is oriented at pi/8 angle
cone2 = fcn_P2P_patchFillConeAtPoint([1 1],[pi/8]);
fcn_P2P_patchPlotPatch(cone2, FigNum=10002);      % Plot orange patch with figure number 1
grid on
axis([-2 2 -2 2]);
axis square

%% DEMO case 10003: Create and plot 6 cones
cones = fcn_P2P_patchFillConeAtPoint([0 0; 1 1; 1.5 0; 0.5 0.7; 0 1.5;1.5 1.5],[pi/4; pi/16; pi/8; 0; pi/18; -pi]);
fcn_P2P_patchPlotPatch(cones, FigNum=10003);      % Plot orange patch with figure number 1
axis([-0.5 2 -0.5 2]);
axis square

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

%% TEST case 20001: two cones with known places and sizes
% Each cone has 6 patches: the base, then five rings. The bases of all cones
% come first, then all first rings, and so on
twoCones = fcn_P2P_patchFillConeAtPoint([3 5; -1 2],[0; pi/4]);
assert(numel(twoCones)==12);
% The base is a square with sides of 0.36 m
baseLimits = [min(twoCones(1).pointsX) max(twoCones(1).pointsX) min(twoCones(1).pointsY) max(twoCones(1).pointsY)];
assert(max(abs(baseLimits - [2.82 3.18 4.82 5.18]))<1e-12);
% Turned by 45 degrees, it stands on a corner
baseLimits = [min(twoCones(2).pointsX) max(twoCones(2).pointsX) min(twoCones(2).pointsY) max(twoCones(2).pointsY)];
halfDiagonal = 0.18*sqrt(2);
assert(max(abs(baseLimits - [-1-halfDiagonal -1+halfDiagonal 2-halfDiagonal 2+halfDiagonal]))<1e-12);
% The first ring of the second cone has a radius of 0.15 m
ringXY = [twoCones(4).pointsX twoCones(4).pointsY];
assert(max(abs(vecnorm(ringXY - [-1 2],2,2) - 0.15))<1e-12);

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_patchFillConeAtPoint([0 0; 1 1], [0; pi/8], FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchFillConeAtPoint([1 2 3], 0), 'P2P:patchFillConeAtPoint:badLocation'
    @() fcn_P2P_patchFillConeAtPoint([1 2; 3 4], 0), 'P2P:patchFillConeAtPoint:badOrientation'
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
[normalAnswers{:}] = fcn_P2P_patchFillConeAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchFillConeAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillConeAtPoint([0 0; 1 1], [0; pi/8], FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchFillConeAtPoint([0 0; 1 1], [0; pi/8], FigNum=-1);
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
printedText = evalc('fcn_P2P_patchFillConeAtPoint([0 0],0);');
assert(isempty(printedText));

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
