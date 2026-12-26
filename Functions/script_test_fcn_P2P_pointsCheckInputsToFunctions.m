% script_test_fcn_P2P_pointsCheckInputsToFunctions.m
% tests fcn_P2P_pointsCheckInputsToFunctions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_P2P_pointsCheckInputsToFunctions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B021
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_pointsCheckInputsToFunctions, and brought to the form of the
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

%% DEMO case 10001: a path that is correct
examplePath = [0 0; 1 2; 3 4]; % N x 2 points, with at least two rows

fcn_P2P_pointsCheckInputsToFunctions(examplePath, 'path'); % says nothing when the input is correct

%% DEMO case 10002: a list of traversals that is correct
oneTraversal.X = [0; 1];       % x of each point (m)
oneTraversal.Y = [0; 0];       % y of each point (m)
oneTraversal.Z = [0; 0];       % z of each point (m)
oneTraversal.Station = [0; 1]; % distance along the traversal (m), always increasing
exampleData.traversal = {oneTraversal, oneTraversal};

fcn_P2P_pointsCheckInputsToFunctions(exampleData, 'traversals');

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

%% TEST case 20001: wrong inputs are refused
fcn_INTERNAL_assertRefused([0 0 0; 1 1 1], 'path');  % three columns
fcn_INTERNAL_assertRefused([0 0], 'path');           % one row
fcn_INTERNAL_assertRefused([0 0; 1 1], 'paths');     % needs three rows
fcn_INTERNAL_assertRefused([1 2], 'station');        % needs one column
fcn_INTERNAL_assertRefused(1, 'stations');           % needs two rows

fcn_INTERNAL_assertRefused([0 0], 'path2or3D');      % one row
fcn_INTERNAL_assertRefused([0; 1], 'path2or3D');     % one column
fcn_INTERNAL_assertRefused([0 0 0], 'elevated_path');     % one row
fcn_INTERNAL_assertRefused([0 0; 1 1], 'elevated_path');  % two columns
fcn_INTERNAL_assertRefused('text', 'dataset');       % not numbers
% The same types, given right, say nothing
fcn_P2P_pointsCheckInputsToFunctions([0 0; 1 1], 'path2or3D');
fcn_P2P_pointsCheckInputsToFunctions([0 0 0; 1 1 1], 'elevated_path');
fcn_P2P_pointsCheckInputsToFunctions([0 0; 1 1; 2 2], 'paths');
fcn_P2P_pointsCheckInputsToFunctions([0; 1], 'stations');

%% TEST case 20002: wrong traversals are refused
goodTraversal = struct('X',[0; 1],'Y',[0; 0],'Z',[0; 0],'Station',[0; 1]);
fcn_INTERNAL_assertRefused(rmfield(goodTraversal,'Z'), 'traversal'); % a field is missing
wrongTraversal = goodTraversal;
wrongTraversal.X = {0; 1}; % not numbers
fcn_INTERNAL_assertRefused(wrongTraversal, 'traversal');
wrongTraversal.X = [0 0; 1 1]; % two columns
fcn_INTERNAL_assertRefused(wrongTraversal, 'traversal');
wrongTraversal.X = [0; 1; 2]; % longer than the others
fcn_INTERNAL_assertRefused(wrongTraversal, 'traversal');
fcn_INTERNAL_assertRefused(goodTraversal, 'traversals'); % not a list

%% TEST case 20003: a wrong traversal inside a list is refused
oneTraversal = struct('X',[0; 1],'Y',[0; 0],'Z',[0; 0],'Station',[0; 1]);
wrongTraversal = oneTraversal;
wrongTraversal.Station = [1; 0]; % decreasing
wrongData.traversal = {oneTraversal, wrongTraversal};
errorText = fcn_INTERNAL_assertRefused(wrongData, 'traversals');
assert(contains(errorText,'strictly increasing'));

%% TEST case 20004: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_pointsCheckInputsToFunctions([1 2], 5), 'P2P:pointsCheckInputsToFunctions:badType'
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

% (none)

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

%% BUG B005: every list of traversals was refused
% The function called a PathClass function that no longer exists. DEMO
% 10002 fails if this comes back.

%% BUG B021: a wrong dataset, and a type that does not exist, were accepted
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
fcn_P2P_pointsCheckInputsToFunctions([1 2], 'dataset'); % correct: says nothing
fcn_INTERNAL_assertRefused([1 2 3], 'dataset');       % three columns
errorText = fcn_INTERNAL_assertRefused([1 2], 'no such type');
assert(contains(errorText,'not known'));
errorText = fcn_INTERNAL_assertRefused([], 'station');
assert(contains(errorText,'station type'));

%% Fail conditions
if 1==0
    %% FAIL 1: a path with three columns
    fcn_P2P_pointsCheckInputsToFunctions([0 0 0; 1 1 1], 'path');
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

function errorText = fcn_INTERNAL_assertRefused(wrongInput, typeName)
% Checks that the input is refused, and returns the error's text
errorText = '';
try
    fcn_P2P_pointsCheckInputsToFunctions(wrongInput, typeName);
catch caughtError
    errorText = caughtError.message;
end
assert(~isempty(errorText));
end % Ends fcn_INTERNAL_assertRefused
