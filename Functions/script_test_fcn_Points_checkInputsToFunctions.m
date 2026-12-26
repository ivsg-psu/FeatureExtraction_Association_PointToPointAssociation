% script_test_fcn_Points_checkInputsToFunctions.m
% This is a script to exercise the function:
% fcn_Points_checkInputsToFunctions.m
%
% This script was written on 2026_12_25 by S. Brennan (drafted with Claude)
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_Points_checkInputsToFunctions
%   % * First write of the script
%   % * Each section can be run on its own
%   % * Added case B021

% TO-DO:
% (none)

%% Set up the workspace
close all

%% DEMO cases: figures start with 1

%% DEMO 10001: a path that is correct
examplePath = [0 0; 1 2; 3 4]; % N x 2 points, with at least two rows

fcn_Points_checkInputsToFunctions(examplePath, 'path'); % says nothing when the input is correct

%% DEMO 10002: a list of traversals that is correct
oneTraversal.X = [0; 1];       % x of each point (m)
oneTraversal.Y = [0; 0];       % y of each point (m)
oneTraversal.Z = [0; 0];       % z of each point (m)
oneTraversal.Station = [0; 1]; % distance along the traversal (m), always increasing
exampleData.traversal = {oneTraversal, oneTraversal};

fcn_Points_checkInputsToFunctions(exampleData, 'traversals');

%% TEST cases: figures start with 2

%% TEST 20001: wrong inputs are refused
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
fcn_Points_checkInputsToFunctions([0 0; 1 1], 'path2or3D');
fcn_Points_checkInputsToFunctions([0 0 0; 1 1 1], 'elevated_path');
fcn_Points_checkInputsToFunctions([0 0; 1 1; 2 2], 'paths');
fcn_Points_checkInputsToFunctions([0; 1], 'stations');

%% TEST 20003: wrong traversals are refused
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

%% TEST 20002: a wrong traversal inside a list is refused
oneTraversal = struct('X',[0; 1],'Y',[0; 0],'Z',[0; 0],'Station',[0; 1]);
wrongTraversal = oneTraversal;
wrongTraversal.Station = [1; 0]; % decreasing
wrongData.traversal = {oneTraversal, wrongTraversal};
errorText = fcn_INTERNAL_assertRefused(wrongData, 'traversals');
assert(contains(errorText,'strictly increasing'));

%% FAST cases: figures start with 8
% None: this function has no fast mode.

%% BUG cases

%% BUG B005: every list of traversals was refused
% The function called a PathClass function that no longer exists. DEMO
% 10002 fails if this comes back.

%% BUG B021: a wrong dataset, and a type that does not exist, were accepted
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
fcn_Points_checkInputsToFunctions([1 2], 'dataset'); % correct: says nothing
fcn_INTERNAL_assertRefused([1 2 3], 'dataset');       % three columns
errorText = fcn_INTERNAL_assertRefused([1 2], 'no such type');
assert(contains(errorText,'not known'));
errorText = fcn_INTERNAL_assertRefused([], 'station');
assert(contains(errorText,'station type'));

%% Fail conditions
if 1==0
    %% FAIL 1: a path with three columns
    fcn_Points_checkInputsToFunctions([0 0 0; 1 1 1], 'path');
end

%% Functions follow
function errorText = fcn_INTERNAL_assertRefused(wrongInput, typeName)
% Checks that the input is refused, and returns the error's text
errorText = '';
try
    fcn_Points_checkInputsToFunctions(wrongInput, typeName);
catch caughtError
    errorText = caughtError.message;
end
assert(~isempty(errorText));
end % Ends fcn_INTERNAL_assertRefused
