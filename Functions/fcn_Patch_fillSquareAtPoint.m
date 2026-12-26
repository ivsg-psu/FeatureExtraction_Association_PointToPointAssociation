function [squarePatch] = fcn_Patch_fillSquareAtPoint(xylocation,orientation)
% fcn_Patch_fillSquareAtPoint
% Makes a square patch, with sides of 4 m, at each location given. It plots
% nothing: use fcn_Patch_plotPatch for that
%
% FORMAT:
%
%       squarePatch = fcn_Patch_fillSquareAtPoint(xylocation,orientation)
%
% INPUTS:
%      xylocation: [Nx2] matrix of [x y] points (m), the center of each square
%      orientation: [Nx1] vector, how far each square is turned (rad)
%
% OUTPUTS:
%
%      squarePatch: a structure array of patches, 1 per square
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_Patch_fillSquareAtPoint.m for a full
%       test suite.
%
% This function was written on 2022_07_05 by Shashank Garikipati

% Revision history:
%      2020_01_28
%      -- wrote the code
%      2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%      -- corrected the header, which described another function
%      - prints nothing (B023)

flag_do_debug = 0; % Flag to plot the results for debugging
flag_check_inputs = 1; % Flag to perform input checking

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end


%% check input arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_check_inputs == 1
    % Are there the right number of inputs?
    if  nargin > 2 || nargin < 2
        error('Incorrect number of input arguments')
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% create new cell structure for barrel information
squarePatch = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

for i = 1:size(xylocation,1)
    squarePatch(i).color = [1 .65 0];
    s = 4;
    
    p1_x = -s/2;
    p1_y = s/2;

    p2_x = -s/2;
    p2_y = -s/2;

    p3_x = s/2;
    p3_y = -s/2;

    p4_x = s/2;
    p4_y = s/2;
    
    
    rot_mat = [cos(orientation(i)) -sin(orientation(i)); sin(orientation(i)) cos(orientation(i))];
    
    xypoints = rot_mat*[p1_x p2_x p3_x p4_x; p1_y p2_y p3_y p4_y];
    
    squarePatch(i).pointsX = [xypoints(1,:)]' + xylocation(i,1);
    squarePatch(i).pointsY = [xypoints(2,:)]' + xylocation(i,2);
end

