function fcn_Points_plotLaneMarkers(path, fig_num)
% fcn_Points_plotLaneMarkers
% Plots a path, and a lane marker line on each side of it, 1.85 m away
% 
% FORMAT:
%
%      fcn_Points_plotLaneMarkers(path,fig_num)
%
% INPUTS:
%
%      path: a Nx2 vector of [X Y] path points, where N is the number of
%      points on the path, N >= 2.
%
%      fig_num: figure number where results are plotted
%
% OUTPUTS:
%
%      (none)
%
% EXAMPLES:
% 
% See the script: script_test_fcn_Points_plotLaneMarkers for a full test 
% suite.
%
% DEPENDENCIES:
%
%      fcn_Path_fillOffsetPathsAboutPath, from the PathClass library
%
% This function was written on 2022_07_19 by Shashank Garikipati
% Questions or comments? sbrennan@psu.edu

% Revision history:
%      2022_07_19
%      2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%      -- calls fcn_Path_fillOffsetPathsAboutPath, since the PathClass
%      function used before is deprecated and its inputs have changed
%      -- corrected the header, which described another function


flag_do_debug = 0; % Flag to plot the results for debugging
flag_check_inputs = 1; % Flag to perform input checking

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
% Are the input vectors the right shape?
if 1 == flag_check_inputs
    % Are there the right number of inputs?
    if 2 ~= nargin
        error('Incorrect number of input arguments')
    end
end

%% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% One marker line on each side of the path, 1.85 m from it. The [] keeps
% PathClass's own default for how corners are treated.
fcn_Path_fillOffsetPathsAboutPath(path,[1.85;-1.85],[],fig_num);
%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _                 
%  |  __ \     | |                
%  | |  | | ___| |__  _   _  __ _ 
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/ 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

end % Ends the function