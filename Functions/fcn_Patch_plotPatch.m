function [h, hpts] = fcn_Patch_plotPatch(patchArray,varargin)
% fcn_Patch_plotPatch
% Plots a visual representation of the objects in a patch structure array
%
% FORMAT: 
%
%       [h,hpts] = fcn_Patch_plotPatch(patchArray,{fig_num},{indices},{flag_show_points})
%
% INPUTS:
%
%      patchStruct: a structure containing subfields of X and Y coordinates
%      in the following form
%           patchArray(i_patch).pointsX
%           patchArray(i_patch).pointsY
%      Note that i_patch denotes an array of patch structures. Each 
%      structure will be plotted separately.
%
%      (OPTIONAL INPUTS)
%      fig_num: a figure number to plot into
%      indices: a vector of indices indicating which patch objects to plot
%      flag_show_points: 1 to show the points of each patch as black stars;
%         0 (default) to keep them hidden. With this input, indices may be
%         given as [] to plot every patch
%
% OUTPUTS:
%
%      h: a vector of handles to the resulting patch objects plotted in
%         order of the indices (if provided)
%      hpts: a vector of handles to the points of each patch, in order of
%            the indices (if provided)
%
% DEPENDENCIES:
%
%      ## NOT CURRENTLY USED: fcn_Patch_checkInputsToFunctions
%
% EXAMPLES:
%      
%       See the script: script_test_fcn_Patch_plotPatch.m for a full test
%       suite. 
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu 

% Revision history:
%     2022_01_25
%     -- wrote the code
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     -- the points' handles (hpts) can be used again; they were all 0
%     -- added flag_show_points, to show the points
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     - an empty figure number opens a new figure (B022)

flag_do_debug = 0; % Flag to plot the results for debugging
flag_this_is_a_new_figure = 1; % Flag to check to see if this is a new figure
flag_check_inputs = 1; % Flag to perform input checking

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end


%% check input arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _       
%  |_   _|                 | |      
%    | |  _ __  _ __  _   _| |_ ___ 
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |                  
%              |_| 
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_check_inputs == 1
    % Are there the right number of inputs?
    if nargin < 1 || nargin > 4
        error('Incorrect number of input arguments')
    end
    
    % Check the data input
    % fcn_Path_checkInputsToFunctions(traversals, 'traversals');

end

% Did the user provide a figure number?
if 1 < nargin && ~isempty(varargin{1})
    fig_num = varargin{1};
    figure(fig_num);
    flag_this_is_a_new_figure = 0;
else    
    fig = figure;
    fig_num = fig.Number;
end

% Did the user provide a specific index vector?
if 3 == nargin || (4 == nargin && ~isempty(varargin{2}))
    idxVec = varargin{2};
else
    idxVec = (1:length(patchArray))';
end

% Does the user want to see the points?
flag_show_points = 0; % Default is to keep them hidden
if 4 == nargin && ~isempty(varargin{3})
    flag_show_points = varargin{3};
end
if flag_show_points
    pointsVisible = 'on';
else
    pointsVisible = 'off';
end

%% Main body of the code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
figure(fig_num);

% Check to see if hold is already on. If it is not, set a flag to turn it
% off after this function is over so it doesn't affect future plotting
flag_shut_hold_off = 0;
if ~ishold
    flag_shut_hold_off = 1;
    hold on
end

NumPatches = length(idxVec);
h = zeros(NumPatches,1);
hpts = zeros(NumPatches,1);
for i_patch= 1:NumPatches
    h(i_patch) = patch(patchArray(idxVec(i_patch)).pointsX,patchArray(idxVec(i_patch)).pointsY,patchArray(idxVec(i_patch)).color);
    % The points are made when the user wants to see them, or asks for their
    % handles. Hidden ones are kept out of legends (HandleVisibility)
    if flag_show_points || nargout > 1
        hpts(i_patch) = plot(patchArray(idxVec(i_patch)).pointsX,patchArray(idxVec(i_patch)).pointsY,'k*',...
            'Visible',pointsVisible,'HandleVisibility',pointsVisible);
    end
end

% Shut the hold off?
if flag_shut_hold_off
    hold off;
end

% Add labels? 
if flag_this_is_a_new_figure == 1
    axis equal
    grid on
    title('X vs Y')
    xlabel('X [m]')
    ylabel('Y [m]')
end

