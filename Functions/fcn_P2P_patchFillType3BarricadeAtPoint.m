function type3Barricade = fcn_P2P_patchFillType3BarricadeAtPoint(xylocation, orientation, options)
% fcn_P2P_patchFillType3BarricadeAtPoint
% Makes the patches of a type 3 barricade, seen from above, at each location
% given.
%
% FORMAT:
%
%       type3Barricade = fcn_P2P_patchFillType3BarricadeAtPoint(xylocation, orientation, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      xylocation: [Nx2] matrix of [x y] points (m), the center of each
%      barricade
%      orientation: [Nx1] vector, how far each barricade is turned (rad)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the barricades. Default is []: no
%      plot. If set to -1, skips any input checking or debugging, and plots
%      nothing.
%
% OUTPUTS:
%
%      type3Barricade: a structure array of patches, 3 per barricade: its
%      two stands, then its board
%
% DEPENDENCIES:
%
%      fcn_P2P_patchPlotPatch
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchFillType3BarricadeAtPoint
%       for a full test suite.
%
% This function was written on 2022_07_15 by Shashank Garikipati
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2020_07_15
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - corrected the name on the first line and the header, which named
%   other functions
% - prints nothing (B023)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_fillType3BarricadeAtPoint, and brought to the form of the
%   IVSG template: optional inputs are given as Name=Value pairs, inputs
%   are checked with their own messages, and FigNum=-1 skips the checks

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_P2P_FLAG_CHECK_INPUTS environment variable.
arguments
    xylocation
    orientation
    options.FigNum = []
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_P2P_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_P2P_FLAG_CHECK_INPUTS");
    MATLABFLAG_P2P_FLAG_DO_DEBUG = getenv("MATLABFLAG_P2P_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_P2P_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_P2P_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_P2P_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_P2P_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____                   _
%   |_   _|                 | |
%     | |  _ __  _ __  _   _| |_ ___
%     | | | '_ \| '_ \| | | | __/ __|
%    _| |_| | | | |_) | |_| | |_\__ \
%   |_____|_| |_| .__/ \__,_|\__|___/
%               | |
%               |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if 0==flag_max_speed && flag_check_inputs
    if ~isnumeric(xylocation) || size(xylocation,2)~=2
        error('P2P:patchFillType3BarricadeAtPoint:badLocation','xylocation must be an N x 2 matrix of [x y] points.');
    end
    if ~isnumeric(orientation) || size(orientation,1)~=size(xylocation,1)
        error('P2P:patchFillType3BarricadeAtPoint:badOrientation','orientation must have one row (rad) per location.');
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is no plots
if (0==flag_max_speed) && ~isempty(options.FigNum)
    figNum = options.FigNum;
    flag_do_plots = 1;
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    __  __       _
%   |  \/  |     (_)
%   | \  / | __ _ _ _ __
%   | |\/| |/ _` | | '_ \
%   | |  | | (_| | | | | |
%   |_|  |_|\__,_|_|_| |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

type3Barricade = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

for i = 1:size(xylocation,1)
    type3Barricade(i).color = [.5 .5 .5];
    type3Barricade(i+size(xylocation,1)).color = [.5 .5 .5];
    type3Barricade(i+2*size(xylocation,1)).color = [1 .65 0];

    height = 0.1;
    width = 1.2;
    standheight = 1;
    standwidth = .05;

    p1_x = -width/2;
    p1_y = -height/2;

    p2_x = -width/2;
    p2_y = height/2 ;

    p3_x = width/2;
    p3_y = height/2;

    p4_x = width/2;
    p4_y = -height/2;

    stand1p1_x = width/2;
    stand1p1_y = standheight/2;

    stand1p2_x = width/2;
    stand1p2_y = -standheight/2;

    stand1p3_x = width/2 - standwidth;
    stand1p3_y = -standheight/2;

    stand1p4_x = width/2 - standwidth;
    stand1p4_y = standheight/2;

    stand2p1_x = -width/2;
    stand2p1_y = standheight/2;

    stand2p2_x = -width/2;
    stand2p2_y = -standheight/2;

    stand2p3_x = -(width/2 - standwidth);
    stand2p3_y = -standheight/2;

    stand2p4_x = -(width/2 - standwidth);
    stand2p4_y = standheight/2;

    rot_mat = [cos(orientation(i)) -sin(orientation(i)); sin(orientation(i)) cos(orientation(i))];

    xypoints = rot_mat*[p1_x p2_x p3_x p4_x; p1_y p2_y p3_y p4_y];
    xystand1points = rot_mat*[stand1p1_x stand1p2_x stand1p3_x stand1p4_x; stand1p1_y stand1p2_y stand1p3_y stand1p4_y];
    xystand2points = rot_mat*[stand2p1_x stand2p2_x stand2p3_x stand2p4_x; stand2p1_y stand2p2_y stand2p3_y stand2p4_y];

    type3Barricade(i).pointsX = (xystand2points(1,:))' + xylocation(i,1);
    type3Barricade(i).pointsY = (xystand2points(2,:))' + xylocation(i,2);
    type3Barricade(i+size(xylocation,1)).pointsX = (xystand1points(1,:))' + xylocation(i,1);
    type3Barricade(i+size(xylocation,1)).pointsY = (xystand1points(2,:))' + xylocation(i,2);
    type3Barricade(i+2*size(xylocation,1)).pointsX = (xypoints(1,:))' + xylocation(i,1);
    type3Barricade(i+2*size(xylocation,1)).pointsY = (xypoints(2,:))' + xylocation(i,2);
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____       _
%   |  __ \     | |
%   | |  | | ___| |__  _   _  __ _
%   | |  | |/ _ \ '_ \| | | |/ _` |
%   | |__| |  __/ |_) | |_| | (_| |
%   |_____/ \___|_.__/ \__,_|\__, |
%                             __/ |
%                            |___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Debug
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plots
    fcn_P2P_patchPlotPatch(type3Barricade,FigNum=figNum);
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    ______                _   _
%   |  ____|              | | (_)
%   | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%   |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%   | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%   |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (none)
