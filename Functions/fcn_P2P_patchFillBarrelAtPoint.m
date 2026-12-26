function barrelPatch = fcn_P2P_patchFillBarrelAtPoint(xylocation, orientation, options)
% fcn_P2P_patchFillBarrelAtPoint
% Makes the patches of a construction barrel, seen from above, at each
% location given
%
% FORMAT:
%
%       barrelPatch = fcn_P2P_patchFillBarrelAtPoint(xylocation, orientation, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      xylocation: [Nx2] matrix of [x y] points (m), the location of each
%      barrel
%
%      orientation: [Nx1] vector, how far each barrel is turned (rad)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the barrels. Default is []: no plot.
%      If set to -1, skips any input checking or debugging, and plots
%      nothing.
%
% OUTPUTS:
%
%      barrelPatch: a structure array of patches, 6 per barrel: the outline,
%      4 rings, and the handle. The outlines of all barrels come first, then
%      all first rings, and so on
%
% DEPENDENCIES:
%
%      fcn_P2P_patchPlotPatch
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchFillBarrelAtPoint
%       for a full test suite.
%
% This function was written on 2022_07_05 by Shashank Garikipati
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2020_01_28
% - wrote the code
%
% 2022_08_08 - George Bodenschatz
% - Added visual detail to barrels
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_fillBarrelAtPoint, and brought to the form of the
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
        error('P2P:patchFillBarrelAtPoint:badLocation','xylocation must be an N x 2 matrix of [x y] points.');
    end
    if ~isnumeric(orientation) || size(orientation,1)~=size(xylocation,1)
        error('P2P:patchFillBarrelAtPoint:badOrientation','orientation must have one row (rad) per location.');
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

barrelPatch = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});

for i = 1:size(xylocation,1)
    barrelPatch(i).color = [1 .65 0];
    barrelPatch(i+size(xylocation,1)).color = [1 1 1];
    barrelPatch(i+2*size(xylocation,1)).color = [1 .65 0];
    barrelPatch(i+3*size(xylocation,1)).color = [1 1 1];
    barrelPatch(i+4*size(xylocation,1)).color = [1 .65 0];
    barrelPatch(i+5*size(xylocation,1)).color = [0 0 0];
    r = 0.2;

    p1_x = (-r/(sqrt(2)+1));
    p1_y = -r;

    p2_x = -r;
    p2_y = (-r/(sqrt(2)+1));

    p3_x = -r;
    p3_y = (r/(sqrt(2)+1));

    p4_x = (-r/(sqrt(2)+1));
    p4_y = r;

    p5_x = (r/(sqrt(2)+1));
    p5_y = r;

    p6_x = r;
    p6_y = (r/(sqrt(2)+1));

    p7_x = r;
    p7_y = -(r/(sqrt(2)+1));

    p8_x = (r/(sqrt(2)+1));
    p8_y = -r;

        rectp1_x = 0.03;
    rectp1_y = 0.01;

    rectp2_x = -0.03;
    rectp2_y = 0.01;

    rectp3_x = -0.03;
    rectp3_y = -0.01;

    rectp4_x = 0.03;
    rectp4_y = -0.01;

    t = linspace(0,2*pi);

    rot_mat = [cos(orientation(i)) -sin(orientation(i)); sin(orientation(i)) cos(orientation(i))];

    xyoctagonpoints = rot_mat*[p1_x p2_x p3_x p4_x p5_x p6_x p7_x p8_x; p1_y p2_y p3_y p4_y p5_y p6_y p7_y p8_y];
    xycirclepoints = [cos(t);sin(t)];
    xyrectanglepoints = rot_mat*[rectp1_x rectp2_x rectp3_x rectp4_x; rectp1_y rectp2_y rectp3_y rectp4_y];

    barrelPatch(i).pointsX = (xyoctagonpoints(1,:))' + xylocation(i,1);
    barrelPatch(i).pointsY = (xyoctagonpoints(2,:))' + xylocation(i,2);
    barrelPatch(i+size(xylocation,1)).pointsX = ((r-.01)*xycirclepoints(1,:))' + xylocation(i,1);
    barrelPatch(i+size(xylocation,1)).pointsY = ((r-.01)*xycirclepoints(2,:))' + xylocation(i,2);
    barrelPatch(i+2*size(xylocation,1)).pointsX = ((r-.025)*xycirclepoints(1,:))' + xylocation(i,1);
    barrelPatch(i+2*size(xylocation,1)).pointsY = ((r-.025)*xycirclepoints(2,:))' + xylocation(i,2);
    barrelPatch(i+3*size(xylocation,1)).pointsX = ((r-.04)*xycirclepoints(1,:))' + xylocation(i,1);
    barrelPatch(i+3*size(xylocation,1)).pointsY = ((r-.04)*xycirclepoints(2,:))' + xylocation(i,2);
    barrelPatch(i+4*size(xylocation,1)).pointsX = ((r-.055)*xycirclepoints(1,:))' + xylocation(i,1);
    barrelPatch(i+4*size(xylocation,1)).pointsY = ((r-.055)*xycirclepoints(2,:))' + xylocation(i,2);
    barrelPatch(i+5*size(xylocation,1)).pointsX = (xyrectanglepoints(1,:))' + xylocation(i,1);
    barrelPatch(i+5*size(xylocation,1)).pointsY = (xyrectanglepoints(2,:))' + xylocation(i,2);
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
    fcn_P2P_patchPlotPatch(barrelPatch,FigNum=figNum);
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
