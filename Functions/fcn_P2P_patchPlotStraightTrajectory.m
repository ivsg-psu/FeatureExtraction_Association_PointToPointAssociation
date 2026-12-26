function fcn_P2P_patchPlotStraightTrajectory(timeHorizon, x0, vehicle, options)
% fcn_P2P_patchPlotStraightTrajectory
% Plots the straight path of a vehicle's CG, and of its left and right sides
%
% FORMAT:
%
%       fcn_P2P_patchPlotStraightTrajectory(timeHorizon, x0, vehicle, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      timeHorizon: [1x1] scalar, the time the path covers (s)
%
%      x0: the 4 x 1 starting state of the vehicle: x and y (m), heading
%      (rad), and speed (m/s), as for fcn_P2P_patchCheckStraightCollisions
%
%      vehicle: a structure with fields df, dr and w, as for
%      fcn_P2P_patchCheckStraightCollisions
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: the number of the figure to plot into. Default is []: a new
%      figure. If set to -1, skips any input checking or debugging.
%
% OUTPUTS:
%
%      (none)
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchPlotStraightTrajectory
%       for a full test suite.
%
% This function was written by Shashank Garikipati
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_07_06
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - corrected the header, which described another function
% - an empty figure number opens a new figure (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_plotStraightTrajectory, and brought to the form of the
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
    timeHorizon
    x0
    vehicle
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
    if ~isnumeric(timeHorizon) || ~isscalar(timeHorizon) || ~(timeHorizon>=0)
        error('P2P:patchPlotStraightTrajectory:badTime','timeHorizon must be one time (s), 0 or more.');
    end
    % Check the trajectory input
    if ~isnumeric(x0) || ~isequal(size(x0),[4 1])
        error('P2P:patchPlotStraightTrajectory:badState','x0 must be a 4 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchPlotStraightTrajectory:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchPlotStraightTrajectory:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchPlotStraightTrajectory:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchPlotStraightTrajectory:badVehicle','Vehicle width empty.');
    end
end

% The figure and the axes to plot into. This function's purpose is to plot,
% so without a figure number it makes a new figure
if isempty(options.FigNum) || flag_max_speed
    figHandle = figure;
else
    figHandle = figure(options.FigNum);
end
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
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

grid(axesHandle,'on')
hold(axesHandle,'on')
axis(axesHandle,'equal')
p0 = x0(1:2)';
h0 = x0(3);
vx = x0(4);

plot(axesHandle,p0(1),p0(2),'k*')

del_t = 0.01;
t = (0:del_t:timeHorizon)';
d = vx*t;
N = length(t);
pv = zeros(N,2);
pv(:,1) = d*cos(h0) + p0(1);
pv(:,2) = d*sin(h0) + p0(2);
% And plot the trajectory
plot(axesHandle,pv(:,1),pv(:,2),'k-.')

% plot outer limits of vehicle trajectory
plot(axesHandle,pv(:,1)-vehicle.dr*cos(h0)-vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)+vehicle.w/2*cos(h0),'b');
plot(axesHandle,pv(:,1)-vehicle.dr*cos(h0)+vehicle.w/2*sin(h0),pv(:,2)-vehicle.dr*sin(h0)-vehicle.w/2*cos(h0),'r');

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

% Nothing more to plot: plotting is what this function is for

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
