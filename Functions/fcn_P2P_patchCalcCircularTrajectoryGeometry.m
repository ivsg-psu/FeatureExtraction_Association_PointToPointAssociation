function [trajectoryRadii,boundingPoints,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0, vehicle, options)
% fcn_P2P_patchCalcCircularTrajectoryGeometry
% Evaluates the initial position and orientation of a vehicle that will
% traverse a circular trajectory. Returns relevant radii for the trajectory
% as well as the initial body bounding box points.
%
% ASSUMPTIONS:
%       1) The vehicle moves at constant speed along a circular trajectory.
%       2) The vehicle is represented by a bounding rectangle.
%       3) The vehicle slip angle is limited to [-90,90] degrees
%       4) A positive trajectory radius indicates CCW travel. Negative
%       indicates CW.
%
% FORMAT:
%
%       [trajectoryRadii,boundingPoints,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0, vehicle, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      x0: a 6 x 1 vector containing the starting (x,y) coordinates of the
%           vehicle, the initial course over ground (CoG), the body slip
%           angle, the longitudinal vehicle speed, and the signed
%           trajectory radius in (m,m), radians, radians, m/s, and m.
%           (Speed is not needed here, but is included for consistency with
%           other vehicle trajectory functions.)
%      vehicle: a structure containing the vehicle properties, which must
%           include fields df, dr, w for the vehicle CG-front bumper
%           distance, CG-rear bumper distance, and body width, in meters,
%           respectively.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot the vehicle where it starts, and the
%      smallest and largest radius. Default is []: no plot. If set to -1,
%      skips any input checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      trajectoryRadii: a 1 x 7 vector representing the relevant radii for
%           a vehicle traveling around a circular trajectory, all positive,
%           with the following elements:
%           (1) the radius upon which the left front corner travels
%           (2) the radius upon which the right front corner travels
%           (3) the radius upon which the right rear corner travels
%           (4) the radius upon which the left rear corner travels
%               (left is the inside of a left turn, where the trajectory
%               radius is positive, and the outside of a right turn)
%           (5) RinsideEdge: a scalar value representing the radius that is
%               tangent to the inside edge of the vehicle and is sometimes
%               the minimum clearance radius; NaN if the tangent point is
%               not on the vehicle's side
%           (6) Rmin: smallest radius on the circular trajectory that the
%               vehicle will "clear" and not collide with an obstacle
%               placed inside this radius
%           (7) Rmax: largest radius on the circular trajectory that the
%               vehicle will "clear" and not collide with an obstacle
%               placed outside of this radius
%      boundingPoints: a 4 x 2 matrix representing the locations of the
%           corners of the bounding box for the vehicle, in the same order:
%           left front, right front, right rear, left rear. If the tangent
%           point of (5) is on the vehicle's side, it is added as a 5th row
%      radiiFlags: a 1 x 2 vector that says which of the elements (1) to
%           (5) is the smallest radius, and which of (1) to (4) the largest
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchCalcCircularTrajectoryGeometry
%       for a full test suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_03_08
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - corrected the header: the outputs' order and sizes. No change to the
%   code
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_CalcCircularTrajectoryGeometry, and brought to the form of the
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
    % Check the trajectory input
    if ~isnumeric(x0) || ~isequal(size(x0),[6 1])
        error('P2P:patchCalcCircularTrajectoryGeometry:badState','x0 must be a 6 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure the trajectory isn't degenerate with a radius of zero
    if 0 == x0(6)
        error('P2P:patchCalcCircularTrajectoryGeometry:badState','Vehicle trajectory radius must have magnitude greater than zero');
    end
    % Make sure the vehicle slip angle is not above 90 degrees in magnitude
    if pi/2 < abs(x0(4))
        error('P2P:patchCalcCircularTrajectoryGeometry:badState','Vehicle slip angle must have magnitude less than pi/2 (90 degrees)');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchCalcCircularTrajectoryGeometry:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchCalcCircularTrajectoryGeometry:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchCalcCircularTrajectoryGeometry:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchCalcCircularTrajectoryGeometry:badVehicle','Vehicle width empty.');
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

% Break out some variables for easier referencing
p0 = x0(1:2);   % Initial location of the vehicle
CoG0 = x0(3);   % Initial course over ground (CoG) of the vehicle
a0 = x0(4);     % Vehicle body slip angle
R = x0(6);      % Magnitude of the radius of the circular trajectory

% Enumerate the body bounding box points for easier reading of the code
LF = 1;
RF = 2;
RR = 3;
LR = 4;
% Enumerate the directions in the matrices for easier reading of the code
X = 1;
Y = 2;

% Calculate center point of vehicle trajectory circle
pc(1) = p0(X) + R*cos(CoG0+pi/2);
pc(2) = p0(Y) + R*sin(CoG0+pi/2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% First, calculate the locations of each of the corner points of the
% vehicle
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Set up the vehicle corner points in standard position (facing along the
% positive x-axis)
boundingPointsNorm = [vehicle.df vehicle.w/2; vehicle.df -vehicle.w/2;...
    -vehicle.dr -vehicle.w/2; -vehicle.dr vehicle.w/2];

% Now, create a matrix to rotate points by the CoG and slip angle
rotMat = [cos(CoG0+a0) sin(CoG0+a0); -sin(CoG0+a0) cos(CoG0+a0)];
% Multiply each X,Y bounding box corner by the rotation matrix
boundingPointsRotated = (rotMat'*boundingPointsNorm')';

% Shift the bounding points so that the vehicle is centered at the initial
% point
boundingPoints(:,X) = boundingPointsRotated(:,X) + p0(X);
boundingPoints(:,Y) = boundingPointsRotated(:,Y) + p0(Y);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Next, calculate the radii associated with each location on the vehicle
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate the radius associated with each of the corners of the vehicle
% bounding box
trajectoryRadii(LF) = norm(boundingPoints(LF,:)-pc);
trajectoryRadii(RF) = norm(boundingPoints(RF,:)-pc);
trajectoryRadii(RR) = norm(boundingPoints(RR,:)-pc);
trajectoryRadii(LR) = norm(boundingPoints(LR,:)-pc);

% Compute the alpha associated with the min radius
if R >= 0
    pa = boundingPoints(LR,:); pb = boundingPoints(LF,:);
else
    pa = boundingPoints(RR,:); pb = boundingPoints(RF,:);
end

% Find the fraction of the distance from pa to pb at which the minimum
% radius is tangent to the line segment a-b
alpha = -((pa(X)-pc(X))*(pb(X)-pa(X)) + (pa(Y)-pc(Y))*(pb(Y)-pa(Y)))/((pb(X)-pa(X))^2 + (pb(Y)-pa(Y))^2);
% The fraction isn't bounded and can be greater than 1 or negative, which
% would indicate an intersection outside of the line segment limits, so
% only handle this case if it happens along the actual side of the vehicle.
if alpha < 1 && alpha > 0
    % Store the tangent point between the inner edge and the minimum radius
    boundingPoints(5,:) = pa + alpha*(pb-pa);
    % Add the point to the plot, if desired
    % Calculate and store the radius associated with this tangent point
    trajectoryRadii(5) = norm(boundingPoints(5,:)-pc);
else
    % If the tangent point lies outside of the vehicle, store a NaN for
    % this point
    trajectoryRadii(5) = NaN;
end

% Calculate the minimum radius, including the potential tangent point. The
% tangent point may not exist: its radius is then NaN, which min leaves out. Store the point that yielded the minimum radius for potential
% logical processing outside of this function.
[trajectoryRadii(6),radiiFlags(1)] = min(trajectoryRadii(1:5));
% Calculate the maximum radius and store the point that yielded the maximum
% radius for potential logical processing outside of this function.
[trajectoryRadii(7),radiiFlags(2)] = max(trajectoryRadii(1:4));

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
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    flag_was_held = ishold(axesHandle);
    hold(axesHandle,'on');
    plot(axesHandle, boundingPoints([1:4 1],1), boundingPoints([1:4 1],2), 'b-', 'LineWidth', 1);
    plot(axesHandle, p0(1), p0(2), 'k+');
    circleAngles = linspace(0,2*pi,361);
    plot(axesHandle, pc(1)+trajectoryRadii(6)*cos(circleAngles), pc(2)+trajectoryRadii(6)*sin(circleAngles), 'r-');
    plot(axesHandle, pc(1)+trajectoryRadii(7)*cos(circleAngles), pc(2)+trajectoryRadii(7)*sin(circleAngles), 'b-');
    axis(axesHandle,'equal');
    if ~flag_was_held
        hold(axesHandle,'off');
    end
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
