function fcn_P2P_patchPlotCircularTrajectory(timeHorizon, x0, vehicle, options)
% fcn_P2P_patchPlotCircularTrajectory
% Plots the circular path of a vehicle's CG, the paths of its corners, and
% the vehicle where it starts
%
% FORMAT:
%
%       fcn_P2P_patchPlotCircularTrajectory(timeHorizon, x0, vehicle, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      timeHorizon: [1x1] scalar, the time the path covers (s)
%      x0: the 6 x 1 starting state of the vehicle: x and y (m), course
%          (rad), body slip angle (rad), speed (m/s), and path radius (m,
%          positive for a left turn), as for fcn_P2P_patchCheckCollisions
%      vehicle: a structure with fields df, dr and w, as for
%          fcn_P2P_patchCheckCollisions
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
%      fcn_P2P_patchCalcCircularTrajectoryGeometry
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchPlotCircularTrajectory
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
% 2026_12_24 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - fixed the first word of the file, which was "xfunction" and
%   stopped every call with an error
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - an empty figure number opens a new figure (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_plotCircularTrajectory, and brought to the form of the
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
        error('P2P:patchPlotCircularTrajectory:badTime','timeHorizon must be one time (s), 0 or more.');
    end
    % Check the trajectory input
    if ~isnumeric(x0) || ~isequal(size(x0),[6 1])
        error('P2P:patchPlotCircularTrajectory:badState','x0 must be a 6 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchPlotCircularTrajectory:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchPlotCircularTrajectory:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchPlotCircularTrajectory:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchPlotCircularTrajectory:badVehicle','Vehicle width empty.');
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
% Enumerate the body positions and directions
RR = 3; LR = 4; X = 1; Y = 2;

p0 = x0(1:2)';
CoG0 = x0(3);
a0 = x0(4);
vx = x0(5);
R = x0(6);

% Reset ranges on angles to avoid having to handle multiple wraps later in
% the code
while CoG0 < 0
  CoG0 = CoG0 + 2*pi;
end
while CoG0 > 2*pi
  CoG0 = CoG0 - 2*pi;
end
while a0 < 0
  a0 = a0 + 2*pi;
end
while a0 > 2*pi
  a0 = a0 - 2*pi;
end

% Plot a plus sign over the circle to make something akin to a CG symbol
plot(axesHandle,p0(1),p0(2),'k+','markersize',8)

% Calculate center point of vehicle trajectory circle
pc(1) = p0(1) + R*cos(CoG0+pi/2);
pc(2) = p0(2) + R*sin(CoG0+pi/2);

% Generate a circular trajectory for the given time horizon
del_t = 0.01;
t = (0:del_t:timeHorizon)';
theta = vx*t/R + CoG0 - sign(R)*pi/2;
N = length(t);
pv = zeros(N,2);
pv(:,1) = abs(R)*cos(theta) + pc(1);
pv(:,2) = abs(R)*sin(theta) + pc(2);
% Plot the circular vehicle CG trajectory
plot(axesHandle,pv(:,1),pv(:,2),'k-.')

% Calculate the various pertinent radii and corner points of the vehicle
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0,vehicle);

% Parse out which radii are which in the geometry
RinsideFront = sign(R)*radii(1);
RoutsideFront = sign(R)*radii(2);
Rmin = sign(R)*radii(6);
Rmax = sign(R)*radii(7);

% Output some descriptive information about the circular trajectory and the
% min and max radii cases
if flag_do_debug
  fprintf(1,"Min radius is %0.2f, max radius is %0.2f\n",Rmin,Rmax);
  locations = {'LF','RF','RR','LR','tangent'};
  fprintf(1,"Min radius on the %s point, max radius on the %s point\n",...
    locations{radiiFlags(1)},locations{radiiFlags(2)});
end

% Calculate the offset to the angular position based on the back end of the
% vehicle (in order to plot the extra portion of the clearance curves)
rear_angles = atan2(vehicleBB(RR:LR,Y)-pc(Y),vehicleBB(RR:LR,X)-pc(X));
% Depending on the travel direction, determine the angle to the rearmost
% point on the vehicle bounding obx
if R > 0
  [~,start_idx] = min(rear_angles);
  start_angle = rear_angles(start_idx);
  % Correct for cases where wrapping has caused a mis-ordering of the start
  % and end angles
  if theta(1) - start_angle > 2*pi
    start_angle = start_angle + 2*pi;
  end
  % Create the vector of points to plot the various radii
  theta_extra = start_angle:pi/180:CoG0 - pi/2;
else
  [~,start_idx] = max(rear_angles);
  start_angle = rear_angles(start_idx);
  % Correct for cases where wrapping has caused a mis-ordering of the start
  % and end angles
  if theta(1) - start_angle > pi
    start_angle = start_angle + 2*pi;
  end
  % Create the vector of points to plot the various radii
  theta_extra = start_angle:-pi/180:CoG0 + pi/2;
end
% Plot the min and max radii along with the radii for the front corners of
% the vehicle
plot(axesHandle,abs(RinsideFront)*cos(theta_extra) + pc(1),abs(RinsideFront)*sin(theta_extra) + pc(2),'-.','color',[0.7 0.7 0.7]);
plot(axesHandle,abs(RinsideFront)*cos(theta) + pc(1),abs(RinsideFront)*sin(theta) + pc(2),'-','color',[0.7 0.7 0.7]);
plot(axesHandle,abs(RoutsideFront)*cos(theta_extra) + pc(1),abs(RoutsideFront)*sin(theta_extra) + pc(2),'-.','color',[0.7 0.7 0.7]);
plot(axesHandle,abs(RoutsideFront)*cos(theta) + pc(1),abs(RoutsideFront)*sin(theta) + pc(2),'-','color',[0.7 0.7 0.7]);
plot(axesHandle,abs(Rmin)*cos(theta_extra) + pc(1),abs(Rmin)*sin(theta_extra) + pc(2),'r-.');
plot(axesHandle,abs(Rmin)*cos(theta) + pc(1),abs(Rmin)*sin(theta) + pc(2),'r-');
plot(axesHandle,abs(Rmax)*cos(theta_extra) + pc(1),abs(Rmax)*sin(theta_extra) + pc(2),'b-.');
plot(axesHandle,abs(Rmax)*cos(theta) + pc(1),abs(Rmax)*sin(theta) + pc(2),'b-');

fcn_INTERNAL_plotVehicle(p0,CoG0+a0,vehicle,axesHandle)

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

%% fcn_INTERNAL_plotVehicle
function fcn_INTERNAL_plotVehicle(pCG,heading,vehicle,axesHandle)

% Enumerate the body positions and directions
LF = 1; RF = 2; RR = 3; LR = 4; X = 1; Y = 2;

% Plot the CG location
plot(axesHandle,pCG(X),pCG(Y),'ko')
plot(axesHandle,pCG(X),pCG(Y),'k+')

% Compute the locations of the bounding box points by adding vectors to the
% CG. To move fore/aft, add df/dr at the heading angle or the heading angle
% - pi. To move left/right, add w/2 at the heading angle plus/minus pi/2.
vehicleBB(LF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading + pi/2);
vehicleBB(LF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading + pi/2);
vehicleBB(RF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading - pi/2);
vehicleBB(RF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading - pi/2);
vehicleBB(RR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading - pi/2);
vehicleBB(RR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading - pi/2);
vehicleBB(LR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading + pi/2);
vehicleBB(LR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading + pi/2);
% Plot the vehicle bounding box
plot(axesHandle,vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),'b-','linewidth',1);

body1Loc(1,1) = pCG(X) + (vehicle.df - 0)*cos(heading) - (((vehicle.w/2-(1/2)*vehicle.w/2))-0)*sin(heading);
body1Loc(1,2) = pCG(Y) + (vehicle.df - 0)*sin(heading) + (((vehicle.w/2-(1/2)*vehicle.w/2))-0)*cos(heading);
body1Loc(2,1) = pCG(X) + ((vehicle.df-(1/3.5)*vehicle.df) - 0)*cos(heading) - (vehicle.w/2-0)*sin(heading);
body1Loc(2,2) = pCG(Y) + ((vehicle.df-(1/3.5)*vehicle.df) - 0)*sin(heading) + (vehicle.w/2-0)*cos(heading);
body1Loc(3,1) = pCG(X) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - 0)*cos(heading) - (vehicle.w/2-0)*sin(heading);
body1Loc(3,2) = pCG(Y) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - 0)*sin(heading) + (vehicle.w/2-0)*cos(heading);
body1Loc(4,1) = pCG(X) + (-vehicle.dr - 0)*cos(heading) - ((vehicle.w/2-(1/2)*vehicle.w/2)-0)*sin(heading);
body1Loc(4,2) = pCG(Y) + (-vehicle.dr - 0)*sin(heading) + ((vehicle.w/2-(1/2)*vehicle.w/2)-0)*cos(heading);

body1Loc(5,1) = pCG(X) + (-vehicle.dr - 0)*cos(heading) - (((-vehicle.w/2+(1/2)*vehicle.w/2))-0)*sin(heading);
body1Loc(5,2) = pCG(Y) + (-vehicle.dr - 0)*sin(heading) + (((-vehicle.w/2+(1/2)*vehicle.w/2))-0)*cos(heading);
body1Loc(6,1) = pCG(X) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - 0)*cos(heading) - (-vehicle.w/2-0)*sin(heading);
body1Loc(6,2) = pCG(Y) + ((-vehicle.dr/2-(1/8)*vehicle.dr/2) - 0)*sin(heading) + (-vehicle.w/2-0)*cos(heading);
body1Loc(7,1) = pCG(X) + ((vehicle.df-(1/3.5)*vehicle.df) - 0)*cos(heading) - (-vehicle.w/2-0)*sin(heading);
body1Loc(7,2) = pCG(Y) + ((vehicle.df-(1/3.5)*vehicle.df) - 0)*sin(heading) + (-vehicle.w/2-0)*cos(heading);
body1Loc(8,1) = pCG(X) + (vehicle.df - 0)*cos(heading) - (((-vehicle.w/2+(1/2)*vehicle.w/2))-0)*sin(heading);
body1Loc(8,2) = pCG(Y) + (vehicle.df - 0)*sin(heading) + (((-vehicle.w/2+(1/2)*vehicle.w/2))-0)*cos(heading);
plot(axesHandle,body1Loc([1:end 1],1),body1Loc([1:end 1],2),'k','linewidth',1);


body2Loc(1,1) = pCG(X) + ((vehicle.df-(1/3)*vehicle.df) - 0)*cos(heading) - (vehicle.w/2-0)*sin(heading);
body2Loc(1,2) = pCG(Y) + ((vehicle.df-(1/3)*vehicle.df) - 0)*sin(heading) + (vehicle.w/2-0)*cos(heading);
body2Loc(2,1) = pCG(X) + ((vehicle.df-(1/3.8)*vehicle.df) - 0)*cos(heading) - ((vehicle.w/2-(1/2)*vehicle.w/2)-0)*sin(heading);
body2Loc(2,2) = pCG(Y) + ((vehicle.df-(1/3.8)*vehicle.df) - 0)*sin(heading) + ((vehicle.w/2-(1/2)*vehicle.w/2)-0)*cos(heading);
body2Loc(3,1) = pCG(X) + ((vehicle.df-(1/3.8)*vehicle.df) - 0)*cos(heading) - ((-vehicle.w/2+(1/2)*vehicle.w/2)-0)*sin(heading);
body2Loc(3,2) = pCG(Y) + ((vehicle.df-(1/3.8)*vehicle.df) - 0)*sin(heading) + ((-vehicle.w/2+(1/2)*vehicle.w/2)-0)*cos(heading);
body2Loc(4,1) = pCG(X) + ((vehicle.df-(1/3)*vehicle.df) - 0)*cos(heading) - ((-vehicle.w/2)-0)*sin(heading);
body2Loc(4,2) = pCG(Y) + ((vehicle.df-(1/3)*vehicle.df) - 0)*sin(heading) + ((-vehicle.w/2)-0)*cos(heading);

body2Loc(5,1) = pCG(X) + ((vehicle.df-(1/1.8)*vehicle.df) - 0)*cos(heading) - ((-vehicle.w/2+(1/4)*vehicle.w/2)-0)*sin(heading);
body2Loc(5,2) = pCG(Y) + ((vehicle.df-(1/1.8)*vehicle.df) - 0)*sin(heading) + ((-vehicle.w/2+(1/4)*vehicle.w/2)-0)*cos(heading);
body2Loc(6,1) = pCG(X) + ((vehicle.df-(1/1.8)*vehicle.df) - 0)*cos(heading) - ((vehicle.w/2-(1/4)*vehicle.w/2)-0)*sin(heading);
body2Loc(6,2) = pCG(Y) + ((vehicle.df-(1/1.8)*vehicle.df) - 0)*sin(heading) + ((vehicle.w/2-(1/4)*vehicle.w/2)-0)*cos(heading);

plot(axesHandle,body2Loc([1:end 1],1),body2Loc([1:end 1],2),'k','linewidth',1);

body3Loc(1,1) = pCG(X) + ((-vehicle.dr/6) - 0)*cos(heading) - ((vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*sin(heading);
body3Loc(1,2) = pCG(Y) + ((-vehicle.dr/6) - 0)*sin(heading) + ((vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*cos(heading);
body3Loc(2,1) = pCG(X) + ((-vehicle.dr/6) - 0)*cos(heading) - (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*sin(heading);
body3Loc(2,2) = pCG(Y) + ((-vehicle.dr/6) - 0)*sin(heading) + (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*cos(heading);
body3Loc(3,1) = pCG(X) + ((-vehicle.dr/1.5) - 0)*cos(heading) - (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*sin(heading);
body3Loc(3,2) = pCG(Y) + ((-vehicle.dr/1.5) - 0)*sin(heading) + (-(vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*cos(heading);
body3Loc(4,1) = pCG(X) + ((-vehicle.dr/1.4) - 0)*cos(heading) - (-0)*sin(heading);
body3Loc(4,2) = pCG(Y) + ((-vehicle.dr/1.4) - 0)*sin(heading) + (-0)*cos(heading);
body3Loc(5,1) = pCG(X) + ((-vehicle.dr/1.5) - 0)*cos(heading) - ((vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*sin(heading);
body3Loc(5,2) = pCG(Y) + ((-vehicle.dr/1.5) - 0)*sin(heading) + ((vehicle.w/2-(1.5/4)*vehicle.w/2)-0)*cos(heading);

plot(axesHandle,body3Loc([1:end 1],1),body3Loc([1:end 1],2),'k','linewidth',1);
end
