function fcn_P2P_patchPlotCircularCollisions(x0, vehicle, patchArray, collAngle, collLoc, options)
% fcn_P2P_patchPlotCircularCollisions
% Plots a vehicle on a circular path at the moment it hits each object, or
% passes closest to it
%
% FORMAT:
%
%       fcn_P2P_patchPlotCircularCollisions(x0, vehicle, patchArray, collAngle, collLoc, ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      x0: the 6 x 1 starting state of the vehicle, as for
%           fcn_P2P_patchCheckCollisions
%      vehicle: a structure with fields df, dr and w, as for
%           fcn_P2P_patchCheckCollisions
%      patchArray: a structure array with N objects
%      collAngle: an N x 1 vector of angles to the collisions, the third
%           output of fcn_P2P_patchCheckCollisions
%      collLoc: an N x 2 matrix of collision locations, its fourth output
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
%       script_test_fcn_P2P_patchPlotCircularCollisions
%       for a full test suite.
%
% This function was written by Shashank Garikipati
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_07_12
% - wrote the code
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - draws every object's collision when the objects are given as a
%   column; before, only the first was drawn
% - corrected the header, which described another function
% - an empty figure number opens a new figure (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_plotCircularCollisions, and brought to the form of the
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
    patchArray
    collAngle
    collLoc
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
        error('P2P:patchPlotCircularCollisions:badState','x0 must be a 6 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchPlotCircularCollisions:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchPlotCircularCollisions:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchPlotCircularCollisions:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchPlotCircularCollisions:badVehicle','Vehicle width empty.');
    end
    if numel(collAngle)~=numel(patchArray) || ~isequal(size(collLoc),[numel(patchArray) 2])
        error('P2P:patchPlotCircularCollisions:badCollisions','collAngle must hold one angle per object, and collLoc one [X Y] row per object.');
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
p0 = x0(1:2);
CoG0 = x0(3);
a0 = x0(4);
R = x0(6);

pc(1) = p0(1) + R*cos(CoG0+pi/2);
pc(2) = p0(2) + R*sin(CoG0+pi/2);

% The angle at which the vehicle starts, as seen from the center
startAngle = CoG0 - sign(R)*pi/2;

% Iterate over all of objects
for obstacleInd = 1:numel(patchArray)
    % Determine the vehicle heading at the point of collision or near miss
    % using the angle of the initial vehicle position, startAngle
    collHeading = startAngle + sign(R)*collAngle(obstacleInd) + (pi/2+a0);
    % Determine the CG location at the point of collision or near miss
    collCG = [abs(R)*cos(startAngle + sign(R)*collAngle(obstacleInd)) ...
              abs(R)*sin(startAngle + sign(R)*collAngle(obstacleInd))] + pc;
    % Plot the vehicle body in the position of the collision or near miss
    fcn_INTERNAL_plotVehicle(collCG,collHeading,vehicle,R,axesHandle)

    % Plot the collision or closest clearance point
    plot(axesHandle,collLoc(obstacleInd,1),collLoc(obstacleInd,2),'r*')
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
function fcn_INTERNAL_plotVehicle(pCG,heading,vehicle,R,axesHandle)

% Enumerate the body positions and directions
LF = 1; RF = 2; RR = 3; LR = 4; X = 1; Y = 2;

% Plot the CG location
plot(axesHandle,pCG(X),pCG(Y),'ko')
plot(axesHandle,pCG(X),pCG(Y),'k+')

if R < 0
    heading = heading + pi;
end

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
% Plot the vehicle bounding box
plot(axesHandle,vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),'b-','linewidth',1);
end
