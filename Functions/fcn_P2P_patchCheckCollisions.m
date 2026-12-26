function [collFlag,time,angle,collLoc,clearance,bodyLoc] = fcn_P2P_patchCheckCollisions(x0, vehicle, patchArray, options)
% fcn_P2P_patchCheckCollisions
% Evaluates a circular vehicle trajectory against a series of patches to
% determine whether there will be collisions between the vehicle and the
% outline of any of the patch objects.
%
% ASSUMPTIONS:
%       1) The vehicle moves at constant speed along a circular trajectory.
%       2) The vehicle is represented by a bounding rectangle.
%       3) A positive trajectory radius indicates CCW travel. Negative
%       indicates CW.
%
% FORMAT:
%
%       [collFlag,time,angle,collLoc,clearance,bodyLoc] = fcn_P2P_patchCheckCollisions(x0, vehicle, patchArray, ...
%           (TimeHorizon=timeHorizon), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      x0: a 6 x 1 vector containing the starting (x,y) coordinates of the
%           vehicle, the initial course, the body slip angle, the
%           longitudinal vehicle speed, and the signed trajectory radius in
%           (m,m), radians, radians, m/s, and m.
%      vehicle: a structure containing the vehicle properties, which must
%           include fields df, dr, w for the vehicle CG-front bumper
%           distance, CG-rear bumper distance, and body width, in meters,
%           respectively.
%      patchArray: a structure array defining the objects with which the
%           vehicle could potentially collide
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      TimeHorizon: how long the plotted path is (s). Default is []: until
%      the last collision or closest approach.
%
%      FigNum: a figure number to plot the path, the objects, and the
%      vehicle at each collision or closest approach. Default is []: no
%      plot. If set to -1, skips any input checking or debugging, and plots
%      nothing.
%
% OUTPUTS:
%
%      collFlag: an N x 1 vector of flags denoting whether there is a
%           collision with each of the objects
%      time: an N x 1 vector of collision times, where N is the number of
%           patch objects: 0 if the vehicle overlaps the object at the
%           start. If there is no collision, the time when the vehicle is
%           closest to the object.
%      angle: an N x 1 vector of angular measurements to the collision
%           locations, where N is the number of patch objects. The datum
%           for these angles is the vehicle start angle.
%      location: a N x 2 vector of collision locations, where N is the
%           number of patch objects and the columns are the x and y
%           coordinates of the collision, or, if there is none, of the
%           closest point of the object.
%       clearance: an N x 1 vector of minimum clearance distances between
%           the vehicle and the patch objects, where N is the number of
%           patch objects. Elements of the clearance vector will be set to
%           NaN if there is a collision with the object.
%       bodyLoc: an N x 2 vector of collision locations in vehicle body
%           fixed coordinates, where N is the number of patch objects and
%           the columns are the x and y coordinates of the collision, or,
%           if there is none, of the closest place on the vehicle.
%
%      If patchArray is empty, all outputs are empty.
%
% DEPENDENCIES:
%
%      fcn_geometry_findIntersectionLineSegmentWithCircle, from the
%      GeometryClass library
%      polyxpoly, from MATLAB's Mapping Toolbox
%      fcn_P2P_patchCalcCircularTrajectoryGeometry
%      fcn_P2P_patchPlotCircularCollisions
%      fcn_P2P_patchPlotCircularTrajectory
%      fcn_P2P_patchPlotPatch
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchCheckCollisions
%       for a full test suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_02_17
% - wrote the code
%
% 2022_03_02
% - substantial debugging of odd cases
%
% 2022_03_15
% - fixed intersection detection and near-miss position calculation,
%   added additional comments
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - the checks for an empty dr and w look at dr and w, not at df
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - an object that the vehicle overlaps at the start is hit at time 0;
%   before, the time was that of a later lap or edge (B013)
% - the clearance looks at every edge of an object outside the path, not
%   only at the one between its two closest corners (B014)
% - plotting keeps what is already in the figure; before, the figure was
%   closed first (B015)
% - no objects gives empty outputs, not an error (B016)
% - an empty figure number means no plot (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_checkCollisions, and brought to the form of the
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
    options.TimeHorizon = []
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
        error('P2P:patchCheckCollisions:badState','x0 must be a 6 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchCheckCollisions:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchCheckCollisions:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchCheckCollisions:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchCheckCollisions:badVehicle','Vehicle width empty.');
    end
    if ~isempty(patchArray) && (~isstruct(patchArray) || ~all(isfield(patchArray,{'pointsX','pointsY'})))
        error('P2P:patchCheckCollisions:badPatches','patchArray must be a structure array with the fields pointsX and pointsY.');
    end
    if ~isempty(options.TimeHorizon) && (~isnumeric(options.TimeHorizon) || ~isscalar(options.TimeHorizon) || ~(options.TimeHorizon>=0))
        error('P2P:patchCheckCollisions:badOption','The TimeHorizon option must be one time (s), 0 or more.');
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

% With no objects, there is nothing to report
[collFlag,time,angle,clearance] = deal(zeros(0,1));
[collLoc,bodyLoc] = deal(zeros(0,2));
if isempty(patchArray)
    warning('P2P:patchCheckCollisions:noObjects','Empty array of objects, nothing to do.');
    return
end

if Inf == abs(x0(6))
    error('P2P:patchCheckCollisions:straightLine','This function does not handle straight line motion. Use fcn_P2P_patchCheckStraightCollisions instead.');
end

% Break out some variables for easier referencing
p0 = x0(1:2);   % Initial location of the vehicle
CoG0 = x0(3);     % Initial heading of the vehicle
a0 = x0(4);     % Vehicle body slip angle
v0 = x0(5);     % Initial (and constant)vehicle speed
R = x0(6);      % Radius of the circular trajectory

% Enumerate some variables for easier code reading
LF = 1;
RF = 2;
RR = 3;
LR = 4;
IT = 5; % Inside tangent edge
X = 1;
Y = 2;

% Determine the number of patches to check
Npatches = length(patchArray);

% Calculate center point of vehicle trajectory circle
pc(X) = p0(X) + R*cos(CoG0+pi/2);
pc(Y) = p0(Y) + R*sin(CoG0+pi/2);

% Determine the unsigned bounding radii for all portions of
% the vehicle as well as the radii for the front left and front right corners
% Calculate the various pertinent radii and corner points of the vehicle
[radii,vehicleBB,radiiFlags] = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0,vehicle);

% Parse out which radii are which from the trajectory calculation
R_LF = radii(LF);
R_RF = radii(RF);
R_RR = radii(RR);
R_LR = radii(LR);
R_IT = radii(IT);
Rmin = radii(6);
Rmax = radii(7);

% Determine the rotation matrix from vehicle body coordinates to inertial
% coordinates. The transpose of this matrix yields the opposite
% transformation, from inertial coordinates to body-fixed coordinates. Be
% careful to translate to align origins in this transformation.
rotMat = [cos(CoG0+a0) sin(CoG0+a0); -sin(CoG0+a0) cos(CoG0+a0)];

% Determine whether the vehicle has a left or right tangent to the minimum
% radius. Set the flags to indicate that there is not one (minimum is on a
% vehicle corner) initially.
flag_check_left_tangent = 0;
flag_check_right_tangent = 0;

% Check and see if the minimum radius is tangent to left side, based on the
% sign of the radius and the flag from the circular geometry calculations
if (R > 0 && IT == radiiFlags(1))
  flag_check_left_tangent = 1;
end
% Check and see if the minimum radius is tangent to right side, based on
% the sign of the radius and the flag from the circular geometry calculations
if (R < 0 && IT == radiiFlags(1))
  flag_check_right_tangent = 1;
end

% Pre-allocate the results with Nans (not viable results) for
% debugging purposes
time = nan(Npatches,1);
angle = nan(Npatches,1);
collLoc = nan(Npatches,2);
clearance = nan(Npatches,1);
collFlag = nan(Npatches,1);
bodyLoc = nan(Npatches,2);

thetaLeftFrontStart = atan2(vehicleBB(LF,Y)-pc(Y),vehicleBB(LF,X)-pc(X));
thetaRightFrontStart = atan2(vehicleBB(RF,Y)-pc(Y),vehicleBB(RF,X)-pc(X));
thetaLeftRearStart = atan2(vehicleBB(LR,Y)-pc(Y),vehicleBB(LR,X)-pc(X));
thetaRightRearStart = atan2(vehicleBB(RR,Y)-pc(Y),vehicleBB(RR,X)-pc(X));
if 1 == flag_check_left_tangent || 1 == flag_check_right_tangent
  thetaITStart = atan2(vehicleBB(5,Y)-pc(Y),vehicleBB(5,X)-pc(X));
end

% Iterate over all of the patches in the patchArray input
for patchInd = 1:Npatches
  % Pull out the points into temporary vectors for code brevity
  xobst = patchArray(patchInd).pointsX;
  yobst = patchArray(patchInd).pointsY;

  % Does the vehicle overlap the object at the start? Then a corner of one
  % is inside the other, or their outlines cross. The checks below only find
  % the moment when contact begins, so they would miss this
  cornersXY = vehicleBB(1:4,:);
  [xCross,yCross] = polyxpoly(cornersXY([1:4 1],X),cornersXY([1:4 1],Y),xobst([1:end 1]),yobst([1:end 1]));
  isObjectInside = inpolygon(xobst,yobst,cornersXY(:,X),cornersXY(:,Y));
  isVehicleInside = inpolygon(cornersXY(:,X),cornersXY(:,Y),xobst,yobst);
  sharedXY = [xobst(isObjectInside) yobst(isObjectInside); cornersXY(isVehicleInside,:); xCross yCross];
  if ~isempty(sharedXY)
    collFlag(patchInd) = 1;
    time(patchInd) = 0;
    angle(patchInd) = 0;
    collLoc(patchInd,:) = sharedXY(1,:);
    bodyLoc(patchInd,:) = (rotMat*(sharedXY(1,:)' - p0))';
    continue
  end

  % Determine the distance from the center of the vehicle trajectory for
  % all vertices on the object
  vertexRadii = sqrt((xobst - pc(1)).^2 + (yobst - pc(2)).^2);
  vertexAngles = atan2(yobst - pc(2), xobst - pc(1));

  % Pre-allocate matrices to store collision locations
  Nvertices = size(xobst,1);
  % There are 14 columns to store two potential intersections for each
  % possible check: each of the four vehicle vertices to an object edge
  % and an object vertex to each of the potentially exposed vehicle sides
  % (left, right, front). This could be expanded to N vertices on the
  % vehicle as well, for more complex vehicle shapes.
  thetaValues = nan(Nvertices,14);

  % Allocate space to store the intersection locations on the vehicle
  % body and in inertial space. The corners of the vehicle are known, so
  % set the values of those right away. Note that this changes the code
  % slightly when the results are processed for output later.
  bodyXYLeftFrontCorner = [vehicle.df vehicle.w/2];
  bodyXYRightFrontCorner = [vehicle.df -vehicle.w/2];
  bodyXYRightRearCorner = [-vehicle.dr -vehicle.w/2];
  bodyXYLeftRearCorner = [-vehicle.dr vehicle.w/2];
  % Allocate the rest with NaN values that can be ignored if not filled
  xyLeftFrontCorner = nan(Nvertices,4);
  xyRightFrontCorner = nan(Nvertices,4);
  xyRightRearCorner = nan(Nvertices,4);
  xyLeftRearCorner = nan(Nvertices,4);
  xyLeftSide = nan(Nvertices,4);
  bodyXYLeftSide = nan(Nvertices,4);
  xyRightSide = nan(Nvertices,4);
  bodyXYRightSide = nan(Nvertices,4);
  xyFront = nan(Nvertices,4);
  bodyXYFront = nan(Nvertices,4);

  % Loop through each of the object vertices and associated edges,
  % checking for intersections with the vehicle vertices and edges
  for vertexInd = 1:Nvertices
    % Determine the index of the next vertex to define edges
    nextVertex = mod(vertexInd,Nvertices)+1;
    % Determine the endpoints of the object edge to be checked
    pa = [xobst(vertexInd) yobst(vertexInd)];
    pb = [xobst(nextVertex) yobst(nextVertex)];

    %%%%% Section 1: vehicle vertex to object edge checks %%%%%

    % Check the left front corner of the vehicle for intersections with
    % the currently selected obstacle edge (between pa and pb)
    [intersectionAngles,intersectionPoint] = ...
      fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_LF);
    % Iterate through any intersections found
    for intIndex = 1:size(intersectionAngles,2)
      % Compute the angle of the intersection and subtract the angle
      % of the LF point at the start of the vehicle trajectory to get
      % the traveled angular distance to the collision point
      thetaValues(vertexInd,2*(LF-1)+intIndex) = intersectionAngles(intIndex) - thetaLeftFrontStart;
      % Store the calculated intersection point
      xyLeftFrontCorner(vertexInd,(2*intIndex-1):(2*intIndex)) = intersectionPoint(intIndex,:);
    end
    % Check the right front corner of the vehicle for intersections with
    % the currently selected obstacle edge (between pa and pb)
    [intersectionAngles,intersectionPoint] = ...
      fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_RF);
    % Iterate through any intersections found
    for intIndex = 1:size(intersectionAngles,2)
      % Compute the angle of the intersection and subtract the angle
      % of the RF point at the start of the vehicle trajectory to get
      % the traveled angular distance to the collision point
      thetaValues(vertexInd,2*(RF-1)+intIndex) = intersectionAngles(intIndex) - thetaRightFrontStart;
      % Store the calculated intersection point
      xyRightFrontCorner(vertexInd,(2*intIndex-1):(2*intIndex)) = intersectionPoint(intIndex,:);
    end
    % If the left side is tangent to the minimum radius, check the
    % tangent point for intersections with the currently selected
    % obstacle edge (between pa and pb)
    if flag_check_left_tangent
      [intersectionAngles,intersectionPoint] = ...
        fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_IT);
      theta_offset = thetaITStart;
      % If the left side is NOT tangent to the minimum radius, check the
      % LR point for intersections with the currently selected obstacle
      % edge (between pa and pb). (Intersections could happen behind the
      % front point in a "sideswipe" scenario.)
    else
      [intersectionAngles,intersectionPoint] = ...
        fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_LR);
      theta_offset = thetaLeftRearStart;
    end
    % Iterate through any intersections found
    for intIndex = 1:size(intersectionAngles,2)
      % Compute the angle of the intersection and subtract the angle
      % of the LR or tangent point at the start of the vehicle
      % trajectory to get the traveled angular distance to the
      % collision point
      thetaValues(vertexInd,2*(LR-1)+intIndex) = intersectionAngles(intIndex) - theta_offset;
      % Store the calculated intersection point
      xyLeftRearCorner(vertexInd,(2*intIndex-1):(2*intIndex)) = intersectionPoint(intIndex,:);
    end
    % If the right side is tangent to the minimum radius, check the
    % tangent point for intersections with the currently selected
    % obstacle edge (between pa and pb)
    if flag_check_right_tangent
      [intersectionAngles,intersectionPoint] = ...
        fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_IT);
      theta_offset = thetaITStart;
      % If the right side is NOT tangent to the minimum radius, check the
      % RR point for intersections with the currently selected obstacle
      % edge (between pa and pb). (Intersections could happen behind the
      % front point in a "sideswipe" scenario.)
    else
      [intersectionAngles,intersectionPoint] = ...
        fcn_geometry_findIntersectionLineSegmentWithCircle(pa,pb,pc,R_RR);
      theta_offset = thetaRightRearStart;
    end
    % Iterate through any intersections found
    for intIndex = 1:size(intersectionAngles,2)
      % Compute the angle of the intersection and subtract the angle
      % of the RR or tangent point at the start of the vehicle
      % trajectory to get the traveled angular distance to the
      % collision point
      thetaValues(vertexInd,2*(RR-1)+intIndex) = intersectionAngles(intIndex) - theta_offset;
      % Store the calculated intersection point
      xyRightRearCorner(vertexInd,(2*intIndex-1):(2*intIndex)) = intersectionPoint(intIndex,:);
    end


    %%%%% Section 2: object vertex to vehicle edge checks %%%%%

    % First check to see if the vertex falls into the vehicle
    % trajectory at all
    if vertexRadii(vertexInd) > Rmin && vertexRadii(vertexInd) < Rmax
      % First, check the front of the vehicle, which will have a
      % collision if the obstacle vertex lies between the radii of
      % the LF and RF points. But need to check both cases since
      % the ordering of the radii magnitude will change depending on
      % the direction of travel.
      if (vertexRadii(vertexInd) >= R_LF && vertexRadii(vertexInd) <= R_RF) || (vertexRadii(vertexInd) <= R_LF && vertexRadii(vertexInd) >= R_RF)
        % If the vertex has an intersection with the front of the
        % vehicle, calculate the intersections
        [intersectionAngles,intersectionPoints] = ...
          fcn_geometry_findIntersectionLineSegmentWithCircle(vehicleBB(LF,:),vehicleBB(RF,:),pc,vertexRadii(vertexInd));
        % Iterate through any intersections found
        for intIndex = 1:size(intersectionAngles,2)
          % Calculate the angle of the vertex minus the angle on
          % the at the starting position where the radius of the
          % vertex hits the front of the vehicle. This yields the
          % angle of the CG at the collision. Store any results
          % in the 12th and 13th columns of the angles matrix.
          thetaValues(vertexInd,12+intIndex) = vertexAngles(vertexInd)-intersectionAngles(intIndex);
          % Store the calculated intersection point(s) in the 1st
          % and 2nd or 3rd and 4th columns of the collision
          % location matrix
          xyFront(vertexInd,(2*intIndex-1):(2*intIndex)) = [xobst(vertexInd),yobst(vertexInd)];
          % Determine the location on the vehicle body by translating the
          % intersection by the amount required to move the vehicle from
          % the start point to the origin and rotating to orient the
          % vehicle so that front is aligned to the x-axis
          bodyXYFront(vertexInd,(2*intIndex-1):(2*intIndex)) = ...
            (rotMat*(intersectionPoints(intIndex,:)' - p0))';
        end
      end
      % Next, calculate any itersections with the left side of the
      % vehicle. Start by determining how much of the left side of
      % the vehicle to check. For an inner side of the vehicle, only
      % the portion ahead of the tangent point needs to be checked,
      % if a tangent exists.
      if flag_check_left_tangent
        % A tangent condition exists, so calculate the intersection
        % angle relative to the starting point of the vehicle using
        % the portion of the left side ahead of the tangent point
        [intersectionAngles,intersectionPoints] = ...
          fcn_geometry_findIntersectionLineSegmentWithCircle(vehicleBB(IT,:),vehicleBB(LF,:),pc,vertexRadii(vertexInd));
      else
        % No tangent condition exists, so calculate the
        % intersection angle relative to the starting point of the
        % vehicle using the entire left side of the vehicle
        [intersectionAngles,intersectionPoints] = ...
          fcn_geometry_findIntersectionLineSegmentWithCircle(vehicleBB(LR,:),vehicleBB(LF,:),pc,vertexRadii(vertexInd));
      end
      % Iterate through any intersections found
      for intIndex = 1:size(intersectionAngles,2)
        % Calculate the angle of the vertex minus the angle on the
        % at the starting position where the radius of the vertex
        % hits the front of the vehicle. This yields the angle of
        % the CG at the collision. Store any results in the 9th
        % and 10th columns of the angles matrix.
        thetaValues(vertexInd,8+intIndex) = vertexAngles(vertexInd)-intersectionAngles(intIndex);
        % Store the calculated intersection point(s) in the 1st and
        % 2nd or 3rd and 4th columns of the collision location
        % matrix
        xyLeftSide(vertexInd,(2*intIndex-1):(2*intIndex)) = [xobst(vertexInd),yobst(vertexInd)];
        % Determine the location on the vehicle body by translating the
        % intersection by the amount required to move the vehicle from the
        % start point to the origin and rotating to orient the vehicle so
        % that front is aligned to the x-axis
        bodyXYLeftSide(vertexInd,(2*intIndex-1):(2*intIndex)) = ...
          (rotMat*(intersectionPoints(intIndex,:)' - p0))';
      end

      % Next, calculate any itersections with the right side of the
      % vehicle. Start by determining how much of the right side of
      % the vehicle to check. For an inner side of the vehicle, only
      % the portion ahead of the tangent point needs to be checked,
      % if a tangent exists.
      if flag_check_right_tangent
        % A tangent condition exists, so calculate the intersection
        % angle relative to the starting point of the vehicle using
        % the portion of the right side ahead of the tangent point
        [intersectionAngles,intersectionPoints] = ...
          fcn_geometry_findIntersectionLineSegmentWithCircle(vehicleBB(IT,:),vehicleBB(RF,:),pc,vertexRadii(vertexInd));
      else
        % No tangent condition exists, so calculate the
        % intersection angle relative to the starting point of the
        % vehicle using the entire right side of the vehicle
        [intersectionAngles,intersectionPoints] = ...
          fcn_geometry_findIntersectionLineSegmentWithCircle(vehicleBB(RR,:),vehicleBB(RF,:),pc,vertexRadii(vertexInd));
      end
      % Iterate through any intersections found
      for intIndex = 1:size(intersectionAngles,2)
        % Calculate the angle of the vertex minus the angle on the
        % at the starting position where the radius of the vertex
        % hits the front of the vehicle. This yields the angle of
        % the CG at the collision. Store any results in the 11th
        % and 12th columns of the angles matrix.
        thetaValues(vertexInd,10+intIndex) = vertexAngles(vertexInd)-intersectionAngles(intIndex);
        % Store the calculated intersection point(s) in the 1st and
        % 2nd or 3rd and 4th columns of the collision location
        % matrix
        xyRightSide(vertexInd,(2*intIndex-1):(2*intIndex)) = [xobst(vertexInd),yobst(vertexInd)];
        % Determine the location on the vehicle body by translating the
        % intersection by the amount required to move the vehicle from the
        % start point to the origin and rotating to orient the vehicle so
        % that front is aligned to the x-axis
        bodyXYRightSide(vertexInd,(2*intIndex-1):(2*intIndex)) = ...
          (rotMat*(intersectionPoints(intIndex,:)' - p0))';
      end
    end
  end

  %%%%% Section 3: first collision selection, or clearance calc %%%%%

  % Check for a case where no intersections were calculated
  if all(isnan(thetaValues),'all')
    collFlag(patchInd) = 0;

    % Inside the vehicle trajectory, the nearest point of the object is
    % always a vertex
    [nearestInnerClearance,nearestInner] = min(Rmin - vertexRadii);

    % Outside, there could be a closer point along an edge of the
    % obstacle (only on the outside due to the convexity of the outer
    % trajectory). It can be on any edge, not only on one that ends at the
    % nearest vertex, so find the point of each edge that is closest to the
    % center of the circle, and keep the closest of these
    edgeStarts = [xobst yobst];
    edgeVectors = edgeStarts([2:end 1],:) - edgeStarts;
    alpha = -sum((edgeStarts - pc).*edgeVectors,2)./sum(edgeVectors.^2,2);
    alpha(isnan(alpha)) = 0; % an edge without length: the same point given twice
    alpha = min(max(alpha,0),1); % stay on the edge
    closestPoints = edgeStarts + alpha.*edgeVectors;
    [closestRadius,closestEdge] = min(vecnorm(closestPoints - pc,2,2));
    pmin = closestPoints(closestEdge,:);
    % Determine the actual clearance from the closest outer point
    nearestOuterClearance = closestRadius - Rmax;

    % Check to see whether the closest point outside the trajectory is
    % closer than the closest point inside the trajectory
    if nearestOuterClearance > nearestInnerClearance

      % If the closest point is outside, the closest point on the
      % vehicle will be the corner on the max radius
      maxCorner = radiiFlags(2);
      theta_offset = atan2(vehicleBB(maxCorner,Y)-pc(Y),vehicleBB(maxCorner,X)-pc(X));

      % The nearest clearance is the outer one, so store it in the
      % output variable
      clearance(patchInd) = nearestOuterClearance;
      % The location is the previously computed closest point
      collLoc(patchInd,:) = pmin;
      % Determine the closest point on the vehicle
      bodyLoc(patchInd,:) = (rotMat*(vehicleBB(radiiFlags(2),:)' - p0))';

    else
      % The inner point is closer, so pull that point out of the
      % matrix with the nearestInner index
      pa = [xobst(nearestInner) yobst(nearestInner)];

      % Calculate the nearest clearance based on the obstacle point
      % and the minimum radius
      clearance(patchInd) = abs(norm(pa - pc) - Rmin);
      % The location is the computed closest point on the obstacle
      collLoc(patchInd,:) = pa;

      % Determine the closest point on the vehicle
      bodyLoc(patchInd,:) = (rotMat*(vehicleBB(radiiFlags(1),:)' - p0))';

      % The closest point is inside, so the closest point on the
      % vehicle will be the corner or tangent on the min radius
      minCorner = radiiFlags(1);
      theta_offset = atan2(vehicleBB(minCorner,Y)-pc(Y),vehicleBB(minCorner,X)-pc(X));
    end
    % Using the offset angle from the inner or outer point, compute the
    % angle of the vehicle CG when the minimum clearance event is
    % reached
    angle(patchInd) = atan2(collLoc(patchInd,Y)-pc(Y),collLoc(patchInd,X)-pc(X)) - theta_offset;
    if R < 0
      angle(patchInd) = 2*pi - angle(patchInd);
    end

    % Compute the time associated with the minimum clearance event
    time(patchInd) = fcn_INTERNAL_rerangeAngles(angle(patchInd))*abs(R)/v0;

  else
    % There is a collision, so determine where/when it occurs
    if R >= 0
      collFlag(patchInd) = 1;
      % Find the index with the minimum angle in each dimension. Then,
      % that identifies the single case which yields the nearest
      % collision. Pull the data appropriately.
      thetaValues = fcn_INTERNAL_rerangeAngles(thetaValues);
      [minVals,idx] = min(thetaValues,[],1);
      [~,idy] = min(minVals);
      idx = idx(idy);
    else
      collFlag(patchInd) = 1;
      % Find the index with the minimum angle in each dimension. Then,
      % that identifies the single case which yields the nearest
      % collision. Pull the data appropriately.
      thetaValues = fcn_INTERNAL_rerangeAngles(2*pi-thetaValues);
      [minVals,idx] = min(thetaValues,[],1);
      [~,idy] = min(minVals);
      idx = idx(idy);
    end

    % Use the indices of the smallest angle value to pull the correct
    % collision location data for output
    angle(patchInd) = thetaValues(idx,idy);
    % With the angle determined, calculate the time required to reach
    % the collision location
    time(patchInd) = angle(patchInd)*abs(R)/v0;

    % Use the index of the nearest angle to determine which collision
    % to select for the output. Grab the location of the collision and
    % the location on the vehicle body and put into the output
    % variables.
    switch(idy)
      % LF - first intersection
      case 1
        collLoc(patchInd,:) = xyLeftFrontCorner(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYLeftFrontCorner(1,1:2);
        % LF - second intersection
      case 2
        collLoc(patchInd,:) = xyLeftFrontCorner(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYLeftFrontCorner(1,1:2);
        % RF - first intersection
      case 3
        collLoc(patchInd,:) = xyRightFrontCorner(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYRightFrontCorner(1,1:2);
        % RF - second intersection
      case 4
        collLoc(patchInd,:) = xyRightFrontCorner(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYRightFrontCorner(1,1:2);
        % RR - first intersection
      case 5
        collLoc(patchInd,:) = xyRightRearCorner(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYRightRearCorner(1,1:2);
        % RR - second intersection
      case 6
        collLoc(patchInd,:) = xyRightRearCorner(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYRightRearCorner(1,1:2);
        % LR - first intersection
      case 7
        collLoc(patchInd,:) = xyLeftRearCorner(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYLeftRearCorner(1,1:2);
        % LR - second intersection
      case 8
        collLoc(patchInd,:) = xyLeftRearCorner(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYLeftRearCorner(1,1:2);
        % Left Side - first intersection
      case 9
        collLoc(patchInd,:) = xyLeftSide(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYLeftSide(idx,1:2);
        % Left Side - second intersection
      case 10
        collLoc(patchInd,:) = xyLeftSide(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYLeftSide(idx,3:4);
        % Right Side - first intersection
      case 11
        collLoc(patchInd,:) = xyRightSide(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYRightSide(idx,1:2);
        % Right Side - second intersection
      case 12
        collLoc(patchInd,:) = xyRightSide(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYRightSide(idx,3:4);
        % Front - first intersection
      case 13
        collLoc(patchInd,:) = xyFront(idx,1:2);
        bodyLoc(patchInd,:) = bodyXYFront(idx,1:2);
        % Front - second intersection
      case 14
        collLoc(patchInd,:) = xyFront(idx,3:4);
        bodyLoc(patchInd,:) = bodyXYFront(idx,3:4);
    end
  end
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
    timeHorizon = options.TimeHorizon;
    if isempty(timeHorizon)
        timeHorizon = max(time);
    end
    fcn_P2P_patchPlotCircularTrajectory(timeHorizon,x0,vehicle,FigNum=figNum);
    fcn_P2P_patchPlotPatch(patchArray,FigNum=figNum);
    fcn_P2P_patchPlotCircularCollisions(x0,vehicle,patchArray,angle,collLoc,FigNum=figNum);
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

%% fcn_INTERNAL_rerangeAngles
function outAngles = fcn_INTERNAL_rerangeAngles(inAngles)
% Grab the input angles for output, by default
outAngles = inAngles;
% Check the output to see if any of the angles are out of range on the high
% side. If so, subtract 2*pi from the ones out of range.
while any(outAngles > 2*pi,'all')
  outAngles(outAngles > 2*pi) = outAngles(outAngles > 2*pi) - 2*pi;
end
% Check the output to see if any of the angles are out of range on the low
% side. If so, add 2*pi to the ones out of range.
while any(outAngles < 0,'all')
  outAngles(outAngles < 0) = outAngles(outAngles < 0) + 2*pi;
end
% Having finished adding and subtracting 2*pi, the output angles are ready
% to return
end
