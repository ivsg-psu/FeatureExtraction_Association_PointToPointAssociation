function [collFlag,time,location,clearance,bodyLoc] = fcn_P2P_patchCheckStraightCollisions(x0, vehicle, patchArray, options)
% fcn_P2P_patchCheckStraightCollisions
% Evaluates a straight vehicle trajectory against a series of patches to
% determine whether there will be collisions between the vehicle and the
% outline of any of the patch objects.
%
% ASSUMPTIONS:
%       1) The vehicle moves at constant speed along a straight trajectory.
%       2) The vehicle travels with zero sideslip angle.
%       3) The vehicle is represented by a bounding rectangle.
%
% FORMAT:
%
%       [collFlag,time,location,clearance,bodyLoc] = fcn_P2P_patchCheckStraightCollisions(x0, vehicle, patchArray, ...
%           (TimeHorizon=timeHorizon), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order.
%
% INPUTS:
%
%      x0: a 4 x 1 vector containing the starting (x,y) coordinates of the
%           vehicle, the initial heading, and the longitudinal vehicle
%           speed, in (m,m), radians, m/s, and m.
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
%           patch objects. If there is no collision, the time when the
%           front of the vehicle is level with the closest point of the
%           object. A time is negative if that has already happened: the
%           vehicle overlaps the object at the start, or is past it. It is
%           0 for an object right behind the vehicle.
%      location: a N x 2 vector of collision locations, where N is the
%           number of patch objects and the columns are the x and y
%           coordinates of the collision, or, if there is none, of the
%           closest point of the object.
%       clearance: an N x 1 vector of minimum clearance distances between
%           the vehicle and the patch objects, where N is the number of
%           patch objects: to the side of the vehicle's path or, for an
%           object right behind the vehicle, behind its rear bumper.
%           Elements of the clearance vector will be set to NaN if there is
%           a collision with the object.
%       bodyLoc: an N x 2 vector of collision locations in vehicle body
%           fixed coordinates, where N is the number of patch objects and
%           the columns are the x and y coordinates of the collision, or,
%           if there is none, of the closest place on the vehicle.
%
%      If patchArray is empty, all outputs are empty.
%
% DEPENDENCIES:
%
%      polyxpoly, from MATLAB's Mapping Toolbox
%      fcn_P2P_patchPlotPatch
%      fcn_P2P_patchPlotStraightCollisions
%      fcn_P2P_patchPlotStraightTrajectory
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_patchCheckStraightCollisions
%       for a full test suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2022_03_03
% - adapted the code from the code for circular trajectories
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - the checks for an empty dr and w look at dr and w, not at df
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - draws the plot once, not once per object (B011)
% - an object right behind the vehicle has a clearance behind it; before,
%   the clearance was negative (B012)
% - the time is right when the object covers a rear corner of the vehicle
%   at the start (B013)
% - no objects gives empty outputs, not an error (B016)
% - the flags, times and clearances are columns, as described above; they
%   were rows (B017)
% - an empty figure number means no plot (B022)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Patch_checkStraightCollisions, and brought to the form of the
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
    if ~isnumeric(x0) || ~isequal(size(x0),[4 1])
        error('P2P:patchCheckStraightCollisions:badState','x0 must be a 4 x 1 vector: the vehicle''s starting state.');
    end
    % Make sure that the vehicle's dimensions df, dr and w are all supplied
    if ~isstruct(vehicle) || ~all(isfield(vehicle,{'df','dr','w'}))
        error('P2P:patchCheckStraightCollisions:badVehicle','One or more necessary vehicle dimensions missing. Check inputs.');
    end
    if isempty(vehicle.df)
        error('P2P:patchCheckStraightCollisions:badVehicle','CG-front bumper distance empty.');
    end
    if isempty(vehicle.dr)
        error('P2P:patchCheckStraightCollisions:badVehicle','CG-rear bumper distance empty.');
    end
    if isempty(vehicle.w)
        error('P2P:patchCheckStraightCollisions:badVehicle','Vehicle width empty.');
    end
    if ~isempty(patchArray) && (~isstruct(patchArray) || ~all(isfield(patchArray,{'pointsX','pointsY'})))
        error('P2P:patchCheckStraightCollisions:badPatches','patchArray must be a structure array with the fields pointsX and pointsY.');
    end
    if ~isempty(options.TimeHorizon) && (~isnumeric(options.TimeHorizon) || ~isscalar(options.TimeHorizon) || ~(options.TimeHorizon>=0))
        error('P2P:patchCheckStraightCollisions:badOption','The TimeHorizon option must be one time (s), 0 or more.');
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
[collFlag,time,clearance] = deal(zeros(0,1));
[location,bodyLoc] = deal(zeros(0,2));
if isempty(patchArray)
    warning('P2P:patchCheckStraightCollisions:noObjects','Empty array of objects, nothing to do.');
    return
end

% Break out some variables for easier referencing
p0 = x0(1:2);   % Initial location of the vehicle
h0 = x0(3);     % Initial heading of the vehicle
v0 = x0(4);     % Initial (and constant) vehicle speed

% Determine the number of patches to check
Npatches = length(patchArray);
[collFlag,time,clearance] = deal(nan(Npatches,1));
[location,bodyLoc] = deal(nan(Npatches,2));

% Define the rotation matrix that rotates the vehicle to point to the
% positive x-axis in order to rotate the obstacles by the same angle
rotMat = [cos(h0) sin(h0); -sin(h0) cos(h0)];

% Iterate over all of the patches to check
for patchInd = 1:Npatches
    % Grab the X,Y points out of the patch structure
    xobst = patchArray(patchInd).pointsX;
    yobst = patchArray(patchInd).pointsY;

    % Shift the X,Y points by the vehicle offset
    xobst = xobst - p0(1);
    yobst = yobst - p0(2);

    % Rotate the scenario/points around the origin to align the vehicle
    % travel with the x-axis to turn this into a "standard" problem
    rotObst = (rotMat*[xobst yobst]')';

    % Determine any obstacles that lie within or across the vehicle path on
    % the positive the x-axis between the back of the vehicle (-vehicle.dr)
    % and some large distance (1e6)
    [xColl,yColl] = polyxpoly([-vehicle.dr 1e6 1e6 -vehicle.dr -vehicle.dr],...
        [-1 -1 1 1 -1]*vehicle.w/2,rotObst([1:end 1],1),rotObst([1:end 1],2));

    % Determine any vertices that fall within the trajectory that are
    % within the width of the vehicle on the x-axis between the back of the
    % vehicle (-vehicle.dr) and some large distance (1e6)
    collVertexInds = find(abs(rotObst(:,2)) < 1*vehicle.w/2 & rotObst(:,1) > -vehicle.dr);

    % Add any vertices that are within the path to the list of collision
    % locations that will be evaluated to find the earliest one on the path
    xColl = [xColl; rotObst(collVertexInds,1)];
    yColl = [yColl; rotObst(collVertexInds,2)];

    % If the object covers a rear corner of the vehicle at the start, that
    % corner is the first place of contact
    rearCorners = [-vehicle.dr vehicle.w/2; -vehicle.dr -vehicle.w/2];
    isCovered = inpolygon(rearCorners(:,1),rearCorners(:,2),rotObst(:,1),rotObst(:,2));
    xColl = [xColl; rearCorners(isCovered,1)]; %#ok<AGROW>
    yColl = [yColl; rearCorners(isCovered,2)]; %#ok<AGROW>

    % Determine whether there is a collision at all
    if ~isempty(xColl)
        % There is a collision if we've gotten here, so set the flag to
        % indicate a collision and set the clearance to NaN
        collFlag(patchInd) = 1;
        clearance(patchInd) = NaN;

        % If there is a collision immediately, find the farthest one
        % toward the back of the vehicle (that would have happened
        % earliest)
        [~,closestCollInd] = min(xColl);
        % Check to see if the collision happens immediately (already in
        % collision state)
        if xColl(closestCollInd) < vehicle.df
            % Fill the output variable for the collision location, rotated
            % and translated back to the original coordinate system
            location(patchInd,:) = ([xColl(closestCollInd) yColl(closestCollInd)]*rotMat)' + p0;
            % Call out the location on the vehicle body as the point on the
            % width of the front of the vehicle that matches the obstacle
            bodyLoc(patchInd,:) = [vehicle.df yColl(closestCollInd)];
            % Compute the time of the collision (negative since it already
            % happened)
            time(patchInd) = (xColl(closestCollInd)-vehicle.df)/v0;
        else
            % Determine the time to reach the collision location that is in
            % front of the vehicle
            time(patchInd) = (xColl(closestCollInd)-vehicle.df)/v0;
            % The object will collide with the front of the vehicle, but
            % use the y-coordinate of the collision to determine where on
            % the front of the vehicle
            bodyLoc(patchInd,:) = [vehicle.df yColl(closestCollInd)];
            % Fill the output variable for the collision location, rotated
            % and translated back to the original coordinate system
            location(patchInd,:) = ([xColl(closestCollInd) yColl(closestCollInd)]*rotMat)' + p0;
        end
    else
        % Since there is not a collision, set the flag appropriately and
        % set the body collision location to NaN
        collFlag(patchInd) = 0;

        % Is any of the object right behind the vehicle, in the strip that
        % is as wide as the vehicle? Then the vehicle drives away from it,
        % and it is closest now
        [xBehind,yBehind] = polyxpoly([-1e6 -vehicle.dr -vehicle.dr -1e6 -1e6],...
            [-1 -1 1 1 -1]*vehicle.w/2,rotObst([1:end 1],1),rotObst([1:end 1],2));
        isInStrip = abs(rotObst(:,2)) < vehicle.w/2;
        xBehind = [xBehind; rotObst(isInStrip,1)]; %#ok<AGROW>
        yBehind = [yBehind; rotObst(isInStrip,2)]; %#ok<AGROW>
        % The points to look at to the side of the path
        sideObst = rotObst;
        if ~isempty(xBehind)
            [xNearest,nearestInd] = max(xBehind);
            clearance(patchInd) = -vehicle.dr - xNearest;
            % Such an object can also reach forward beside the vehicle. That
            % part can be closer: its corners, and where its edges pass the
            % rear bumper
            nextObst = rotObst([2:end 1],:);
            fraction = (-vehicle.dr - rotObst(:,1))./(nextObst(:,1) - rotObst(:,1));
            isPassing = fraction > 0 & fraction < 1;
            passingObst = rotObst + fraction.*(nextObst - rotObst);
            sideObst = [rotObst(rotObst(:,1) >= -vehicle.dr,:); passingObst(isPassing,:)];
        end
        if ~isempty(xBehind) && (isempty(sideObst) || clearance(patchInd) <= min(abs(sideObst(:,2)))-vehicle.w/2)
            bodyLoc(patchInd,:) = [-vehicle.dr yBehind(nearestInd)];
            time(patchInd) = 0;
            location(patchInd,:) = ([xNearest yBehind(nearestInd)]*rotMat)' + p0;
            continue
        end

        % Now find the minimum clearance of all of the points on the
        % obstacle
        [clearance(patchInd),minClearanceInd] = min(abs(sideObst(:,2))-vehicle.w/2);
        % Determine whether the near miss is on the right or left front
        % corner of the vehicle and store the result
        bodyLoc(patchInd,:) = [vehicle.df vehicle.w/2*sign(sideObst(minClearanceInd,2))];
        % Determine the time to get to the minimum clearance location with
        % the front of the vehicle
        time(patchInd) = (sideObst(minClearanceInd,1)-vehicle.df)/v0;
        % Store the location of the minimum clearance location, rotated
        % and translated back to the original coordinate system
        location(patchInd,:) = (sideObst(minClearanceInd,:)*rotMat)' + p0;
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
        timeHorizon = max([time; 0]);
    end
    fcn_P2P_patchPlotStraightTrajectory(timeHorizon,x0,vehicle,FigNum=figNum);
    fcn_P2P_patchPlotPatch(patchArray,FigNum=figNum);
    fcn_P2P_patchPlotStraightCollisions(collFlag,location,clearance,bodyLoc,vehicle,x0(3),FigNum=figNum);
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
