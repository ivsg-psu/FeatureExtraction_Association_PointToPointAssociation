function [patchArray, varargout] = fcn_Patch_inferPrimitive(patchArray,varargin)
% fcn_Patch_inferPrimitive
% Infer the most appropriate 2D primitive shape: a circle, a rectangle, or
% irregular. A circle and a rectangle are both fitted to the patch, and the
% one that lies closer to the outline of the patch is kept. If neither is
% close, the patch is irregular. This may be extended into 3d in the future
% with truncated rectangular pyramids and truncated cones as the primitives.
%
% The outline is the closed line through the points in the order given, so
% the points must be in order around the patch, in either direction. "Close"
% means that the typical (RMS) distance between the shape and the outline is
% at most 10% of the size of the patch, its size being the square root of
% its area. A patch whose points spread 3 times as far one way as the other,
% or more, is never taken as a circle. The circle that is returned goes
% through the points, but it is judged with the radius that suits the
% outline best, since the sides between the points lie inside it.
%
% Only these two shapes are known, so a shape that is close to a rectangle
% is called one: an ellipse, half a circle, or a long, thin wedge.
%
% FORMAT:
%
%       [patchArray, varargout] = fcn_Patch_inferPrimitive(patchArray,{fig_num},{indices})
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
%
%      (OPTIONAL INPUTS)
%      fig_num: a figure number to plot into
%      indices: a vector of indices indicating which patch objects to plot
%
% OUTPUTS:
%
%      patchArray: the updated patch structure, with these fields filled in:
%           primitive  - 'circular', 'rectangular' or 'irregular'
%           primparams - for a circle, [xCenter yCenter radius];
%                        for a rectangle, [xCenter yCenter length width angle]
%                        where length is the longer side, and angle is the
%                        direction of that side from the X axis, in radians,
%                        from 0 up to pi (for a square, either side may be
%                        taken as the length);
%                        else []
%           aabb       - for a circle or a rectangle, the axis-aligned
%                        bounding box of the points, if it was empty
%
%      (OPTIONAL OUTPUTS, only when a figure number is given)
%      hpr: a vector of handles to the plotted primitives in order of the
%           indices (if provided); NaN for a patch that is irregular
%
% DEPENDENCIES:
%
%      fcn_Patch_determineAABB
%
%      ## NOT CURRENTLY USED: fcn_Patch_checkInputsToFunctions
%
% EXAMPLES:
%
%       See the script: script_test_fcn_Patch_inferPrimitive.m for a full test
%       suite.
%
% This function was written by C. Beal
% Questions or comments? cbeal@bucknell.edu

% Revision history:
%     2022_01_25
%     -- wrote the code
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     -- runs again: an unfinished rectangle fit from 2022_02_18 used
%     variables that were never set, so every call stopped with an error
%     -- a long, thin patch stays irregular instead of being called a circle
%     2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
%     -- fits rectangles too, and keeps the better of the two shapes. Some
%     patches that were called circular are now rectangular or irregular
%     - an empty figure number means no plot (B022)

flag_do_debug = 0; % Flag to add debugging code
flag_check_inputs = 1; % Flag to perform input checking
flag_plot_prim = 0; % Flag to plot the axis-aligned bounding boxes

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
    if nargin < 1 || nargin > 3
        error('Incorrect number of input arguments')
    end
    
    % Check the data input
    
    % fcn_Path_checkInputsToFunctions(traversals, 'traversals');
    
end

% Did the user provide a figure number?
if 1 < nargin && ~isempty(varargin{1})
    fig_num = varargin{1};
    figure(fig_num);
    flag_plot_prim = 1;
end

% Did the user provide a specific index vector?
if 3 == nargin
    idxVec = varargin{2};
else
    idxVec = (1:length(patchArray))';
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

% The largest distance between a shape and the outline that still counts as a
% fit: the RMS distance, divided by the square root of the patch's area
maxRelativeError = 0.10;

NumPatches = length(idxVec);
% Loop through all of the patches
for i_patch = 1:NumPatches
    % Until a shape is found, the patch is irregular and has no parameters
    patchArray(idxVec(i_patch)).primitive = 'irregular';
    patchArray(idxVec(i_patch)).primparams = [];

    % Pull out the points of this patch
    x = patchArray(idxVec(i_patch)).pointsX(:);
    y = patchArray(idxVec(i_patch)).pointsY(:);
    if numel(x) < 3
        continue; % too few points to define a shape
    end

    % The size of the patch, to compare the errors with. Points on one line
    % enclose no area, so they have no shape
    patchArea = polyarea(x,y);
    if ~(patchArea > 1e-9*(max(x)-min(x)+max(y)-min(y))^2)
        continue;
    end
    patchSize = sqrt(patchArea);

    % Both fits are judged on points spread evenly along the outline. The
    % corners alone cannot decide: the four corners of any rectangle also
    % lie exactly on a circle
    outlineXY = fcn_INTERNAL_spreadPointsAlongOutline(x,y);
    circleError = inf; % no circle yet

    % Find the centroid of the data
    centroid = [median(x) median(y)];
    % Create a shifted data set with the centroid at the origin
    centeredXY = [x - centroid(1) y - centroid(2)];
    % The singular values say how far the points spread along the direction
    % where they spread most, and across it
    spread = svd(centeredXY,'econ');
    % Calculate the aspect ratio of the data
    AR = spread(1)/spread(2);

    % Check the aspect ratio to determine whether fitting a circle is
    % practical
    if 3 > AR
        % Create an anonymous function to optimize for the circle center and
        % radius. This function is specific to each set of points for a patch
        centerFun = @(p) sum((p(3)^2 - ((x-p(1)).^2 + (y-p(2)).^2)).^2);
        % Set the initial guess for the center of the circle to the center of
        % the box around the points
        x0 = [(min(x)+max(x))/2; (min(y)+max(y))/2];
        % Set the initial guess for the radius of the circle to average of the
        % width and height of the box
        x0(3) = mean([max(x)-min(x); max(y)-min(y)]);
        % Find the optimal center and radius of the circle
        [soln,~] = fminsearch(centerFun,x0);
        circleParameters = [soln(1) soln(2) abs(soln(3))];
        % How round is the outline? The fitted circle goes through the
        % corners, so the straight sides between them all lie inside it. The
        % rectangle is fitted to the outline itself. To judge both alike, the
        % circle is judged with the radius that suits the outline best, which
        % is the mean distance to the center
        distanceToCenter = hypot(outlineXY(:,1)-soln(1), outlineXY(:,2)-soln(2));
        circleError = sqrt(mean((distanceToCenter - mean(distanceToCenter)).^2))/patchSize;
    end

    % Fit a rectangle
    [rectangleParameters, rectangleRMS] = fcn_INTERNAL_fitRectangle(x,y,outlineXY);
    rectangleError = rectangleRMS/patchSize;

    % Keep the better shape, if it is close enough
    if min(circleError,rectangleError) > maxRelativeError
        continue; % neither fits: the patch stays irregular
    end
    if circleError < rectangleError
        patchArray(idxVec(i_patch)).primitive = 'circular';
        patchArray(idxVec(i_patch)).primparams = circleParameters;
    else
        patchArray(idxVec(i_patch)).primitive = 'rectangular';
        patchArray(idxVec(i_patch)).primparams = rectangleParameters;
    end

    % Make sure the axis-aligned bounding box is populated
    if isempty(patchArray(idxVec(i_patch)).aabb)
        patchArray(idxVec(i_patch)) = fcn_Patch_determineAABB(patchArray(idxVec(i_patch)));
    end
end

% Plot, if requested by providing a figure handle
if flag_plot_prim
    figure(fig_num);
    
    % Check to see if hold is already on. If it is not, set a flag to turn it
    % off after this function is over so it doesn't affect future plotting
    flag_shut_hold_off = 0;
    if ~ishold
        flag_shut_hold_off = 1;
        hold on
    end
    
    % Plot the fitted circles and rectangles
    axesHandle = gca;
    theta = 0:2:360;
    hprim = nan(NumPatches,1);
    for i_patch= 1:NumPatches
        shapeParameters = patchArray(idxVec(i_patch)).primparams;
        switch patchArray(idxVec(i_patch)).primitive
            case 'circular'
                shapeX = shapeParameters(3)*cosd(theta)+shapeParameters(1);
                shapeY = shapeParameters(3)*sind(theta)+shapeParameters(2);
            case 'rectangular'
                [shapeX, shapeY] = fcn_INTERNAL_findRectangleCorners(shapeParameters);
            otherwise
                continue; % no shape was found for this patch
        end
        hprim(i_patch) = plot(axesHandle,shapeX,shapeY,'k-.');
    end
    
    varargout{1} = hprim;
    
    % Shut the hold off?
    if flag_shut_hold_off
        hold off;
    end
end

end % Ends fcn_Patch_inferPrimitive

%% Functions follow

function outlineXY = fcn_INTERNAL_spreadPointsAlongOutline(x,y)
% Spreads 400 points evenly along the closed line through the given points
closedXY = [x y; x(1) y(1)];
stepLengths = hypot(diff(closedXY(:,1)),diff(closedXY(:,2)));

% A point given twice in a row makes a step of zero length: leave it out
flag_keep = [true; stepLengths>0];
closedXY = closedXY(flag_keep,:);
distanceAlong = [0; cumsum(stepLengths(stepLengths>0))];

NumSpread = 400;
wantedDistances = ((1:NumSpread)' - 0.5)/NumSpread*distanceAlong(end);
outlineXY = interp1(distanceAlong,closedXY,wantedDistances);
end % Ends fcn_INTERNAL_spreadPointsAlongOutline


function [rectangleParameters, rmsError] = fcn_INTERNAL_fitRectangle(x,y,outlineXY)
% Finds the rectangle [xCenter yCenter length width angle] closest to the
% outline of a patch, and its RMS distance from that outline

% First guess: the smallest rectangle that holds all the points. One of its
% sides lies along a side of the convex hull (the shape of a rubber band
% around the points), so it is enough to try each side of the hull
hullIndices = convhull(x,y);
hullXY = [x(hullIndices) y(hullIndices)];
hullAngles = atan2(diff(hullXY(:,2)),diff(hullXY(:,1)));
smallestArea = inf;
for ith_side = 1:length(hullAngles)
    angle = hullAngles(ith_side);
    turnToRectangle = [cos(angle) -sin(angle); sin(angle) cos(angle)];
    turnedXY = hullXY*turnToRectangle; % X is now along this side
    lowest  = min(turnedXY,[],1);
    highest = max(turnedXY,[],1);
    sides = highest - lowest;
    if prod(sides) < smallestArea
        smallestArea = prod(sides);
        centerXY = (lowest + highest)/2*turnToRectangle'; % turned back
        firstGuess = [centerXY sides angle];
    end
end

% Refine it. The smallest rectangle is pushed outward by the points that lie
% farthest out, so with noisy points it is too large. The search works on
% numbers that all start at 1, because fminsearch takes its first steps in
% proportion to the starting values. A change of 1 moves the center or a
% side by the length of that side, and turns the rectangle by 1 radian
stepSizes = [firstGuess(3) firstGuess(4) firstGuess(3) firstGuess(4) 1];
turnCenter = [cos(firstGuess(5)) sin(firstGuess(5)); -sin(firstGuess(5)) cos(firstGuess(5))];
toParameters = @(p) [firstGuess(1:2) + ((p(1:2)-1).*stepSizes(1:2))*turnCenter, ...
    firstGuess(3:5) + (p(3:5)-1).*stepSizes(3:5)];
meanSquareError = @(p) mean(fcn_INTERNAL_distanceToRectangle(outlineXY,toParameters(p)).^2) ...
    /(firstGuess(3)*firstGuess(4));
searchOptions = optimset('Display','off','TolX',1e-6,'TolFun',1e-10,'MaxFunEvals',3000,'MaxIter',3000);
bestP = fminsearch(meanSquareError,ones(1,5),searchOptions);
rectangleParameters = toParameters(bestP);
rmsError = sqrt(mean(fcn_INTERNAL_distanceToRectangle(outlineXY,rectangleParameters).^2));

% The length is the longer side, and the angle is its direction
rectangleParameters(3:4) = abs(rectangleParameters(3:4));
if rectangleParameters(3) < rectangleParameters(4)
    rectangleParameters(3:4) = rectangleParameters([4 3]);
    rectangleParameters(5) = rectangleParameters(5) + pi/2;
end

% A rectangle looks the same after half a turn, so keep the angle from 0 up
% to pi. Rounding can leave an angle of 0 just below pi: call that 0
rectangleParameters(5) = mod(rectangleParameters(5),pi);
if pi - rectangleParameters(5) < 1e-9
    rectangleParameters(5) = 0;
end
end % Ends fcn_INTERNAL_fitRectangle


function distances = fcn_INTERNAL_distanceToRectangle(pointsXY,rectangleParameters)
% Finds the distance from each point to the nearest side of a rectangle

% Turn the points so that the rectangle is centered at the origin and lined
% up with the axes. It is then the same in all four quarters, so only the
% sizes of X and Y matter
angle = rectangleParameters(5);
turnedXY = (pointsXY - rectangleParameters(1:2))*[cos(angle) -sin(angle); sin(angle) cos(angle)];
beyondSides = abs(turnedXY) - abs(rectangleParameters(3:4))/2; % negative inside

% Outside, the distance is measured to the nearest side or corner; inside,
% to the nearest side
distanceOutside = sqrt(sum(max(beyondSides,0).^2,2));
distanceInside  = max(-max(beyondSides,[],2),0);
distances = distanceOutside + distanceInside; % one of the two is always 0
end % Ends fcn_INTERNAL_distanceToRectangle


function [cornersX, cornersY] = fcn_INTERNAL_findRectangleCorners(rectangleParameters)
% Finds the corners of a rectangle, the first one repeated at the end
alongLength = [-1 1 1 -1 -1]*rectangleParameters(3)/2;
alongWidth  = [-1 -1 1 1 -1]*rectangleParameters(4)/2;
angle = rectangleParameters(5);
cornersX = rectangleParameters(1) + cos(angle)*alongLength - sin(angle)*alongWidth;
cornersY = rectangleParameters(2) + sin(angle)*alongLength + cos(angle)*alongWidth;
end % Ends fcn_INTERNAL_findRectangleCorners
