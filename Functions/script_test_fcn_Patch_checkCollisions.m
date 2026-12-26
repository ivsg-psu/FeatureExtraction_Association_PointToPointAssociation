 % Script to generate vehicle path and collision data using a constant
% radius circular model of the vehicle behavior. Assumes the vehicle CG
% travels on the circle, defined as 

% Notation: px denotes points. For example, p0 is initial point, pc is the
% center point, etc.

% Revision history
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - each section makes its own variables, so that it can be run on its own
% - no longer adds a folder that exists only on another computer
% - the comments on df and dr were the wrong way round
% - added cases B013 to B016 and B022, and random objects

% Set the getNewData flag to 1 to set new obstacles by mouse clicking
flag_getNewObst = 1;

% Try to add the path to the geometry library containing the function to
% % find intersections between circles and line segments
% addpath('~/Documents/MATLAB/PSU_GeometryLib/Functions/')
% % Confirm that the function path was added successfully, or throw an error
% if ~exist('fcn_geometry_findIntersectionLineSegmentWithCircle')
%   error('Cannot find needed dependency fcn_geometry_findIntersectionLineSegmentWithCircle.m')
% end

% Clear existing data if new data is desired
if 1 == flag_getNewObst
  clearvars -except flag*
end

%% Example 1
% positive radius with 3 barrels showing collisions and near miss

fig_num = 1;

% Vehicle trajectory information
vx = 20;                      % longitudinal speed (m/s)
R = 20;                       % path radius (m) with sign (+ left, - right)
p0 = [10,-5];     % initial position of vehicle (m,m)
CoG0 = pi/2;     % initial course-over-ground of vehicle (rad)
a0 = 5*pi/180;  % vehicle body slip angle (rad)
tf = 2;        % time horizon to plot (arbitrary)
% Create a vector of the trajectory information
x0 = [p0'; CoG0; a0; vx; R];
% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qwert';
obstacles(1).color = [0.4, 0.4, 0.4];
obstacles(1).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77];
obstacles(1).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87];

obstacles(2).id = 'qweri';
obstacles(2).color = [0.4, 0.4, 0.4];
obstacles(2).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77]-7;
obstacles(2).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]+8;

obstacles(3).id = 'twepo';
obstacles(3).color = [0.4, 0.4, 0.4];
obstacles(3).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77]-16;
obstacles(3).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]+10;

[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles,fig_num,tf)

%% Example 2
% positive radius with a barrels showing single collision

fig_num = 2;

% Vehicle trajectory information
vx = 20;                      % longitudinal speed (m/s)
R = -10;                       % path radius (m) with sign (+ left, - right)
p0 = [10,-5];      % initial position of vehicle (m,m)
CoG0 = pi/2;     % initial course-over-ground of vehicle (rad)
a0 = 5*pi/180;  % vehicle body slip angle (rad)
tf = 1;        % time horizon to plot (arbitrary)
% Create a vector of the trajectory information
x0 = [p0'; CoG0; a0; vx; R];
% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qwert';
obstacles(1).color = [0.4, 0.4, 0.4];
obstacles(1).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77] + 13;
obstacles(1).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87];


[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles,fig_num,tf)

%% Example 3
% Vertex/vertices is within track width

% Vehicle trajectory information
vx = 20;                      % longitudinal speed (m/s)
R = -10;                       % path radius (m) with sign (+ left, - right)
p0 = [10,-5];      % initial position of vehicle (m,m)
CoG0 = pi/2;     % initial course-over-ground of vehicle (rad)
a0 = 5*pi/180;  % vehicle body slip angle (rad)
tf = 1;        % time horizon to plot (arbitrary)
% Create a vector of the trajectory information
x0 = [p0'; CoG0; a0; vx; R];
% Vehicle dimensional information
vehicle.dr = 2.2;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qwert';
obstacles(1).color = [0.4, 0.4, 0.4];
obstacles(1).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77] ;
obstacles(1).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87];

[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles,3,tf)

%% Example 4

fig_num = 4;

% Vehicle trajectory information
vx = 20;                      % longitudinal speed (m/s)
R = 20;                       % path radius (m) with sign (+ left, - right)
p0 = [10,-5];     % initial position of vehicle (m,m)
CoG0 = pi/2;     % initial course-over-ground of vehicle (rad)
a0 = 5*pi/180;  % vehicle body slip angle (rad)
tf = 1;        % time horizon to plot (arbitrary)
% Create a vector of the trajectory information
x0 = [p0'; CoG0; a0; vx; R];
% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qwert';
obstacles(1).color = [1, 0.7, 0.2];
obstacles(1).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77].*0.3 + 6.5;
obstacles(1).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]*0.3 + 5;

obstacles(2).id = 'qwot1';
obstacles(2).color = [1, 0.7, 0.2];
obstacles(2).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77].*0.3 + 6.9;
obstacles(2).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]*0.3 + 4;

obstacles(3).id = 'qwerx';
obstacles(3).color = [1, 0.7, 0.2];
obstacles(3).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77].*0.3 + 5.7;
obstacles(3).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]*0.3+ 6;

obstacles(4).id = 'qwe0t';
obstacles(4).color = [1, 0.7, 0.2];
obstacles(4).pointsX = [2.86; 1.94; 1.56; 1.94; 2.86; 3.77; 4.15; 3.77].*0.3 + 4.8;
obstacles(4).pointsY = [3.49; 3.87; 4.79; 5.70; 6.08; 5.70; 4.79; 3.87]*0.3 + 7;


[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles,fig_num,tf)

%% BUG B002: this script gave the time before the figure number
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The function takes the figure number first, then the time. The calls above
% had the two swapped, so each plot went to the wrong figure and lasted the
% wrong time, with no error message.
close all
fig_num = 20001;
tf = 2;
x0 = [10; -5; pi/2; 5*pi/180; 20; 20]; % x, y (m), course, body slip (rad), speed (m/s), radius (m)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_Patch_fillSquareAtPoint([-10 15], 0); % a 4 m square on the vehicle's path
fcn_Patch_checkCollisions(x0,vehicle,obstacles,fig_num,tf);

% The plot is in the figure asked for, and in no other
assert(isequal([findall(groot,'Type','figure').Number],fig_num));
% The vehicle's path has one point every 0.01 s, so 2 s gives 201 points
pathLine = findall(groot,'Type','line','LineStyle','-.','Color',[0 0 0]);
assert(isscalar(pathLine));
assert(numel(pathLine.XData)==201);

%% BUG B010: an empty rear distance or width was not noticed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The checks looked at the front distance three times
x0 = [10; -5; pi/2; 5*pi/180; 20; 20]; % x, y (m), course, body slip (rad), speed (m/s), radius (m)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_Patch_fillSquareAtPoint([-10 15], 0);
for fieldName = {'dr','w'}
    incompleteVehicle = vehicle;
    incompleteVehicle.(fieldName{1}) = [];
    errorText = '';
    try
        fcn_Patch_checkCollisions(x0,incompleteVehicle,obstacles);
    catch caughtError
        errorText = caughtError.message;
    end
    assert(endsWith(errorText,'empty.'));
end

%% BUG B013: an object that the vehicle overlaps at the start
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The time was that of a later edge, up to nearly a lap away
x0 = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2);
for squareX = [20 22.5] % around the vehicle, and at its side
    [collFlags,collTime,collAngle] = fcn_Patch_checkCollisions(x0, vehicle, fcn_Patch_fillSquareAtPoint([squareX 0], 0));
    assert(collFlags==1 && collTime==0 && collAngle==0);
end

%% BUG B014: the clearance missed an edge between two far corners
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The vehicle circles around (0,0); its right front corner is farthest out.
% The object's long side is at x = 30, but its two closest corners are at
% x = 33, and only the edge between those two was looked at
x0 = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2);
longObject = struct('pointsX',[30; 33; 33; 30],'pointsY',[-20; -1; 1; 20]);
[collFlags,~,~,collLoc,clearance] = fcn_Patch_checkCollisions(x0, vehicle, longObject);
assert(collFlags==0);
assert(abs(clearance - (30-hypot(21,3.5)))<1e-9);
assert(max(abs(collLoc - [30 0]))<1e-9);

%% BUG B015: plotting closed the user's figure first
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
close all
figure(90015); hold on
plot(1:3,1:3,'g','Tag','drawnBefore');
fcn_Patch_checkCollisions([20; 0; pi/2; 0; 10; 20], struct('df',3.5,'dr',1.8,'w',2), fcn_Patch_fillSquareAtPoint([0 20], 0), 90015, 1);
assert(isscalar(findall(groot,'Tag','drawnBefore')));

%% BUG B016 and B022: no objects, and an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
x0 = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_Patch_fillSquareAtPoint([0 20], 0);
warning('off','all'); % the function warns that there is nothing to do
[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0, vehicle, obstacles([]));
warning('on','all');
assert(isempty(collFlags) && isempty(collTime) && isempty(collAngle) && isempty(collLoc) && isempty(clearance) && isempty(bodyCollLoc));
figuresBefore = numel(findall(groot,'Type','figure'));
collFlags = fcn_Patch_checkCollisions(x0, vehicle, obstacles, [], 1);
assert(collFlags==1);
assert(numel(findall(groot,'Type','figure'))==figuresBefore); % no plot

%% TEST: 200 random objects, checked with a second method
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The vehicle is moved around in small steps. At each step, the separating
% axis method says whether it overlaps the object: two convex shapes are
% apart if, seen along one of their sides, there is a gap between them
rng(1);
stepAngle = 0.004;
driveAngles = 0:stepAngle:2*pi;
for ith_case = 1:200
    vehicle = struct('df',1+3*rand,'dr',1+2*rand,'w',1+2*rand);
    radius = (4+30*rand)*sign(randn);
    x0 = [10*randn(2,1); 2*pi*rand; 0.35*(2*rand-1); 5+20*rand; radius];
    centerXY = x0(1:2)' + radius*[cos(x0(3)+pi/2) sin(x0(3)+pi/2)];
    objectXY = 3*randn(6,2);
    hullIndices = convhull(objectXY);
    placeAngle = 2*pi*rand;
    objectXY = objectXY(hullIndices(1:end-1),:) + centerXY + (abs(radius)+5*randn)*[cos(placeAngle) sin(placeAngle)];
    [collFlags,collTime,~,~,clearance] = fcn_Patch_checkCollisions(x0, vehicle, struct('pointsX',objectXY(:,1),'pointsY',objectXY(:,2)));
    gaps = fcn_INTERNAL_findGaps(objectXY, vehicle, x0, centerXY, driveAngles);
    if abs(min(gaps))<0.1
        continue % they only just touch, or only just do not: the steps cannot tell
    end
    firstOverlap = find(gaps<=0,1);
    assert(collFlags==~isempty(firstOverlap));
    if collFlags
        assert(abs(collTime - driveAngles(firstOverlap)*abs(radius)/x0(5)) <= 1.01*stepAngle*abs(radius)/x0(5));
    else
        % The room is measured from points spread along the object's outline
        radii = fcn_Patch_CalcCircularTrajectoryGeometry(x0,vehicle);
        closedXY = [objectXY; objectXY(1,:)];
        outlineXY = interp1(1:size(closedXY,1),closedXY,linspace(1,size(closedXY,1),5000));
        outlineRadii = vecnorm(outlineXY-centerXY,2,2);
        room = min(max(outlineRadii-radii(7),radii(6)-outlineRadii));
        assert(abs(clearance-room)<0.01);
    end
end

%%
%%

% 
% [collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles,tf,1)
% 
% 
% % % Add obstacles
% % if 1 == flag_getNewObst
% %   %pause(); % Used for zooming the plot to create more accurate obstacles, if desired
% %   Nobstacles = 1;
% %   % Create an template obstacle structure array to fill
% %   obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
% % 
% %   Nbarrels = 1;
% %   % Add barrels to scenario
% %   obstacles = fcn_Patch_fillBarrelAtPoint(Nbarrels,pi/8)
% % 
% %   % Create some obstacles in the global coordinates
% %   for obstacleInd = Nbarrels+1:Nobstacles
% %     % Add an obstacle by clicking to generate the points and then
% %     % turning the points into a patch object
% %     [xobst,yobst] = ginput;
% %     obstacles(obstacleInd).pointsX = xobst;
% %     obstacles(obstacleInd).pointsY = yobst;
% %     obstacles(obstacleInd).color = [0.4 0.4 0.4];
% %   end
% % end
% %% Check for a collision at the initial configuration
% 
% % Set a flag that will be set if any of the obstacles yield a collision
% initial_collision_flag = 0;
% 
% % Loop through each obstacle, checking for collisions with the vehicle
% for obstacleInd = 1:Nobstacles
%   % Use the polyxpoly function to check for overlaps between the car
%   % bounding box and obstacle polyshapes  
%   % If there are entries in the intersection vectors, there is a
%   % collision. Checking XI only since XI and YI are the same size.
%   [XI,YI] = polyxpoly(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1]));
%   if ~isempty(XI)
%     % Since the intersection vectors were non-empty, there is a
%     % collision. Set the flag appropriately.
%     initial_collision_flag = 1;
%     % Output the collision notification
%     fprintf(1,'Vehicle initial position is in conflict with obstacle %d.\n',obstacleInd);
%     % Determine the overlap between the vehicle and obstacle
%     collisionPoly = intersect(polyshape(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y)),polyshape(obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1])));
%     % Plot the overlapped region in red for the user's review
%     plot(collisionPoly,'facecolor','red')
%   end
% end
% 
% %% Determine the nearest collision
% 
% % Run this check only if the vehicle does not begin in a state of collision
% initial_collision_flag =0;
% if 0 == initial_collision_flag
% tic     % Start timer
% % Run the main collision detection algorithm
% [collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_Patch_checkCollisions(x0,vehicle,obstacles)
% ET = toc;   % Stop timer and store the elapsed time
%   
%   fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);
%   
%   % Plot the car body
%   Rabs = abs(R);
%   frontEdgeOffset = sign(R)*pi/2;
%   
%   % Iterate over all of objects
%   for obstacleInd = 1:Nobstacles
%     % Determine the vehicle heading at the point of collision or near miss
%     % using the angle of the initial vehicle position, theta(1)
%     collHeading = theta(1) + sign(R)*collAngle(obstacleInd) + (pi/2+a0);
%     % Determine the CG location at the point of collision or near miss
%     collCG = [R*cos(theta(1) + sign(R)*collAngle(obstacleInd)) ...
%               R*sin(theta(1) + sign(R)*collAngle(obstacleInd))] + pc;
%     % Plot the vehicle body in the position of the collision or near miss
%     plotVehicleBB(collCG,collHeading,vehicle,1)
%     
%     % Plot the collision or closest clearance point
%     plot(collLoc(obstacleInd,1),collLoc(obstacleInd,2),'r*')
%     
%     % Report the findings, either for a collision or near miss
%     if 1 == collFlags(obstacleInd)
%       fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',obstacleInd,collTime(obstacleInd),collLoc(obstacleInd,1),collLoc(obstacleInd,2));
%     else
%       fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',obstacleInd,clearance(obstacleInd),collLoc(obstacleInd,1),collLoc(obstacleInd,2),collTime(obstacleInd));
%     end
%   end
%   
%   [~,firstColl] = conditionalMin(collTime,collFlags,'== 1');
%   if isempty(firstColl)
%     firstColl = 1;
%   end
%   % Activate figure(1) in case it was de-selected
%   figure(1)
%   % Grab the handle to the axis object of the current figure
%   a1 = gca;
%   % Create or address figure 2
%   f2 = figure(2);
%   % Clear the contents of figure 2, if any
%   clf
%   % Copy all of the contents of the axis object in figure 1 to figure 2
%   a2 = copyobj(a1,f2);
%   % Address figure 2
%   figure(2)
%   % Set the axes fairly tightly around the collision location
%   axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);
% end
% 
% % function plotVehicleBB(pCG,heading,vehicle,figHandle)
% % 
% % % Enumerate the body positions and directions
% % LF = 1; RF = 2; RR = 3; LR = 4; X = 1; Y = 2;
% % 
% % % Address the specified figure
% % figure(figHandle)
% % % Plot the CG location
% % plot(pCG(X),pCG(Y),'ko')
% % plot(pCG(X),pCG(Y),'k+')
% % 
% % % Compute the locations of the bounding box points by adding vectors to the
% % % CG. To move fore/aft, add df/dr at the heading angle or the heading angle
% % % - pi. To move left/right, add w/2 at the heading angle plus/minus pi/2.
% % vehicleBB(LF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading + pi/2);
% % vehicleBB(LF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading + pi/2);
% % vehicleBB(RF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading - pi/2);
% % vehicleBB(RF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading - pi/2);
% % vehicleBB(RR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading - pi/2);
% % vehicleBB(RR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading - pi/2);
% % vehicleBB(LR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading + pi/2);
% % vehicleBB(LR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading + pi/2);
% % % Plot the vehicle bounding box
% % plot(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),'b-','linewidth',1);
% % end
% 
% 
% %%
%  % Script to generate vehicle path and collision data using a constant
% % radius circular model of the vehicle behavior. Assumes the vehicle CG
% % travels on the circle, defined as 
% 
% % Notation: px denotes points. For example, p0 is initial point, pc is the
% % center point, etc.
% addpath('C:\Users\shash\OneDrive\Desktop\FeatureExtraction_Association_PointToPointAssociation\Utilities')  
% 
% % Set the getNewData flag to 1 to set new obstacles by mouse clicking
% flag_getNewObst = 1;
% 
% % Try to add the path to the geometry library containing the function to
% % % find intersections between circles and line segments
% % addpath('~/Documents/MATLAB/PSU_GeometryLib/Functions/')
% % % Confirm that the function path was added successfully, or throw an error
% % if ~exist('fcn_geometry_findIntersectionLineSegmentWithCircle')
% %   error('Cannot find needed dependency fcn_geometry_findIntersectionLineSegmentWithCircle.m')
% % end
% 
% % Clear existing data if new data is desired
% if 1 == flag_getNewObst
%   clearvars -except flag*
% end
% 
% % Enumerate the body positions and directions
% LF = 1; RF = 2; RR = 3; LR = 4; X = 1; Y = 2;
% 
% % Vehicle trajectory information
% vx = 20;                      % longitudinal speed (m/s)
% R = 20;                       % path radius (m) with sign (+ left, - right)
% p0 = [10,-5];     % initial position of vehicle (m,m)
% CoG0 = pi/2;     % initial course-over-ground of vehicle (rad)
% a0 = 5*pi/180;  % vehicle body slip angle (rad)
% tf = 1;        % time horizon to plot (arbitrary)
% % Create a vector of the trajectory information
% x0 = [p0'; CoG0; a0; vx; R];
% % Vehicle dimensional information
% vehicle.dr = 2.2;       % CG-rear bumper distance (m)
% vehicle.df = 3.5;        % CG-front bumper distance (m)
% vehicle.w = 2.3;        % vehicle width (m)
% 
% 
% % Reset ranges on angles to avoid having to handle multiple wraps later in
% % the code
% while CoG0 < 0
%   CoG0 = CoG0 + 2*pi;
% end
% while CoG0 > 2*pi
%   CoG0 = CoG0 - 2*pi;
% end
% while a0 < 0
%   a0 = a0 + 2*pi;
% end
% while a0 > 2*pi
%   a0 = a0 - 2*pi;
% end
% 
% % Set up a figure for plotting the collision geometry
% figure(1)
% clf
% hold on
% grid on
% axis equal
% 
% % Plot the vehicle CG at the initial location
% plot(p0(1),p0(2),'k*')
% % Plot a plus sign over the circle to make something akin to a CG symbol
% plot(p0(1),p0(2),'k+','markersize',8)
% 
% % Calculate center point of vehicle trajectory circle
% pc(1) = p0(1) + R*cos(CoG0+pi/2);
% pc(2) = p0(2) + R*sin(CoG0+pi/2);
% 
% % Generate a circular trajectory for the given time horizon
% del_t = 0.01;
% t = (0:del_t:tf)';
% theta = vx*t/R + CoG0 - sign(R)*pi/2;
% N = length(t);
% pv = zeros(N,2);
% pv(:,1) = abs(R)*cos(theta) + pc(1);
% pv(:,2) = abs(R)*sin(theta) + pc(2);
% % Plot the circular vehicle CG trajectory
% plot(pv(:,1),pv(:,2),'k-.')
% 
% % Calculate the various pertinent radii and corner points of the vehicle
% [radii,vehicleBB,radiiFlags] = fcn_Patch_CalcCircularTrajectoryGeometry(x0,vehicle);
% 
% % Parse out which radii are which in the geometry
% RinsideFront = sign(R)*radii(1);
% RoutsideFront = sign(R)*radii(2);
% Rmin = sign(R)*radii(6);
% Rmax = sign(R)*radii(7);
% 
% % Output some descriptive information about the circular trajectory and the
% % min and max radii cases
% fprintf(1,"Min radius is %0.2f, max radius is %0.2f\n",Rmin,Rmax);
% locations = {'LF','RF','RR','LR','tangent'};
% fprintf(1,"Min radius on the %s point, max radius on the %s point\n",...
%   locations{radiiFlags(1)},locations{radiiFlags(2)});
% 
% % Calculate the offset to the angular position based on the back end of the
% % vehicle (in order to plot the extra portion of the clearance curves)
% rear_angles = atan2(vehicleBB(RR:LR,Y)-pc(Y),vehicleBB(RR:LR,X)-pc(X));
% % Depending on the travel direction, determine the angle to the rearmost
% % point on the vehicle bounding obx
% if R > 0
%   [~,start_idx] = min(rear_angles);
%   start_angle = rear_angles(start_idx);
%   % Correct for cases where wrapping has caused a mis-ordering of the start
%   % and end angles
%   if theta(1) - start_angle > 2*pi
%     start_angle = start_angle + 2*pi;
%   end
%   % Create the vector of points to plot the various radii
%   theta_extra = start_angle:pi/180:CoG0 - pi/2;
% else
%   [~,start_idx] = max(rear_angles);
%   start_angle = rear_angles(start_idx);
%   % Correct for cases where wrapping has caused a mis-ordering of the start
%   % and end angles
%   if theta(1) - start_angle > pi
%     start_angle = start_angle + 2*pi;
%   end
%   % Create the vector of points to plot the various radii
%   theta_extra = start_angle:-pi/180:CoG0 + pi/2;
% end
% % Plot the min and max radii along with the radii for the front corners of
% % the vehicle
% plot(abs(RinsideFront)*cos(theta_extra) + pc(1),abs(RinsideFront)*sin(theta_extra) + pc(2),'-.','color',[0.7 0.7 0.7]);
% plot(abs(RinsideFront)*cos(theta) + pc(1),abs(RinsideFront)*sin(theta) + pc(2),'-','color',[0.7 0.7 0.7]);
% plot(abs(RoutsideFront)*cos(theta_extra) + pc(1),abs(RoutsideFront)*sin(theta_extra) + pc(2),'-.','color',[0.7 0.7 0.7]);
% plot(abs(RoutsideFront)*cos(theta) + pc(1),abs(RoutsideFront)*sin(theta) + pc(2),'-','color',[0.7 0.7 0.7]);
% plot(abs(Rmin)*cos(theta_extra) + pc(1),abs(Rmin)*sin(theta_extra) + pc(2),'r-.');
% plot(abs(Rmin)*cos(theta) + pc(1),abs(Rmin)*sin(theta) + pc(2),'r-');
% plot(abs(Rmax)*cos(theta_extra) + pc(1),abs(Rmax)*sin(theta_extra) + pc(2),'b-.');
% plot(abs(Rmax)*cos(theta) + pc(1),abs(Rmax)*sin(theta) + pc(2),'b-');
% 
% % Plot the initial vehicle location
% plotVehicleBB(p0,CoG0+a0,vehicle,1)
% 
% % Add obstacles
% if 1 == flag_getNewObst
%   %pause(); % Used for zooming the plot to create more accurate obstacles, if desired
%   Nobstacles = 1;
%   % Create an template obstacle structure array to fill
%   obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
% 
%   Nbarrels = 0;
%   % Add barrels to scenario
% %   obstacles = fcn_Patch_fillBarrelAtPoint(Nbarrels,pi/8)
% 
%   % Create some obstacles in the global coordinates
%   for obstacleInd = Nbarrels+1:Nobstacles
%     % Add an obstacle by clicking to generate the points and then
%     % turning the points into a patch object
%     [xobst,yobst] = ginput;
%     obstacles(obstacleInd).pointsX = xobst;
%     obstacles(obstacleInd).pointsY = yobst;
%     obstacles(obstacleInd).color = [0.4 0.4 0.4];
%   end
% end
% 
% % Plot the patch object over the trajectory lines using the patch plotting
% % utility
% [h,hpts] = fcn_Patch_plotPatch(obstacles,1);
% % Update the axis limits to see the complete scenario
% axis auto
% 
% %% Check for a collision at the initial configuration
% 
% % Set a flag that will be set if any of the obstacles yield a collision
% initial_collision_flag = 0;
% 
% % Loop through each obstacle, checking for collisions with the vehicle
% for obstacleInd = 1:Nobstacles
%   % Use the polyxpoly function to check for overlaps between the car
%   % bounding box and obstacle polyshapes
%   [XI,YI] = polyxpoly(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1]));
%   
%   % If there are entries in the intersection vectors, there is a
%   % collision. Checking XI only since XI and YI are the same size.
%   if ~isempty(XI)
%     % Since the intersection vectors were non-empty, there is a
%     % collision. Set the flag appropriately.
%     initial_collision_flag = 1;
%     % Output the collision notification
%     fprintf(1,'Vehicle initial position is in conflict with obstacle %d.\n',obstacleInd);
%     % Determine the overlap between the vehicle and obstacle
%     collisionPoly = intersect(polyshape(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y)),polyshape(obstacles(obstacleInd).pointsX([1:end 1]),obstacles(obstacleInd).pointsY([1:end 1])));
%     % Plot the overlapped region in red for the user's review
%     plot(collisionPoly,'facecolor','red')
%   end
% end
% 
% %% Determine the nearest collision
% 
% % Run this check only if the vehicle does not begin in a state of collision
% if 0 == initial_collision_flag
%   tic     % Start timer
%   % Check for straight-line motion
%   if Inf == abs(R)
%     error('This script does not handle straight line motion. Use script_test_fcn_Patch_checkStraightCollisions instead.');
%   else
%     % Run the main collision detection algorithm
%     [collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc,men] = fcn_Patch_checkCollisions(x0,vehicle,obstacles)
%   end
%   ET = toc;   % Stop timer and store the elapsed time
%   
%   fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);
%   
%   % Plot the car body
%   Rabs = abs(R);
%   frontEdgeOffset = sign(R)*pi/2;
%   
%   % Iterate over all of objects
%   for obstacleInd = 1:Nobstacles
%     % Determine the vehicle heading at the point of collision or near miss
%     % using the angle of the initial vehicle position, theta(1)
%     collHeading = theta(1) + sign(R)*collAngle(obstacleInd) + (pi/2+a0);
%     % Determine the CG location at the point of collision or near miss
%     collCG = [R*cos(theta(1) + sign(R)*collAngle(obstacleInd)) ...
%               R*sin(theta(1) + sign(R)*collAngle(obstacleInd))] + pc;
%     % Plot the vehicle body in the position of the collision or near miss
%     plotVehicleBB(collCG,collHeading,vehicle,1)
%     
%     % Plot the collision or closest clearance point
%     plot(collLoc(obstacleInd,1),collLoc(obstacleInd,2),'r*')
%     
%     % Report the findings, either for a collision or near miss
%     if 1 == collFlags(obstacleInd)
%       fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',obstacleInd,collTime(obstacleInd),collLoc(obstacleInd,1),collLoc(obstacleInd,2));
%     else
%       fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',obstacleInd,clearance(obstacleInd),collLoc(obstacleInd,1),collLoc(obstacleInd,2),collTime(obstacleInd));
%     end
%   end
%   
%   [~,firstColl] = conditionalMin(collTime,collFlags,'== 1');
%   if isempty(firstColl)
%     firstColl = 1;
%   end
%   % Activate figure(1) in case it was de-selected
%   figure(1)
%   % Grab the handle to the axis object of the current figure
%   a1 = gca;
%   % Create or address figure 2
%   f2 = figure(2);
%   % Clear the contents of figure 2, if any
%   clf
%   % Copy all of the contents of the axis object in figure 1 to figure 2
%   a2 = copyobj(a1,f2);
%   % Address figure 2
%   figure(2)
%   % Set the axes fairly tightly around the collision location
%   axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);
% end
% 
% function plotVehicleBB(pCG,heading,vehicle,figHandle)
% 
% % Enumerate the body positions and directions
% LF = 1; RF = 2; RR = 3; LR = 4; X = 1; Y = 2;
% 
% % Address the specified figure
% figure(figHandle)
% % Plot the CG location
% plot(pCG(X),pCG(Y),'ko')
% plot(pCG(X),pCG(Y),'k+')
% 
% % Compute the locations of the bounding box points by adding vectors to the
% % CG. To move fore/aft, add df/dr at the heading angle or the heading angle
% % - pi. To move left/right, add w/2 at the heading angle plus/minus pi/2.
% vehicleBB(LF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading + pi/2);
% vehicleBB(LF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading + pi/2);
% vehicleBB(RF,X) = pCG(X) + vehicle.df*cos(heading)    + vehicle.w/2*cos(heading - pi/2);
% vehicleBB(RF,Y) = pCG(Y) + vehicle.df*sin(heading)    + vehicle.w/2*sin(heading - pi/2);
% vehicleBB(RR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading - pi/2);
% vehicleBB(RR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading - pi/2);
% vehicleBB(LR,X) = pCG(X) + vehicle.dr*cos(heading-pi) + vehicle.w/2*cos(heading + pi/2);
% vehicleBB(LR,Y) = pCG(Y) + vehicle.dr*sin(heading-pi) + vehicle.w/2*sin(heading + pi/2);
% % Plot the vehicle bounding box
% plot(vehicleBB([1:end 1],X),vehicleBB([1:end 1],Y),'b-','linewidth',1);
% end
%

%% Functions follow
function gaps = fcn_INTERNAL_findGaps(objectXY, vehicle, x0, centerXY, driveAngles)
% For each angle that the vehicle has driven around the center, the widest
% gap between it and a convex object, over all directions of their sides;
% negative when they overlap. Instead of moving the vehicle forward, the
% object is turned backward around the center.
turnAngles = driveAngles*sign(x0(6));
heading = x0(3)+x0(4);
cornersXY = [vehicle.df vehicle.w/2; vehicle.df -vehicle.w/2; -vehicle.dr -vehicle.w/2; -vehicle.dr vehicle.w/2];
cornersXY = x0(1:2)' + cornersXY*[cos(heading) sin(heading); -sin(heading) cos(heading)];
fromCenter = objectXY - centerXY;
turnedX = centerXY(1) + fromCenter(:,1)*cos(turnAngles) + fromCenter(:,2)*sin(turnAngles);
turnedY = centerXY(2) - fromCenter(:,1)*sin(turnAngles) + fromCenter(:,2)*cos(turnAngles);
gaps = -inf(size(driveAngles));
numCorners = size(objectXY,1);
for ith_direction = 1:numCorners+2
    if ith_direction <= numCorners % across a side of the object
        nextCorner = mod(ith_direction,numCorners)+1;
        directionX = turnedY(nextCorner,:) - turnedY(ith_direction,:);
        directionY = turnedX(ith_direction,:) - turnedX(nextCorner,:);
        directionLength = hypot(directionX,directionY);
        directionX = directionX./directionLength;
        directionY = directionY./directionLength;
    else % along or across the vehicle
        directionX = cos(heading + (ith_direction-numCorners)*pi/2)*ones(size(driveAngles));
        directionY = sin(heading + (ith_direction-numCorners)*pi/2)*ones(size(driveAngles));
    end
    alongObject = turnedX.*directionX + turnedY.*directionY;
    alongVehicle = cornersXY(:,1)*directionX + cornersXY(:,2)*directionY;
    gaps = max(gaps, max(min(alongObject,[],1)-max(alongVehicle,[],1), min(alongVehicle,[],1)-max(alongObject,[],1)));
end
end % Ends fcn_INTERNAL_findGaps
