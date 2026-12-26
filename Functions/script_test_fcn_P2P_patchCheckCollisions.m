% script_test_fcn_P2P_patchCheckCollisions.m
% tests fcn_P2P_patchCheckCollisions.m
%
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - each section makes its own variables, so that it can be run on its own
% - no longer adds a folder that exists only on another computer
% - the comments on df and dr were the wrong way round
% - added cases B013 to B016 and B022, and random objects
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchCheckCollisions, and brought to the form of the
%   IVSG template
% - Added cases for fast mode, plotting, and wrong inputs

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case 10001: positive radius with 3 barrels showing collisions and near miss
figNum = 10001;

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

[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckCollisions(x0,vehicle,obstacles, FigNum=figNum, TimeHorizon=tf)

%% DEMO case 10002: positive radius with a barrels showing single collision
figNum = 10002;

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


[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckCollisions(x0,vehicle,obstacles, FigNum=figNum, TimeHorizon=tf)

%% DEMO case 10003: Vertex/vertices is within track width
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

[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckCollisions(x0,vehicle,obstacles, FigNum=10003, TimeHorizon=tf)

%% DEMO case 10004: The built-in sets
figNum = 10004;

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


[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckCollisions(x0,vehicle,obstacles, FigNum=figNum, TimeHorizon=tf)

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case 20001: 200 random objects, checked with a second method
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
    [collFlags,collTime,~,~,clearance] = fcn_P2P_patchCheckCollisions(x0, vehicle, struct('pointsX',objectXY(:,1),'pointsY',objectXY(:,2)));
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
        radii = fcn_P2P_patchCalcCircularTrajectoryGeometry(x0,vehicle);
        closedXY = [objectXY; objectXY(1,:)];
        outlineXY = interp1(1:size(closedXY,1),closedXY,linspace(1,size(closedXY,1),5000));
        outlineRadii = vecnorm(outlineXY-centerXY,2,2);
        room = min(max(outlineRadii-radii(7),radii(6)-outlineRadii));
        assert(abs(clearance-room)<0.01);
    end
end

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20; 60 60],[0; 0]), FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchCheckCollisions([1; 2], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20],0)), 'P2P:patchCheckCollisions:badState'
    @() fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5), fcn_P2P_patchFillSquareAtPoint([0 20],0)), 'P2P:patchCheckCollisions:badVehicle'
    @() fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), struct('X',1)), 'P2P:patchCheckCollisions:badPatches'
    @() fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20],0), TimeHorizon=-1), 'P2P:patchCheckCollisions:badOption'
    @() fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;Inf], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20],0)), 'P2P:patchCheckCollisions:straightLine'
    };
for ith_case = 1:size(badCases,1)
    errorID = '';
    try
        badCases{ith_case,1}();
    catch caughtError
        errorID = caughtError.identifier;
    end
    assert(strcmp(errorID,badCases{ith_case,2}));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% FAST case 80001: fast mode gives the same answers, and no figure
figuresBefore = numel(findall(groot,'Type','figure'));
normalAnswers = cell(1,6);
fastAnswers = cell(1,6);
rng(1);
[normalAnswers{:}] = fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20; 60 60],[0; 0]), FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20; 60 60],[0; 0]), FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20; 60 60],[0; 0]), FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCheckCollisions([20;0;pi/2;0;10;20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20; 60 60],[0; 0]), FigNum=-1);
end
fastTime = toc(fastTimer);
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',1000*normalTime/numCalls,1000*fastTime/numCalls);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG B002: this script gave the time before the figure number
% 2026_12_24 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The function takes the figure number first, then the time. The calls above
% had the two swapped, so each plot went to the wrong figure and lasted the
% wrong time, with no error message.
close all
figNum = 20001;
tf = 2;
x0 = [10; -5; pi/2; 5*pi/180; 20; 20]; % x, y (m), course, body slip (rad), speed (m/s), radius (m)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_P2P_patchFillSquareAtPoint([-10 15], 0); % a 4 m square on the vehicle's path
fcn_P2P_patchCheckCollisions(x0,vehicle,obstacles, FigNum=figNum, TimeHorizon=tf);

% The plot is in the figure asked for, and in no other
assert(isequal([findall(groot,'Type','figure').Number],figNum));
% The vehicle's path has one point every 0.01 s, so 2 s gives 201 points
pathLine = findall(groot,'Type','line','LineStyle','-.','Color',[0 0 0]);
assert(isscalar(pathLine));
assert(numel(pathLine.XData)==201);

%% BUG B010: an empty rear distance or width was not noticed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The checks looked at the front distance three times
x0 = [10; -5; pi/2; 5*pi/180; 20; 20]; % x, y (m), course, body slip (rad), speed (m/s), radius (m)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_P2P_patchFillSquareAtPoint([-10 15], 0);
for fieldName = {'dr','w'}
    incompleteVehicle = vehicle;
    incompleteVehicle.(fieldName{1}) = [];
    errorText = '';
    try
        fcn_P2P_patchCheckCollisions(x0,incompleteVehicle,obstacles);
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
    [collFlags,collTime,collAngle] = fcn_P2P_patchCheckCollisions(x0, vehicle, fcn_P2P_patchFillSquareAtPoint([squareX 0], 0));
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
[collFlags,~,~,collLoc,clearance] = fcn_P2P_patchCheckCollisions(x0, vehicle, longObject);
assert(collFlags==0);
assert(abs(clearance - (30-hypot(21,3.5)))<1e-9);
assert(max(abs(collLoc - [30 0]))<1e-9);

%% BUG B015: plotting closed the user's figure first
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
close all
figure(90015); hold on
plot(1:3,1:3,'g','Tag','drawnBefore');
fcn_P2P_patchCheckCollisions([20; 0; pi/2; 0; 10; 20], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([0 20], 0), FigNum=90015, TimeHorizon=1);
assert(isscalar(findall(groot,'Tag','drawnBefore')));

%% BUG B016 and B022: no objects, and an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
x0 = [20; 0; pi/2; 0; 10; 20];
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_P2P_patchFillSquareAtPoint([0 20], 0);
warning('off','all'); % the function warns that there is nothing to do
[collFlags,collTime,collAngle,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckCollisions(x0, vehicle, obstacles([]));
warning('on','all');
assert(isempty(collFlags) && isempty(collTime) && isempty(collAngle) && isempty(collLoc) && isempty(clearance) && isempty(bodyCollLoc));
figuresBefore = numel(findall(groot,'Type','figure'));
collFlags = fcn_P2P_patchCheckCollisions(x0, vehicle, obstacles, FigNum=[], TimeHorizon=1);
assert(collFlags==1);
assert(numel(findall(groot,'Type','figure'))==figuresBefore); % no plot

%% Fail conditions
if 1==0
    % (none: the wrong inputs are tested above)
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
