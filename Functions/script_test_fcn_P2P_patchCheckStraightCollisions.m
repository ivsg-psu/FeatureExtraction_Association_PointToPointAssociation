% script_test_fcn_P2P_patchCheckStraightCollisions.m
% tests fcn_P2P_patchCheckStraightCollisions.m
%
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%   Original Write of code
% - C.Beal
%   Functionalized code and added example, creating test suite with
%   different cases
%
% 2022_07_)6-- Shashank Garikipati
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - corrected the expected points in Examples 1, 4, 6 and 7, which did not
%   fit the barrels in those examples. The new values were worked out
%   separately, by walking along each barrel's outline in small steps.
%
% 2026_12_25 - S. Brennan, sbrennan@psu.edu (drafted with Claude)
% - case B010 makes its own variables, so that it can be run on its own
% - the comments on df and dr were the wrong way round
% - added cases B011 to B013, B016, B017, B019 and B022, and random objects
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed with fcn_P2P_patchCheckStraightCollisions, and brought to the form of the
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

%% DEMO case 10001: vehicle vertex to object left edge collision with figure num
figNum = 10001;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184];
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+8;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle1, TimeHorizon=t_h, FigNum=figNum);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10001)
a1 = gca;
f2 = figure(10102);
clf
a2 = copyobj(a1,f2);
figure(10102)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(collFlags(:),1));
assert(all(abs(collLoc - [-5.7348 29.6786])<0.001,'all'));

%% DEMO case 10002: vehicle vertex to right object edge collision with figure num
figNum = 10002;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184];
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569];

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle1, TimeHorizon=t_h, FigNum=figNum);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10002)
a1 = gca;
f2 = figure(10202);
clf
a2 = copyobj(a1,f2);
figure(10202)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(round(collLoc,2),[-4.93 21.74]));

%% DEMO case 10003: object vertex to vehicle edge collision
figNum = 10003;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle2 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle2(1).id = 'qweit';
obstacle2(1).color = [ 0.4 0.4 0.4];
obstacle2(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-2;
obstacle2(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle2, TimeHorizon=t_f, FigNum=figNum);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10003)
a1 = gca;
f2 = figure(10302);
clf
a2 = copyobj(a1,f2);
figure(10302)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(round(collLoc,2),[-6.36 17.12]));

%% DEMO case 10004: vehicle vertex to right object edge collision with figure num
figNum = 10004;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 5*pi/8;      % initial heading of vehicle (rad)
t_h = 1.5;         % time horizon to check (s)
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.5;       % CG-rear bumper distance (m)
vehicle.df = 3.0;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle1 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle1(1).id = 'qwert';
obstacle1(1).color = [ 0.4 0.4 0.4];
obstacle1(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+1;
obstacle1(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569];

obstacle1(2).id = 'qwert';
obstacle1(2).color = [ 0.4 0.4 0.4];
obstacle1(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+5;
obstacle1(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-8;

obstacle1(3).id = 'qwert';
obstacle1(3).color = [ 0.4 0.4 0.4];
obstacle1(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-2;
obstacle1(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+8;


% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle1, TimeHorizon=t_h, FigNum=figNum);
ET = toc;

fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10004)
a1 = gca;
f2 = figure(10402);
clf
a2 = copyobj(a1,f2);
figure(10402)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision point is correct
assert(isequal(collFlags(:),[1;1;1]));
assert(all(abs(collLoc - [-4.184 21.569; -0.184 13.569; -7.184 29.569])<0.001,'all'));

%% DEMO case 10005: vehicle "misses" object
figNum = 10005;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [1,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle3 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle3(1).id = 'qwwrt';
obstacle3(1).color = [ 0.4 0.4 0.4];
obstacle3(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-8;
obstacle3(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle3, TimeHorizon=t_f, FigNum=figNum);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10005)
a1 = gca;
f2 = figure(10502);
clf
a2 = copyobj(a1,f2);
figure(10502)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure near miss point is correct
assert(isequal(round(collLoc,2),[-12.72,18.92]));

%% DEMO case 10006: vehicle "misses" multiple object
figNum = 10006;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [1,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacle3 = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacle3(1).id = 'qwwrt';
obstacle3(1).color = [ 0.4 0.4 0.4];
obstacle3(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-8;
obstacle3(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

obstacle3(2).id = 'qwwrt';
obstacle3(2).color = [ 0.4 0.4 0.4];
obstacle3(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+ 5;
obstacle3(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

obstacle3(3).id = 'qwwrt';
obstacle3(3).color = [ 0.4 0.4 0.4];
obstacle3(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-9;
obstacle3(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+7;
% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacle3, TimeHorizon=t_f, FigNum=figNum);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10006)
a1 = gca;
f2 = figure(10602);
clf
a2 = copyobj(a1,f2);
figure(10602)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure near miss point is correct
assert(isequal(collFlags(:),[0;0;0]));
assert(all(abs(collLoc - [-12.715 18.923; -1.159 16.763; -15.159 28.763])<0.001,'all'));

%% DEMO case 10007: multiple objects => multiple collision and misses
figNum = 10007;

% Vehicle trajectory information
vx =20;        % longitudinal speed (m/s)
p0 = [2,8];     % initial position of vehicle (m,m)
h0 = 6*pi/8;      % initial heading of vehicle (rad)
t_f = 1.5;
% Create a vector of the trajectory information
x0 = [p0'; h0; vx];

% Vehicle dimensional information
vehicle.dr = 1.8;       % CG-rear bumper distance (m)
vehicle.df = 3.5;        % CG-front bumper distance (m)
vehicle.w = 2.3;        % vehicle width (m)

% Define an octagon obstacle that represents a barrel
obstacles = struct('id',{},'color',{},'primitive',{},'primparams',{},'aabb',{},'pointsX',{},'pointsY',{});
obstacles(1).id = 'qweot';
obstacles(1).color = [ 0.4 0.4 0.4];
obstacles(1).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-3;
obstacles(1).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-5;

% Defineing second obstacle patch
obstacles(2).id = 'qwept';
obstacles(2).color = [ 0.4 0.4 0.4];
obstacles(2).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]+3;
obstacles(2).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]-13;

% Defineing third obstacle patch
obstacles(3).id = 'qwipt';
obstacles(3).color = [ 0.4 0.4 0.4];
obstacles(3).pointsX = [-6.159;-6.711;-6.517;-5.691;-4.715;-4.163;-4.357;-5.184]-7;
obstacles(3).pointsY = [21.763;22.590;23.565;24.117;23.923;23.097;22.122;21.569]+6  ;

% detect collision and show visualization
tic
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions(x0,vehicle,obstacles, TimeHorizon=t_f, FigNum=figNum);
ET = toc;


fprintf(1,'Determined collision geometry for %d objects in %0.3f seconds.\n',length(collFlags),ET);

for collInd = 1:length(collFlags)
    if 1 == collFlags(collInd)
        fprintf(1,'  For object %d, found a collision with TTC of %0.2f seconds at (%0.2f,%0.2f)\n',collInd,collTime(collInd),collLoc(collInd,1),collLoc(collInd,2));
    else
        fprintf(1,'  For object %d, no collision detected. Smallest clearance distance is %0.2f units at (%0.2f,%0.2f), occurring at %0.2f seconds.\n',collInd,clearance(collInd),collLoc(collInd,1),collLoc(collInd,2),collTime(collInd));
    end
end

[~,firstColl] = fcn_P2P_conditionalMin(collTime,collFlags,'== 1');

% Create another copy of the figure zoomed into the collision
figure(10007)
a1 = gca;
f2 = figure(10702);
clf
a2 = copyobj(a1,f2);
figure(10702)
axis([collLoc(firstColl,1)-2 collLoc(firstColl,1)+2 collLoc(firstColl,2)-2 collLoc(firstColl,2) + 2]);

% assertion to ensure collision and near miss points are correct
assert(isequal(collFlags(:),[1;1;0]));
assert(all(abs(collLoc - [-7.357 17.122; -1.256 9.6296; -13.159 27.763])<0.001,'all'));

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

%% TEST case 20001: 300 random objects, checked with a second method
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The object is cut with the strip that the vehicle sweeps, with MATLAB's
% polyshape. What is left of it says when the vehicle gets there; if
% nothing is, the rest of the object says how much room there is
rng(1);
for ith_case = 1:300
    vehicle = struct('df',1+3*rand,'dr',1+2*rand,'w',1+2*rand);
    x0 = [10*randn(2,1); 2*pi*rand; 5+20*rand];
    % A shape with 3 to 8 corners, first as seen from the vehicle
    numCorners = randi([3 8]);
    cornerAngles = (0:numCorners-1)'*2*pi/numCorners + 0.3*rand;
    bodyXY = 3*(0.3+rand(numCorners,1)).*[cos(cornerAngles) sin(cornerAngles)] + [60*rand-15 6*randn];
    turn = [cos(x0(3)) sin(x0(3)); -sin(x0(3)) cos(x0(3))];
    worldXY = bodyXY*turn + x0(1:2)';
    [collFlags,collTime,~,clearance] = fcn_P2P_patchCheckStraightCollisions(x0, vehicle, struct('pointsX',worldXY(:,1),'pointsY',worldXY(:,2)));
    shape = polyshape(bodyXY);
    halfWidth = vehicle.w/2;
    ahead  = intersect(shape, polyshape([-vehicle.dr 1e4 1e4 -vehicle.dr],[-1 -1 1 1]*halfWidth));
    behind = intersect(shape, polyshape([-1e4 -vehicle.dr -vehicle.dr -1e4],[-1 -1 1 1]*halfWidth));
    beside = intersect(shape, polyshape([-vehicle.dr 1e4 1e4 -vehicle.dr],[-1 -1 1 1]*1e4));
    assert(collFlags==(area(ahead)>1e-9));
    if collFlags
        assert(abs(collTime - (min(ahead.Vertices(:,1))-vehicle.df)/x0(4))<1e-6);
    elseif area(behind)>1e-9
        room = -vehicle.dr - max(behind.Vertices(:,1));
        if area(beside)>1e-9
            room = min(room, min(abs(beside.Vertices(:,2)))-halfWidth);
        end
        assert(abs(clearance-room)<1e-6);
    else
        assert(abs(clearance - (min(abs(bodyXY(:,2)))-halfWidth))<1e-6);
    end
end

%% TEST case 20002: with a figure number, the results are plotted
figNum = 20002;
rng(1);
fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0; 30 8],[0; 0]), FigNum=figNum);
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(isscalar(figHandle));
assert(~isempty([findall(figHandle,'Type','line'); findall(figHandle,'Type','patch')]));

%% TEST case 20003: wrong inputs are errors, each with its own ID
badCases = {
    @() fcn_P2P_patchCheckStraightCollisions([1; 2], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0],0)), 'P2P:patchCheckStraightCollisions:badState'
    @() fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5), fcn_P2P_patchFillSquareAtPoint([20 0],0)), 'P2P:patchCheckStraightCollisions:badVehicle'
    @() fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), struct('X',1)), 'P2P:patchCheckStraightCollisions:badPatches'
    @() fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0],0), TimeHorizon=-1), 'P2P:patchCheckStraightCollisions:badOption'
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
normalAnswers = cell(1,5);
fastAnswers = cell(1,5);
rng(1);
[normalAnswers{:}] = fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0; 30 8],[0; 0]), FigNum=[]);
rng(1);
[fastAnswers{:}] = fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0; 30 8],[0; 0]), FigNum=-1);
assert(isequaln(normalAnswers,fastAnswers));
assert(numel(findall(groot,'Type','figure'))==figuresBefore);

%% FAST case 80002: the time per call, in normal and in fast mode
numCalls = 20;
normalTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0; 30 8],[0; 0]), FigNum=[]);
end
normalTime = toc(normalTimer);
fastTimer = tic;
for ith_call = 1:numCalls
    fcn_P2P_patchCheckStraightCollisions([0;0;0;10], struct('df',3.5,'dr',1.8,'w',2), fcn_P2P_patchFillSquareAtPoint([20 0; 30 8],[0; 0]), FigNum=-1);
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

%% BUG B010: an empty rear distance or width was not noticed
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The checks looked at the front distance three times
x0 = [2; 8; 6*pi/8; 20]; % x, y (m), heading (rad), speed (m/s)
vehicle = struct('df',3.5,'dr',1.8,'w',2.3); % CG to front bumper, CG to rear bumper, width (m)
obstacles = fcn_P2P_patchFillSquareAtPoint([-8 18], 0);
for fieldName = {'dr','w'}
    incompleteVehicle = vehicle;
    incompleteVehicle.(fieldName{1}) = [];
    errorText = '';
    try
        fcn_P2P_patchCheckStraightCollisions(x0,incompleteVehicle,obstacles);
    catch caughtError
        errorText = caughtError.message;
    end
    assert(endsWith(errorText,'empty.'));
end

%% BUG B011: the plot was drawn once per object
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% With 3 objects, 9 patches and 3 paths were drawn on top of each other
close all
obstacles = fcn_P2P_patchFillSquareAtPoint([20 0; 30 8; 40 -8], [0; 0; 0]);
fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], struct('df',3.5,'dr',1.8,'w',2), obstacles, TimeHorizon=1, FigNum=90011);
fh = findall(groot,'Type','figure','Number',90011);
assert(numel(findall(fh,'Type','patch'))==3);
assert(isscalar(findall(fh,'Type','line','LineStyle','-.')));

%% BUG B012: an object right behind the vehicle had a negative clearance
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The square reaches from x = -22 to -18, and the rear bumper is at x = -1.8
close all
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_P2P_patchFillSquareAtPoint([-20 0], 0);
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, obstacles, TimeHorizon=1, FigNum=90012);
assert(collFlags==0 && collTime==0);
assert(abs(clearance-16.2)<1e-9);
assert(abs(collLoc(1)+18)<1e-9 && abs(bodyCollLoc(1)+1.8)<1e-9);
% The vehicle is drawn where it starts
vehicleBox = findall(groot,'Type','line','LineStyle','-','Color',[0 0 1],'LineWidth',1);
assert(any(arrayfun(@(oneLine) max(abs([min(oneLine.XData) max(oneLine.XData)] - [-1.8 3.5]))<1e-9, vehicleBox)));
% A part beside the vehicle can be closer than the part behind it. This L
% ends 8.2 m behind the bumper, and its long arm passes 0.5 m to the side
shapeL = struct('color',[1 0 0],'pointsX',[-12; -10; -10; 5; 5; -12],'pointsY',[-3; -3; 1.5; 1.5; 3; 3]);
[collFlags,~,~,clearance] = fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, shapeL);
assert(collFlags==0 && abs(clearance-0.5)<1e-9);

%% BUG B013: the time was wrong when the object covers the rear of the vehicle
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
% The square reaches from x = -4 to 0 and covers both rear corners, at
% x = -1.8. The front bumper, at x = 3.5, passed there 0.53 s ago
obstacles = fcn_P2P_patchFillSquareAtPoint([-2 0], 0);
[collFlags,collTime] = fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], struct('df',3.5,'dr',1.8,'w',2), obstacles);
assert(collFlags==1 && abs(collTime+0.53)<1e-9);

%% BUG B016, B017 and B022: no objects, columns, and an empty figure number
% 2026_12_25 by S. Brennan, sbrennan@psu.edu (drafted with Claude)
vehicle = struct('df',3.5,'dr',1.8,'w',2);
obstacles = fcn_P2P_patchFillSquareAtPoint([20 0; 30 8], [0; 0]);
warning('off','all'); % the function warns that there is nothing to do
[collFlags,collTime,collLoc,clearance,bodyCollLoc] = fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, obstacles([]));
warning('on','all');
assert(isempty(collFlags) && isempty(collTime) && isempty(collLoc) && isempty(clearance) && isempty(bodyCollLoc));
figuresBefore = numel(findall(groot,'Type','figure'));
[collFlags,collTime,~,clearance] = fcn_P2P_patchCheckStraightCollisions([0; 0; 0; 10], vehicle, obstacles, TimeHorizon=1, FigNum=[]);
assert(isequal(size(collFlags),[2 1]) && isequal(size(collTime),[2 1]) && isequal(size(clearance),[2 1]));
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
% (none)
