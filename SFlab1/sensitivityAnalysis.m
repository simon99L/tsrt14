%% ========================================================================
%% =========================== 7. Sensitivity =============================
%% ========================================================================
% Run sensorCalibration.m
clc; clear k str sm mm

% Construct motion model
mm = exnl('ctcv2d');

% Calculating measurment noise distribution
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % Linear transformation (difference)
Psensors = Psensors(1:4,1:4);       % Covariance of sensors  
Pe = A*Psensors*A';                 % Measurment noise covariance
ehat = A*errorsMean(1:4);           % Measurment noise mean
e = ndist(ehat,Pe);                 % Measurment noise distribution

% Disturb microphone location
load("datasetReal1.mat")
fac = 0.2;
disturbed_mic_loc1 = mic_locations(1:8) + fac*0.7071; % All northeast
disturbed_mic_loc2 = mic_locations(1:8) +... % Sensor 1 nothwest
    fac*[-0.7071;0.7071;0;0;0;0;0;0];
disturbed_mic_loc3 = mic_locations(1:8) +...     % Sensor 1 and 4 southeast
    fac*[0.7071;-0.7071;0;0;0;0;0.7071;-0.7071];
disturbed_mic_loc4 = mic_locations(1:8) +...     % Sensor 1 northwest
    fac*[-0.7071;0.7071;0;0;0.7071;-0.7071;0;0];  % Sensor 3 southeast
vec = [0.7071;0.7071]*fac;
norm_vec = norm(vec)

% Construct measurment model
h = ['[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]'];
sm = sensormod(h,[5 0 3 8]);
sm.pe = e;
sm.x0 = [x0,0,0,0]; 
sm.fs = 2;

% Construct motion model and add sensor model
mm = exnl('ctcv2d');
mm = removesensor(mm, 1:2);
mm = addsensor(mm, sm);
mm.fs = 2; % Sampling freq.
q1 = 0.0085*1;   % Tuning parameter for the process noise
Q = q1*diag([1 1 1 1 1]); % All process noise is the same (can be changed)
mm.pv = Q; % Process noise covariance 

% Initial state distribution
mm.x0 = [x0,0,0,0]; % Initial state estimate
mm.px0 = blkdiag([0.0045 -0.0003;-0.0003 0.0033],0.001*eye(3)); % Covariance

% Generate measurments
ns = 4;
index = 1;
for j = 2:ns
    r(:,index) = (tphat(1,:) - tphat(j,:))*c;
    index = index + 1;
end
N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % Measurments as sig object


% Filter the measurments with disturbed miclocation 1 
mm.th = disturbed_mic_loc1;
zhatpf1 = pf(mm,y,'Np',500);

% Filter the measurments with disturbed miclocation 2 
mm.th = disturbed_mic_loc2;
zhatpf2 = pf(mm,y,'Np',500);

% Filter the measurments with disturbed miclocation 3 
mm.th = disturbed_mic_loc3;
zhatpf3 = pf(mm,y,'Np',500);

% Filter the measurments with disturbed miclocation 4
mm.th = disturbed_mic_loc4;
zhatpf4 = pf(mm,y,'Np',500);

% Plot all estimated trajectories
xpos = position(2,:);
ypos = position(3,:);
figure(1),clf
subplot(2,2,1)
xplot2(zhatpf1), hold on
sm.th = disturbed_mic_loc1;
sm.plot
plot(xpos,ypos, 'r', 'LineWidth',2)
axis([-4 4 -4 4])
subplot(2,2,2)
xplot2(zhatpf2), hold on
sm.th = disturbed_mic_loc2;
sm.plot
plot(xpos,ypos, 'r', 'LineWidth',2)
axis([-4 4 -4 4])
subplot(2,2,3)
xplot2(zhatpf3), hold on
sm.th = disturbed_mic_loc3;
sm.plot
plot(xpos,ypos, 'r', 'LineWidth',2)
axis([-4 4 -4 4])
subplot(2,2,4)
xplot2(zhatpf4), hold on
sm.th = disturbed_mic_loc4;
sm.plot
plot(xpos,ypos, 'r', 'LineWidth',2)
axis([-4 4 -4 4])
