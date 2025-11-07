%% ========================================================================
% ===========================  Question 11.1  =============================
% =========================================================================
% Tracking/navigation: estimating x when the map m is known.
% Mapping: Estimating the map m when the trajektory is known.
% SLAM: When both the state and the map is considered as states to
% estimate.

clear

% Experiment setup
N=16;
fs=1; T=1/fs;                 % Sampling frequency/interval
m0=[0 1 1 1 1 0 1 -1 0 -1 -1 -1 -1 0 -1 1]';  % True sensor positions
p0=[0.9 -0.2]';               % Initial target position
M=length(m0)/2;               % Number of sensors

% Sensor model
smod=exsensor('toa',M);       % TOA model
smod.x0=p0;                   % Initial state
smod.th=m0(:);                % Sensor grid
R=1e-3*eye(M);                % Measurement noise
smod.pe=R;

% Motion model
mmod=exmotion('ctpva2d',1/fs);

% Total model
tmod=addsensor(mmod,smod);
tmod.x0=[p0' 2*pi/N -0.01 pi/2 2*pi/N]'; % Initial state
pv=tmod.pv;
tmod.pv=[];  % No process noise in simulation
% tmod.pv=1e-7*eye(6);  % testing process noise in simulation

% Plots
y=simulate(tmod,2*N);         % Two laps
figure(1), clf
xplot2(y)
hold on
plot(smod,'linewidth',2,'fontsize',18)
axis([-1.2 1.2 -1.2 1.2])

%% ==============================  (a)  ===================================
% First, create a nominal model by copying the true one and then
% perturbeing the map with Gaussian noise with std diviation of, for
% example 0.1. Use the perturbed model as initial model for calibration,
% and estimate the map m as accuratly as possible assuming the trajectory
% is known. Compute the uncertainty in the estimate as an approx Gaussian
% distribution mhat = N(m,Pm), and compare with the true positions. 
clc

sigma = 0.1;
m = m0 + sigma*randn(2*M,1);
mpert = tmod;
mpert.th = m;

% calibrate
mhat = calibrate(mpert,y);
for k = 1:M
    Pth{k} = ndist(mhat.th(2*k-1:2*k), mhat.P(2*k-1:2*k,2*k-1:2*k));
end
figure(2),clf
plot(smod,'linewidth',2,'fontsize',18), hold on
plot2(Pth{:}, 'legend','off')

% compare true and estimated map
disp('mpert.th:')
disp(mpert.th')
disp('mhat.th:')
disp(mhat.th')
disp('tmod.th:')
disp(tmod.th')

% variance of the map coordinates
disp('Variance of the map coordinates:')
disp(diag(mhat.P)')

% Good estimate of the map.

%% ==============================  (b)  ===================================
% Use the estimated map from above and apply the EKF for estimating the
% state (n_x = 6) and covariance. Compare with tracking using the true map
% and the disturbed map.

tmod.pv = pv;   % no process noise
mhat.pv = pv;
mpert.pv = pv;
mhat.pe = mpert.pe;

xhat1 = ekf(tmod,y);    % True model (map)
xhat2 = ekf(mhat,y);    % Estimatd model (map)
xhat3 = ekf(mpert,y);   % Pertubed model (map)

% plot the trajectorys for comparison
xplot2(xhat1,xhat2,xhat3, 'conf',90)

%% ==============================  (c)  ===================================
% Apply the EKF-SLAM. First, generate the augemnted model and then call the
% EKF. Initialize with the the true initial state and the perturbed map, 
% and check the it improves. Try different motion models. 
% Does the map improve?
% How does the tracking error evolve over time? Comment on the result.

% Define the process noise model for CV model and augemnt the motion model 
% with the stationary map states

B = [T^2/2 0; 0 T^2/2;T 0;0 T]; % Page 344
q = 1e1;                        % tuning param for white noise variance
Q4 = B*q*B';                    % process noise for the 2D CV model
Q4aug = zeros(4 + 2*M);
Q4aug(1:4,1:4) = Q4;            % augmented covariance matrix (20x20)

% Use the map to estimate the map and trajectory. Try different initial
% conditions.

mmot = exmotion('cv2d', T);     % motion model
maug = augment(mmot,2*M);       % 4 states and 16 landmark states
nx = mmot.nn(1);                % state dim of target (4 target states)
s = exsensor('toaslam', M, 1, nx);  % TOASLAM sensor model
ms = addsensor(maug,s);         % augmented SLAM model
ms.x0 = [p0' 0 2*pi/N m'];      % initial state es before and pert. landm.
P0 = diag([0 0 0 0]);           % known initial target states
Pmm = sigma^2 * eye(2*M);       % Covariance of landmark positions
ms.px0 = diag([diag(P0);diag(Pmm)]); % augmented initial covariance matrix
ms.pv = Q4aug;                  % process noise in the motion but
                                % no process noise in the landmarks
ms.pe = R;                      % meas. noise given in the excerecise

% Use EKF filtering to estimate target states and landmark positions
% simultaniously. You have a initial guess of the landmarks which is the
% perturbed true landmarks. Here you have assumed a constant number
% of landmarks so no landmark initalization is needed.
xekfslam = ekf(ms,y); 
figure(3), clf
subplot(1,2,1)
xplot2(xekfslam,'conf',90), hold on
title('EKF-SLAm with CV-model')

for k=1:8
    % get initial landmark uncertainty and position estimate for landmark k
    Pmmk = squeeze(xekfslam.Px(1,4+2*k-1:4+2*k,4+2*k-1:4+2*k));
    mhatk = xekfslam.x(1,4+2*k-1:4+2*k)';
    Pth0{k} = ndist(mhatk,Pmmk);            % save data
    % get last landmark uncertainty and position estimate for landmark k
    Pmmk = squeeze(xekfslam.Px(end,4+2*k-1:4+2*k,4+2*k-1:4+2*k));
    mhatk = xekfslam.x(end,4+2*k-1:4+2*k)';
    Pthhat{k} = ndist(mhatk,Pmmk);           % save data
end

% plot uncertainty and estimate for the landmarks 
plot2(Pth0{:}, 'legend', 'off');            % first
plot2(Pthhat{:}, 'legend', 'off');          % last
hold on
plot(smod,'linewidth',2,'fontsize',18)
xplot2(y)
axis([-1.2 1.2 -1.2 1.2])

% Try different motion model. For this case CTPVA2D             
Q6 = diag([0.1 0.1 0.01 0.001 0.01 0.001]); % much less process noise
Q6aug = zeros(6 + 2*M);
Q6aug(1:6,1:6) = Q6;                % aug. process noise

mmot = exmotion('ctpva2d',T);       % motion model
maug = augment(mmot,2*M);           % aug. motion model with landmarks
nx = mmot.nn(1);                    % state dim of target (6 target states)
s = exsensor('toaslam', M, 1, nx);  % TOASLAM sensor model
ms = addsensor(maug, s);
ms.x0 = [p0' 2*pi/N -0.01 pi/2 2*pi/N m'];
P0 = diag([0 0 0 0 0 0]);       % known initial target state
ms.px0 = diag([diag(P0);diag(Pmm)]);
ms.pv = Q6aug;
ms.pe = R;

clear xekfslam
xekfslam = ekf(ms,y);
subplot(1,2,2)
xplot2(xekfslam,'conf',90), hold on
title('EKF-SLAM with CT-model')

clear Pth0 Pthhat Pmmk mhatk
for k=1:8
    % get initial landmark uncertainty and position estimate for landmark k
    Pmmk = squeeze(xekfslam.Px(1,6+2*k-1:6+2*k,6+2*k-1:6+2*k));
    mhatk = xekfslam.x(1,6+2*k-1:6+2*k)';
    Pth0{k} = ndist(mhatk,Pmmk);            % save data
    % get last landmark uncertainty and position estimate for landmark k
    Pmmk = squeeze(xekfslam.Px(end,6+2*k-1:6+2*k,6+2*k-1:6+2*k));
    mhatk = xekfslam.x(end,6+2*k-1:6+2*k)';
    Pthhat{k} = ndist(mhatk,Pmmk);           % save data
end

% plot uncertainty and estimate for the landmarks 
plot2(Pth0{:}, 'legend', 'off');            % first
plot2(Pthhat{:}, 'legend', 'off');          % last
hold on
plot(smod,'linewidth',2,'fontsize',18)
xplot2(y)
axis([-1.2 1.2 -1.2 1.2])


%% ========================================================================
% ===========================  Question 11.3  =============================
% =========================================================================
% Tracking in sensor networks was treated in Exerecise 8.6. In addition,
% now also assume that the sensor positions are uncertain. Consider first
% the mapping (more genderally, the calibration) problem. Assume that you
% have a ground truth trajectory, e.g, using GPS.

%% ==============================  (a)  ===================================
% The mapping problem.
% Simulate data just as in EKF/UKF Exerecise 8.6. y.x contains ground
% truth.
% Make a copy of your model mmspert = mms, and perturbe the sensor
% positions.
% Calibrate the positions.

clear 
clc
close all

% sensor network
s = exsensor('toa',4);
s.th = [1 1 1 -1 -1 -1 -1 1]; s.x0 = [0; 0];
s.pe = 0.001*eye(4);
figure(1), clf, hold on
plot(s)
axis([-2 2 -2 2])
s

% motion model
m = exmotion('cv2d');

% combined models
sm = addsensor(m,s) 
sm.pv = 0.1*sm.pv;  % reduce the velocity
sm.px0 = sm.pe;  
sm

% simulate measurments and true target traj
z = simulate(sm, 10);
figure(1)
xplot2(z);    % plot traj.
title('Simulated traj. and sensor network')

% new for this exerecise
mmspert = sm;
sigma = 0.1;
mmspert.th = sm.th + sigma*randn(size(sm.th));
mmspert.P = sigma^2 * eye(8);
mmspert.th
mmshat = calibrate(mmspert,z)
mmshat.th

% ==============================  (b)  ===================================
% In the EKF SLAM problem, the target is tracked and the sensor positions
% are estimated simultaneously:
% Generate a TOA model with extra states for positions. The last argument
% gives how many states there will be in the motion model.
% Augemnt your motion model with 2M empty states.
% Combine sensor and motion models.
% Set the initial state and its covariance.
% Apply the EKF.

s = exsensor('toaslam',4,1,4);
maug = augment(m,2*4);
mslam = addsensor(maug, s);
mslam.x0 = [m.x0;mmspert.th];
P0 = zeros(4);      % known initial target position
mslam.px0 = diag([diag(P0); diag(mmspert.P)]);

xekfslam = ekf(mslam, z);
xplot2(xekfslam,'conf',90)

for k = 1:4
    Pmmk = squeeze(xekfslam.Px(1,4+2*k-1:4+2*k,4+2*k-1:4+2*k));
    mhatk = squeeze(xekfslam.x(1,4+2*k-1:4+2*k))';
    pth0{k} = ndist(mhatk,Pmmk);
    Pmmk = squeeze(xekfslam.Px(end,4+2*k-1:4+2*k,4+2*k-1:4+2*k));
    mhatk = squeeze(xekfslam.x(end,4+2*k-1:4+2*k))';
    pthhat{k} = ndist(mhatk,Pmmk);
end

plot2(pth0{:}, 'legend', 'off')
plot2(pthhat{:},'legend','off')
