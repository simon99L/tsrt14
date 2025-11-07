%% ========================================================================
%% ======================  1. Sensor calibration  =========================
%% ========================================================================
clear;clc;close all;

addpath('CollectedData\')
addpath('..\')
load('tphatcal.mat'); % Load calibration data

% speed of sound wave
c = 343; % [m/s] 

% Compute measurement errors for each sensor
detectTimeDiff = diff(tphat')'; % Time between detections
detectTimeDiff = detectTimeDiff(:,1:end-1); % Remove faulty detection
error = (detectTimeDiff - 0.5)*c; % Error in range between detections

% Compute histograms of the measurement errors 
figure(1);clf;
for k=1:8
    subplot(2,4,k)
    histfit(error(k,:),21,'normal'), hold on
    xlim([-0.3 0.3])
    str = sprintf('Mic. %d', k);
    title(str)
    xlabel('Error [m]')
end

% Compute the bias and the standard deviation of the measurement noise
errorsMean = mean(error')'; % Mean of the error (Bias)
errorVariance = var(error')'; % The variance of the error 
errorsSTD = sqrt(errorVariance); % The STD of the error 

% covariance matrix for the independent sensor noises
Psensors = diag([errorVariance]);

%% ========================================================================
%% ======================  3. Experiments  ================================
%% ========================================================================
clear detectTimeDiff error k tphat;clc;
load("datasetReal1.mat")
fs = 2;
% Brief description of the microphone configurations,
% and the obtained data.

%% 1) 2D TDOA as range differences (3 obs)
clear sm11 sm12 eMean eVar e eDiffVar eDiffMean
clc

% Constructing the sensor model:

nx = 2; % target dimensions 
nu = 0; % Not used
ny = 3; % Number of observations 
nth = 4*2; % Number of sensor parameters

nn = [nx,nu,ny,nth];
sm11 = sensormod('TDOA2fun',nn);
sm12 = sensormod('TDOA2fun',nn);

% Calculating mean and variance for ref.-sensor difference observations
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
Psensors1 = Psensors(1:4,1:4);      % covariance of the good sensor config.  
Pdiff1 = A*Psensors1*A';            % covariance of the differences
diffMean1 = A*errorsMean(1:4);      % mean of the differences
e1 = ndist(diffMean1,Pdiff1);       % ndist obj of the diff. meas. noise

% Calculating mean and variance for ref.-sensor difference observations
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
Psensors2 = Psensors(5:8,5:8);  % covariance of the good sensor config.  
Pdiff2 = A*Psensors2*A';             % covariance of the differences
diffMean2 = A*errorsMean(5:8);     % mean of the differences
e2 = ndist(diffMean2,Pdiff2);          % ndist obj of the diff. meas. noise

% Uppdating the model with information:
sm11.name = 'sm11';
sm11.x0 = x0; 
sm11.th = mic_locations(1:8);
sm11.pe = e1;
sm11.fs = fs;

sm12.name = 'sm12';
sm12.x0 = x0; 
sm12.th = mic_locations(9:16);
sm12.pe = e2;
sm12.fs = fs;

% Display models
sm11.disp
disp(' ')
disp('Covariance of the error:')
disp('pe = ' );disp(sm11.pe.cov)

sm12.disp
disp(' ')
disp('Covariance of the error:')
disp('pe = ' );disp(sm12.pe.cov)

% plot the two config
figure(2), clf
plot(sm11)
axis([-5 5 -5 5])
title('Configuration 1')
figure(3), clf
plot(sm12)
axis([-5 5 -5 5])
title('Configuration 2')

%% 2) 2D TDOA with bias state
clear sm21 eMean eVar e1 e2 

nx = 3; % Number of target dimensions 
nu = 0; % Not used
ny = 4; % Number of measurment (ny=nth/2)
nth = ny*2; % Number of sensor position (nth=ny*2)

nn = [nx,nu,ny,nth];
sm21 = sensormod('TDOA3fun',nn);
sm22 = sensormod('TDOA3fun',nn);

% Constructing error distributon objekt
e1 = ndist(errorsMean(1:4), diag(errorVariance(1:4)));
e2 = ndist(errorsMean(5:8), diag(errorVariance(5:8)));

% Uppdating the models with information:
sm21.name = 'sm21';
sm21.x0 = [x0 0]; % Initial target position
sm21.th = mic_locations(1:8); % Sensor locations
sm21.pe = e1;
sm21.fs = fs; 

sm22.name = 'sm22';
sm22.x0 = [x0 0]; % Initial target position
sm22.th = mic_locations(9:16); % Sensor locations
sm22.pe = e2;
sm22.fs = fs; 

% Plot and display model
sm21.disp
disp(' ')
disp('Covariance of the error:')
disp('pe = ' );disp(sm21.pe.cov)

sm22.disp
disp(' ')
disp('Covariance of the error:')
disp('pe = ' );disp(sm22.pe.cov)


%% ========================================================================
%% ======================  4. Configuration analysis  =====================
%% ========================================================================
clear e e1 ei ej i j nn ns nth nu nx ny index y1 y2 r1 r2
load('tphatreal.mat')

% Compare your two configurations using at
% least one of your sensor models in at least 
% one of the following aspects:

% (a) Compute the nonlinear least squares (nls) loss function V (x)
% on a grid over plausible target coordinates for a certain measurement y.

% Measurments from configuration 1
ns = 4;
index = 1;
r1 = zeros(1,3);
for j = 2:ns
    r1(1,index) = (tphat(1,1) - tphat(j,1))*c;
    index = index + 1;
end

% Measurments from configuration 2
ns = 8;
index = 1;
r2 = zeros(1,3);
for j = 6:ns
    r2(1,index) = (tphat(5,1) - tphat(j,1))*c;
    index = index + 1;
end

% Construct signal objects
y1 = simulate(sm11); % Measurment for configuration 1
y1.y = r1;
y2 = simulate(sm12); % Measurment for configuration 2
y2.y = r2;

% Plott NLS loss function on a grid
figure(4);clf;
subplot(1,2,1)
sm11.plot, hold on
xgrid = linspace(-5,5,100);
ygrid = linspace(-5,5,100);
lh2(sm11,y1, xgrid, ygrid)
axis([-5 5 -5 5])
hold off;
title('NLS loss function config. 1')

subplot(1,2,2)
sm12.plot, hold on
xgrid = linspace(-5,5,100);
ygrid = linspace(-5,5,100);
lh2(sm12,y2,xgrid,ygrid)
axis([-5 5 -5 5])
hold off;
title('NLS loss function config. 2')

% (b) Compute the Cramér-Rao lower bound (crlb) as a function of
% target position.

xgrid = linspace(-5,5,20);
ygrid = linspace(-5,5,20);

figure(51);clf;

subplot(1,2,1)
sm11.plot, hold on
crlb2(sm11,[],xgrid,ygrid);
axis([-5 5 -5 5])
title('CRLB config. 1')
% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)

subplot(1,2,2)
sm12.plot, hold on
crlb2(sm12,[],xgrid,ygrid);
axis([-5 5 -5 5])
title('CRLB config. 2')
% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)

% ANSWER: The Cramér-Rao lower bound shows that configuration 1 where 
% the sensors are located in a square around the target is the best. 
% It is best because the elipse is smaller for that configuration.


%% ========================================================================
%% ======================  5. Localization  ===============================
%% ========================================================================
clear r y X_snapshot1 P_snapshot Xhat_snapshot,clc

load('tphatreal.mat')

% -------------------------------------------------------------------------
% 1) TDOA as range differences with referense sensor
% -------------------------------------------------------------------------

% The range diffrences r as measurements
ns = 4;
index = 1;
for j = 2:ns
    r(:,index) = (tphat(1,:) - tphat(j,:))*c;
    index = index + 1;
end

N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % measurments as sig object

% Compute NLS estimate of position
for k = 1:N
    smhat = estimate(sm11,y(k),'thmask',zeros(1,8));
    X_snapshot(k,:)=smhat.x0;
    P_snapshot(k,:,:)=smhat.px0.cov;
end

Xhat_snapshot1 = sig(y.y,fs,[],X_snapshot,[],P_snapshot);

figure(6),clf
subplot(1,2,2)
sm11.plot, hold on
xplot2(Xhat_snapshot1,'conf',90)
title('Method 2')

% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)

% -------------------------------------------------------------------------
% 2) TDOA with unknown range/pulse emission time, r0
% -------------------------------------------------------------------------
clear r y X_snapshot P_snapshot,clc

% measurement
r = tphat(1:4,:)' * c; % [m]
N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % measurments as sig object

% Compute NLS estimate of position
for k = 1:N
    smhat = estimate(sm21,y(k),'thmask',zeros(1,8));
    X_snapshot(k,:)=smhat.x0(1:2);
    Px = smhat.px0.cov;
    P_snapshot(k,:,:)=Px(1:2,1:2);
end

Xhat_snapshot2 = sig(y.y,fs,[],X_snapshot,[],P_snapshot);

subplot(1,2,1)
sm21.plot, hold on
xplot2(Xhat_snapshot2,'conf',90), hold on
title('Method 1')

% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)

% -------------------------------------------------------------------------
% Comparison
% -------------------------------------------------------------------------
figure(7),clf
xplot2(Xhat_snapshot1,[], Xhat_snapshot2), hold on
title('Comparison of two localization methods')


%% ========================================================================
%% ======================  6. Tracking  ===================================
%% ========================================================================
clc; clear cooTurnModel

% =========================  motion models  ===============================
fs = 2;
Ts = 1/fs;
ny = 2;

% coordinated turn model
cooTurnModel = exmotion('ctcv2d',Ts);
cooTurnModel.x0 = [x0 0 0 0];
cooTurnModel.px0 = blkdiag( squeeze( Xhat_snapshot1.Px(1 , :, :) ) , 0.001*eye(3));
q1 = 0.0085*1;   % tuning parameter for the process noise
Q = q1*diag([1 1 1 1 1]); % all process noise is the same (can be changed)
cooTurnModel.pv = Q;

% linear motion, constant velocity in 2D
linModel = exlti('cv2d');
linModel.fs = fs;
linModel.R = squeeze( mean( Xhat_snapshot1.Px , 1) );
q2 = 1; % tuning param for the process noise
linModel.Q = linModel.Q * q2; 

% ========  measurement model for nonlinear coordinated trun model  =======

nn = [5 0 2 0]; % 5 states and 2 measurments
H = '[eye(2) , zeros(2,3)]*x';  % only observ position
measModel = sensormod(H,nn);
measModel.fs = fs;
measModel.pe = squeeze( mean( Xhat_snapshot1.Px , 1) ) ;  

% ==================  combined motion and measurment model  ===============
% Combine the motion models with the measurment model

cooTurnModel = addsensor(cooTurnModel, measModel)

% virtual measurment (Snapshot estimates of position)
yVir = sig( Xhat_snapshot1.x , fs , [] , [] , Xhat_snapshot1.Px );

% -------------------------------------------------------------------------
%                      EKF for cooTurnModel
% -------------------------------------------------------------------------

Xhat_ekf = ekf(cooTurnModel,yVir)
figure(8), clf
sm11.plot, hold on
xplot2(Xhat_ekf)
%xplot2(Xhat_ekf, 'conf', 90)
title('EKF with Coordinated turn model')

% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)

% -------------------------------------------------------------------------
%                        KF for linModel
% -------------------------------------------------------------------------

Xhat_kf = kalman(linModel,yVir,'alg',2,'k',0);
figure(9), clf
sm11.plot, hold on
xplot2(Xhat_kf)
%xplot2(Xhat_kf, 'conf', 90)
title('KF with Linear model')

% Plot true trajectory
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',1)


% -------------------------------------------------------------------------
%                        PF of cooTurnModel (ctcv2d)
% -------------------------------------------------------------------------
clear y r Xhat_pf;clc;

% Construct dynamic model with costom measurment model
cooTurnModel2 = exnl('ctcv2d');
cooTurnModel2 = removesensor(cooTurnModel2, 1:2)
h = ['[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]'];

% meas. model
measMod = sensormod(h,[5 0 3 8]);

% Calculating mean and variance for ref.-sensor difference observations
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
Psensors1 = Psensors(1:4,1:4);      % covariance of the good sensor config.  
Pdiff1 = A*Psensors1*A';            % covariance of the differences
diffMean1 = A*errorsMean(1:4);      % mean of the differences
e1 = ndist(diffMean1,Pdiff1);       % ndist obj of the diff. meas. noise

% Uppdating the model with information:
measMod.x0 = [x0,0,0,0]; 
measMod.th = mic_locations(1:8);
measMod.pe = e1;
measMod.fs = fs;

cooTurnModel2 = addsensor(cooTurnModel2, measMod)

cooTurnModel2.fs = fs; % Sampling freq.
cooTurnModel2.x0 = [x0,0,0,0]; % Initial states        
cooTurnModel2.th = mic_locations(1:8); % Mic. locations

% Initial state distribution
cooTurnModel2.px0 = blkdiag( squeeze( Xhat_snapshot1.Px(1 , :, :) ) , 0.001*eye(3));
cooTurnModel2.pe = sm11.pe; % Measurment noise distribution
Q = q1*diag([1 1 1 1 1]); % All process noise is the same (can be changed)
cooTurnModel2.pv = Q; % Process noise distribution
cooTurnModel2.name = 'cooTurnModel2';
cooTurnModel2.disp

% The range diffrences r as measurements
ns = 4;
index = 1;
for j = 2:ns
    r(:,index) = (tphat(1,:) - tphat(j,:))*c;
    index = index + 1;
end
N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % Measurments as sig object

% zhatpf = pf(cooTurnModel2,y,'Np',500, 'animate', 'on', 'delay', 0.5,'type','xplot2', 'ind', [1 2])
zhatpf1 = pf(cooTurnModel2,y,'Np',500, 'delay', 0.5,'type','xplot2', 'ind', [1 2]);

% scatter plot
figure(10),clf
xplot2(zhatpf1, 'scatter', 'on'), hold on
sm11.plot, hold on
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',2)
title('PF of cooTurnModel')

% -------------------------------------------------------------------------
%                        PF of CV2D motion model
% -------------------------------------------------------------------------
clear y r Xhat_pf;clc;

% Construct dynamic model with costom measurment model
linModel2 = exnl('cv2d');
linModel2 = removesensor(linModel2, 1:2);
h = ['[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]'];
% meas. model
measMod = sensormod(h,[4 0 3 8]);

% Calculating mean and variance for ref.-sensor difference observations
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
Psensors1 = Psensors(1:4,1:4);      % covariance of the good sensor config.  
Pdiff1 = A*Psensors1*A';            % covariance of the differences
diffMean1 = A*errorsMean(1:4);      % mean of the differences
e1 = ndist(diffMean1,Pdiff1);       % ndist obj of the diff. meas. noise

% Uppdating the model with information:
measMod.x0 = [x0,0,0]; 
measMod.th = mic_locations(1:8);
measMod.pe = e1;
measMod.fs = fs;

linModel2 = addsensor(linModel2, measMod);

linModel2.fs = fs; % Sampling freq.
linModel2.x0 = [x0,0,0]; % Initial states        
linModel2.th = mic_locations(1:8); % Mic. locations

% Initial state distribution
linModel2.px0 = blkdiag( squeeze( Xhat_snapshot1.Px(1 , :, :) ) , 0.001*eye(2));
linModel2.pe = sm11.pe; % Measurment noise distribution
Q = q1*diag([1 1 1 1]); % All process noise is the same (can be changed)
linModel2.pv = Q; % Process noise distribution
linModel2.name = 'linModel2';
linModel2.disp

% The range diffrences r as measurements
ns = 4;
index = 1;
for j = 2:ns
    r(:,index) = (tphat(1,:) - tphat(j,:))*c;
    index = index + 1;
end
N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % Measurments as sig object

% zhatpf = pf(linModel2,y,'Np',500, 'animate', 'on', 'delay', 0.5,'type','xplot2', 'ind', [1 2])
zhatpf2 = pf(linModel2,y,'Np',500, 'delay', 0.5,'type','xplot2', 'ind', [1 2]);

% scatter plot
figure(11),clf
xplot2(zhatpf2, 'scatter', 'on'), hold on
sm11.plot, hold on
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',2)
title('PF of CV2D')

% -------------------------------------------------------------------------
%                        Plot the result of both models (PF)
% -------------------------------------------------------------------------

% scatter plot
figure(12),clf
subplot(1,2,1)
% xplot2(zhatpf1, 'scatter', 'on'), hold on
xplot2(zhatpf1), hold on
sm11.plot, hold on
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',2)
title('PF of CTCV2D')
subplot(1,2,2)
% xplot2(zhatpf2, 'scatter', 'on'), hold on
xplot2(zhatpf2), hold on
sm11.plot, hold on
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',2)
xlabel('x1')
ylabel('x2')
title('PF of CV2D')

%% ========================================================================
%% ======================  7. Sensitivity  ================================
%% ========================================================================
clc

% -------------------------------------------------------------------------
%                        PF of cooTurnModel (ctcv2d)
% -------------------------------------------------------------------------
clear y r zhatpf3 cooTurnModel2 measMod;clc; close all

% Construct dynamic model with costom measurment model
cooTurnModel2 = exnl('ctcv2d');
cooTurnModel2 = removesensor(cooTurnModel2, 1:2);
h = ['[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) ;' ...
      'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]'];

% measurment model
measMod = sensormod(h,[5 0 3 8]);

% Calculating mean and variance for ref.-sensor difference observations
A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
Psensors1 = Psensors(1:4,1:4);      % covariance of the good sensor config.  
Pdiff1 = A*Psensors1*A';            % covariance of the differences
diffMean1 = A*errorsMean(1:4);      % mean of the differences
e1 = ndist(diffMean1,Pdiff1);       % ndist obj of the diff. meas. noise

% Disturb microphone location
dist_fac = 0.1;
% disturbed_mic_loc = mic_locations(1:8) + dist_fac*[-0.7071;0.7071;0;0;0;0;0;0];
disturbed_mic_loc = mic_locations(1:8) + dist_fac*0.7071;
dist_vec = [0.7071;0.7071]*dist_fac;
norm_dist_vec = norm(dist_vec)

% Uppdating the sensor model with information:
measMod.x0 = [x0,0,0,0]; 
measMod.th = disturbed_mic_loc;
measMod.pe = e1;
measMod.fs = fs;

% Add sensor model to motion model
cooTurnModel2 = addsensor(cooTurnModel2, measMod);
cooTurnModel2.fs = fs; % Sampling freq.
cooTurnModel2.x0 = [x0,0,0,0]; % Initial states        
cooTurnModel2.th = disturbed_mic_loc; % Mic. locations

% Initial state distribution
cooTurnModel2.px0 = blkdiag( squeeze( Xhat_snapshot1.Px(1 , :, :) ) , 0.001*eye(3));
cooTurnModel2.pe = sm11.pe; % Measurment noise distribution
Q = q1*diag([1 1 1 1 1]); % All process noise is the same (can be changed)
cooTurnModel2.pv = Q; % Process noise distribution
cooTurnModel2.name = 'cooTurnModel2';
%cooTurnModel2.disp

% The range diffrences r as measurements
ns = 4;
index = 1;
for j = 2:ns
    r(:,index) = (tphat(1,:) - tphat(j,:))*c;
    index = index + 1;
end
N = 70;                     % Number of measurments to use
y = sig(r(1:N,:), fs);      % Measurments as sig object

% zhatpf = pf(cooTurnModel2,y,'Np',500, 'animate', 'on', 'delay', 0.5,'type','xplot2', 'ind', [1 2])
zhatpf3 = pf(cooTurnModel2,y,'Np',500, 'delay', 0.5,'type','xplot2', 'ind', [1 2]);

% scatter plot
figure(13),clf
xplot2(zhatpf3), hold on
measMod.plot, hold on
xpos = position(2,:);
ypos = position(3,:);
plot(xpos,ypos, 'r', 'LineWidth',2)
title('PF-est. with disturbed mic. location')

% % -------------------------------------------------------------------------
% %                        PF of cooTurnModel (ctcv2d)
% % -------------------------------------------------------------------------
% clear y r zhatpf3 ;clc;
% 
% % Construct dynamic model with costom measurment model
% cooTurnModel2 = exnl('ctcv2d');
% cooTurnModel2 = removesensor(cooTurnModel2, 1:2);
% h = ['[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) ;' ...
%       'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) ;' ...
%       'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]'];
% 
% % meas. model
% measMod = sensormod(h,[5 0 3 8]);
% 
% % Calculating mean and variance for ref.-sensor difference observations
% A = [1 -1 0 0;1 0 -1 0;1 0 0 -1];   % linear transformation (difference)
% Psensors1 = Psensors(1:4,1:4);      % covariance of the good sensor config.  
% Pdiff1 = A*Psensors1*A';            % covariance of the differences
% diffMean1 = A*errorsMean(1:4);      % mean of the differences
% e1 = ndist(diffMean1,Pdiff1);       % ndist obj of the diff. meas. noise
% 
% % Uppdating the model with information:
% measMod.x0 = [x0,0,0,0]; 
% measMod.th = mic_locations(1:8);
% measMod.pe = e1;
% measMod.fs = fs;
% 
% cooTurnModel2 = addsensor(cooTurnModel2, measMod);
% 
% % Disturb microphone location
% factor = 1;
% % disturbed_mic_loc = mic_locations(1:8) + factor*[-0.7071;0.7071;0.7071;0.7071;
% %                                                   0.7071;-0.7071;-0.7071;-0.7071];
% 
% disturbed_mic_loc = mic_locations(1:8) + factor*[-0.7071;0.7071;0;0;
%                                                   0;0;-0.7071;-0.7071];
% dist_vec = [0.7071;0.7071]*factor;
% norm_dist_vec = norm(dist_vec)
% 
% cooTurnModel2.fs = fs; % Sampling freq.
% cooTurnModel2.x0 = [x0,0,0,0]; % Initial states        
% cooTurnModel2.th = disturbed_mic_loc; % Mic. locations
% 
% % Initial state distribution
% cooTurnModel2.px0 = blkdiag( squeeze( Xhat_snapshot1.Px(1 , :, :) ) , 0.001*eye(3));
% cooTurnModel2.pe = sm11.pe; % Measurment noise distribution
% Q = q1*diag([1 1 1 1 1]); % All process noise is the same (can be changed)
% cooTurnModel2.pv = Q; % Process noise distribution
% cooTurnModel2.name = 'cooTurnModel2';
% %cooTurnModel2.disp
% 
% % The range diffrences r as measurements
% ns = 4;
% index = 1;
% for j = 2:ns
%     r(:,index) = (tphat(1,:) - tphat(j,:))*c;
%     index = index + 1;
% end
% N = 70;                     % Number of measurments to use
% y = sig(r(1:N,:), fs);      % Measurments as sig object
% 
% % zhatpf = pf(cooTurnModel2,y,'Np',500, 'animate', 'on', 'delay', 0.5,'type','xplot2', 'ind', [1 2])
% zhatpf3 = ekf(cooTurnModel2,y);
% 
% % scatter plot
% figure(13),clf
% xplot2(zhatpf3), hold on
% sm11.plot, hold on
% xpos = position(2,:);
% ypos = position(3,:);
% plot(xpos,ypos, 'r', 'LineWidth',2)
% title('PF-est. with disturbed mic. location')
