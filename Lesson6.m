%% ========================================================================
% ===========================  Question 7.10  =============================
% =========================================================================
% Implement your own KF.

clear 
clc
close all

% model
fs = 1;
F = [0.55 0.4;0.99 0];
G = [0.3; 0.2];
H = [0.2 0.7];
Q = 0.1^2;  % process noise
Qbar = G*Q*G'; 
R = 0.02^2; % meas. noise
lm = lss(F,[],H,[],Qbar,R,fs);
lm = lss2nl(lm);
x0 = [4;2];
lm.x0 = x0;

% measurments
N = 50;
z = simulate(lm,N);
figure(1)
plot(z);
title('Simulated measurments')

figure(2)
xplot(z);
title('Simulated states')

% init
xhat = [0;0];
P0 = eye(2);
P = P0;

for k = 1:N
    % measurment update
    K = P*H'*inv(H*P*H'+R);
    xhat = xhat + K*(z.y(k)-H*xhat);
    P = P - K*H*P;
    xf(:,k) = xhat; % save state estimate
    Pf(k,:,:) = P; % save state cov
    yhat(:,k) = H*xhat; % for comparison
    % prediction
    xhat = F*xhat;
    P = F*P*F' + G*Q*G';
end

zhatkf = sig(yhat', fs, [], xf', [], Pf);

figure(1)
plot(z,zhatkf)
title('Simulated and estimated measurments')

figure(2)
xplot(z,zhatkf)
subplot(2,1,1)
title('Simulated and estimated states')


%% ========================================================================
% ===========================  Question 8.6  ==============================
% =========================================================================
clear 
clc
close all

% sensor network
sm = exsensor('toa',4);
sm.th = [1 1 1 -1 -1 -1 -1 1]; sm.x0 = [0; 0];
sm.pe = 0.01*eye(4);
figure(1), clf, hold on
plot(sm)
axis([-2 2 -2 2])
sm

% motion model
mm = exmotion('cv2d');

% combined models
cm = addsensor(mm,sm) 
cm.pv = 0.1*cm.pv;  % reduce the velocity
cm.px0 = cm.pe;  
cm

% simulate measurments and true target traj
z = simulate(cm, 10);
figure(1)
xplot2(z);    % plot traj.
title('Simulated traj. and sensor network')

%% filtering
q = 0.8;        % tuning var. for the process noise
Q = q*cm.pv.cov;
zhatekf = ekf(cm,z,'Q',Q); % ekf
zhatukf = ukf(cm,z, 'Q',Q); % ukf

% plot ekf estimated traj
figure(2), clf
sm.plot, hold on
xplot2(z,zhatekf, 'conf',90)
%xplot2(z,zhatekf)
title('EKF traj.')

% plot ukf estimated traj
figure(3), clf
sm.plot, hold on
xplot2(z,zhatukf, 'conf',90)
%xplot2(z,zhatukf)
title('UKF traj.')

% try ekf2
zhatekf2 = ekf2(cm,z,'Q',Q); % 2ekf
figure(4), clf
sm.plot, hold on
xplot2(z,zhatekf2, 'conf',90)
title('EKF2 traj.')

%% ========================================================================
% ===========================  Question 9.5  ==============================
% =========================================================================
% Continuation of Exerecise 8.6. Compare the PF with EKF and UKF.
clc

% pf
%zhatpf = pf(cm,z);

% animation
figure(7),clf
sm.plot, hold on
xplot2(z)
axis([-2 2 -2 2])
zhatpf = pf(cm,z,'Np',100, 'animate', 'on', 'delay',0.5,'type','xplot2', 'ind', [1 2]), hold on

% compare estimated traj, with ekf
figure(5),clf
sm.plot, hold on
xplot2(z,zhatpf, zhatekf, 'conf',90)

% scatter plot
figure(6),clf
sm.plot, hold on
xplot2(z,zhatpf, 'scatter', 'on')

