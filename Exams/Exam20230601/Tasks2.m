% =========================================================================
% ===========================  Task2  =====================================
% =========================================================================
clear,clc,close all
load data20230601.mat

% data
Nth = 6;    % number of landmark param
landmarks = reshape(ex2_m, [Nth,1]);
y = ex2_y;
Ny = 6;         % measurement dimsension
N = length(y);  % number of measurements (time instances)
R = 10^2 * eye(2);  % measurement covariance (one landmark)
fs = 1;     % Hz
T = 1/fs;   % sec

% ==============================  (a)  ===================================%
% Tracking the RC car

% motion model: unknown motion so CV2D is a good stat
ma = exmotion('cv2d',T);
% default process noise to start with. Depends on the accel. of the RC car
% which is unknown

% constructing a sensor model
% target state is position and velocity
Nx = 4;
nn = [Nx 0 Ny Nth];
hstr = '[th(1:2) - x(1:2);th(3:4) - x(1:2);th(5:6) - x(1:2)]';
sa = sensormod(hstr, nn);
sa.pe = blkdiag(R, R, R);
sa.th = landmarks;
sa.fs = fs;

% combine models for filtering
mfa = addsensor(ma,sa)

% extended kalman filter
z = sig(y',fs)
Px0 = diag([500 500 500 500]).^2;  % high init uncertainty
x0 = zeros(Nx,1); % unknown init pos and velocity
% measurement and process noise taken from model
xhatEKF = ekf(mfa,z,'P0',Px0);

% plot result
figure(1),clf
plot(sa),hold on            % plot landmarks
xplot2(xhatEKF,'conf',90)   % plot state traj
axis([-50 400 -50 500])

% ==============================  (b)  ===================================%
% SLAM problem

Rm = 50^2 * eye(2); % landmark covariance

% augement the motion model in (a) with landmark position
mb = augment(ma,Nth);  

% new sensor model where landmarks is states
% constructing a sensor model
% target state is position and velocity
nnb = [Nx+6 0 Ny 0];
hstrb = '[x(5:6) - x(1:2);x(7:8) - x(1:2);x(9:10) - x(1:2)]';
sb = sensormod(hstrb, nnb)
sb.pe = blkdiag(R, R, R);
sb.fs = fs;

% add sensor model to augemented motion model
mfb = addsensor(mb,sb)

% estimate target traj. and landmarks with EKFSLAM
P0 = blkdiag(Px0,Rm,Rm,Rm)
p0 = xhatEKF.x(1,1:2)'; % estimated target initial pos. from (a)
x0 = [0;0;0;0;landmarks];
mfb.x0 = x0;
xhatEKFSLAM = ekf(mfb,z,'P0',P0);

% plot result
figure(2),clf, hold on
xplot2(xhatEKFSLAM,'conf',90,'col','r')   % plot state traj
xplot2(xhatEKFSLAM(end), 'conf',90,'col','r',5:6)
xplot2(xhatEKFSLAM(end), 'conf',90,'col','r',7:8)
xplot2(xhatEKFSLAM(end), 'conf',90,'col','r',9:10)
axis([-50 400 -50 500])

% ==============================  (c)  ===================================%
% (a) but with landmarks from (b)

mfc = mfa;
sc = sa;
xhatbEnd = xhatEKFSLAM(end);
mfc.th = xhatbEnd.x(5:10);
sc.th = xhatbEnd.x(5:10);

% extended kalman filter
z = sig(y',fs)
Px0 = diag([500 500 500 500]).^2;  % high init uncertainty
x0 = zeros(Nx,1); % unknown init pos and velocity
% measurement and process noise taken from model
xhatEKFc = ekf(mfc,z,'P0',Px0);

% plot result
figure(3),clf
plot(sc),hold on            % plot landmarks
xplot2(xhatEKF,'conf',90)   % plot state traj
plot(sc),hold on            % plot landmarks
xplot2(xhatEKFc,'conf',90,'col','r')   % plot state traj
axis([-50 400 -50 500])

%% ========================================================================
% ===========================  Task2  =====================================
% =========================================================================
clear,clc,close all
load data20230601.mat

% ==============================  (a)  ====================================
% Calibration of barometer
c0_prs = ex4_c0cm_prs;
c78_prs = ex4_c78cm_prs;

% construct the LS problem
hcal0 = [ones(length(c0_prs),1) zeros(length(c0_prs),1)];
hcal78 = [ones(length(c78_prs),1) 0.78.*ones(length(c78_prs),1)];
hcal = [hcal0;hcal78];

C = hcal\[c0_prs;c78_prs];  % LS estimate of param
C0 = C(1)
C1 = C(2)

Rbar = var([c0_prs-mean(c0_prs);c78_prs-mean(c78_prs)]);  % variance of barom

t = ex4_t;
y_prs = ex4_prs;

% point estimates
hhat = (y_prs-C0)/C1;

% plot
figure(1), clf
plot(t,hhat,'x')

% ==============================  (b)  ====================================
% dead reckoning

% estimating bias of the acc. 
c0_acc_z = ex4_c0cm_acc(:,3);
c78_acc_z = ex4_c78cm_acc(:,3);
g = 9.82;

acc_bias = mean([c0_acc_z;c78_acc_z]) - g
Racc = var([c0_acc_z-mean(c0_acc_z);c78_acc_z-mean(c78_acc_z)])


% dead reckoning
u = ex4_acc(:,3)-g; % input
Rb = 0.001; % bias variance, somthing reasnoble
q = [Racc 0;0 Rb];
x0 = [0;0;acc_bias];
xhat = x0;

for k = 2:length(u)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gu = [T^2/2;T;0];
    Gv = [T^2/2 0;T 0;0 T];
    Q = Gv*q*Gv';

    xhat = F*xhat + Gu*u(k);
    xhatDead(:,k) = xhat;
end

% plot
figure(2),clf
plot(t,xhatDead(1,:)'), hold on
plot(t,xhatDead(2,:)')
plot(t,xhatDead(3,:)')

% ==============================  (c)  ====================================
% filtering

% filtering
u = ex4_acc(:,3)-g; % input
y = y_prs-C0;   % modified pressure meas for linear meas. model
H = [C1 0 0];   % measurement function
Rb = 0.001; % bias variance, somthing reasnoble
q = [Racc 0;0 Rb];
x0 = [2.22;0;acc_bias]; % init hight from point est.
xhat = x0;
P0 = diag([0 1 1]);
Phat = P0;

for k = 2:length(u)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gu = [T^2/2;T;0];
    Gv = [T^2/2 0;T 0;0 T];
    Q = Gv*q*Gv';

    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;
    
    if ~isnan(y_prs(k))
        K = Phat*H'*(H*Phat*H' + Rbar)^-1;
        epsilon = y(k) - H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end

    xhatFilt(:,k) = xhat;

end

% plot
figure(1), hold on
plot(t,xhatFilt(1,:)','LineWidth',2)
plot(t,xhatFilt(2,:)')
plot(t,xhatFilt(3,:)')
legend('point est.','filt. hight', 'filt. vel.', 'filt. bias')
