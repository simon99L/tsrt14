% =========================================================================
% =========================  Task 1  ======================================
% =========================================================================
clear, clc, close all

% ============================  (d)  =====================================%

PA = [0.2 0;0 0.33]; PB = [0.33 0;0 0.5];
XA = ndist([0.8;2], PA); XB = ndist([2;3], PB)

xhat = safefusion(XA,XB)

%% ========================================================================
% =========================  Task 2  ======================================
% =========================================================================
clear, clc, close all
load data20220602.mat

t = ex2_t;
T = 1;      % from looking at diff(t)
y1 = ex2_y1;
y2 = ex2_y2;
y3 = ex2_y3;

R = 5^2;    % meas. variance
N = length(y1); % number of measurements (time instances)

% ===========================  (a)  ======================================%
% Snapshot estimates

% sensor model
nx = 2; % target state dim
% toa sensor as stated in the question, meas distance
s = exsensor('toa',3,1,nx)
s.th = [0 0 100 50 100 -50]; % known sensor positions
s.pe = blkdiag(R,R,R);  % meas noise 
s.x0 = [60;0];          % initial position in the middle
s.px0 = diag([100 100]).^2; % pretty high initial uncertainty

y = sig([y1;y2;y3]',t); % measurements

for k = 1:N
    % finding estimate with NWLS
    shat = estimate(s,y(k),'thmask',zeros(1,6)); 
    xhatSnap(k,:) = shat.x0;
    Psnap(k,:,:) = shat.px0.cov;
end

xhatSnapshot = sig(y.y,t',[],xhatSnap,[],Psnap) 

% plot snapshot estimates
figure(1),clf
xplot2(xhatSnapshot,'conf',90)

% ===========================  (b)  ======================================%
% filtering

% motion model: From (a) I see that the ATV mostly moves straight. I.e. a
% CV2D model should work
m = exmotion('cv2d',T)
% stick with the deafault process noise to begin with

% combine models for filtering
mf1 = addsensor(m,s);
mf1.x0 = [xhatSnapshot.x(1,:)';0;0];
mf1.px0 = blkdiag(squeeze(mean(xhatSnapshot.Px,1)),50^2,50^2)

% filtering of the snapshot estimates can be done with a linear model
mf2 = exlti('cv2d',T); 
% measurement noise should be approx. the same as the uncertainty 
% of the snapshot estimates
mf2.R = squeeze(mean(xhatSnapshot.Px,1));   % measures pos
% stick with the deafualt process noise to begin with

yvirt = sig(xhatSnapshot.x,t');  % virtual measurements

% filtering
% process and meas. noise in models
x0 = [xhatSnapshot.x(1,:)';0;0];  % init pos from snapshot estimate
% init uncertainty from snap.est. Higher uncertainty for unknown velocity
Px0 = blkdiag(squeeze(mean(xhatSnapshot.Px,1)),50^2,50^2); 

xhatEKF = ekf(mf1,y); % filtering raw meas with ekf
% time varying KF for linear model (virtual meas)
xhatKF = kalman(mf2,yvirt,'P0',Px0,'x0',x0,'alg',2); 

% ploting resulting traj
figure(2), hold on
plot(s)
xplot2(xhatEKF,'conf',90,'col','r')
xplot2(xhatKF,'conf',90,'col','g')

%% ========================================================================
% =========================  Task 4  ======================================
% =========================================================================
clear, clc, close all
load data20220602.mat

t = ex4_t-ex4_t(1); % time starts at 0

yacc = ex4_acc(1,:)';
N = length(yacc); % number of meas. (time instances)

% figure(1)
% plot(t,yacc)

calInd = find(t>3.79, 1);   % almost stationary from plot
Ra = var(yacc(1:calInd)');  % approximate accel. variance
Rb = 0.0001;                % something reasnoble for bias variance

% ===========================  (a)  ======================================%
% dead reckoning

% using CV model with added bias state for estimating the accel. bias. The
% accel. measurements is used as input to the model. The process noise is
% related to the acceleration (diviation).

u = yacc;       % use accel. as input
x0 = [0;0;0];   % unknown starting pos so origin is a choice
P0 = diag([0 0 0]); % zero init uncertainty
xhat = x0;
Phat = P0;


for k = 2:N
    T = t(k)-t(k-1);    % sampling time
    F = [1 T -T^2/2;0 1 -T;0 0 1];  % state transition matrix
    Gu = [T^2/2;T;0];       % input matrix
    Gv = [T^2/2 0;T 0;0 T]; % process noise matrix
    Q = Gv*[Ra 0;0 Rb]*Gv';

    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;

    % save dead reckoning
    xhatDead(k,:) = xhat;
    PhatDead(k,:,:) = Phat;
end

%z = sig(yacc,t,u,xhatDead,[],PhatDead);

% plot dead reckoning
figure(1), clf
plot(t,xhatDead(:,1)), hold on
plot(t,xhatDead(:,2))
xlabel('time')
ylabel('position and velocity')
title('Dead reckoning: Pos. and Vel.')

% ===========================  (b)  ======================================%
% filtering 

yvirt = 0;
H = [0 1 0];
boundLow = 0.1;

Ra = 0.1^2;     % tuning process accel. noise
Rb = 0.0001^2;   % tuning process bias noise
Ryvirt = 0.04^2;  
xhat = x0;
Phat = P0;

for k = 2:N
    T = t(k)-t(k-1);    % sampling time
    F = [1 T -T^2/2;0 1 -T;0 0 1];  % state transition matrix
    Gu = [T^2/2;T;0];       % input matrix
    Gv = [T^2/2 0;T 0;0 T]; % process noise matrix
    Q = Gv*[Ra 0;0 Rb]*Gv';

    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;

    if norm(yacc(k)-xhat(3))<boundLow
        K = Phat*H'*(H*Phat*H'+ Ryvirt)^-1; % zero meas. noise
        epsilon = yvirt-H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end

    % save filtering estimates
    xhatFilt(k,:) = xhat;
    PhatFilt(k,:,:) = Phat;
    
end

%z = sig(yacc,t,u,xhatDead,[],PhatDead);

% plot virtual filtering estimates
figure(2), clf
plot(t,xhatFilt(:,1)), hold on
plot(t,xhatFilt(:,2))
plot(t,xhatFilt(:,3))
xlabel('time')
title('DeVirtual filtering: Pos. , Vel. and bias')
legend('pos.','vel.','bias')

% ===========================  (c)  ======================================%
% further improvments

H2 = [1 0 0];
Ryvirt2 = 0.01^2;

xhat = x0;
Phat = P0;

for k = 2:N
    T = t(k)-t(k-1);    % sampling time
    F = [1 T -T^2/2;0 1 -T;0 0 1];  % state transition matrix
    Gu = [T^2/2;T;0];       % input matrix
    Gv = [T^2/2 0;T 0;0 T]; % process noise matrix
    Q = Gv*[Ra 0;0 Rb]*Gv';

    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;

     if norm(yacc(k)-xhat(3))<boundLow
        K = Phat*H'*(H*Phat*H'+ Ryvirt)^-1; % zero meas. noise
        epsilon = yvirt-H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end

    if ( ( k<10 || (k>1340 && k<1350) ) || (k>2100 && k<2110) ) || k>3000
        K = Phat*H2'*(H2*Phat*H2' + Ryvirt2)^-1; % zero meas. noise
        epsilon = yvirt-H2*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H2*Phat;
    end

    % save filtering estimates
    xhatFilt(k,:) = xhat;
    PhatFilt(k,:,:) = Phat;
    
end

%z = sig(yacc,t,u,xhatDead,[],PhatDead);

% plot virtual filtering estimates
figure(3), clf
plot(t,xhatFilt(:,1)), hold on
plot(t,xhatFilt(:,2))
plot(t,xhatFilt(:,3))
xlabel('time')
title('DeVirtual filtering: Pos. , Vel. and bias')
legend('pos.','vel.','bias')