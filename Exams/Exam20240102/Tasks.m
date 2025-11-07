% =========================================================================
% ===========================  Task 2  ====================================
% =========================================================================
clear, clc, close all
load data20240102.mat

y = ex2_y';
t = ex2_t';
R = 0.001;
fs = 1;
T = 1;

% ==============================  (a)  ====================================

% construct sensor model. i use toa as sensor model as it models distance
s = exsensor('toa',3,1,2); % 3 sensors and 1 target with state dim 2
s.th = [-1 0 0 0 1 0];  % sensor pos
s.pe = diag([R,R,R]);   % meas noise
s.fs = fs;

% estimate initial pos
z = sig(y,t);
shat = nls(s,z(1),'thmask',zeros(1,6)) % estimate initial pos
s.x0 = shat.x0;
s.px0 = shat.px0.cov;
x0dist = ndist(shat.x0,shat.px0.cov);

% plot sensor network and initial pos
figure(1),clf
plot(s), hold on
plot2(x0dist,'legend','off')
axis([-1.5 1.5 -2 6])

% ==============================  (b)  ====================================
% filtering

% motion model
Q = diag([0.01 0.1]);
m = exmotion('cv2d',T);
Gv = [T^2*eye(2);T*eye(2)];
m.pv = Gv*Q*Gv';

% combine models
mf = addsensor(m,s)

% init
P0 = blkdiag(shat.px0.cov,diag([1 1])); 
x0 = [shat.x0;0;0];
mf.x0 = x0;
% process noise and meas noise in model

% EKF filtering
xhatEKF = ekf(mf,z,'P0',P0);

% PF filtering
Np = 100;
xhatPF = pf(mf,z,'Np',Np,'proposal','opt');

% plot result
xplot2(xhatEKF,'conf',90)
xplot2(xhatPF, 'conf',90, 'col','r')

%% ========================================================================
% ===========================  Task 3  ====================================
% =========================================================================
clear, clc, close all

% ==============================  (a)  ====================================
syms lam x y1 H e
assume([lam,y1,H,x],'real')

NLL = 1/2 * log(2*pi*lam) + (y1-H*x)^2/(2*lam)
dNLLdlam = diff(NLL,lam)
dNLLdlam2 = diff(dNLLdlam,lam)

solve(dNLLdlam == 0,lam)

% ==============================  (b)  ====================================

LL = -1/2 * log(2*pi*lam) - (y1-H*x)^2/(2*lam);
dLLdlam = diff(LL,lam)
dLLdlam2 = diff(dLLdlam,lam)
dLLdlam2 = subs(dLLdlam2,y1-H*x,e)
expand(dLLdlam2)

%% ========================================================================
% ===========================  Task 4  ====================================
% =========================================================================
clear, clc, close all
load data20240102.mat

T = 1;
fs = 1;
N = length(ex4_yh);     % numer of observations
t = 0:N-1;

% look at the true traj of h
figure(1), hold on
plot(t,ex4_h)

Rh = 10^2;      % meas. noise for compass
Rw = 1;         % meas. noise for gyro
yh = ex4_yh';
yw = ex4_yw';

% ==============================  (a)  ====================================
% KF with h and b as states

% model
F = [1 -T;0 1];
Gu = [T;0];
Gv = [T;0];
H = [1 0];

% process noise
Q = Gv*Rw*Gv';

ma = lss(F,Gu,H,[],Q,Rh,fs)

% KF
za = sig(yh,fs,yw);  % meas. and input
x0 = [0;0];         % unknown initial state
P0 = diag([0.1 1]).^2;
xhata = kalman(ma, za, 'alg',2,'P0',P0)

% plot result
figure(2)
xplot(xhata,'conf',90)
subplot(2,1,1), hold on
plot(t,ex4_h,'-r')
subplot(2,1,2), hold on
yline(1,'-r')

% ==============================  (b)  ====================================
% % KF with h, w, b as states

% model
Fb = [1 T 0;0 1 0;0 0 1];
Gvb = [T^2/2;T;0];
Hb = [1 0 0;0 1 1];

% process noise
q = 2^2;    % tuning var for process noise (angular acceleration variance)
Qb = Gvb*q*Gvb';

% meas. noise
R = [Rh 0;0 Rw];

mb = lss(Fb,[],Hb,[],Qb,R,fs)

% KF
zb = sig([yh,yw],fs);  % meas. and input
x0 = [0;0;0];         % unknown initial state
P0 = diag([0.1 0.1 1]).^2;
xhatb = kalman(mb, zb, 'alg',2,'P0',P0)

% plot result
figure(3)
xplot(xhatb,'conf',90)
subplot(3,1,1), hold on
plot(t,ex4_h,'-r')
subplot(3,1,2), hold on
plot(t,ex4_w,'-r')
subplot(3,1,3), hold on
yline(1,'-r')