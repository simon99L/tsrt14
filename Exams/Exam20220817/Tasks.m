%% ========================================================================
% =============================  Task 2  ==================================
% =========================================================================
clear,clc,close all
load data20220817.mat

t = ex2_t';
y = ex2_y';
T = 1;       % based on diff(t) = [1 1 1 1 ...]
fs = 1;

% ============================  (a)  =====================================%
sensorPos = [1000;1000]
X = [y(:,1).*cos(y(:,2)),y(:,1).*sin(y(:,2))] + sensorPos';
% plot measurements in cartesian coordinates
figure(1),clf
plot(X(:,1),X(:,2),'x'), hold on
plot(X(1,1),X(1,2),'xm'), % plot init pos
% plot radar position
plot(1000,1000,'or')

% constructing a sensor model
s = exsensor('radar'); % one sensor, one target, two dim state
R = diag([10^2 0.1^2]);
s.pe = R;
s.th = sensorPos; % position of radar
s.x0 = [X(1,1),X(1,2)];

% Based on the plot a coordinated turn model seems good.
m = exmotion('ctpv2d',T);

% process noise: based on deafult
% Uncertainty of velocity should be much greater than the others as it is
% in m/s. I.e. fast movment.
Q = blkdiag(zeros(2),30^2,0.01^2,0.1^2);
m.pv = Q;

% ============================  (b)  =====================================%
% combining models for filtering
ms = addsensor(m,s)

% filtering using UKF
ms.x0 = [X(1,1),X(1,2),0,0,0];   % init postion with initial position and 
                                % the rest to zero
P0 = blkdiag(zeros(2), 100^2,3,3); % somtheing reasonable
m.px0 = P0;

zb = sig(y,fs);
xhatUKF = ukf(ms,zb)
%xhatUKF = nltf(ms,zb,'P0',P0,'ukftype','ut1')
figure(2),clf
plot(X(:,1),X(:,2),'x'), hold on
xplot2(xhatUKF,'conf',90)  
plot(s)
axis([0 3000 500 2500])

% ============================  (b)  =====================================%
xhatPF = pf(ms,zb,'Np',1000)
figure(3),clf
plot(X(:,1),X(:,2),'x'), hold on
%xplot2(xhatPF,'conf',90,'scatter','on')  
xplot2(xhatPF,'scatter','on') 
plot(s)
axis([0 3000 500 2500])

%% ========================================================================
% =============================  Task 3  ==================================
% =========================================================================
clear,clc,close all

N = 10000;
sigma = 0.1;

x = 0;
y = [cos(x);sin(x)] + sigma * randn(2,N);

xhat = atan2(y(2,:),y(1,:));

MSE = 1/N * sum((0-xhat).^2)
figure(1),clf
hist(xhat,40)

%% ========================================================================
% =============================  Task 4  ==================================
% =========================================================================
clear,clc,close all
load data20220817.mat

ycal = ex4_y(3,200:330);
y = ex4_y(3,335:410);
tcal = ex4_t(200:330);
t = ex4_t(335:410);
g = 9.82;

% calibration
bias = mean(ycal-g)

% dead reckoning
u = y-g-bias;
x0 = [0;0];
xhat = x0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T;0 1];
    Gu = [T^2/2;T];
    
    xhat = F*xhat + Gu*u(k);
    xhatDead(:,k) = xhat;
end

figure(1),clf
subplot(2,1,1)
plot(t',xhatDead(1,:))
subplot(2,1,2)
plot(t',xhatDead(2,:))

% ============================  (b)  =====================================%
ycal = ex4_y(:,200:330);
y = ex4_y(:,335:410);
tcal = ex4_t(200:330);
t = ex4_t(335:410);
g = 9.82;
gvec = [0;0;g];

% calibration
bias = mean(ycal-gvec,2)

% dead reckoning
x0 = [0;0];
xhat = x0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T;0 1];
    Gu = [T^2/2;T];
    u = norm(y(:,k)-bias)-g;
    
    xhat = F*xhat + Gu*u;
    xhatDead(:,k) = xhat;
end

figure(2),clf
subplot(2,1,1)
plot(t',xhatDead(1,:))
subplot(2,1,2)
plot(t',xhatDead(2,:))