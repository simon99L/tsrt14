%% ========================================================================
% ==========================  Task 1  =====================================
% =========================================================================
clear
clc

XA = ndist([0.8;2],[0.2 0;0 0.33]);
XB = ndist([2;3],[0.33 0;0 0.5]);

safefusion(XA,XB)

%% ========================================================================
% ==========================  Task 2  =====================================
% =========================================================================
clear,clc,close all
load data20220602

% ============================  (a)  =====================================%
y1 = ex2_y1';
y2 = ex2_y2';
y3 = ex2_y3';

t = ex2_t;
T = 1;
fs = 1;

nxa = 2; ns = 3;
sa = exsensor('toa',ns,1,nxa);
sa.x0 = [60;0];
sa.th = [0 0 100 50 100 -50];
sa.pe = [5 0 0;0 5 0;0 0 5].^2;
sa.px0 = eye(2)*100;

y = sig([y1 y2 y3],t)

for k = 1:length(t)
    shat = estimate(sa,y(k),'thmask',zeros(1,ns*2));
    xhatSnapshot(:,k) = shat.x0;
    PhatSnapshot(k,:,:) = shat.px0.cov;
end

z = sig(y.y,t,[],xhatSnapshot',[],PhatSnapshot)
figure(1),clf
plot(sa),hold on
xplot2(z,'conf',90)

% ============================  (b)  =====================================%
clc
% first model (linear)
ms1 = exlti('cv2d',T);
q = 1;
ms1.Q = q * ms1.Q;
ms1.R = squeeze(mean(PhatSnapshot));

% second model (nonlinear)
m = exmotion('cv2d',T);
ms2 = addsensor(m,sa);
ms2.x0 = [xhatSnapshot(:,1);0;0];
P0 = diag([10 10 50 50]);
ms2.px0 = P0;
q = 1;
ms2.pv = q * ms2.pv.cov;

% filtering with snapshots
yvir = sig(xhatSnapshot',t);
x0 = [xhatSnapshot(:,1);0;0];
Q = q * ms1.Q;
R = squeeze(mean(PhatSnapshot));
xhatKF = kalman(ms1,yvir,'alg',2,'P0',P0,'x0',x0,'R',R,'Q',Q);
figure(2),clf
plot(sa),hold on
xplot2(xhatKF,'conf',90,'legend','Snapshot')

% filtering with raw measuremnts
xhatEKF = ekf(ms2,y,'P0',P0,'x0',x0, 'Q',Q);
xplot2(xhatEKF,'conf',90,'col','r','legend','Raw')
legend('','','','','snapshot','raw','Location','NorthWest')

% ============================  (c)  =====================================%

x0 = [0;0;0;0];
%x0 = [xhatSnapshot(:,1);0;0];
sc = removesensor(sa,1);
sc.x0 = x0(1:2);
ms3 = removesensor(ms2,1) % remove sensor 1
ms3.x0 = x0;
ms3.px0 = P0;

% filtering with raw measuremnts
y.y = y.y(:,2:3);
%xhatEKF2 = ekf(ms3,y,'P0',P0*100, 'Q',Q);
xhatEKF2 = pf(ms3,y);
figure(3),clf
plot(sc), hold on
%xplot2(xhatEKF2,'conf',90,'col','b','legend','Raw')
xplot2(xhatEKF2,'col','b','legend','Raw','scatter','on')
legend('','','','','snapshot','raw','Location','NorthWest')

%% ========================================================================
% ==========================  Task 4  =====================================
% =========================================================================
clear,clc,close all
load data20220602

t = ex4_t-ex4_t(1);
y = ex4_acc(1,:);
figure(1),clf
plot(t,y)

% calibration
Ncal = 421;
bias = mean(y(1:Ncal))
accVar = var(y(1:Ncal)-bias)

% ============================  (a)  =====================================%
% Dead reckoning
%qa = 0.1^2;
qa = accVar;
qb = 0.0001^2;
u = y;
x0 = [0;0;0];
P0 = diag([1 1 1]);
xhat = x0;
Phat = P0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gu = [T^2/2;T;0];
    Gv = [T^2/2;T;0];
    Q = Gv*qa*Gv' + T*diag([0 0 qb]);

    % TU
    xhat = F*xhat + Gu*u(k);
    %Phat = F*Phat*F' + Q;
    xhatDead(:,k) = xhat;
end
figure(2),clf
plot(t,xhatDead(1:2,:)')

% ============================  (b)  =====================================%
yvirt = 0;
R = 0.04^2;
theta = 0.05;
x0 = [0;0;0];
P0 = diag([1 1 1]);
xhat = x0;
Phat = P0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gu = [T^2/2;T;0];
    Gv = [T^2/2;T;0];
    Q = Gv*qa*Gv' + T*diag([0 0 qb]);
    H = [0 1 0];
    % MU
    if norm(y(k)-xhat(3)) < theta
        K = Phat*H'*(H*Phat*H'+R)^-1;
        epsilon = yvirt-H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end
    
    % TU
    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;
    xhatFilt(:,k) = xhat;
end
figure(3),clf
plot(t,xhatFilt')
figure(4),clf
plot(t,xhatFilt(3,:)')

% ============================  (c)  =====================================%
pvirt = 0;
Rc = diag([0.01 , 0.04].^2);
x0 = [0;0;0];
P0 = diag([1 1 1]);
xhat = x0;
Phat = P0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gu = [T^2/2;T;0];
    Gv = [T^2/2;T;0];
    Q = Gv*qa*Gv' + T^2*diag([0 0 qb]);
    H = [0 1 0];
    H2 = [1 0 0;0 1 0];

    % MU
    if norm(y(k)-xhat(3)) < theta
        K = Phat*H'*(H*Phat*H'+R)^-1;
        epsilon = yvirt-H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end

    if ((k<10) || ((k>1340) && (k<1350))) || ((k>2100) && (k<2110))
        K = Phat*H2'*(H2*Phat*H2'+Rc)^-1;
        epsilon = pvirt-H2*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H2*Phat;
    end
    
    % TU
    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;
    xhatFilt(:,k) = xhat;
end
figure(5),clf
plot(t,xhatFilt')


%% ==========================  (4 ALT)  ==================================%
pvirt = 0;
Rc = diag([0.01 , 0.04].^2);
x0 = [0;0;0];
P0 = diag([1 1 1]);
xhat = x0;
Phat = P0;

for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T 0;0 1 -T;0 0 1];
    Gu = [0;T;0];
    Gv = [0;T;0];
    Q = Gv*qa*Gv' + T*diag([0 0 qb]);
    H = [0 1 0];
    H2 = [1 0 0;0 1 0];

    % MU
    if norm(y(k)-xhat(3)) < theta
        K = Phat*H'*(H*Phat*H'+R)^-1;
        epsilon = yvirt-H*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    end

    if ((k<10) || ((k>1340) && (k<1350))) || ((k>2100) && (k<2110))
        K = Phat*H2'*(H2*Phat*H2'+Rc)^-1;
        epsilon = pvirt-H2*xhat;
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H2*Phat;
    end
    
    % TU
    xhat = F*xhat + Gu*u(k);
    Phat = F*Phat*F' + Q;
    xhatFilt(:,k) = xhat;
end
figure(5),clf
plot(t,xhatFilt')
