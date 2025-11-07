% =========================================================================
% =============================  Task 1  ==================================
% =========================================================================
clear,clc,close all

PA = [0.2 0;0 0.33];
PB = [0.33 0;0 0.5];
xA = [0.8;2];
xB = [2;3];

P = (PA^-1 + PB^-1)^-1
xhat = P*(PA^-1 * xA + PB^-1 * xB)

%% ========================================================================
% =============================  Task 2  ==================================
% =========================================================================
clear,clc,close all
load data20221020.mat

% ===============================  (a)  ==================================%
y = ex2_y';
sigma_r = 100;
sigma_phi = 0.1;
fs = 2; % Hz
T = 1/fs; % sec

% creating radar sensor model
sa = exsensor('radar', 1,1);            % one target and one sensor
sa.th = [0 0];                          % location of radar sensor
sa.pe = diag([sigma_r^2 sigma_phi^2]);  % measurement noise
sa.fs = fs

% ===============================  (b)  ==================================%
% ploting the trasnfomed measuremnets
figure(1),clf
plot(y(:,1).*cos(y(:,2)), y(:,1).*sin(y(:,2)), 'x'), hold on

% Observation: Based on the plot I see that the target moves in a circle
% motion. I.e. the best choice would be to use a coordinated turn model in
% 2D.

% creating a ctcv2d
ma = exmotion('ctpv2d',T);

% ===============================  (c)  ==================================%
% combining sensor and motion model for filtering
ms = addsensor(ma,sa);
p0 = [y(1,1).*cos(y(1,2)); y(1,1).*sin(y(1,2))]; % first position
x0 = [p0;0;0;0];    % rest of the unknown states put to zero
ms.x0 = x0
ms.pv = diag([0 0 500 0 0.1].^2);

z = sig(y,T);  % signal object used in filter function
Px0 = blkdiag(10*eye(2), 100, 3, 3);    % init. uncertainty
ms.px0 = Px0;
xhatUKF = nltf(ms,z,'ukftype','ut1')
%xhatUKF = ukf(ms,z)

xplot2(xhatUKF, 'conf',90)
%xplot2(xhatUKF)

% ===============================  (d)  ==================================%
xhatPF = pf(ms,z,'Np',1000)
figure(2),clf
plot(y(:,1).*cos(y(:,2)), y(:,1).*sin(y(:,2)), 'x'), hold on
%xplot2(xhatPF,'scatter','on')
xplot2(xhatPF,'conf',90)

%% ========================================================================
% =============================  Task 4  ==================================
% =========================================================================
clear,clc,close all
load data20221020.mat

N = length(ex4_acc);
% compute the normalized acceleration measurements
for k = 1:N
    yacc(k,:) = ex4_acc(k,1:2)./norm(ex4_acc(k,1:2));
end
ygyr = ex4_gyr(:,3);
fs = 100;
T = 1/fs;
z = sig(yacc,fs);
N = length(yacc);

h = '[-cos(x);sin(x)]';
s = sensormod(h,[1 0 2 0])
s.pe = eye(2)*0.01^2;

M = N;
% for k = 1:M
%     xhat = estimate(s,z(k));
%     xSnapshots(k) = xhat.x0;
%     Psnapshots(k) = xhat.px0.cov;
% end
% 
% xhatSnapshot = sig(yacc(1:M,:),fs,[],xSnapshots')
load xhatSnap.mat
xplot(xhatSnapshot), hold on


% ===============================  (b)  ==================================%
% Constructing motion model
Gv = T;
q = 0.1;
Q = Gv*q*Gv;

m = nl('x + th*u',[],[1 1 0 1],fs);
m.pv = Gv*q*Gv';
m.th = T;
m.thlabel = 'T'

x0 = 0;
P0 = 0.1;
xhat = x0;
P = P0;
xhatb = zeros(N,1);
u = ygyr;
% dead reconing
for k = 2:N
    xhat = xhat + T*u(k);
    P = P + Q;
    
    % save
    xhatb(k) = xhat;
    Pb(k,:,:) = P;
end

xhatDead = sig(zeros(N,0),fs,[],xhatb,[],Pb);
xplot(xhatDead,'col','g','conf',90)
axis([0 8 -1.5 2.5])

% ===============================  (c)  ==================================%
% combining models
ms = addsensor(m,s)

zc = sig(yacc,fs,u)
xhatEKF = ekf(ms,zc,'P0',P0)

figure(2),clf
xplot(xhatSnapshot,xhatDead,xhatEKF, 'conf',90)
axis([0 8 -1.5 2.5])