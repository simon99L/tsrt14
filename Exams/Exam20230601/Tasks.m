%% ========================================================================
% ==========================  Task 2  =====================================
% =========================================================================
clear,clc
load data20230601.mat

% ==========================   (a)  =======================================

Nm = 3; % number of landmarks
m = reshape(ex2_m,[6,1]); % approx landmark position
y = ex2_y; % measurements
fs = 1; 
T = 1/fs;

I2 = eye(2);
Z2 = zeros(2);
Fa = [I2 T*I2;Z2 I2];
Ga = [I2*T^2/2;T*I2];
Gu = zeros(4,6);
Q = eye(2);
Qa = Ga*Q*Ga';

Ha = repmat([-eye(2) Z2],[Nm,1]);
Da = eye(6);
R = 100*eye(6);

modela = lss(Fa,Gu,Ha,Da,Qa,R,fs)

z = sig(y',T, repmat(m',[length(y),1]));

P0 = eye(4)*10000;
x0 = [mean(ex2_m') 0 0]';
xhata = kalman(modela,z,'P0',P0,'alg',2,'x0',x0)

figure(1),clf
plot(ex2_m(1,:)', ex2_m(2,:)','rx','LineWidth',2), hold on
xplot2(xhata,'conf',90)
axis([50 400,-100 500])

% ==========================   (b)  ======================================

Fb = blkdiag(Fa,I2,I2,I2);
Gb = [Ga;Z2;Z2;Z2];
Hb = [Ha, Da];
Qb = Gb*Q*Gb';
Rm = 50^2*I2;

modelb = lss(Fb,[],Hb,[],Qb,R,fs);
zb = sig(y',T);

P0b = blkdiag(P0,Rm,Rm,Rm);
x0b = [x0;m];
xhatb = kalman(modelb,zb,'P0',P0b,'alg',2,'x0',x0b)

figure(2),clf
plot(ex2_m(1,:)', ex2_m(2,:)','rx','LineWidth',2), hold on
xplot2(xhatb,'conf',90)
axis([-50 450,-100 600])
xplot2(xhatb(end),'conf',90, 'col','r',5:6)
xplot2(xhatb(end),'conf',90,'col','r',7:8)
xplot2(xhatb(end),'conf',90,'col','r',9:10)

% ==========================   (c)  ======================================
xhatbEnd = xhatb(end);
mCal = xhatbEnd.x(5:end)';
zc = sig(y',T, repmat(mCal',[length(y),1]));
xhatc = kalman(modela,zc,'P0',P0,'alg',2,'x0',x0)

mCal =  reshape(mCal,[2,3]);

figure(1)
plot(mCal(1,:)', mCal(2,:)','mo','LineWidth',2), hold on
xplot2(xhatc,'conf',90,'col','g')
axis([50 400,-100 500])

%% ========================================================================
% ==========================  Task 4  =====================================
% =========================================================================
clear
clc
close all

load data20230601.mat

c0cm_prs = ex4_c0cm_prs;
c78cm_prs = ex4_c78cm_prs;
t = ex4_t;

y0 = c0cm_prs;
y78 = c78cm_prs;
yc = [y0;y78];
h0 = [ones(length(c0cm_prs),1),zeros(length(c0cm_prs),1)];
h78 = [ones(length(c78cm_prs),1),0.78*ones(length(c78cm_prs),1)];
h = [h0;h78];

C = h\yc; % LS
C0 = C(1);
C1 = C(2);
R = var([ y0 - mean(y0) ; y78 - mean(y78)]);

prs = ex4_prs;
y_prs = prs(~isnan(prs));

% As there is only one measurement per time inctanse there is no
% fusion of information. I.e., no need to use WLS.
hhat = (y_prs-C0)/C1;
figure(1),clf
plot(t(~isnan(prs)),hhat, 'x'), hold on

% b) Simulation
clc
cyacc = [ex4_c0cm_acc(:,3);ex4_c78cm_acc(:,3)];
accMean = mean(cyacc);
Racc = var(cyacc - accMean);
q = 10000*[Racc 0;0 Racc];
%q = [0.01 0;0 0.01];
g = 9.82;
x0 = [hhat(1);0;mean(cyacc)-g];
P0 = diag([10 10 10])
H = [C1 0 0]; % linearized measurement relation
y = prs;
u = ex4_acc(:,3)-g;
xhat = x0;  % init
Phat = P0;  % init


% EKF algorithm
for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gw = [T^2/2 0;T 0;0 T];
    Gu = [T^2/2;T;0];
    Q = Gw*q*Gw';

    xhatSim(:,k) = xhat;    % save filter estimates
    PhatSim(k,:,:)= Phat;   % save filter estimates

    % TU
    xhat = F*xhat + Gu*u(k);
    Phat = Q + F*Phat*F';
end

figure(2),clf
plot(t,xhatSim(1,:)), hold on
plot(t,xhatSim(2,:))
plot(t,xhatSim(3,:))

% c)

xhat = x0;  % init
Phat = P0;  % init

% EKF algorithm
for k = 2:length(t)
    T = t(k)-t(k-1);
    F = [1 T -T^2/2;0 1 -T;0 0 1];
    Gw = [T^2/2 0;T 0;0 T];
    Gu = [T^2/2;T;0];
    Q = Gw*q*Gw';
    Q(3,3) = 0.01*T;

    % MU
    S = R + H*Phat*H';
    K = Phat*H'*S^-1;
    if ~isnan(y(k))
        epsilon = y(k)-(H*xhat+C0);
        xhat = xhat + K*epsilon;
        Phat = Phat - K*H*Phat;
    else
        Phat = Phat - K*H*Phat;
    end
    xhatFilt(:,k) = xhat;    % save filter estimates
    PhatFilt(k,:,:)= Phat;   % save filter estimates

    % TU
    xhat = F*xhat + Gu*u(k);
    Phat = Q + F*Phat*F';
end

figure(1)
plot(t,xhatFilt(1,:))
plot(t,xhatFilt(2,:))
plot(t,xhatFilt(3,:))
