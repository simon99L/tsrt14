%% Init
initSigSys

%% ========================================================================
% ===========================  Example 2.1  ===============================
% =========================================================================
clc
figure(1);clf
p1 = [0;0]; % sensor pos 1
p2 = [2;0]; % sensor pos 2
x0 = [1;1]; % target pos
Y1 = ndist(x0,0.05*[1 -0.8;-0.8 1]);    % create distribution 1 (dim 2)
Y2 = ndist(x0,0.05*[1 0.8;0.8 1]);      % create distribution 2 (dim 2)
y1 = rand(Y1,20);   % create 20 samples from distr 1
y2 = rand(Y2,20);   % create 20 samples from distr 2
plot2(Y1,Y2,'conf',90,'legend','off','markersize',18)   % plot distr
hold on
% plot the data points by converting the raw data to pdfclass object
plot2(empdist(y1),empdist(y2),'conf',90,'legend', 'off','linewidth',2)
axis([-0.5 2.5 -0.5 1.5])
hold on
plot(p1(1),p1(2),'*b',p2(1),p2(2),'*g','linewidth',2) % plot sensor pos
text(p1(1),p1(2),'S1')  % add text to data point
text(p2(1),p2(2),'S2')  % add text to data point

%% ========================================================================
% ===========================  Example 2.2  ===============================
% =========================================================================
clc
figure(2);clf

sm = sensormod('[x;x]',[2 0 4 0]);
sm.x0 = x0;
sm.pe = blkdiag(cov(Y1),cov(Y2));  % combine covariance matricies from S1
                                   % and S2
y = simulate(sm,1);  % simulate sensor measurement
xls = ls(sm,y);
xwls = wls(sm,y);
xplot2(xls,xwls, 'conf', 90, 'linewidth',2)
axis([-0.5 2.5 -0.5 1.5])
hold on
plot(p1(1),p1(2),'*b',p2(1),p2(2),'*g','linewidth',2) % plot sensor pos
text(p1(1),p1(2),'S1')  % add text to data point
text(p2(1),p2(2),'S2')  % add text to data point

%% ========================================================================
% ===========================  Example 2.3  ===============================
% =========================================================================
% Page 29
% Two sensors with good range resolution

clc
figure(3);clf

xhatwls = fusion(Y1,Y2);    % sensor fusion formula (WLS)
xhatls = 0.5*Y1 + 0.5*Y2;   % sensor fusion formula (LS)
% Plot the CIs of the original PDFs
plot2(Y1,Y2, 'conf', 90,'legend', 'off','col', 'k','linewidth',2); hold on
% Plot the CIs of the fused PDFs
plot2(xhatwls, xhatls, 'conf', 90,'legend', 'off','linewidth',2); 
axis([-0.5 2.5 -0.5 1.5])
plot(p1(1),p1(2),'*b',p2(1),p2(2),'*g','linewidth',2) % plot sensor pos
text(p1(1),p1(2),'S1')  % add text to data point
text(p2(1),p2(2),'S2')  % add text to data point

%% ========================================================================
% ===========================  Example 2.5  ===============================
% =========================================================================
% Page 34
% Two sensors with good range resolution. Safe fusion example.

clc
figure(4);clf

xhat12 = fusion(Y1,Y2);             % fused estimate (SFF)
xhat121 = fusion(Y1,xhat12);        % double-counting Y1 information
xhatsafe = safefusion(Y1,xhat12);   % safe fusion (not double-counting)
% Plot the CIs of the fused estimate, double-counted estimate and safe
% fused estimate
plot2(xhat12,xhat121,xhatsafe,'conf',90,'legend','off','linewidth',2)
hold on
plot(p1(1),p1(2),'*b',p2(1),p2(2),'*g','linewidth',2) % plot sensor pos
text(p1(1),p1(2),'S1')  % add text to data point
text(p2(1),p2(2),'S2')  % add text to data point
axis([-0.5 2.5 -0.5 1.5])

%% ========================================================================
% ===========================  Example 2.6  ===============================
% =========================================================================
% Page 35
% Processing order in safe fusion.

clc
figure(5);clf

X1 = ndist([1;1],0.1*[1.5 0;0 3]);    % create distribution 1 (dim 2)
X2 = ndist([2;2],0.1*[2 1;1 2]);    % create distribution 2 (dim 2)
X3 = ndist([3;3],0.1*[3 0;0 1.5]);    % create distribution 3 (dim 2)
% Create the fused estimates by fusing in different orders.
Y1 = safefusion(safefusion(X1,X2),X3);  % (1,2),(3)
Y2 = safefusion(safefusion(X1,X3),X2);  % (1,3),(2) 
Y3 = safefusion(safefusion(X2,X3),X1);  % (2,3),(1)
plot2(Y1,Y2,Y3,'conf',90,'legend','off','linewidth',3)
hold on
plot2(X1,X2,X3,'conf',90,'legend','off','linewidth',1)

% The resulting safe fusion between the three observations is different
% depending on the order of the fusion.

%% ========================================================================
% ===========================  Example 3.1  ===============================
% =========================================================================
% Page 46
% Range and bearing sensor, problem setup.

clc
clear
close all

figure(1);clf

% inverse mapping (inverse sensor model x = h^-1(y))
hinv = inline('[p(1)+R*cos(Phi);p(2)+R*sin(Phi)]','R','Phi','p');

% sensor 1
R1 = ndist(100*sqrt(2),5);  % range dist. of sensor 1
Phi1 = ndist(pi/4,0.1);     % bearing dist. of sensor 1
p1 = [0;0];                 % position of sensor 1

R2 = ndist(100*sqrt(2),5);  % range dist. of sensor 2
Phi2 = ndist(3*pi/4,0.1);   % bearing dist. of sensor 2
p2 = [200;0];               % position of sensor 2

xhat1 = hinv(R1, Phi1, p1); 
xhat2 = hinv(R2, Phi2, p2);
plot2(xhat1, xhat2, 'legend','off')
hold on 
axis([-10 210 -10 210])

% The matlab function "inline" is used to create a static function. This is
% the same as using anonymous functions

%% ========================================================================
% ===========================  Example 3.2  ===============================
% =========================================================================
% Page 51
% NLS for a pair of TOA sensors

clc

figure(2);clf
subplot(1,2,1)

th = [0.4 0.1 0.6 0.1]; x0 = [0.5 0.5]; % Position
s = exsensor('toa',2);                  % TOA sensor model (2 sensors)
s.th = th; s.x0 = x0;                   % Change defaults
s.pe = 0.001*eye(2);                    % Noise variance 
plot(s); hold on                        % Plot network
y = simulate(s,1);                      % Generate observations
lh2(s,y,[0:0.02:1],[0:0.02:1]);         % Liklihood function plot
axis([0 1 0 1])
title('Liklihood function (Gaussian noise)')

subplot(1,2,2)
s0 = s; s0.x0 = [0.3;0.3];              % Prior model for estimation
[xhat,shat,res] = ml(s0,y);             % ML calls NLS
shat                                    % Estimate signal model
xplot2(xhat,'conf',90); hold on         % Estimate and covariance plot
plot(res.TH(1,:),res.TH(2,:), '*-')     % Estimate for each iteration
axis([0 1 0 1])
title('NLS estimate, each iteration')

%% ========================================================================
% ===========================  Example 3.3  ===============================
% =========================================================================
% Page 54-55
% Ranging sensors: WLS on linearized model

clc

N = 10;
R1 = ndist(100*sqrt(2),5);          % Range distribution sensor 1
Phi1 = ndist(pi/4,0.1);             % Bearing distribution sensor 1
R2 = ndist(100*sqrt(2),5);          % Range distribution sensor 2
Phi2 = ndist(3*pi/4,0.1);           % Bearing distribution sensor 2
p1 = [0;0]; p2 = [200;0];           % Positions of sensors
Y1 = [R1;Phi1]; Y2 = [R2;Phi2];     % Sensor measurment random variables
y1 = rand(Y1,N); y2 = rand(Y2,N);   % 10 samples per sensor

% Vectorize measurments (rand returns (N,nx) matrix)
y1vec = y1';
y1vec = y1vect(:);
y2vec = y2';
y2vec = y2vect(:);

% Define h(x) and J(x)
hstr = '[sqrt((x(1,:)-p(1)).^2 + (x(2,:) - p(2)).^2); atan2((x(2,:)-p(2)), (x(1,:) - p(1)))]';
h = inline(hstr,'x','p');   % h(x)
dhstr11 = '[(x(1,:)-p(1))./sqrt((x(1,:) - p(1)).^2 + (x(2,:) - p(2)).^2),';
dhstr12 = '(x(2,:)-p(2))./sqrt((x(1,:) - p(1)).^2 + (x(2,:) - p(2)).^2);';
dhstr21 = '-(x(2,:)-p(2))./((x(1,:) - p(1)).^2 + (x(2,:) - p(2)).^2),';
dhstr22 = '(x(1,:)-p(1))./((x(1,:) - p(1)).^2 + (x(2,:) - p(2)).^2)]';
dh = inline([dhstr11 dhstr12 dhstr21 dhstr22],'x','p'); % J(x)
% Linearization point
xbar = [100;90];
% Approximate linear model
y1bar = y1vec-repmat(h(xbar,p1)-dh(xbar,p1)*xbar,N,1);  % approx output 1
H1 = repmat(dh(xbar,p1),N,1);   % Linearized model (sensor 1)
y2bar = y2vec-repmat(h(xbar,p2)-dh(xbar,p2)*xbar,N,1);  % approx output 2
H2 = repmat(dh(xbar,p2),N,1);   % Linearized model (sensor 2)
ybar = [y1bar;y2bar];   % approx output vec
H = [H1;H2];            % linearized sensor model (Both sensors)
% WLS estimate
xhat = H\ybar

%% ========================================================================
% ===========================  Example 4.4  ===============================
% =========================================================================
% Page 82
% TOA and DOA measurments

clc
clear

figure(1);clf

M = 2; N = 1;
th = [0.4 0.1 0.6 0.1];
x0 = [0.5 0.5];
stoa = exsensor('toa',M,N);
stoa.th = th;
stoa.x0 = x0;
stoa.pe = 0.005*eye(M);
plot(stoa)
axis([0 1 0 1])
stoa
y = simulate(stoa,1);
y.y
hold on
lh2(stoa,y)

figure(2);clf
plot(stoa)
hold on
crlb(stoa)
axis([0 1 0 1])

% s=exsensor('toa',3,1);
% plot(s)
% hold on
% crlb(s)
% hold off
% crlb2(s);

%% ========================================================================
% ===========================  Example 9.9.1  =============================
% =========================================================================
% Page 251
% PF

clear

x = 1:100;
h = 20+filter(1,[1 -1.8 0.81],randn(1,100));
N = 15;
z = 100+filter(1,[1 -1.8 0.81],randn(N,1));
u = 2*ones(N,1);
x0 = 20 + cumsum(u);
y = z-interp1(x,h,x0);
yn = y + randn(N,1);
figure(1),clf
plot(x0,y,'o-b',x,h,'g',x0,z-y,'go','linewidth',3)

m.f = inline('x+u','x','u');
m.h = inline('z-interp1(x,h,xp)','xp','h','x','z');
m.pv = ndist(0,5);
m.pe = ndist(0,1);
m.p0 = udist(10,90);

Np = 100; 
w = ones(Np,1)/Np;
xp = rand(m.p0,Np);
figure(2);clf
for k=1:N
    % MU
    yp = m.h(xp,h,x,z(k));
    w = w.*pdf(m.pe,repmat(yn(k,:), Np, 1)-yp);
    w = w/sum(w);
    subplot(3,1,1), stem(xp,Np*w/10)
    xhat(k,:) = w(:)'*xp;
    % Resample
    [xp,w] = resampling(xp,w);
    subplot(3,1,2), stem(xp,Np*w)
    % Time update
    v = rand(m.pv,Np);
    xp = m.f(xp,u(k,:)')+v;
    subplot(3,1,3), stem(xp,Np*w)
    pause(1.0)

end
