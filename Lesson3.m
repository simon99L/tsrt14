%% ========================================================================
% ===========================  Question 2.10  =============================
% =========================================================================
clear 
clc
close all

sm = exsensor('gps2d',2,1);
sm.x0 = [1;1];
sm.pe = 0.01*eye(4);
plot(sm); hold on
sm

% evaluate preformance
y = simulate(sm,1);
lh2(sm,y)
[xls, sls] = ls(sm,y);
[xwls, swls] = wls(sm,y);
figure(2)
%plot(sm,sls,swls)
xplot2(xls,xwls,'conf',90)

%% ========================================================================
% ===========================  Question 3.10  =============================
% =========================================================================
clear 
clc
close all

sm = exsensor('toa',4);
sm.th = [1 1 1 -1 -1 -1 -1 1]; sm.x0 = [0; 0];
sm.pe = 0.01*eye(4);
figure(1), clf, hold on
plot(sm)
axis([-2 2 -2 2])
sm

% evaluate the network preformance
y = simulate(sm,1);
grid = [-2:0.1:2];
lh2(sm,y,grid,grid)
xls = ls(sm,y);
xwls = wls(sm,y);
xnls = estimate(sm,y, 'thmask', zeros(sm.nn(4)));
figure(2); clf
plot(sm), hold on
xplot2(xls,xwls,'conf',90), hold on
figure(4),clf
plot(xnls,'conf',90)
axis([-2 2 -2 2])

% Cremer-Rao lower bound
figure(3), clf
crlb(sm,y)
axis([-2 2 -2 2])

%% ========================================================================
% ===========================  Question 3.7  ==============================
% =========================================================================
clear 
clc
close all

% Solving the parameters by using SLS principle and minimizing VSLS with
% Monte Carlo approach. I.e. solving a and b with linear LS as a function
% of c, plugging in this in to a new LS problem. The cost function is
% minimized.

% generate measurments without noise
a = 1; b = -2; c = 3;
N = 1000;
k = (1:N)';
y = a + b*log(k + c);  % meas

% create the SLS cost function for a grid of c
cg = 0:0.1:5;   % ambigious length and step size

for i = 1:length(cg)
    % calc xhat^l with LS
    H = [ones(N,1) log(k + cg(i))]; 
    xhat = H\y; % LS
    a(i) = xhat(1);
    b(i) = xhat(2);
    VSLS(i) = sum((y-H*xhat).^2);
end

% find c (xhat^l) that minimizes the costfunction VSLS
[~,ind] = min(VSLS);
a(ind)
b(ind)
cg(ind)

%% ========================================================================
% ===========================  Question 4.7  ==============================
% =========================================================================
clear 
clc
close all

% Compute an approiximate Gaussian sistribution for Y using TT1, TT2, UT
% and MCT, respectivly, and illustrate with a plot.
X = ndist([1;1],eye(2));
h = inline('[x(1,:)*x(2,:);x(1,:)/x(2,:)]');    % nonlinear transformation
Y1 = tt1eval(X,h)
Y2 = tt2eval(X,h)
Y3 = uteval(X,h)
Y4 = mceval(X,h)

% plot
figure(1),clf
plot2(Y1,Y2,Y3,Y4)

%% ========================================================================
% ===========================  Question 4.8  ==============================
% =========================================================================
clear 
clc
close all

% consider the sensor model
h = '[x(1,:).*x(2,:);x(1,:)./x(2,:)]';

%% ================================  (a)  =================================
% Turn this into a sensormod object
clc

sm = sensormod(h,[2 0 2 0]);
sm.pe = ndist([0;0],[0.1 0.05;0.05 0.3]);
sm

%% ================================  (b)  =================================
% Simulate meas using x = [1 1]^T

sm.x0 = [1;1];
y = simulate(sm,1);

% ================================  (c)  =================================
% Using the meas in b), estimate x using LS and WLS. Explain the result.

xhatLS = ls(sm,y);
xhatWLS = wls(sm,y);

% plot
figure(1),clf
plot(sm),hold on
xplot2(xhatLS,xhatWLS,'conf',90)
axis auto

%% ========================================================================
% ===========================  Question 4.9  ==============================
% =========================================================================
clear 
clc
close all

th = [1 1 1 0 1 -1 0 -1 -1 -1 -1 0 -1 1 0 1];
x0 = [0;0]; 
s = exsensor('TOA',8);
s.th = th;
s.x0 = x0;
s.pe = 0.1*eye(8)
figure(1),clf
plot(s), axis([-1.5 1.5 -1.5 1.5])
title('Sensor network')

%% ================================  (a)  =================================
% Simulate a meas
clc

y = simulate(s,1);

%% ================================  (b)  =================================
% Estimate the target location. For this, create a new sensor model and
% perterb the target position a bit. Use the LS and WLS methods of the
% sensor model class. To get a difference, use a different meas. variance
% for each sensor. Plot the estimate with an uncert. interval overlayd in
% the sensor model plot.
clc

s2 = s;
s2.x0 = [0.2;0.2];          % perturb target position
s2.pe = diag(rand(8,1));    % perturb meas. noise covariances 
xhatLS = ls(s2,y);          % meas. from s and model form s2
xhatWLS = wls(s2,y);
xhatNLS = ml(s2,y);         % estimate the target location with NLS
figure(1),clf
plot(s), hold on
plot(s2)
xplot2(xhatLS, xhatWLS, xhatNLS,'conf',90)


%% ================================  (c)  =================================
% Compute the CRLB and illustrate with a level curve overlayed in the
% sensor model plot.

figure(2),clf
plot(s), hold on
crlb(s)

%% ========================================================================
% ===========================  Question 5.4  ==============================
% =========================================================================
clear 
clc
close all

% ================================  (a)  =================================
% Simulate N data for x = 0, sigma^2 = 0.1 and apply the MLE. What is the
% MSE? Compare to the approx in 5.3b.

N = 10000;
pe = ndist([0;0],0.1*eye(2));
y = repmat([1;0],1,N) + rand(pe,N)';
xhatML = atan2(y(2,:),y(1,:));
figure(1),clf
hist(xhat,50)
xlabel('x')
mse = mean(xhat.^2)

%% ================================  (b)  =================================
% Simulate data from H0 and H1, respectivly, using e ~ N(0,0.1*I2). Apply
% the test y^T*y < h or y^T*y > h. Plot the ROC curve using numerical eval
% of false alarm rate and detection probability.
clc
N = 10000;
y0 = rand(pe,N)';
y1 = repmat([1;0],1,N) + rand(pe,N)';

T0 = sum(y0.^2, 1)';
T0 = sort(T0);
T1 = sum(y1.^2,1)';
T1 = sort(T1);

s = sensormod('[cos(x(1,:));sin(x(1,:))]',[1 0 2 0]);
s.pe = 0.1*eye(2)
s.x0 = 0;
figure(2),clf
roc(s);
title('ROC curve')
xlabel('PFA'), ylabel('PD')