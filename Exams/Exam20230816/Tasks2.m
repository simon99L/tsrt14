% =========================================================================
% ============================  Task2  ====================================
% =========================================================================
clear, clc, close all
load data20230816.mat

fs = 1;
T = 1;
N = length(ex2_y);
za = sig(ex2_y',fs,zeros(N,1),ex2_x');
R = 10^2*eye(2);    % meas noise cov

figure(1),clf
xplot2(za)

% ==============================  (a)  ===================================%
% mapping problem

nn = [2 0 6 6];
s = sensormod('[th(1:2)-x(1:2);th(3:4)-x(1:2);th(5:6)-x(1:2)]',nn);
s.pe = blkdiag(R,R,R)
s.fs = fs;

% estimate landmark pos
shat = calibrate(s,za); % NWLS 
shat.P

% plot res
plot(shat,'conf',90)
title('estimated landmark pos. with 90% conf. int')

% ==============================  (b)  ===================================%
% SLAM

% new sensor model
nn = [10 0 6 0];
s = sensormod('[x(5:6)-x(1:2);x(7:8)-x(1:2);x(9:10)-x(1:2)]',nn);
s.pe = blkdiag(R,R,R)

% motion model
m = exmotion('cv2d',T);
maug = augment(m,6);
mslam = addsensor(maug,s);

% EKF slam
zb = sig(ex2_y',fs);
% process and meas. noise in model
P0 = blkdiag(diag([0 0 10 10]).^2, 1000^2*eye(6))
xhat = ekf(mslam,zb,'P0',P0,'x0',zeros(10,1))

% plot traj
figure(2), hold on
xplot2(xhat,'conf',90)
% plot landmarks
xplot2(xhat(end),'conf',90,'col','r',5:6)
xplot2(xhat(end),'conf',90,'col','r',7:8)
xplot2(xhat(end),'conf',90,'col','r',9:10)

%% ========================================================================
% ============================  Task4  ====================================
% =========================================================================
clear, clc, close all
load data20230816.mat

y = ex4_y;
x = 250:0.001:350;
N = length(x);

LL1 = @(y,x) log(0.4/sqrt(2*pi*0.0043) * exp(-(y-x).^2/(2*0.0043))+0.006);
LL0 = log(0.01);

for i = 1:N
    LLR(i) = sum(LL1(x(i),y)-LL0);
end

figure(1)
plot(x,LLR)
yline(0,'-r')

[~,ind] = findpeaks(LLR,'MinPeakHeight',0);
x(ind)

