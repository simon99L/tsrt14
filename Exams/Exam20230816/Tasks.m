% ========================================================================%
% ==========================  Task 2  ====================================%
% ========================================================================%

%% ============================  (a)  =====================================
clear, clc, close all
load data20230816.mat

x = ex2_x;
y = ex2_y;
fs = 1; % Hz
T = 1/fs; % sec
N = length(y);
R = 10^2 * eye(2);

% sensor model
nn = [2 0 6 6];
%sa = sensormod('[th(1:2)-x;th(3:4)-x;th(5:6)-x]',nn);
sa = sensormod(@(t,x,u,th) th - repmat(x,[3,1]), nn)
sa.x0 = x(:,1);
sa.pe = blkdiag(R,R,R);
sa.fs = fs;
%sa.th = [50 270 120 150 320 400];
sa

% estimating landmarks given known trajectory
za = sig(y',fs,zeros(size(y')),x');
shata = calibrate(sa,za)
% plot result
figure(1),clf
plot(shata), hold on
xplot2(za)
% m1cal = ndist(shata.th(1:2),shata.P(1:2,1:2))
% m2cal = ndist(shata.th(3:4),shata.P(3:4,3:4))
% m3cal = ndist(shata.th(5:6),shata.P(5:6,5:6))
% plot2(m1cal,m2cal,m3cal,'legend','off', 'col','r')
axis([0 450 -200 500])

% disp covariance of the landmark position
shata.P(5:6,5:6)

% ============================  (b)  =====================================
% SLAM problem

mm = exmotion('cv2d',T);
mmaug = augment(mm,6)
nn = [10 0 6 0];
sb = sensormod('[x(5:6)-x(1:2);x(7:8)-x(1:2);x(9:10)-x(1:2)]',nn)
modelb = addsensor(mmaug,sb);
modelb.pe = blkdiag(R,R,R);

% filtering
zb = sig(y',fs);
%x0 = [x(:,1);zeros(8,1)];
x0 = zeros(10,1);
P0 = diag([1 1 100 100 10000 10000 10000 10000 10000 10000]);
xhatb = ekf(modelb,zb,'x0',x0,'P0',P0);
xhatbEnd = xhatb(end); 
PxEnd = squeeze(xhatbEnd.Px);
PxEnd(5:6,5:6)

% plot result
figure(2),clf
xplot2(xhatb,'conf',90,'col','m'), hold on
xplot2(xhatbEnd,'conf',90,'col','g',5:6)
xplot2(xhatbEnd,'conf',90,'col','g',7:8)
xplot2(xhatbEnd,'conf',90,'col','g',9:10)

%% =======================================================================%
% ==========================  Task 4  ====================================%
% ========================================================================%

% ============================  (a)  =====================================
clear, clc, close all
load data20230816.mat

y = ex4_y;
x = (250:0.01:350)';


R = 0.0043;
Pr = 0.4;
range = 350-250;

p1 = @(x,y) Pr/sqrt(2*pi*R) * exp(-(x-y).^2 /(2*R)) + (1-Pr)/range;
p0 = @(x,y) 1/range;

LLR = zeros(size(x));

for i = 1:length(LLR)
    LLR(i) = sum(log(p1(x(i),y)) - log(p0(x(i),y)));
end

figure(1),clf
plot(x,LLR), hold on
yline(0,'--')

[~,ind] = findpeaks(LLR,'MinPeakHeight',0);
x(ind)

