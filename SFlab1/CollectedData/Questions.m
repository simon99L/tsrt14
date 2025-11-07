%% ========================================================================
% ===========================  Question 1  ================================
% =========================================================================
clear 
clc
close all

addpath('CollectedData\')
load tphatcal.mat

differ = diff(tphat')';
differ = differ(:,1:end-1); % remove outlier (last difference)
error = differ-0.5;
errorsMean = mean(error')';
errorVariance = var(error')';

% plot the histograms together witht the fitted normal distributions
figure(1);clf
for i = 1:8
    subplot(4,4,i)
    histfit(error(i,:),11)
end

%% ========================================================================
% ========================  Test pairwise diff (6 obs)  ===================
% =========================================================================

clc

% mean and variance for pairwise different observations
ns = 4;
index = 1;
for i = 1:ns-1
    for j = i+1:ns
        ej = ndist(errorsMean(j),errorVariance(j));
        ei = ndist(errorsMean(i),errorVariance(i));
        eVar(index) = var(ei-ej);
        eMean(index) = mean(ei-ej);
        index = index + 1;
    end
end

% measurement noise for pairwise difference
e = ndist(eMean'.*336,diag(eVar).*336^2)


% measurements of pairwise difference
load tphatreal.mat 
n = 4;
index = 1;
for i = 1:n-1
    for j = i+1:n
        pairwiseDifferences(index) = tphat(i,1) - tphat(j,1);
        index = index + 1;
    end
end

rij = pairwiseDifferences.*336

% Sensor model

nSensor = 4; nTarget = 1; stateDim = 2;
sm = exsensor('tdoa2', nSensor,nTarget,stateDim);
sm.x0 = [0.023444175720215;1.066157829446938]; % Change later
sm.th = [-3.0226 3.127 2.8897 3.4078 2.8332 -3.6765 -3.0502 -3.5568];
sm.pe = e;
sm.pe
sm

% plot sensor config
figure(1),clf,hold on
plot(sm)

% estimate
y = simulate(sm,1);
y.y = rij

xhatNLS = ml(sm,y);
xhatNLS.x;
xplot2(xhatNLS,'conf',90);

% performence
figure(2);clf
plot(sm), hold on
grid = [-3:0.1:3];
lh2(sm,y,grid,grid)

%% ========================================================================
% ========================  Test pairwise diff (3 obs)  ===================
% =========================================================================
% Choosing S1 as reference sensor and make 3 differences with this.

clc
clear pairwiseDifferences i e eMean eVar
load tphatreal.mat 
load G6April3Real.mat

% sampling freq
fs = 2;

% mean and variance for pairwise different observations (3 obs)
e1 = ndist(errorsMean(1),errorVariance(1)); % dist for ref sensor error
ns = 4;
index = 1;
for j = 2:ns
        ej = ndist(errorsMean(j),errorVariance(j));
        eVar(index) = var(e1-ej);
        eMean(index) = mean(e1-ej);
        index = index + 1;
end

% measurement noise for pairwise difference
e = ndist(eMean'.*336,diag(eVar).*336^2);
%e = ndist(eMean',diag(eVar))

% measurements of pairwise difference
load tphatreal.mat 
index = 1;
for j = 2:ns
    pairwiseDifferences(index,:) = (tphat(1,:) - tphat(j,:));
    index = index + 1;
end

rij = pairwiseDifferences.*336;
%rij = pairwiseDifferences

h1 = '[sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2);';
h2 =   'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2);';
h3 =   'sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)]';
h = [h1 h2 h3];

nObs = 3; stateDim = 2; thDim = 8;
sm = sensormod(h, [stateDim 0 nObs thDim]);
sm.x0 = [1.066157829446938;0.870731000023654]; % Change later
sm.th = [-3.0226 3.127 2.8897 3.4078 2.8332 -3.6765 -3.0502 -3.5568];
sm.fs = 1;
sm.pe = e;
sm.pe

% plot sensor config
figure(1),clf
plot(sm); hold on

% plot true traj
xpos = position(:,2);
ypos = position(:,3);
plot(xpos,ypos, 'r', 'LineWidth',2), hold on

% estimate
clear y
y = simulate(sm,1);
y.y = rij(:,1)';

% estimate
clear xhatmat Pmat 

for k = 1:70
    y = simulate(sm,1);
    y.y;
    y.y = rij(:,k)';
    smhat = estimate(sm,y,'thmask',zeros(1,8));
    Pall = smhat.px0.cov;
    Px = Pall(1:2,1:2);
    xhatmat(k,:)=smhat.x0(1:2)';
    Pmat(k,:,:)=Px;
end

xhat=sig(xhatmat,fs,[],xhatmat,Pmat);
xhat.Px = Pmat; xhat.fs = fs; 
xplot2(xhat,'conf',90)
title('TDOA with pairwise diff (3 obs)')
%xplot2(xhat)

%% performence
figure(3);clf
plot(sm), hold on
grid = [-3:0.1:3];
lh2(sm,y,grid,grid)

%% ========================================================================
% ============  TDOA with unknown range/pulse emission time, r0  ==========
% =========================================================================
% Choosing S1 as reference sensor and make 3 differences with this.

clc
clear pairwiseDifferences i e eMean eVar
load tphatreal.mat 
load G6April3Real.mat

% sampling freq
fs = 2;

% measurement
r = 336*tphat(1:4,:); % [m]

% meas noise
e = ndist(errorsMean(1:4)*336, diag(errorVariance(1:4).*336.^2))

% Sensor model
nSensor = 4; nTarget = 1; targetStateDim = 2;
sm = exsensor('tdoa1', nSensor,nTarget,targetStateDim);
sm.x0 = [1.066157829446938;0.870731000023654;0];
sm.th = [-3.0226 3.127 2.8897 3.4078 2.8332 -3.6765 -3.0502 -3.5568];
sm.fs = fs;
sm.pe = e;
sm.pe
sm

% plot sensor config
figure(2),clf
plot(sm); hold on

% plot true traj
xpos = position(:,2);
ypos = position(:,3);
plot(xpos,ypos, 'r', 'LineWidth',2), hold on

% estimate

% xhatmat = xhat';
% Pmat(1,:,:) = Px

clear xhatmat Pmat 

for k = 1:70
    y = simulate(sm,1);
    y.y;
    y.y = r(:,k)';
    smhat = estimate(sm,y,'thmask',zeros(1,8));
    Pall = smhat.px0.cov;
    Px = Pall(1:2,1:2);
    xhatmat(k,:)=smhat.x0(1:2)';
    Pmat(k,:,:)=Px;
end

xhat=sig(xhatmat,fs,[],xhatmat,Pmat);
xhat.Px = Pmat; xhat.fs = fs; 
xplot2(xhat,'conf',90)
title('TDOA with unknown range/pulse emission time, r0')
%xplot2(xhat)

%% performence
figure(3);clf
plot(sm), hold on
grid = [-3:0.1:3];
lh2(sm,y,grid,grid)