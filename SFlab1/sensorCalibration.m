%% ========================================================================
%% ======================  1. Sensor calibration  =========================
%% ========================================================================
clear;clc;close all;

addpath('CollectedData\')
load('tphatcal.mat'); % Load calibration data

% speed of sound wave
c = 343; % [m/s] 

% Compute measurement errors for each sensor
detectTimeDiff = diff(tphat')'; % Time between detections
detectTimeDiff = detectTimeDiff(:,1:end-1); % Remove faulty detection
error = (detectTimeDiff - 0.5)*c; % Error in range between detections

% Compute histograms of the measurement errors 
figure(1);clf;
for k=1:8
    subplot(2,4,k)
    histfit(error(k,:),21,'normal'), hold on
    xlim([-0.3 0.3])
    str = sprintf('Mic. %d', k);
    title(str)
    xlabel('Error [m]')
end

% Compute the bias and the standard deviation of the measurement noise
errorsMean = mean(error')'; % Mean of the error (Bias)
errorVariance = var(error')'; % The variance of the error 
errorsSTD = sqrt(errorVariance); % The STD of the error 

% covariance matrix for the independent sensor noises
Psensors = diag([errorVariance]);