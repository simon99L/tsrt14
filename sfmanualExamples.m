% Init
clear 
clc
close all
initSigSys

%% ========================================================================
% ===========================  SIGMOD example  ============================
% =========================================================================
clear
clc
close all

% Define the sine wave model as an inline function or string
modelExpr = 'sin(2*pi*th(1)*t)';

% Create the SIGMOD object
% Here, 'modelExpr' is the expression defining the model,
% [1 1] represents the dimensions of 't' and 'th' respectively
sineModel = sigmod(modelExpr, [1 1]);

% Set the frequency parameter, for example, 0.1 Hz
sineModel.th = 0.1;

% Define the time vector for simulation, e.g., 0 to 10 seconds
t = (0:0.01:10)';  % Sampling rate of 100 Hz

% Simulate the signal using the model
simulatedSignal = simulate(sineModel, t);

% Plot the simulated signal
plot(t, simulatedSignal.y);
xlabel('Time (s)');
ylabel('Amplitude');
title('Simulated Sine Wave Signal');

%% ========================================================================
% ===========================  SENSORMOD example 1 ========================
% =========================================================================
% page 13
% Two range sensors

clear
clc

figure(1); clf
M = 2; N = 1;               % M sensors and N targets
th = [0.4 0.1 0.6 0.1];     % Soensor position
x0 = [0.5 0.5];             % Target position
stoa = exsensor('toa',M,N); % Create TOA network object
stoa.th = th;
stoa.x0 = x0;
stoa.pe = 0.005*eye(M);     % Measurment noise
plot(stoa)                  % Plot network
stoa                        % Display network
y = simulate(stoa, 1);      % Simulate one measurment
y.y                         % Measurments
hold on
lh2(stoa,y);                % Add liklihood curves
axis([0 1 0 1])

%% ========================================================================
% ===========================  SENSORMOD example 2 ========================
% =========================================================================
% page 14
% Two bearing sensors

clear
clc

figure(2); clf
M = 2; N = 1;               % M sensors and N targets
th = [0.4 0.1 0.6 0.1];     % Soensor position
x0 = [0.5 0.5];             % Target position
sdoa = exsensor('doa',M,N); % Create DOA network object
sdoa.th = th;
sdoa.x0 = x0;
sdoa.pe = 0.005*eye(M);     % Measurment noise
plot(sdoa)                  % Plot network
sdoa                        % Display network
y = simulate(sdoa, 1);      % Simulate one measurment
y.y                         % Measurments
hold on
lh2(sdoa,y);                % Add liklihood curves
axis([0 1 0 1])

%% ========================================================================
% ===========================  CRLB example  ==============================
% =========================================================================

clear
clc

% Good config.
figure(1);clf
M = 4; N = 1;
s = exsensor('tdoa2',M,N);
th = [-1 0 0 -1 1 0 0 1];
x0 = [0 0];
s.th = th;
s.x0 = x0;
s.pe = 1*eye(6);
plot(s);hold on
s
y = simulate(s,1);
crlb2(s,y,[-3:0.1:3],[-3:0.1:3]);
axis([-3 3 -3 3])

% Bad config
figure(2);clf
th = [-1 0 0 -1 1 -2 -2 1];
x0 = [0 0];
s.th = th;
s.x0 = x0;
s.pe = 1*eye(6);
plot(s);hold on
s
y = simulate(s,1);
crlb2(s,y,[-3:0.1:3],[-3:0.1:3]);
axis([-3 3 -3 3])
