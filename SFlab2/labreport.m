%% TSRT14, Lab 2: Orientation
% _This lab report describes the experiences made while working with lab 2
% in TSRT14 Sensor Fusion._
%
%% *Group members:*
%
% # NN1 (YYMMDD-NNNN), LiU-ID
% # NN2 (YYMMDD-NNNN), LiU-ID
%
%% _Usage_
% _This file is intended to be a template for reporting the results on lab
% 2. Use the function names as indicated in the preparatory lab work (these
% are included at appropriate places), and copy filterTempate.m into
% ekfFilter.m before starting to make your changes (it will be included at
% the end of the report for reference)._
%
% _There is no need to be talkative when answering the questions, assume
% that the person reading the report has read the lab instructions. The
% purpose is to show that you have been able to observe and experience the
% important aspects of the lab and do not miss out on anything important._
%
% _Use the different cells in this file to collect data for the plots you
% are asked for in each steps of the lab. Running the cells interactively
% will collect a dataset, which is then saved in |DATAFILE.mat|. The
% collection of datasets are then extracted when publishing this file,
% to make a report you can hand in._
%
% _Before publishing, remove any and all text in italic (lines starting and
% ending with an underscore (_)) to minimize the report length. Make sure to
% publish to pdf._

if inpublish  % Load saved data when publishing.
  load DATAFILE
end


%% 1. Connect the phone with your lab computer
% *No need to document this step.*

%% 2. Get to know your data
% *Shortly describe your observations?*

if ~inpublish  % Don't recollect data during publish
  %[xhat2, meas2] = filterTemplate();
  %save DATAFILE -append xhat2 meas2
end
%%

% _Put your code to visualize the data here_

figure(1),clf
subplot(3,1,1)
plot(meas2.t,meas2.acc(1,:))
title('Acc. meas2 in x-axis')
subplot(3,1,2)
plot(meas2.t,meas2.acc(2,:))
title('Acc. meas2 in y-axis')
subplot(3,1,3)
plot(meas2.t,meas2.acc(3,:))
title('Acc. meas2 in z-axis')

figure(2),clf
subplot(3,1,1)
plot(meas2.t,meas2.gyr(1,:))
title('Gyr meas2 in x-axis')
subplot(3,1,2)
plot(meas2.t,meas2.gyr(2,:))
title('Gyr meas2 in y-axis')
subplot(3,1,3)
plot(meas2.t,meas2.gyr(3,:))
title('Gyr meas2 in z-axis')

figure(3),clf
subplot(3,1,1)
plot(meas2.t,meas2.mag(1,:))
title('Mag. meas2 in x-axis')
subplot(3,1,2)
plot(meas2.t,meas2.mag(2,:))
title('Mag. meas2 in y-axis')
subplot(3,1,3)
plot(meas2.t,meas2.mag(3,:))
title('Mag. meas2 in z-axis')


%%
% *Result*
%
% * _A histogram of the measurements for each sensor and axis._
% * _A plot of the signals over time. If there are trends figure out a way
% to deal with these._
% * _The determined average acceleration vector, angular velocity vector,
% and magnetic field, and their respective covariance matrices._

clc

% Plot estimated normal distributins for acc.
figure(4), clf
subplot(3,1,1)
histfit(meas2.acc(1, ~any(isnan(meas2.acc(1,:)), 1)),21)
title('x-axis acceleration')
subplot(3,1,2)
histfit(meas2.acc(2, ~any(isnan(meas2.acc(2,:)), 1)),21)
title('y-axis acceleration')
subplot(3,1,3)
histfit(meas2.acc(3, ~any(isnan(meas2.acc(3,:)), 1)),21)
title('z-axis acceleration')

% Plot estimated normal distributins for gyr.
figure(5), clf
subplot(3,1,1)
histfit(meas2.gyr(1, ~any(isnan(meas2.gyr(1,:)), 1)),21)
title('x-axis gyr')
subplot(3,1,2)
histfit(meas2.gyr(2, ~any(isnan(meas2.gyr(2,:)), 1)),21)
title('y-axis gyr')
subplot(3,1,3)
histfit(meas2.gyr(3, ~any(isnan(meas2.gyr(3,:)), 1)),21)
title('z-axis gyr')

% Plot estimated normal distributins for mag.
figure(6), clf
subplot(3,1,1)
histfit(meas2.mag(1, ~any(isnan(meas2.mag(1,:)), 1)),21)
title('x-axis mag')
subplot(3,1,2)
histfit(meas2.mag(2, ~any(isnan(meas2.mag(2,:)), 1)),21)
title('y-axis mag')
subplot(3,1,3)
histfit(meas2.mag(3, ~any(isnan(meas2.mag(3,:)), 1)),21)
title('z-axis mag')


% Calculate mean and variances off acceleration measurments
accMean = mean(meas2.acc(:, ~any(isnan(meas2.acc), 1)), 2)
gyrMean = mean(meas2.gyr(:, ~any(isnan(meas2.gyr), 1)), 2)
magMean = mean(meas2.mag(:, ~any(isnan(meas2.mag), 1)), 2)

accVar = var(meas2.acc(:, ~any(isnan(meas2.acc), 1)),1, 2)
gyrVar = var(meas2.gyr(:, ~any(isnan(meas2.gyr), 1)),1, 2)
magVar = var(meas2.mag(:, ~any(isnan(meas2.mag), 1)),1, 2)

% covariances
accCov = cov(meas2.acc(:, ~any(isnan(meas2.acc), 1))')
gyrCov = cov(meas2.gyr(:, ~any(isnan(meas2.gyr), 1))')
magCov = cov(meas2.mag(:, ~any(isnan(meas2.mag), 1))')

calGyr = struct('m',gyrMean,'R',gyrCov);
calAcc = struct('m',accMean,'R',accCov);
calMag = struct('m',magMean,'R',magCov);

%% 3. Add the EKF time update step
% _*Include your time update function* from the
% preparations here:_
%
% _For simplicity, use the same function for the case with and without gyro
% support and differentiate the two, eg, by checking for empty gyro input._
%
% <include>tu_qw.m</include>
%
%%
% _*Motivate parameter choices:*_
%

% We choose the estimated gyro error covariance as the process noise
% covariance matrix because its reasonable to assume that the process
% noise is propartional to gyro error covariance.
%%
% *Result*
%
% _Run the indicated code below to generate results to plot._
if ~inpublish  % Don't recollect data during publish
  % [xhat3, meas3] = ekfFilter([],[],calGyr);
  % save DATAFILE -append xhat3 meas3
end
%%
figure
visDiff(xhat3, meas3);
%%
% *_Shortly describe your observations:_*
%
% * _What has gyroscope measurements added?_
% * _What is the difference between starting the program with the phone flat
%   on the desk and in a random pose?  Why?_

% When rotating the phone it largly follows google's representation. I.e.
% the filter manage to approximate the angular velocity pretty well but not
% the absolut angle.

% When starting the program with the phone flat the z-direction corresponds
% with the google filter. But when rotating the phone much there is a bias
% introduced in the angles.

% By starting the program in a random angle the angles still starts out in
% a flat pose (z-angle = 0). We think that this is because we dont have a 
% measurment of absolut angle. Only a relative angle from integraing the 
% angular velocity.

%% 4. Add the EKF accelerometer measurement update step
% _*Include your accelerometer measurement update function* from the
% preparations here:_
%
% <include>mu_g.m</include>
%
%%
% _*Motivate parameter choices:*_
%

% We used the covariance matrix from the calibration as maesurment noise
% covariance matrix. I.e. the noise is assumed known.

%%
% *Result*
%
% _Run the indicated code below to generate results to plot._
if ~inpublish  % Don't recollect data during publish
  [xhat4, meas4] = ekfFilter([], calAcc, calGyr);
  save DATAFILE -append xhat4 meas4
end
%%
figure
visDiff(xhat4, meas4);
%%
% _*Shortly describe your observations:*_
%
% * _What has the accelerometer added?_
% * _What happens when you shake or quickly slide the phone on a surface?
%   Why?_
%

% With the measurment update for the acceleration measurment we eliminate
% the bias in pitch and roll angle.

% When the phone shakes on the surface we get distrurbances in roll and
% pitch angle.

%% 5. Add accelerometer outlier rejection
% _*Describe your accelerometer outlier rejection:*_
%
% * _What is considered an outlier?_
% * _What do you do when you encounter an outlier?_

% The measurement is considered an outlier if the norm of the measurement
% deviates from the calibrated norm more than 0.5 m/s^2.

%%
% _*How did you implement the outlier rejection?*_
%%
%
%   % _Write code to clarify here._
%
    % 
    % acc = data(1, 2:4)';
    % accBoundLow = calAcc.m(3)- 0.5;
    % accBoundHigh = calAcc.m(3)+0.5;
    % if ~any(isnan(acc)) && ...           % Acc measurements are available.
    %         (accBoundLow < norm(acc)) &&  (norm(acc) < accBoundHigh) 
    %     [x, P] = mu_g(x,P,acc-[calAcc.m(1:2);0],calAcc.R,[0;0;calAcc.m(3)]);
    %     ownView.setAccDist(0);
    % else
    %     ownView.setAccDist(1);
    % end

%%
% *Result*
%
% _Run the indicated code below to generate results to plot._
if ~inpublish  % Don't recollect data during publish
  [xhat5, meas5] = ekfFilter([], calAcc, calGyr);
  save DATAFILE -append xhat5 meas5
end
%%
figure
visDiff(xhat5, meas5);
%%
% _*Shortly describe your observations:*_
%
% * _What happens when you shake or quickly slide the phone on surface?
%   Why?_

% We get less disturbences in the pitch and roll angle. This is because we
% filter out the measurments effected by external forces except for
% gravity. The norm of the acceleration should be around 9.81 m/s^2 at all
% times when no forces is effecting the phone.

%% 6. Add the EKF magnetometer measurement update step
% _*Include your magnetometer measurement update function* from the
% preparations here:_
%
% <include>mu_m.m</include>
%
%%
% _*Motivate parameter choices:*_
%

% We used the covariance matrix from the calibration as maesurment noise
% covariance matrix. I.e. the noise is assumed known. Though the magnetic
% field inside a building varies alot so the calibration may have to be
% done in the spot you are about to use.

%%
% *Result*
%
% _Run the indicated code below to generate results to plot._
if ~inpublish  % Don't recollect data during publish
  [xhat6, meas6] = ekfFilter([], calAcc, calGyr, calMag);
  save DATAFILE -append xhat6 meas6
end
%%
figure
visDiff(xhat6, meas6);
%%
% _*Shortly describe your observations:*_
%
% * _What has the magnetometer added?_
% * _What happens when you put the phone close to a magnet?  (Use a
%   refridgerator magnet, or hold the phone close to, eg, the keyboard
%   which is usually magnetic.)  Why?_

% The magnetometer has added information about the yaw angle to the 
% estimated pose. This has redused the overall orientation error.

% When the phone is close to a magnet the yaw angle drifts and has a bias.
% The magnet disturbes the magnatic field and the measurment equation
% is nolonger valid. At the time 34 sec the phone is moved to a 
% refridgerator and you can see that the error increases rapidly.

%% 7. Add magnetometer outlier rejection
% _*Describe your magnetometer outlier rejection:*_
%
% * _What is considered an outlier?_
% * _What do you do when you encounter an outlier?_
%

% The norm of the magnetometer measurment vector should stay constant. 


%%
% _*How did you implement the outlier rejection?*_

% During the test we measured the norm of the magnetic field to around 43
% micro Tesla. This value shanged with time which made this difficult.
% The norm of the magnetic vector should be approximatly 43 so we rejected
% magnetic measurments with a norm of 43 +- 20. Twenty was a parameter that
% was tuned.
%%
%
%   % _Write code to clarify here._

    % mag = data(1, 8:10)';
    % m0 = [0;sqrt(mag(1).^2 + mag(2).^2); mag(3)];
    % magNorm = norm(calMag.m);
    % magBoundLow = magNorm-20;
    % magBoundHigh = magNorm+20;
    % if ~any(isnan(mag)) && ...   % Mag measurements are available.          
    %         (magBoundLow < norm(mag)) &&  (norm(mag) < magBoundHigh) 
    %     [x, P] = mu_m(x, P, mag, calMag.R, m0);
    %     ownView.setMagDist(0);
    % else
    %     ownView.setMagDist(1);
    % end
%
%%
% *Result*
%
% _Run the indicated code below to generate results to plot.  Save the
% resulting matrices in a mat-file, just in case you have to restart matlab
% before compiling the report._
if ~inpublish  % Don't recollect data during publish
  [xhat7, meas7] = ekfFilter([], calAcc, calGyr, calMag);
  save DATAFILE -append xhat7 meas7
end
%%
figure
visDiff(xhat7, meas7);
%%
% _*Shortly describe your observations:*_
%
% * _What happens when you put the phone close to a magnet?  Why?_

% When outlier rejection is used the estimated orientation is not visibly
% improved compared to the estimate computed without outlier rejection.

% Close to a magnet the magnetometer is always disturbed and the
% magnetometer measurment are rejected. 

%% 8. Test your filter without gyroscope measurements
% _The easiest way to do this is to run your full filter implementation and
% switch gyro measurements on and off in the app._
%
%%
% *Result*
%
% _Run the indicated code below to generate results to plot._
if ~inpublish  % Don't recollect data during publish
  [xhat8, meas8] = ekfFilter([], calAcc, calGyr, calMag);
  save DATAFILE -append xhat8 meas8
end
figure
visDiff(xhat8, meas8);
%%
% _*Shortly describe your observations:*_
%
% * _How does the behavor differ when using and not the gyroscope?_
% * _Some phones has no gyroscope, to reduce the production cost and
%   preserve battery.  How does that affect their ability to estimate
%   orientation?_

% When the gyroscope is not used the time update step assums that the
% orientation is constant. This makes the estimate very unresponsive to
% fast changes to orientation.
% For every iteration the state covariance is
% increased according to P = P + Gw*Rw*Gw.'; puting more trust in the
% measurments and slowly converging to the correct orientation.

% This makes it usless to use a time update step because we do not know the
% direction of the orientation change rate. We tested to tune the process noise parameter to 
% very high. This makes the orientation to converge faster but we can see
% the it is has difficulty to determine the direction of rotation when
% moving the phone quick. 

% When sliding the phone the z-direction stays good but the pitch and roll 
% gets alot of disturbances. The yew is not working very good.

% When increasing the process noise with the tuning param to about q = 1000
% the orientation gets pretty good but still has no clue on the direction
% of the movment.

%% 9. If you are interested and have time
% _No need to report back if you did this, but feel free if you did._

%% APPENDIX: Main loop
%
% <include>ekfFilter.m</include>
%
