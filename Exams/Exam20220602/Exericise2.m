%% Exercise 2
clear,clc
load data20220602
T = mean( diff ( ex2_t )); % Sample time
%% Exercise 2 a
% Make a TOA measurement model with 3 sensors
sm = exsensor('toa', 3, 1) ;
% Place the sensors in the correct locations
sm.th = [0 0 100 50 100 -50]';
% Set the measurement noise as given in the exercise
sm.pe = 5^2* eye(3) ;
% Create combined measurements that are easier to work with
y = [ ex2_y1 ; ex2_y2 ; ex2_y3 ]';
Y = sig(y , ex2_t ) ;
% Estimate the trajectory as snapshots
for i = 1: numel( ex2_y1 )
    xhat = estimate(sm , Y(i) , 'thmask' , zeros(6 , 1) );
    X_snapshot(i , :) = xhat.x0 ;
    P_snapshot(i , :, :) = cov( xhat.px0 );
end
Xhat_snapshot = sig(y , ex2_t , [] , X_snapshot , [] , P_snapshot ) ;
% Plot the result
figure(1) ; clf
plot( sm ); hold on ;
xplot2( Xhat_snapshot , 'conf', 90) ;

%% Exercise 2 b
% We have not much information about the motion , but CV seems reasonable
% given part (a). The motion model should be the same in both the filter ,
% its the same target that we are tracking . Hence , define it once for all .
clc
mm = exmotion('cv2d', T);
% Set the process noise , this is a tuning parameter
G = kron([T^2/2; T], eye(2) );
q = eye(2);
Q = G*q*G';
mm.pv = Q;
% Use the first two measurements for initialization
mm.x0 = [ X_snapshot(1,:)'; ( X_snapshot(2, :) - X_snapshot(1 , :) )'/T];
mm.px0 = blkdiag( squeeze( P_snapshot(1 , :, :) ) ,...
    10/ T* squeeze( P_snapshot(1 , : , :) + P_snapshot(2 , : , :) ));

% Set up the measurement model for the snapshot measurements
sm1 = sensormod( @(t , x , u , th ) [ eye(2) , zeros(2) ]*x , [4 , 0 , 2, 0]) ;
sm1.pe = 2*squeeze( mean( P_snapshot , 1) ) ; % Pick something reasonable

% Create model for snapshot measurements
mms1 = addsensor(mm , sm1 );
Y1 = sig( X_snapshot , ex2_t , [] , [] , P_snapshot );

% Run the EKF
Xhat_ekf1 = ekf( mms1 , Y1 );
figure(2),clf
plot( sm ); hold on ;
xplot2 ( Xhat_ekf1 , 'conf', 90) ;

