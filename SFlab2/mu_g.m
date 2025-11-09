function [x, P] = mu_g(x, P, yacc, Ra, g0)
% Implements the accelerometer measurement update, where yacc is the 
% measurements from the accelerometer and Ra is the measurement noise 
% covariance matrix.

% Measurement function for specific force from IMU
% yB_a = T_SI * (a_inert - g)
% If the accelerometer is assumed stationary, ie no interital acceleration,
% then a_inert = [0 0 0]'. This gives 
% yB_a = T_SI * (- g)
% where -g = -[0 0 -9.81]' for the ENU frame.
% I.e. g0 = [0 0 9.81] for the ENU frame.

hx = Qq(x).'*g0;    % measurment function (3x1)
[dQqdq0, dQqdq1, dQqdq2, dQqdq3] = dQqdq(x);   % three dim tensor

% Jacobian of measurement function (4x1)
H = [dQqdq0(3,:).' dQqdq1(3,:).' dQqdq2(3,:).' dQqdq3(3,:).']*(g0(3));

% EKF
S = Ra + H*P*H.';
K = P*H.'*inv(S);   % Kalman gain
eps = yacc - hx;    % measurement residual

% MU
x = x + K*eps;                  % update state estimate
P = P - K*H*P;                  % update covariance estimate
[x, P] = mu_normalizeQ(x, P);   % normalization

end

