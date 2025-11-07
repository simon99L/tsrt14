function [x, P] = mu_g(x, P, yacc, Ra, g0)
% Implements the accelerometer measurement update, where yacc is the 
% measurements from the accelerometer and Ra is the measurement noise 
% covariance matrix.

hx = Qq(x).'*g0;    % measurment function (3x1)
[dQqdq0, dQqdq1, dQqdq2, dQqdq3] = dQqdq(x);   % three dim tensor

% Jacobian
H = [dQqdq0(3,:).' dQqdq1(3,:).' dQqdq2(3,:).' dQqdq3(3,:).']*(g0(3));

% EKF
S = Ra + H*P*H.';
K = P*H.'*inv(S);
eps = yacc - hx;

% MU
x = x + K*eps;
P = P - K*H*P;
[x, P] = mu_normalizeQ(x, P);   % normalization

end

