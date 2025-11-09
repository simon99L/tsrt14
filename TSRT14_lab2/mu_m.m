function [x, P] = mu_m(x, P, ymag, Rm, m0)
% Implements a magnetometer measurement update, where ymag is the 
% measurements from the magnetometer.

hx = Qq(x).'*m0;    % measurment function (3x1)
[dQqdq0, dQqdq1, dQqdq2, dQqdq3] = dQqdq(x);   % three dim tensor
H1 = [dQqdq0(2,:).' dQqdq1(2,:).' dQqdq2(2,:).' dQqdq3(2,:).']*m0(2);
H2 = [dQqdq0(3,:).' dQqdq1(3,:).' dQqdq2(3,:).' dQqdq3(3,:).']*m0(3);
H = H1 + H2;    % Jacobian

% EKF
S = Rm + H*P*H.';
K = P*H.'*inv(S);
eps = ymag - hx;

% MU
x = x + K*eps;
P = P - K*H*P;
[x, P] = mu_normalizeQ(x, P);   % normalization

end

