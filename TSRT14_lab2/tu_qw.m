function [x, P] = tu_qw(x, P, omega, T, Rw)
% Implements the time update function, where omega is the measured
% angular rate, T the time since the last measurement, and Rw the 
% process noise covariance matrix.

F = (eye(4) + 1/2 * Somega(omega)*T);   % state propagation matrix
Gw = T/2 * Sq(x);                       % process noise matrix (4x3)

x = F*x;                        % state time update
P = F*P*F.' + Gw*Rw*Gw.';       % process noice time update
[x, P] = mu_normalizeQ(x, P);   % normalization

end
