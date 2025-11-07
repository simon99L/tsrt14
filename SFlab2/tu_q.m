function [x, P] = tu_q(x, P, T, Rw)
% Implements the time update function, where T is the time since the 
% last measurement, and Rw the process noise covariance matrix. This is the
% verision of the time update where no angular rate measurement is
% availible. Here the state is asumed constant.

Gw = T/2 * Sq(x);           % process noise matrix ()

x = x;                      % constant state assumption
P = P + Gw*Rw*Gw.';         % process noice time update

end

