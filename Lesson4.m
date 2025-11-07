%% ========================================================================
% ===========================  Question 6.1  =============================
% =========================================================================
clear 
clc
close all

syms P G S z x xhat Pz

%Pz = P*G^2 + S;

expr = -P*Pz*(z-G*x)^2 - S*Pz*(x-xhat)^2 + (Pz*x-S*xhat - P*G*z)^2 ...
        + S*P*(z-G*xhat)^2

expr2 = subs(expr,Pz,P*G^2 + S)

expand(expr2)


%% ========================================================================
% ===========================  Question 12.1  =============================
% =========================================================================
clear 
clc
close all

%% ==============================  (b)  ===================================

syms a b T  

A = [0 1;-a -b];

A1 = eye(2)-A*T/2;
A2 = eye(2)+A*T/2

RHS = simplify(A1^-1 * A2)

%% ========================================================================
% ===========================  Question 12.2  =============================
% =========================================================================
clear 
clc
close all

syms A T          % Define A as a symbolic variable
f = exp(A*T);     % Define the function e^AT

% Compute the Taylor expansion around A = 0, up to the 5th order
taylorExpansion = taylor(f, A, 'Order', 6);

% Display the Taylor expansion
taylorExpansion