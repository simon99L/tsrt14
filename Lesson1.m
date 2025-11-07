%% ========================================================================
% ===========================  Question 3.2  ==============================
% =========================================================================
clear 
clc
close all

syms x 
h = atan(x);
dhdx = diff(h,x)
d2hdx2 = diff(h,x,2)

%% ========================================================================
% ===========================  Question 2.3  ==============================
% =========================================================================
clear 
clc
close all

% Define a symbolic variable for N
syms k N

% Define the sum of expr
sum = symsum(k, k, 1, N)

% Define the sum of squares expression
sumOfSquares = symsum(k^2, k, 1, N);

% Simplify the expression
simplifiedSum = simplify(sumOfSquares);

