function h = TDOA1fun(t,x,u,th)
%TDOA1 Summary of this function goes here
%   Detailed explanation goes here

h = [sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2);
     sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2);
     sqrt((x(1,:)-th(1)).^2+(x(2,:)-th(2)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2);
     sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) - sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2);
     sqrt((x(1,:)-th(3)).^2+(x(2,:)-th(4)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2);
     sqrt((x(1,:)-th(5)).^2+(x(2,:)-th(6)).^2) - sqrt((x(1,:)-th(7)).^2+(x(2,:)-th(8)).^2)];

end

