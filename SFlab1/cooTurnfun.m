function f = cooTurnfun(t,x,u,th)
%HFUN Summary of this function goes here
%   Detailed explanation goes here

f = [ x(1,:)+2*x(3,:)./(eps+x(5,:)).*sin((eps+x(5,:))*0.5/2).*cos(x(4,:)+x(5,:)*0.5/2);
      x(2,:)+2*x(3,:)./(eps+x(5,:)).*sin((eps+x(5,:))*0.5/2).*sin(x(4,:)+(eps+x(5,:))*0.5/2);
      x(3,:);
      x(4,:)+x(5,:)*0.5;
      x(5,:)                                                                                  ];

end

