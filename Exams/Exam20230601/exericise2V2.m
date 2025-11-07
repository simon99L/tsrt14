% Exerecise 2
clear,clc
load data20230601.mat

% ==========================   (a)  =======================================

y = ex2_y;
M = ex2_m;
Nm = 3;
N = length(y);
fs = 1;
T = 1/fs;

sa = sensormod('[th(1:2)-x(1:2);th(3:4)-x(1:2);th(5:6)-x(1:2)]',[4 0 6 6])
sa.th = reshape(M,[6,1]);

ma = exmotion('cv2d',T);

modela = addsensor(ma,sa)
modela.x0 = [mean(M,2);0;0];
modela.px0 = 10000*eye(4);
modela.pe = eye(6)*100;

z = sig(y',T);
xhata = ekf(modela,z)

figure(1),clf
plot(M(1,:)', M(2,:)','rx','LineWidth',2), hold on
xplot2(xhata,'conf',90)
axis([50 400,-100 500])

% ==========================   (b)  =======================================

sb = sensormod('[x(5:6)-x(1:2);x(7:8)-x(1:2);x(9:10)-x(1:2)]',[10 0 6 0]);
mbaug = augment(ma,2*Nm);
modelb = addsensor(mbaug,sb);
modelb.pe = modela.pe;
modelb.x0 = [mean(M,2);0;0;reshape(M,[6,1])];
Rm = 50^2 * eye(2);
modelb.px0 = blkdiag(10000*eye(4),Rm,Rm,Rm);

xhatb = ekf(modelb,z);

figure(2),clf
plot(M(1,:)', M(2,:)','rx','LineWidth',2), hold on
xplot2(xhatb,'conf',90)
axis([-50 450,-100 600])
xplot2(xhatb(end),'conf',90, 'col','r',5:6)
xplot2(xhatb(end),'conf',90,'col','r',7:8)
xplot2(xhatb(end),'conf',90,'col','r',9:10)

% ==========================   (c)  =======================================

modelc = modela;
xhatbEnd = xhatb(end);
Mcal = reshape(xhatbEnd.x(5:10)', [2,3]);
modelc.th = reshape(Mcal,[6,1]);
xhatc = ekf(modelc,z)
figure(1)
plot(Mcal(1,:)', Mcal(2,:)','gx','LineWidth',2), hold on
xplot2(xhatc,'conf',90,'col','g')