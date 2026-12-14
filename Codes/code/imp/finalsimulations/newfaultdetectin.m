clc;clear all;close all;
x=zeros(12,1)
tspan=0:0.001:10;
[t,y]=ode45('newnofault',tspan,x);
x1=y(end,:)';
tspan1=10:0.001:20;
[t1,y1]=ode45('newdistquad',tspan1,x1);
x2=y1(end,:)';
x22=x2(1:6,1);
tspan2=20:0.001:35;
[t2,y2]=ode45('faultyquad',tspan2,x22);
% e1=sqrt(0.05)*randn(6,length(y));
% mm1=[mean(e1(1,:)) mean(e1(2,:)) mean(e1(3,:)) mean(e1(4,:)) mean(e1(5,:)) mean(e1(6,:))];
% e1=e1-mm1'*ones(1,length(y));
% e2=sqrt(0.05)*randn(6,length(y1));
% mm2=[mean(e2(1,:)) mean(e2(2,:)) mean(e2(3,:)) mean(e2(4,:)) mean(e2(5,:)) mean(e2(6,:))];
% e2=e2-mm2'*ones(1,length(y1));
% y=y+e1';
% y1=y1+e2';
yy=y';yy1=y1';yy2=y2';
Y=[yy(1:6,:),yy1(1:6,:),yy2];
for i=1:1:length(Y)-1
    dy(:,i+1)=Y(:,i+1)-Y(:,i);
end
dy(:,length(Y))=zeros(6,1);
Ts=0.001;
state=[Y;dy/Ts];

eta1_hatdot=0;eta2_hatdot=0;eta3_hatdot=0;eta4_hatdot=0;eta5_hatdot=0;eta6_hatdot=0;eta7_hatdot=0;eta8_hatdot=0;eta9_hatdot=0;eta10_hatdot=0;eta11_hatdot=0;eta12_hatdot=0;u1_hatdot=0;u2_hatdot=0;u3_hatdot=0;u4_hatdot=0;
Ixx=1.25;    %moment of inertia about x axis (N*m*s^2)
Iyy=1.25;    %moment of inertia about y axis (N*m*s^2)
Izz=2.5;   %moment of inertia about y axis (N*m*s^2)
J_TP=0;
K1=0.010;   %Ns/m
K2=0.010;   %Ns/m
K3=0.010;   %Ns/m
K4=0.012;   %Ns/m
K5=0.012;   %Ns/m
K6=0.012;   %Ns/m
m=2;        %kg
b=54.2e-6;     %thrust factor  (N*s^2)
d=1.1*10^(-6); %drag factor  (N*m*s^2)
l=0.2;     %m
g=9.8;      %m/s^2
n=12; %number of states
mm=4;  %number of inputs
t=0;
alfa=0;gama=0;
eta1_hat=0;eta2_hat=0;eta3_hat=0;eta4_hat=0;eta5_hat=0;eta6_hat=0;eta7_hat=0;eta8_hat=0;eta9_hat=0;eta10_hat=0;eta11_hat=0;eta12_hat=0;u1_hat=0;u2_hat=0;u3_hat=0;u4_hat=0;u1=0;u2=0;u3=0;u4=0;
ohat(:,1)=[eta1_hat eta2_hat eta3_hat eta4_hat eta5_hat eta6_hat eta7_hat eta8_hat eta9_hat eta10_hat eta11_hat eta12_hat];
for i=1:1:length(Y)
    eta1=state(1,i);eta2=state(2,i);eta3=state(3,i);eta4=state(4,i);eta5=state(5,i);eta6=state(6,i);eta7=state(7,i);eta8=state(8,i);eta9=state(9,i);eta10=state(10,i);eta11=state(11,i);eta12=state(12,i);
    [eta1_hatdot,eta2_hatdot,eta3_hatdot,eta4_hatdot,eta5_hatdot,eta6_hatdot,eta7_hat,eta8_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat] =observernew(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,eta1,eta2,eta3,eta4,eta5,eta6,eta7,eta8,eta9,eta10,eta11,eta12,alfa,gama);
    eta1_hat=eta1_hatdot*Ts+eta1_hat;eta2_hat=eta2_hatdot*Ts+eta2_hat;eta3_hat=eta3_hatdot*Ts+eta3_hat;eta4_hat=eta4_hatdot*Ts+eta4_hat;eta5_hat=eta5_hatdot*Ts+eta5_hat;eta6_hat=eta6_hatdot*Ts+eta6_hat;eta7_hat=eta7_hatdot*Ts+eta7_hat;eta8_hat=eta8_hatdot*Ts+eta8_hat;eta9_hat=eta9_hatdot*Ts+eta9_hat;eta10_hat=eta10_hatdot*Ts+eta10_hat;eta11_hat=eta11_hatdot*Ts+eta11_hat;eta12_hat=eta12_hatdot*Ts+eta12_hat;
    ohat(:,i+1)=[eta1_hat eta2_hat eta3_hat eta4_hat eta5_hat eta6_hat eta7_hat eta8_hat eta9_hat eta10_hat eta11_hat eta12_hat];
    R(i+1,1)=residual(eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat);
end
tt=0:0.001:32;

figure
plot(tt,state(1,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(1,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_1');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(2,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(2,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_2');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(3,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(3,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_3');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(4,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(4,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_4');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(5,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(5,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_5');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(6,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(6,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_6');xlabel('\fontsize{14} time(s)');

figure
tt1=0:0.001:30;
plot(tt1,R(1:length(tt1),1),'k','linewidth',2)
grid on;
legend('\fontsize{14} Residaul');
ylabel('\fontsize{14} Residual');xlabel('\fontsize{14} time(s)');


figure
plot3(0.1*round(10*state(1,1:length(tt))),0.1*round(10*state(2,1:length(tt))),0.1*round(10*state(3,1:length(tt))),'o-k')
grid on;

figure
subplot(3,1,1)
plot(tt,state(1,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(1,1:length(tt)),'r','linewidth',1)
grid on;
ylabel('\fontsize{14} x_1');xlabel('\fontsize{14} time(s)');
legend('\fontsize{14} Measured Position','\fontsize{14} Estimated Position');
subplot(3,1,2)
plot(tt,state(2,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(2,1:length(tt)),'r','linewidth',1)
grid on;
ylabel('\fontsize{14} x_2');xlabel('\fontsize{14} time(s)');
subplot(3,1,3)
plot(tt,state(3,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(3,1:length(tt)),'r','linewidth',1)
grid on;
ylabel('\fontsize{14} x_3');xlabel('\fontsize{14} time(s)');
figure
subplot(3,1,1)
plot(tt,state(4,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(4,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured Orientation','\fontsize{14} Estimated Orientation');
ylabel('\fontsize{14} x_4');xlabel('\fontsize{14} time(s)');
subplot(3,1,2)
plot(tt,state(5,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(5,1:length(tt)),'r','linewidth',1)
grid on;
ylabel('\fontsize{14} x_5');xlabel('\fontsize{14} time(s)');
subplot(3,1,3)
plot(tt,state(6,1:length(tt)),'-.k','linewidth',2)
hold on;
plot(tt,ohat(6,1:length(tt)),'r','linewidth',1)
grid on;
ylabel('\fontsize{14} x_6');xlabel('\fontsize{14} time(s)');
