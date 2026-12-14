function [eta1_hatdot,eta2_hatdot,eta3_hatdot,eta4_hatdot,eta5_hatdot,eta6_hatdot,eta7_hatdot,eta8_hatdot...
    ,eta9_hatdot,eta10_hatdot,eta11_hatdot,eta12_hatdot,u1_hatdot,u2_hatdot,u3_hatdot,u4_hatdot] =...
    observer(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat...
    ,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat,udot1,udot2,udot3,udot4,eta1,eta2,eta3,eta4,eta5,eta6...
    ,eta7,eta8,eta9,eta10,eta11,eta12,u1,u2,u3,u4,alfa,gama)

%% 2nd:Model parameter(TSMC article)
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
% if t<T_fault
    
A1=eta7_hat;
A2=eta8_hat;
A3=eta9_hat;
A4=eta10_hat;
A5=eta11_hat;
A6=eta12_hat;
A7 = 0.1e1 / m * (sin(eta6) * sin(eta4) + cos(eta6) * sin(eta5) * cos(eta4)) * u1 - 0.1e1 * K1 * eta7 / m;
A8 = 0.1e1 / m * (-0.1e1 * cos(eta6) * sin(eta4) + sin(eta5) * sin(eta6) * cos(eta4)) * u1 - 0.1e1 * K2 * eta8 / m;
A9 = 0.1e1 / m * (-0.1e1 * m * g + cos(eta5) * cos(eta4) * u1) - 0.1e1 * K3 * eta9 / m;
A10 = 0.1e1 / Ixx * (u2 + Iyy * eta12 * eta11 - 0.1e1 * Izz * eta12 * eta11) - 0.1e1 * K4 * eta10*l / Ixx;
A11 = -0.1e1 * (-u3 + Ixx * eta10 * eta12 - 0.1e1 * Izz * eta10 * eta12) / Iyy - 0.1e1 * K5 * eta11*l / Iyy;
A12 = 0.1e1 / Izz * (Ixx * eta10 * eta11 - 0.1e1 * Iyy * eta10 * eta11 + u4) - 0.1e1 * K6 * eta12*l / Izz;
A=[A1;A2;A3;A4;A5;A6;A7;A8;A9;A10;A11;A12;zeros(mm,1)];
B=[zeros(n,mm);eye(mm)];

% Best result
P=ones(16,8);
P(1,1)=35.316;
P(2,1)=98.205;
P(3,1)=24.169;
P(4,2)=40.391;
P(3,3)=9.6455;
P(6,4)=13.197;
P(13,5)=89.613;
P(14,6)=57.521;
P(15,7)=5.978;
P(16,8)=23.478;


P(10,6)=1/Ixx;
P(11,7)=1/Iyy;
P(12,8)=1/Izz;

P(7,2)=0;
P(7,3)=0;
P(7,4)=0;
P(7,5)=0;
P(8,2)=0;
P(8,3)=0;
P(8,4)=0;
P(8,5)=0;
P(9,2)=0;
P(9,3)=0.5;
P(9,5)=0;
c1=10;c2=10;c3=20;c4=25;cb1=0.1;cb2=1.5;cb3=1;cb4=0.5;
zeta=[c1*eta3_hat+eta9_hat;c2*eta4_hat+eta10_hat;c3*eta5_hat+eta11_hat;c4*eta6_hat+eta12_hat];
zetad=zeros(4,12);zetad(1,3)=c1;zetad(1,9)=1;zetad(2,4)=c2;zetad(2,10)=1;zetad(3,5)=c3;zetad(3,11)=1;zetad(4,6)=c4;zetad(4,12)=1;
gam=[cb1 0 0 0;0 cb2 0 0;0 0 cb3 0;0 0 0 cb4];
s=zetad*A(1:12,1)+gam*zeta;
for i=1:1:4
veq(i,1)=s(i,1)*sign(s(i,1));
end
y=[eta3+eta1+eta2;eta4;eta5;eta6;u1;u2;u3;u4];
v=veq;
hx_hat=[eta3_hat+eta1_hat+eta2_hat;eta4_hat;eta5_hat;eta6_hat;u1_hat;u2_hat;u3_hat;u4_hat];
C=zeros(8,16);C(1,1)=1;C(1,2)=1;C(1,3)=1;C(2,4)=1;C(3,5)=1;C(4,6)=1;C(5,13)=1;C(6,14)=1;C(7,15)=1;C(8,16)=1;
% L=(P*P')^-1*C';
X_hatdot=A+B*v+P*(y-hx_hat);
eta1_hatdot=X_hatdot(1);
eta2_hatdot=X_hatdot(2);
eta3_hatdot=X_hatdot(3);
eta4_hatdot=X_hatdot(4);
eta5_hatdot=X_hatdot(5);
eta6_hatdot=X_hatdot(6);
eta7_hatdot=X_hatdot(7);
eta8_hatdot=X_hatdot(8);
eta9_hatdot=X_hatdot(9);
eta10_hatdot=X_hatdot(10);
eta11_hatdot=X_hatdot(11);
eta12_hatdot=X_hatdot(12);
u1_hatdot=X_hatdot(13);
u2_hatdot=X_hatdot(14);
u3_hatdot=X_hatdot(15);
u4_hatdot=X_hatdot(16);
