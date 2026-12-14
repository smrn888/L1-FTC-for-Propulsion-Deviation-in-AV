function [eta1_hatdot,eta2_hatdot,eta3_hatdot,eta4_hatdot,eta5_hatdot,eta6_hatdot,eta7_hat,eta8_hat...
    ,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat] =...
    observerfreemodel11(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat...
    ,eta11_hat,eta12_hat,eta1,eta2,eta3,eta4,eta5,eta6...
    ,eta7,eta8,eta9,eta10,eta11,eta12,alfa,gama)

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
y=[eta3+eta1+eta2;eta4;eta5;eta6];
hx_hat=[eta3_hat+eta1_hat+eta2_hat;eta4_hat;eta5_hat;eta6_hat];
C=[1 1 1 0 0 0;0 0 0 1 0 0;0 0 0 0 1 0;0 0 0 0 0 1];
P=0.1*eye(6,6);
L=P^-1*C';
uo=L*(y-hx_hat);
%% no fault quad
dx=zeros(6,1);
x(1)=eta1_hat;x(2)=eta2_hat;x(3)=eta3_hat;x(4)=eta4_hat;x(5)=eta5_hat;x(6)=eta6_hat;
xx=[x(1);x(2);x(3);x(4);x(5);x(6)];
%%
%%MH
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
%%
%%CH & parameter
ch=zeros(6,6);
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=0;gam=0;si=0;

ch(4,5)=izz*x(6);ch(4,6)=-iyy*x(5);ch(5,3)=-izz*x(6);ch(5,5)=ixx*x(4);ch(6,4)=iyy*x(5);ch(6,5)=-ixx*x(4);
%%
%%GH
gh=zeros(6,1);gh(3,1)=-m*g;
%%
%%OH
oh=jtp*[zeros(3,6);0 -x(6) x(5) -x(5) x(5) -x(5);x(6) 0 -x(4) x(4) -x(4) x(4);-x(5) x(4) 0 0 0 0];
%%
%%EH
Ebf=[b 0 0 0 0 0;0 b 0 0 0 0;0 0 b b b b;-d 0 0 -b*l 0 -b*l;0 -d -b*l 0 b*l 0;b*l 0 -d d -d d];
phi=al;teta=si;si=gam;
Rte=[cos(si)*cos(teta) -sin(si)*cos(phi)+cos(si)*sin(teta)*sin(phi) sin(si)*sin(phi)+cos(si)*cos(phi)*sin(teta);sin(si)*cos(teta) cos(si)*cos(phi)+sin(si)*sin(teta)*sin(phi) -cos(si)*sin(phi)+sin(si)*sin(teta)*cos(phi);-sin(teta) sin(phi)*cos(teta) cos(phi)*cos(teta)];
Ehf=[Rte zeros(3,3);zeros(3,3) eye(3,3)]*Ebf;
%%
%%U1,U12,..
u1=[0;0;212.72;212.72;212.72;212.72];u12=[0;0;212.72^2;212.72^2;212.72^2;212.72^2];
Af=zeros(6,3);Af(1,1)=1;Af(2,2)=1;Af(4,3)=1;
%%
%%Fhaero
kaero=zeros(6,6);kaero(1,1)=-kf;kaero(2,2)=-kf;kaero(3,3)=-kf;kaero(4,4)=-kt*l;kaero(5,5)=-kt*l;kaero(6,6)=-kt*l;
Faero=kaero*xx;
%%
%%Force
U=u12(3:6,1);
f=zeros(6,4);
F=[sin(gam)*cos(al);sin(gam)*sin(al);cos(gam)-1];
omega22=zeros(6,3);omega22(1,1)=212.72^2;omega22(2,2)=212.72^2;omega22(4,3)=212.72^2;
omega2=zeros(6,3);omega2(1,1)=212.72;omega2(2,2)=212.72;omega2(4,3)=212.72;
dxx=inv(mh)*(ch*xx+gh+oh*u1+Ehf*u12+Faero)+inv(mh)*(oh*omega2+Ehf*omega22)*F;
dx(1)=dxx(1,1);
dx(2)=dxx(2,1);
dx(3)=dxx(3,1);
dx(4)=dxx(4,1);
dx(5)=dxx(5,1);
dx(6)=dxx(6,1);
F=[1 1 1 0 0 0;0 0 0 1 0 0;0 0 0 0 1 0;0 0 0 0 0 1;zeros(2,6)]*[dx(1);dx(2);dx(3);dx(4);dx(5);dx(6)];
xdotd=[1 1 1 0 0 0;0 0 0 1 0 0;0 0 0 0 1 0;0 0 0 0 0 1;zeros(2,6)]*[eta7;eta8;eta9;eta10;eta11;eta12];
% umfo=-F+xdotd-uo;
% umfo=umfo+uo;
umfo=uo;
%%
X_hatdot=[dx(1);dx(2);dx(3);dx(4);dx(5);dx(6)]+umfo;
eta1_hatdot=X_hatdot(1);
eta2_hatdot=X_hatdot(2);
eta3_hatdot=X_hatdot(3);
eta4_hatdot=X_hatdot(4);
eta5_hatdot=X_hatdot(5);
eta6_hatdot=X_hatdot(6);
eta7_hat=X_hatdot(1);
eta8_hat=X_hatdot(2);
eta9_hat=X_hatdot(3);
eta10_hat=X_hatdot(4);
eta11_hat=X_hatdot(5);
eta12_hat=X_hatdot(6);
u1_hat=umfo(3,1);u2_hat=umfo(4,1);u3_hat=umfo(5,1);u4_hat=umfo(6,1);

