clc;close all;clear all;
syms x11 x12 x13 x14 x15 x16 al gam;
si=0.5*pi-al;
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
f=2;
%%CH
% ch=zeros(8,8);
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;

ch(4,5)=izz*x16;ch(4,6)=-iyy*x15;ch(5,3)=-izz*x16;ch(5,5)=ixx*x14;ch(6,4)=iyy*x15;ch(6,5)=-ixx*x14;ch(6,6)=0;ch(7,7)=0;
%%GH
gh=zeros(7,1);gh(3,1)=-m*g;
%%
%%OH
oh1=jtp*[zeros(3,6);0 -x16 x15 -x15 x15 -x15;x16 0 -x14 x14 -x14 x14;-x15 x14 0 0 0 0];
oh=[oh1 zeros(6,1);zeros(1,7)];
%%aero
x1=[x11;x12;x13;x14;x15;x16];
kaero=zeros(6,6);kaero(1,1)=-kf;kaero(2,2)=-kf;kaero(3,3)=-kf;kaero(4,4)=-kt*l;kaero(5,5)=-kt*l;kaero(6,6)=-kt*l;
Faero1=kaero*x1;
Faero=[Faero1;zeros(1,1)];
%%
u1=[0;0;212.72;212.72;212.72;212.72];
if f==4
delf1=0;
delf2=0;
delf3=0;
delf4=1;
end
if f==3
delf1=0;
delf2=0;
delf3=1;
delf4=0;
end
if f==2
delf1=0;
delf2=1;
delf3=0;
delf4=0;
end
if f==1
delf1=1;
delf2=0;
delf3=0;
delf4=0;
end
%%EH
Ef1=b*l*delf2-b*l*delf4;Ef2=-b*l*delf1+b*l*delf3;
Ebf=[b 0 0 0 0 0;0 b 0 0 0 0;0 0 b b b b;-d 0 0 -b*l 0 -b*l;0 -d -b*l 0 b*l 0;Ef1 Ef2 -d d -d d];
phi=al;teta=si;si=gam;
Rte=[cos(si)*cos(teta) -sin(si)*cos(phi)+cos(si)*sin(teta)*sin(phi) sin(si)*sin(phi)+cos(si)*cos(phi)*sin(teta);sin(si)*cos(teta) cos(si)*cos(phi)+sin(si)*sin(teta)*sin(phi) -cos(si)*sin(phi)+sin(si)*sin(teta)*cos(phi);-sin(teta) sin(phi)*cos(teta) cos(phi)*cos(teta)];
Ehf=[Rte zeros(3,3);zeros(3,3) eye(3,3)]*Ebf;
% Ehf*10^5
%%
%%U1,U12,..
u1=[0;0;212.72;212.72;212.72;212.72;0];u12=[0;0;212.72^2;212.72^2;212.72^2;212.72^2;0];u121=[0;0;212.72^2;212.72^2;212.72^2;212.72^2];
Af=zeros(6,3);Af(1,1)=1;Af(2,2)=1;Af(3,3)=delf1;Af(4,3)=delf2;Af(5,3)=delf3;Af(6,3)=delf4;
%%
%%Force
xs1=[x11;x12;x13;x14;x15;x16;sin(al)];
U=u12(3:6,1);
F=[sin(gam)*cos(al);sin(gam)*sin(al);cos(gam)-1];
omega22=zeros(6,3);omega22(1,1)=212.72^2;omega22(2,2)=212.72^2;omega22(3,3)=(212.72^2)*delf1;omega22(5,3)=(212.72^2)*delf3;omega22(6,3)=(212.72^2)*delf4;omega22(4,3)=(212.72^2)*delf2;
omega2=zeros(7,3);omega2(1,1)=212.72;omega2(2,2)=212.72;omega2(4,3)=212.72*delf2;omega2(3,3)=212.72*delf1;omega2(5,3)=212.72*delf3;omega2(6,3)=212.72*delf4;
dxx=[inv(mh) zeros(6,1);zeros(1,7)]*(-ch*xs1+gh+oh*u1+[Ehf*u121;zeros(1,1)]+Faero)+[inv(mh) zeros(6,1);zeros(1,7)]*((oh*omega2+[Ehf*omega22;zeros(1,3)])*F);
ali2=dxx(4,1)
dxx(5,1)
Ts=0.001;
xs12=dxx*Ts+xs1
Af2=[diff(xs12,x11) diff(xs12,x12) diff(xs12,x13) diff(xs12,x14) diff(xs12,x15) diff(xs12,x16) diff(xs12,al)]


% xs1=[x11;x12;x13;x14;x15;x16;sin(gam)];
% U=u12(3:6,1);
% F=[sin(gam)*cos(al);sin(gam)*sin(al);cos(gam)-1];
% omega22=zeros(6,3);omega22(1,1)=212.72^2;omega22(2,2)=212.72^2;omega22(3,3)=(212.72^2)*delf1;omega22(5,3)=(212.72^2)*delf3;omega22(6,3)=(212.72^2)*delf4;omega22(4,3)=(212.72^2)*delf2;
% omega2=zeros(7,3);omega2(1,1)=212.72;omega2(2,2)=212.72;omega2(4,3)=212.72*delf2;omega2(3,3)=212.72*delf1;omega2(5,3)=212.72*delf3;omega2(6,3)=212.72*delf4;
% dxx=[inv(mh) zeros(6,1);zeros(1,7)]*(-ch*xs1+gh+oh*u1+[Ehf*u121;zeros(1,1)]+Faero)+[inv(mh) zeros(6,1);zeros(1,7)]*((oh*omega2+[Ehf*omega22;zeros(1,3)])*F);
% ali2=dxx(4,1)
% Ts=0.001;
% xs12=dxx*Ts+xs1
% 
% Af2gam=[diff(xs12,x11) diff(xs12,x12) diff(xs12,x13) diff(xs12,x14) diff(xs12,x15) diff(xs12,x16) diff(xs12,gam)]
