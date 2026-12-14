function cstate=faultywSMC(eta1,eta2,eta3,eta4,eta5,eta6,eta7,eta8,eta9,eta10,eta11,eta12,u)
dx=zeros(6,1);
xx=[eta1,eta2,eta3,eta4,eta5,eta6]';
uo=u;
%%
%%MH
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
%%
%%CH & parameter
ch=zeros(6,6);
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=(10*pi)/180;gam=(15*pi)/180;si=0.5*pi-al;

ch(4,5)=izz*xx(6);ch(4,6)=-iyy*xx(5);ch(5,3)=-izz*xx(6);ch(5,5)=ixx*xx(4);ch(6,4)=iyy*xx(5);ch(6,5)=-ixx*xx(4);
%%
%%GH
gh=zeros(6,1);gh(3,1)=-m*g;
%%
%%OH
oh=jtp*[zeros(3,6);0 -xx(6) xx(5) -xx(5) xx(5) -xx(5);xx(6) 0 -xx(4) xx(4) -xx(4) xx(4);-xx(5) xx(4) 0 0 0 0];
%%
%%EH
Ebf=[b 0 0 0 0 0;0 b 0 0 0 0;0 0 b b b b;-d 0 0 -b*l 0 -b*l;0 -d -b*l 0 b*l 0;b*l 0 -d d -d d];
phi=xx(4);teta=xx(5);si=xx(6);
Rte=[cos(si)*cos(teta) -sin(si)*cos(phi)+cos(si)*sin(teta)*sin(phi) sin(si)*sin(phi)+cos(si)*cos(phi)*sin(teta);sin(si)*cos(teta) cos(si)*cos(phi)+sin(si)*sin(teta)*sin(phi) -cos(si)*sin(phi)+sin(si)*sin(teta)*cos(phi);-sin(teta) sin(phi)*cos(teta) cos(phi)*cos(teta)];
Ehf=[Rte zeros(3,3);zeros(3,3) eye(3,3)]*Ebf;
%%
%%U1,U12,..
u1=[0;0;uo(1,1);uo(2,1);uo(3,1);uo(4,1)];u12=[0;0;uo(1,1)^2;uo(2,1)^2;uo(3,1)^2;uo(4,1)^2];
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
omega22=zeros(6,3);omega22(1,1)=uo(1,1)^2;omega22(2,2)=uo(2,1)^2;omega22(4,3)=uo(3,1)^2;
omega2=zeros(6,3);omega2(1,1)=uo(1,1);omega2(2,2)=uo(2,1);omega2(4,3)=uo(3,1);
dxx=inv(mh)*(-ch*xx+gh+oh*u1+Ehf*u12+Faero)+inv(mh)*(oh*omega2+Ehf*omega22)*F;
cstate(1)=xx(1,1)+0.001*dxx(1,1);
cstate(2)=xx(2,1)+0.001*dxx(2,1);
cstate(3)=xx(3,1)+0.001*dxx(3,1);
cstate(4)=xx(4,1)+0.001*dxx(4,1);
cstate(5)=xx(5,1)+0.001*dxx(5,1);
cstate(6)=xx(6,1)+0.001*dxx(6,1);
cstate(7)=dxx(1,1);
cstate(8)=dxx(2,1);
cstate(9)=dxx(3,1);
cstate(10)=dxx(4,1);
cstate(11)=dxx(5,1);
cstate(12)=dxx(6,1);