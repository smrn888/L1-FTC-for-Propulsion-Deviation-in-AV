function u=adaptmimosmc2(eta1,eta2,eta3,eta4,eta5,eta6,eta7,eta8,eta9,eta10,eta11,eta12,al1,gam1)
x=[eta1,eta2,eta3,eta4,eta5,eta6]';
xd=[eta7,eta8,eta9,eta10,eta11,eta12]';
%%
%%MH
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
%%
%%CH & parameter
ch=zeros(6,6);
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=(al1*pi)/180;gam=(gam1*pi)/180;si=0.5*pi-al;

ch(4,5)=izz*x(6);ch(4,6)=-iyy*x(5);ch(5,3)=-izz*x(6);ch(5,5)=ixx*x(4);ch(6,4)=iyy*x(5);ch(6,5)=-ixx*x(4);
%%
%%GH
gh=zeros(6,1);gh(3,1)=-m*g;
%%f
f=[0 sind(gam1)*cosd(al1) 0 0;0 sind(gam1)*sind(al1) 0 0;1 0 0 0;0 cosd(gam1) 0 0;0 0 1 0;0 0 0 1];
%%
%%OH
oh=jtp*[zeros(3,6);0 -x(6) x(5) -x(5) x(5) -x(5);x(6) 0 -x(4) x(4) -x(4) x(4);-x(5) x(4) 0 0 0 0]*f;
%%
%%EH
Ebf=[b 0 0 0 0 0;0 b 0 0 0 0;0 0 b b b b;-d 0 0 -b*l 0 -b*l;0 -d -b*l 0 b*l 0;b*l 0 -d d -d d];
phi=al;teta=si;si=gam;
Rte=[cos(si)*cos(teta) -sin(si)*cos(phi)+cos(si)*sin(teta)*sin(phi) sin(si)*sin(phi)+cos(si)*cos(phi)*sin(teta);sin(si)*cos(teta) cos(si)*cos(phi)+sin(si)*sin(teta)*sin(phi) -cos(si)*sin(phi)+sin(si)*sin(teta)*cos(phi);-sin(teta) sin(phi)*cos(teta) cos(phi)*cos(teta)];
Ehf=[Rte zeros(3,3);zeros(3,3) eye(3,3)]*Ebf*f*100;
G=Ehf+oh;
b=zeros(4,4);
b(1,1)=sum(G(1,:));
b(2,2)=sum(G(2,:));
b(3,3)=sum(G(3,:));
b(4,4)=sum(G(4,:));

%%
%%U1,U12,..
u1=[0;0;212.72;212.72;212.72;212.72];u12=[0;0;212.72^2;212.72^2;212.72^2;212.72^2];
Af=zeros(6,3);Af(1,1)=1;Af(2,2)=1;Af(4,3)=1;
%%
%%Fhaero
kaero=zeros(6,6);kaero(1,1)=-kf;kaero(2,2)=-kf;kaero(3,3)=-kf;kaero(4,4)=-kt*l;kaero(5,5)=-kt*l;kaero(6,6)=-kt*l;
Faero=kaero*x;
%%
%%Force
U=u12(3:6,1);
f=zeros(6,4);
F=[sin(gam)*cos(al);sin(gam)*sin(al);cos(gam)-1];
omega22=zeros(6,3);omega22(1,1)=212.72^2;omega22(2,2)=212.72^2;omega22(4,3)=212.72^2;
omega2=zeros(6,3);omega2(1,1)=212.72;omega2(2,2)=212.72;omega2(4,3)=212.72;
H=inv(mh)*(-ch*x+gh+Faero);
H1=H(1:4,1);
k=3;
H1=H1+xd(1:4,1)+3*sign([x(1,1);x(2,1);x(3,1);x(4,1)]);

u=-inv(b)*H1;