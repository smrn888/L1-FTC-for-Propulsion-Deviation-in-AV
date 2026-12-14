function [eta1_hatdot,eta2_hatdot,eta3_hatdot,eta4_hatdot,eta5_hatdot,eta6_hatdot,eta7_hat,eta8_hat...
    ,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat] =...
    observernew(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat...
    ,eta11_hat,eta12_hat,eta1,eta2,eta3,eta4,eta5,eta6...
    ,eta7,eta8,eta9,eta10,eta11,eta12,alfa,gama)

dx=zeros(12,1);
x(1)=eta1_hat;x(2)=eta2_hat;x(3)=eta3_hat;x(4)=eta4_hat;x(5)=eta5_hat;x(6)=eta6_hat;x(7)=eta7_hat;x(8)=eta8_hat;x(9)=eta9_hat;x(10)=eta10_hat;x(11)=eta11_hat;x(12)=eta12_hat;
xx=[x(1);x(2);x(3);x(4);x(5);x(6);x(7);x(8);x(9);x(10);x(11);x(12)];
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=0;gam=0;si=0;U1=b*4*212.72^2;
y=[eta3+eta1+eta2;eta4;eta5;eta6];
hx_hat=[eta3_hat+eta1_hat+eta2_hat;eta4_hat;eta5_hat;eta6_hat];
C=[1 1 1 0 0 0 zeros(1,6);0 0 0 1 0 0 zeros(1,6);0 0 0 0 1 0 zeros(1,6);0 0 0 0 0 1 zeros(1,6)];
P=0.1*eye(12,12);
L=P^-1*C';
uo=L*(y-hx_hat);
dxx=[zeros(1,6) 1 zeros(1,5);zeros(1,7) 1 zeros(1,4);zeros(1,8) 1 zeros(1,3);zeros(1,9) 1 zeros(1,2);zeros(1,10) 1 zeros(1,1);zeros(1,11) 1]*xx;
dxx(7)=(sin(xx(4))*sin(xx(6))+cos(xx(4))*sin(xx(5))*cos(xx(6)))*U1*(1/m)-(kf/m)*xx(7);
dxx(8)=(-sin(xx(4))*cos(xx(6))+cos(xx(4))*sin(xx(5))*sin(xx(6)))*U1*(1/m)-(kf/m)*xx(8);
dxx(9)=-g+(cos(xx(4))*cos(xx(5)))*U1*(1/m)-(kf/m)*xx(9);
dxx(10)=((iyy-izz)/ixx)*xx(11)*xx(12)-(kt*l*(1/m)*xx(10));
dxx(11)=((izz-ixx)/iyy)*xx(10)*xx(12)-(kt*l*(1/m)*xx(11));
dxx(12)=((ixx-iyy)/izz)*xx(10)*xx(11)-(kt*l*(1/m)*xx(12));
dxx=dxx+uo;
eta1_hatdot=dxx(1,1);
eta2_hatdot=dxx(2,1);
eta3_hatdot=dxx(3,1);
eta4_hatdot=dxx(4,1);
eta5_hatdot=dxx(5,1);
eta6_hatdot=dxx(6,1);
eta7_hatdot=dxx(6,1);
eta8_hatdot=dxx(7,1);
eta9_hatdot=dxx(8,1);
eta10_hatdot=dxx(9,1);
eta11_hatdot=dxx(10,1);
eta12_hatdot=dxx(11,1);
umfo=uo;
u1_hat=umfo(3,1);u2_hat=umfo(4,1);u3_hat=umfo(5,1);u4_hat=umfo(6,1);
