function dx=newnofault(t,x)
dx=zeros(12,1);
xx=[x(1);x(2);x(3);x(4);x(5);x(6);x(7);x(8);x(9);x(10);x(11);x(12)];
ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.810156293119999;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=0;gam=0;si=0;U1=b*4*212.72^2;

dxx=[zeros(1,6) 1 zeros(1,5);zeros(1,7) 1 zeros(1,4);zeros(1,8) 1 zeros(1,3);zeros(1,9) 1 zeros(1,2);zeros(1,10) 1 zeros(1,1);zeros(1,11) 1]*xx;
dxx(7)=(sin(xx(4))*sin(xx(6))+cos(xx(4))*sin(xx(5))*cos(xx(6)))*U1*(1/m)-(kf/m)*xx(7);
dxx(8)=(-sin(xx(4))*cos(xx(6))+cos(xx(4))*sin(xx(5))*sin(xx(6)))*U1*(1/m)-(kf/m)*xx(8);
dxx(9)=-g+(cos(xx(4))*cos(xx(5)))*U1*(1/m)-(kf/m)*xx(9);
dxx(10)=((iyy-izz)/ixx)*xx(11)*xx(12)-(kt*l*(1/m)*xx(10));
dxx(11)=((izz-ixx)/iyy)*xx(10)*xx(12)-(kt*l*(1/m)*xx(11));
dxx(12)=((ixx-iyy)/izz)*xx(10)*xx(11)-(kt*l*(1/m)*xx(12));
dx(1)=dxx(1,1);
dx(2)=dxx(2,1);
dx(3)=dxx(3,1);
dx(4)=dxx(4,1);
dx(5)=dxx(5,1);
dx(6)=dxx(6,1);
dx(7)=dxx(7,1);
dx(8)=dxx(8,1);
dx(9)=dxx(9,1);
dx(10)=dxx(10,1);
dx(11)=dxx(11,1);
dx(12)=dxx(12,1);