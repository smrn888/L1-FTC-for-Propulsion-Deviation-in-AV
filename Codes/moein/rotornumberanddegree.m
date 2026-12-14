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
yy=y';yy1=y1';yy2=y2';
Y=[yy(1:6,:),yy1(1:6,:),yy2];
Ts=0.001;
dy(1:6,1)=0;
for i=1:1:length(Y)-1
    dy(:,i+1)=dy(:,i)+Ts*Y(:,i);
end
dy(:,length(Y))=zeros(6,1);
Ts=0.001;
state=[dy;Y];
%%noise
e1=sqrt(0.1)*randn(12,length(state));
mm1=[mean(e1(1,:)) mean(e1(2,:)) mean(e1(3,:)) mean(e1(4,:)) mean(e1(5,:)) mean(e1(6,:)) mean(e1(7,:)) mean(e1(8,:)) mean(e1(9,:)) mean(e1(10,:)) mean(e1(11,:)) mean(e1(12,:))];
e1=e1-mm1'*ones(1,length(state));
state=state+e1;
ydot=Y;
for i=1:1:length(Y)-1
    ddy(:,i+1)=ydot(:,i+1)-ydot(:,i);
end
yddot=ddy/Ts;
%%MH
mh=zeros(6,6);
mh(1,1)=1;mh(2,2)=1;mh(3,3)=1;mh(4,4)=0.04;mh(5,5)=0.04;mh(6,6)=0.08;
yddotmh=mh*yddot;
mhzddot=yddotmh(4,:);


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
fault_occured=0;
jj=2;
Teta_hat(:,1)=[0;0;0];
p(:,:,1)=10^3*eye(3);
K(:,1)=zeros(3,1);
landa=0.99;
fi(:,1)=[1;1;1];
for i=1:1:length(Y)
    eta1=state(1,i);eta2=state(2,i);eta3=state(3,i);eta4=state(4,i);eta5=state(5,i);eta6=state(6,i);eta7=state(7,i);eta8=state(8,i);eta9=state(9,i);eta10=state(10,i);eta11=state(11,i);eta12=state(12,i);
    [eta1_hatdot,eta2_hatdot,eta3_hatdot,eta4_hatdot,eta5_hatdot,eta6_hatdot,eta7_hat,eta8_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat] =observernew(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,eta1,eta2,eta3,eta4,eta5,eta6,eta7,eta8,eta9,eta10,eta11,eta12,alfa,gama);
    eta1_hat=eta1_hatdot*Ts+eta1_hat;eta2_hat=eta2_hatdot*Ts+eta2_hat;eta3_hat=eta3_hatdot*Ts+eta3_hat;eta4_hat=eta4_hatdot*Ts+eta4_hat;eta5_hat=eta5_hatdot*Ts+eta5_hat;eta6_hat=eta6_hatdot*Ts+eta6_hat;eta7_hat=eta7_hatdot*Ts+eta7_hat;eta8_hat=eta8_hatdot*Ts+eta8_hat;eta9_hat=eta9_hatdot*Ts+eta9_hat;eta10_hat=eta10_hatdot*Ts+eta10_hat;eta11_hat=eta11_hatdot*Ts+eta11_hat;eta12_hat=eta12_hatdot*Ts+eta12_hat;
    ohat(:,i+1)=[eta1_hat eta2_hat eta3_hat eta4_hat eta5_hat eta6_hat eta7_hat eta8_hat eta9_hat eta10_hat eta11_hat eta12_hat];
    R(i+1,1)=residual(eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat);
    if R(i+1,1)>2*10^4
        fault_occured=1;
    end
    if fault_occured==1 
      x1=[ohat(1:2,i);state(3:6,i)];
      %%CH
    ch=zeros(6,6);
    ixx=0.04;iyy=0.04;izz=0.08;m=1;g=9.8;l=40;jtp=10.4*10^-5;b=5.42*10^-5;d=1.1*10^-6;kf=0.01;kt=0.012;al=(10*pi)/180;gam=(15*pi)/180;si=0.5*pi-al;

    ch(4,5)=izz*x1(6);ch(4,6)=-iyy*x1(5);ch(5,3)=-izz*x1(6);ch(5,5)=ixx*x1(4);ch(6,4)=iyy*x1(5);ch(6,5)=-ixx*x1(4);
    %%GH
    gh=zeros(6,1);gh(3,1)=-m*g;
    %%
    %%OH
    oh=jtp*[zeros(3,6);0 -x1(6) x1(5) -x1(5) x1(5) -x1(5);x1(6) 0 -x1(4) x1(4) -x1(4) x1(4);-x1(5) x1(4) 0 0 0 0];
    %%aero
    kaero=zeros(6,6);kaero(1,1)=-kf;kaero(2,2)=-kf;kaero(3,3)=-kf;kaero(4,4)=-kt*l;kaero(5,5)=-kt*l;kaero(6,6)=-kt*l;
    Faero=kaero*x1;
    u1=[0;0;212.72;212.72;212.72;212.72];
    ppp=(ch*x1+gh+oh*u1+Faero);
    iden(jj-1,1)=(mhzddot(1,i)-ppp(3,1))/(b*212.72^2);
%     iden(jj-1,1)=log(iden(jj-1,1))-log(0.5);
    fi(:,jj)=[1;1;1];
    p(:,:,jj)=(p(:,:,jj-1)-p(:,:,jj-1)*fi(:,jj)*inv(landa+fi(:,jj)'*p(:,:,jj-1)*fi(:,jj))*fi(:,jj)'*p(:,:,jj-1))/landa;
    K(:,jj)=p(:,:,jj)*fi(:,jj);
    Teta_hat(:,jj)=Teta_hat(:,jj-1)+K(:,jj)*(iden(jj-1)-fi(:,jj)'*Teta_hat(:,jj-1));
%     solve1=roots([1 0 -1+Teta_hat(2,jj-1)^2 -2*Teta_hat(1,jj-1)*Teta_hat(2,jj-1) Teta_hat(1,jj-1)^2]);
%     for shom=1:1:length(solve1);
%         if solve1(shom,1)==real(solve1(shom,1))
%             if abs(solve1(shom,1))<1
%                 alphaid(1,jj)=asind(solve1(shom,1));
%             end
%         end
%     end
    jj=jj+1;
    
    end
end
tt=0:0.001:32;

figure
plot(tt,state(1,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(1,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_1');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(2,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(2,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_2');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(3,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(3,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_3');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(4,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(4,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_4');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(5,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(5,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_5');xlabel('\fontsize{14} time(s)');

figure
plot(tt,state(6,1:length(tt)),'--k','linewidth',2)
hold on;
plot(tt,ohat(6,1:length(tt)),'r','linewidth',1)
grid on;
legend('\fontsize{14} Measured','\fontsize{14} Estimated');
ylabel('\fontsize{14} x_6');xlabel('\fontsize{14} time(s)');

figure
tt1=0:0.001:30;
plot(tt1,R(1:length(tt1),1),'k','linewidth',2)
jth=3*10^5*ones(length(tt1),1);
hold on;
plot(tt1,jth,'--r','linewidth',2)
grid on;
legend('\fontsize{14} Residaul','\fontsize{14} Threshold');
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
