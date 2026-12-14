function R = residual(eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat)
% function [R,R_a] = residual(eta1_hat,eta2_hat,eta3_hat,eta4_hat,eta5_hat,eta6_hat,eta7_hat,eta8_hat,eta9_hat,eta10_hat,eta11_hat,eta12_hat,u1_hat,u2_hat,u3_hat,u4_hat)

% Ixx=8.1e-3;    %moment of inertia about x axis (N*m*s^2)
% Iyy=8.1e-3;    %moment of inertia about y axis (N*m*s^2)
% Izz=14.2e-3;   %moment of inertia about y axis (N*m*s^2)
% J_TP=104e-6;
% K1=0.010;     %Ns/m
% K2=0.010;     %Ns/m
% K3=0.010;     %Ns/m
% K4=0.012;     %Ns/m
% K5=0.012;     %Ns/m
% K6=0.012;     %Ns/m
% m=1;          %kg
% b=54.2e-6;     %thrust factor  (N*s^2)
% d=1.1*10^(-6); %drag factor  (N*m*s^2)
% l=0.24;     %m
% g=9.8;      %m/s^2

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

R=(norm([eta3_hat-(0.1e1 / m * (-0.1e1 * m * g + cos(eta5_hat) * cos(eta4_hat) * u1_hat ) - 0.1e1 * K3 * eta9_hat / m);...
         eta4_hat-(0.1e1 / Ixx * (u2_hat + Iyy * eta12_hat * eta11_hat + Iyy * eta12_hat * eta11_hat - 0.1e1 * Izz * eta12_hat * eta11_hat) - 0.1e1 * K4 * eta10_hat / Ixx);
         eta5_hat-(-0.1e1 * (-u3_hat + Ixx * eta10_hat * eta12_hat - 0.1e1 * Izz * eta10_hat * eta12_hat) / Iyy - 0.1e1 * K5 * eta11_hat / Iyy);
         eta6_hat-(0.1e1 / Izz * (Ixx * eta10_hat * eta11_hat - 0.1e1 * Iyy * eta10_hat * eta11_hat + u4_hat) - 0.1e1 * K6 * eta12_hat / Izz)]))^2;
% J_RMS(1)=Delta_T/2*(+f(M,b,g,k,m,b)); %
% 
% R_a=(norm([u1-u1_hat;u2-u2_hat]))^2;
% J_RMS(1)=h/2*(f(M,b,g,k,m,a)+f(M,b,g,k,m,b)); %
% J_RMS=1/Delta_T*sqrt(( integral((norm(R))^2,t,t-Delta_T)));
% J_RMS_th=
% J_a_RMS=1/Delta_T_a*sqrt(( integral((norm(R_a))^2,t,t-Delta_T_a)));
% J_a_RMS_th=