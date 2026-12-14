% ============================================
% رسم نتایج - اصلاح شده
% ============================================

% tt صحیح (برابر با 35 ثانیه تا 35 نقطه)
tt = 0:0.001:35;  % ← این درست است! 35,001 عنصر

fprintf('state: %d × %d\n', size(state, 1), size(state, 2));
fprintf('tt: %d\n', length(tt));
fprintf('fault (original): %d\n', fault);

% ✅ اصلاح: fault را محدود کن
fault = min(fault, length(tt));
fprintf('fault (adjusted): %d\n\n', fault);

% ============================================
% رسم 1: x_1
% ============================================
figure
plot(tt, state(1, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(1, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(1, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Position Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_1');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 2: x_2
% ============================================
figure
plot(tt, state(2, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(2, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(2, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Position Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_2');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 3: x_3
% ============================================
figure
plot(tt, state(3, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(3, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(3, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Position Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_3');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 4: x_4
% ============================================
figure
plot(tt, state(4, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(4, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(4, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Orientation Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_4');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 5: x_5
% ============================================
figure
plot(tt, state(5, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(5, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(5, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Orientation Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_5');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 6: x_6
% ============================================
figure
plot(tt, state(6, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(6, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(6, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('\fontsize{14} Orientation Without SMC', '\fontsize{14} SMC');
ylabel('\fontsize{14} x_6');
xlabel('\fontsize{14} time(s)');

% ============================================
% رسم 3D: مسیر در فضا
% ============================================
figure
plot3(0.1*round(10*state(1, 1:length(tt))), ...
      0.1*round(10*state(2, 1:length(tt))), ...
      0.1*round(10*state(3, 1:length(tt))), 'o-k')
hold on
plot3(cstate(1, :), cstate(2, :), cstate(3, :), 'or', 'linewidth', 1)
grid on;
legend('\fontsize{14} Position without SMC', '\fontsize{14} Position with SMC');
title('3D Trajectory');
xlabel('x'); ylabel('y'); zlabel('z');

% ============================================
% رسم Subplots: 3 موقعیت
% ============================================
figure
subplot(3, 1, 1)
plot(tt, state(1, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(1, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(1, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('Without SMC', 'With SMC');
ylabel('x_1');

subplot(3, 1, 2)
plot(tt, state(2, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(2, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(2, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
ylabel('x_2');

subplot(3, 1, 3)
plot(tt, state(3, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(3, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(3, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
ylabel('x_3');
xlabel('time(s)');

% ============================================
% رسم Subplots: 3 جهت‌گیری
% ============================================
figure
subplot(3, 1, 1)
plot(tt, state(4, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(4, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(4, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
legend('Without SMC', 'With SMC');
ylabel('x_4');

subplot(3, 1, 2)
plot(tt, state(5, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(5, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(5, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
ylabel('x_5');

subplot(3, 1, 3)
plot(tt, state(6, 1:length(tt)), '-.k', 'linewidth', 2)
hold on;
plot(tt(1:fault), state(6, 1:fault), 'r', 'linewidth', 1)
plot(tt(fault:length(tt)), cstate(6, 1:length(tt)-fault+1), 'r', 'linewidth', 1)
grid on;
ylabel('x_6');
xlabel('time(s)');

% ============================================
% رسم Thrust کنترل‌کننده
% ============================================
figure
ll = 212.72 * ones(1, fault);
ll(1, fault+1:fault+1+length(inp)-1) = inp(1, 1:end);
plot(tt(1:length(ll)), ll(1, 1:length(ll)), 'r', 'linewidth', 1)
grid on;
ylabel('Thrust');
xlabel('time(s)');
title('Control Input (Thrust)');

fprintf('\nPlotting completed!\n');