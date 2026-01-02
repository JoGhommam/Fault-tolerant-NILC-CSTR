%% Adaptive tan-based PPC for THREE systems
% Now with THREE adaptive laws per system:
%   - theta_hat_i(t)
%   - k1_i(t) (position PPC gain)
%   - k2_i(t) (velocity PPC gain)

clear; clc; close all;

%% True parameters for each system
theta_true = [2.0; 1.5; 2.5];
Nsys = 3;

%% Desired trajectory
x_d   = @(t) 1.0 * sin(0.5 * t);
dx_d  = @(t) 0.5 * cos(0.5 * t);

%% Prescribed performance for each system
rho1_0   = [1.0; 1.0; 1.0];
rho1_inf = [0.2; 0.2; 0.2];
l1       = [0.5; 0.5; 0.5];

rho2_0   = rho1_0;
rho2_inf = rho1_inf;
l2       = l1;

rho1  = @(t,i) (rho1_0(i) - rho1_inf(i))*exp(-l1(i)*t) + rho1_inf(i);
drho1 = @(t,i) -(rho1_0(i) - rho1_inf(i))*l1(i)*exp(-l1(i)*t);

rho2  = @(t,i) (rho2_0(i) - rho2_inf(i))*exp(-l2(i)*t) + rho2_inf(i);
drho2 = @(t,i) -(rho2_0(i) - rho2_inf(i))*l2(i)*exp(-l2(i)*t);

%% Base (initial) gains and adaptation gains
k1_init  = 2.0;   % initial k1 for all systems
k2_init  = 2.0;   % initial k2 for all systems
Gamma_th = 5.0;   % adaptation gain for theta
Gamma_k1 = 0.5;   % adaptation gain for k1
Gamma_k2 = 0.5;   % adaptation gain for k2

% Bounds for adaptive gains
k1_min = 0.5;  k1_max = 20;
k2_min = 0.5;  k2_max = 20;
theta_min = -20; theta_max = 20;

%% Simulation setup
T  = 10;
dt = 1e-3;
t  = 0:dt:T;
N  = numel(t);

%% Allocate arrays
x1        = zeros(N,Nsys);
x2        = zeros(N,Nsys);
theta_hat = zeros(N,Nsys);
k1_hat    = zeros(N,Nsys);
k2_hat    = zeros(N,Nsys);

e1 = zeros(N,Nsys);
e2 = zeros(N,Nsys);
z1 = zeros(N,Nsys);
z2 = zeros(N,Nsys);
u  = zeros(N,Nsys);

%% Different initial conditions (inside bounds)
for i = 1:Nsys
    r1_0 = rho1(0,i);
    r2_0 = rho2(0,i);

    % Choose different offsets within bounds
    offset1 = (0.2*i) * r1_0;        % x1 offset
    offset2 = (-0.15*i) * r2_0;      % x2 offset

    x1(1,i) = x_d(0) + offset1;
    x2(1,i) = dx_d(0) + offset2;

    theta_hat(1,i) = 0.0;
    k1_hat(1,i)    = k1_init;
    k2_hat(1,i)    = k2_init;
end

alpha1_prev = zeros(1,Nsys);

%% ============ MAIN SIMULATION ============
for k = 1:N-1
    tk = t(k);

    for i = 1:Nsys

        %% ---- e1 and z1 ----
        e1(k,i) = x1(k,i) - x_d(tk);
        r1 = rho1(tk,i);
        dr1_i = drho1(tk,i);

        sigma1 = e1(k,i)/r1;
        sigma1 = min(max(sigma1,-0.999),0.999);
        z1(k,i) = tan(0.5*pi*sigma1);

        %% ---- virtual control alpha1 (with adaptive k1_hat) ----
        k1_i = k1_hat(k,i);

        x_d_dot = dx_d(tk);
        alpha1 = x_d_dot ...
                 - r1*(2/pi)*(k1_i*z1(k,i))/(1+z1(k,i)^2) ...
                 + (e1(k,i)*dr1_i)/r1;

        %% ---- e2 and z2 ----
        e2(k,i) = x2(k,i) - alpha1;
        r2 = rho2(tk,i);
        dr2_i = drho2(tk,i);

        sigma2 = e2(k,i)/r2;
        sigma2 = min(max(sigma2,-0.999),0.999);
        z2(k,i) = tan(0.5*pi*sigma2);

        %% ---- alpha1_dot ----
        if k == 1
            alpha1_dot = 0;
        else
            alpha1_dot = (alpha1 - alpha1_prev(i))/dt;
        end
        alpha1_prev(i) = alpha1;

        %% ---- control law (with adaptive k2_hat and theta_hat) ----
        k2_i   = k2_hat(k,i);
        th_i   = theta_hat(k,i);

        u(k,i) = alpha1_dot ...
                 - th_i * x2(k,i) ...
                 - r2*(2/pi)*(k2_i*z2(k,i))/(1+z2(k,i)^2) ...
                 + (e2(k,i)*dr2_i)/r2;

        %% ---- adaptive law for theta_hat ----
        Phi = (1+z2(k,i)^2)*(0.5*pi)*x2(k,i)/r2;
        theta_hat(k+1,i) = theta_hat(k,i) + dt*Gamma_th*Phi*z2(k,i);
        theta_hat(k+1,i) = min(max(theta_hat(k+1,i),theta_min),theta_max);

        %% ---- adaptive law for k1_hat ----
        k1_dot = Gamma_k1 * z1(k,i)^2;  % nonnegative => k1 increases if z1≠0
        k1_hat(k+1,i) = k1_hat(k,i) + dt*k1_dot;
        k1_hat(k+1,i) = min(max(k1_hat(k+1,i),k1_min),k1_max);

        %% ---- adaptive law for k2_hat ----
        k2_dot = Gamma_k2 * z2(k,i)^2;
        k2_hat(k+1,i) = k2_hat(k,i) + dt*k2_dot;
        k2_hat(k+1,i) = min(max(k2_hat(k+1,i),k2_min),k2_max);

        %% ---- plant dynamics ----
        x1(k+1,i) = x1(k,i) + dt*x2(k,i);
        x2(k+1,i) = x2(k,i) + dt*(theta_true(i)*x2(k,i) + u(k,i));
    end
end

% Final e1 values
e1(N,:) = x1(N,:) - x_d(t(N));

%% ===================== PLOTS =====================

colors = {'b','r','g'};
lw = 1.6;

%% Superimposed e1_i with bounds
figure; hold on;
for i = 1:Nsys
    plot(t, e1(:,i), colors{i}, 'LineWidth', lw);
end
for i = 1:Nsys
    r1vec = arrayfun(@(tt) rho1(tt,i), t);
    plot(t, +r1vec, [colors{i} '--'], 'LineWidth', 1.2);
    plot(t, -r1vec, [colors{i} '--'], 'LineWidth', 1.2);
end
title('Superimposed Position Errors e_{1,i}(t) with PPC bounds');
xlabel('Time (s)'); ylabel('e_{1,i}');
legend('e_{1,1}','e_{1,2}','e_{1,3}', ...
       '\rho_{1,1}','-\rho_{1,1}', ...
       '\rho_{1,2}','-\rho_{1,2}', ...
       '\rho_{1,3}','-\rho_{1,3}');
grid on;

%% Superimposed e2_i with bounds
figure; hold on;
for i = 1:Nsys
    plot(t, e2(:,i), colors{i}, 'LineWidth', lw);
end
for i = 1:Nsys
    r2vec = arrayfun(@(tt) rho2(tt,i), t);
    plot(t, +r2vec, [colors{i} '--'], 'LineWidth', 1.2);
    plot(t, -r2vec, [colors{i} '--'], 'LineWidth', 1.2);
end
title('Superimposed Velocity Errors e_{2,i}(t) with PPC bounds');
xlabel('Time (s)'); ylabel('e_{2,i}');
legend('e_{2,1}','e_{2,2}','e_{2,3}', ...
       '\rho_{2,1}','-\rho_{2,1}', ...
       '\rho_{2,2}','-\rho_{2,2}', ...
       '\rho_{2,3}','-\rho_{2,3}');
grid on;

%% Optional: show adaptive gains and theta for system 1
figure;
subplot(3,1,1);
plot(t,theta_hat(:,1),'b','LineWidth',1.4); hold on;
yline(theta_true(1),'r--','LineWidth',1.4);
title('\thetâ_1(t) vs \theta_{true,1}');
grid on;

subplot(3,1,2);
plot(t,k1_hat(:,1),'m','LineWidth',1.4);
title('Adaptive gain k_{1,1}(t)');
grid on;

subplot(3,1,3);
plot(t,k2_hat(:,1),'c','LineWidth',1.4);
title('Adaptive gain k_{2,1}(t)');
xlabel('Time (s)');
grid on;

%% ============================================
%      DISPLAY ALL ADAPTIVE LAWS FOR ALL SYSTEMS
% ============================================

colors = {'b','r','g'};
lw = 1.6;

%% === Plot all theta_hat_i(t) in one figure ===
figure; hold on;
for i = 1:Nsys
    plot(t, theta_hat(:,i), colors{i}, 'LineWidth', lw);
end
title('\thetâ_i(t) for all 3 systems');
xlabel('Time (s)');
ylabel('\thetâ_i');
legend('\thetâ_1','\thetâ_2','\thetâ_3');
grid on;

%% === Plot all k1_hat_i(t) in one figure ===
figure; hold on;
for i = 1:Nsys
    plot(t, k1_hat(:,i), colors{i}, 'LineWidth', lw);
end
title('Adaptive gain k_{1,i}(t) for all 3 systems');
xlabel('Time (s)');
ylabel('k_{1,i}');
legend('k_{1,1}','k_{1,2}','k_{1,3}');
grid on;

%% === Plot all k2_hat_i(t) in one figure ===
figure; hold on;
for i = 1:Nsys
    plot(t, k2_hat(:,i), colors{i}, 'LineWidth', lw);
end
title('Adaptive gain k_{2,i}(t) for all 3 systems');
xlabel('Time (s)');
ylabel('k_{2,i}');
legend('k_{2,1}','k_{2,2}','k_{2,3}');
grid on;

%% ============================================
%   REAL STATES WITH PERFORMANCE BOUNDS
% ============================================

colors = {'b','r','g'};
lw = 1.6;

%% --- Position states x1_i(t) ---
figure; hold on;
for i = 1:Nsys
    plot(t, x1(:,i), colors{i}, 'LineWidth', lw);
end

% Desired and bounds for each system
for i = 1:Nsys
    r1vec = arrayfun(@(tt) rho1(tt,i), t);
    xdvec = x_d(t);

    plot(t, xdvec + r1vec, [colors{i} '--'], 'LineWidth', 1.2);
    plot(t, xdvec - r1vec, [colors{i} '--'], 'LineWidth', 1.2);
end

title('Real State x_{i1}(t) with Performance Bounds');
xlabel('Time (s)');
ylabel('x_{i1}');
legend('x_{1,1}','x_{1,2}','x_{1,3}', ...
       'x_d+\rho_{1,1}','x_d-\rho_{1,1}', ...
       'x_d+\rho_{1,2}','x_d-\rho_{1,2}', ...
       'x_d+\rho_{1,3}','x_d-\rho_{1,3}');
grid on;

%% --- Velocity states x2_i(t) ---
figure; hold on;
for i = 1:Nsys
    plot(t, x2(:,i), colors{i}, 'LineWidth', lw);
end

for i = 1:Nsys
    r2vec = arrayfun(@(tt) rho2(tt,i), t);
    xd_dot_vec = dx_d(t);

    plot(t, xd_dot_vec + r2vec, [colors{i} '--'], 'LineWidth', 1.2);
    plot(t, xd_dot_vec - r2vec, [colors{i} '--'], 'LineWidth', 1.2);
end

title('Real State x_{i2}(t) with Performance Bounds');
xlabel('Time (s)');
ylabel('x_{i2}');
legend('x_{2,1}','x_{2,2}','x_{2,3}', ...
       'xd\_dot+\rho_{2,1}','xd\_dot-\rho_{2,1}', ...
       'xd\_dot+\rho_{2,2}','xd\_dot-\rho_{2,2}', ...
       'xd\_dot+\rho_{2,3}','xd\_dot-\rho_{2,3}');
grid on;

