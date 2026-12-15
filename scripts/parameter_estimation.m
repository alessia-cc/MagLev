close all;
clear all;
clc

%% Plot settings
set(groot, ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex', ...
    'defaultAxesFontSize', 14, ...
    'defaultLineLineWidth', 2, ...
    'defaultAxesTitleFontSizeMultiplier', 20/14, ...
    'defaultAxesTitleFontWeight', 'bold');

%% Experimental data %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Relation u = u(x)
x_exp = [0.010; 0.014; 0.016; 0.018; 0.022];   % [m]
u_exp = [0.415; 0.555; 0.620; 0.680; 0.800];   % [-]

% Relation i = i(u)
data5 = load("Current_transient_measurements\fi_induttanza1.mat"); % 0.022 m
data4 = load("Current_transient_measurements\fi_induttanza2.mat"); % 0.018 m
data3 = load("Current_transient_measurements\fi_induttanza3.mat"); % 0.016 m
data2 = load("Current_transient_measurements\fi_induttanza4.mat"); % 0.014 m
data1 = load("Current_transient_measurements\fi_induttanza5.mat"); % 0.010 m

t = data1.ans(1, 1:350);

i1_t = data1.ans(3, 1:350);
i2_t = data2.ans(3, 1:350);
i3_t = data3.ans(3, 1:350);
i4_t = data4.ans(3, 1:350);
i5_t = data5.ans(3, 1:350);

i_t = [i1_t; i2_t; i3_t; i4_t; i5_t];
i_t_fit = zeros(size(i_t, 1), size(i_t, 2));

% Delete the transient (Note that current extracted is in the form i = i(t))
i1 = data1.ans(3, end-1000:end);
i2 = data2.ans(3, end-1000:end);
i3 = data3.ans(3, end-1000:end);
i4 = data4.ans(3, end-1000:end);
i5 = data5.ans(3, end-1000:end);

% Calculate the mean value to get rid of the noise
i1_m = mean(i1);
i2_m = mean(i2);
i3_m = mean(i3);
i4_m = mean(i4);
i5_m = mean(i5);

% Stack in one column vector
u_cal = u_exp; % [-]
i_cal = [i1_m; i2_m; i3_m; i4_m; i5_m]; % [A]

% Exponential model
expModel = @(q, t) q(1) - q(2).*exp(-q(3) .* t);

for i = 1:5
    % Initial guess
    q0 = [max(i_t(i, :)), max(i_t(i, :)) - min(i_t(i, :)), 1];

    % Parameter estimation
    options = optimoptions('lsqcurvefit', 'Display','iter');

    q = lsqcurvefit(expModel, q0, t, i_t(i, :), [], [], options);

    % Fitted curve
    i_t_fit(i, :) = expModel(q, t);

    q = [];
end

% RMSE of the exponential fits
rmse_fit = zeros(size(i_t, 1), 1);

for i = 1:size(i_t, 1)
    res_fit     = i_t(i, :) - i_t_fit(i, :); % residuals [A]
    rmse_fit(i) = sqrt(mean(res_fit.^2)); % [A]
end

fprintf('\n--- RMSE of the exponential fits ---\n');
for i = 1:size(i_t, 1)
    fprintf('x = %.3f m | u = %.3f | RMSE = %.4f A\n', x_exp(i), u_exp(i), rmse_fit(i));
end

% Tau calculation: time to obtain the 63.2 % of steady-state value
tau = zeros(length(x_exp), 1);

for i = 1:5
    [~, idx_min] = min(abs((0.632 * i_cal(i)) - i_t_fit(i, :)));

    tau(i) = t(idx_min);
end

for i = 1:5
    % Plot
    figure;
    plot(t, i_t(i, :), 'Color', [0.5 0.5 0.5]);
    hold on;
    plot(t, i_t_fit(i, :), 'r-');
    hold on;
    xline(tau(i), 'r--', 'LineWidth', 1.5);
    grid on;
    title(['Experiment: $x$ = ', num2str(x_exp(i)), ' m | $u$ = ', num2str(u_exp(i))]);
    xlabel('Time [s]');
    ylabel('Current [A]');
    xlim tight;
    ylim padded;
    legend('Experimental', 'Exponential Fit', '$\tau$', Location='best');
    hold on;
end

%% Estimation of polynomial coefficients for dL/dx and line coefficients for i = i(u) %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% System's data
n  = 4;                      % polynomial degree
m  = 0.061;                  % mass [kg]
g  = 9.81;                   % gravity acceleration [m/s^2]
Fem = 2*m*g;                   % Fem = 1/2*i^2*dL/dx = m*g => dL/dx = 2*m*g/i^2
sig_u = 0.005;               % uncertanty on u_exp [-]
sig_i = 0.05;                % uncertanty on i_cal [A]

if n >= numel(x_exp)
    error('Servono piu'' punti sperimentali di n (n = %d, punti = %d).', n, numel(x_exp));
end

% Organize data in a struct (the only aim is to use this struct in the local functions)
D.n = n;
D.Fk = Fem;
D.x_exp = x_exp;
D.u_exp = u_exp;
D.u_cal = u_cal(:);   
D.i_cal = i_cal(:);
D.sig_u = sig_u;
D.sig_i = sig_i;
D.x_grid = linspace(min(x_exp), max(x_exp), 200);
D.nres = numel(x_exp) + numel(u_cal);

% Normalized variable xi in [-1, 1]: avoids coefficients on the order of 1e7 and ensures the optimization is well-conditioned
xm = mean(x_exp);
xs = (max(x_exp) - min(x_exp))/2;
D.xi = @(x) (x - xm)/xs;

% FIRST GUESS
kc = polyfit(u_cal, i_cal, 1); % kc contains the coefficients of a polynomial of order 1 that best approximates the experimental curve i = i(u)
k_init = kc(1); % initial guess slope
c_init = kc(2); % initial guess intercept

dL_init = Fem ./ max(k_init*u_exp + c_init, 1e-3).^2; % calculate dL(x)/dx knowing k_init and c_init
a_init  = polyfit(D.xi(x_exp), dL_init, n); % a_init contains the coefficients of a polynomial of order n that best approximates the experimental curve dL(x)/dx
th0 = [a_init, k_init, c_init]; % vector of initial guesses on polynomial coeffcients and line coefficients

% OPTIMIZATION
cost = @(th) sum(residuals(th, D).^2); % minimize the sum of the square of the residuals

options = optimset('Display', 'off', 'TolFun', 1e-14, 'TolX', 1e-12, 'MaxFunEvals', 2e4, 'MaxIter', 2e4);

[th, fval, exitflag, output] = fminsearch(cost, th0, options);

fprintf('Exit flag: %d\n', exitflag);
fprintf('Iterations: %d\n', output.iterations);
fprintf('Function evaluations: %d\n', output.funcCount);
fprintf('Final cost: %.6e\n', fval);

% Optimal values of polynomial coefficients and line coefficients found after optimization
a  = th(1:n+1);
ki = th(n+2);
ci = th(n+3);

% Reconstruct the polynomial coefficients found in a physical form
base = [1/xs, -xm/xs];
p = a(1);

for j = 2:n+1
    p = conv(p, base);
    p(end) = p(end) + a(j);
end

% RESULTS
[u_mod, P_exp] = model(th, D, x_exp);
res_u = u_exp - u_mod;
rmse_u = sqrt(mean(res_u.^2));
P_grid = polyval(a, D.xi(D.x_grid));

fprintf('\n Results for the polynomial of order n = %d: \n', n);
for j = 1:n+1
    fprintf('p(%d) = %+.6e\n', j, p(j));
end

fprintf('\n Results for the line: \n');
fprintf('ki = %.6f   ci = %.6f \n', ki, ci);

fprintf('RMSE on the function u(x) = %.3e [-]\n', rmse_u);
fprintf('RMSE on the function i(u) = %.3e [A]\n', sqrt(mean((ki*u_cal(:) + ci - i_cal(:)).^2)));
fprintf('min dL/dx on the grid = %.3e [H/m] (it must be > 0)\n', min(P_grid));

% % Save the results (only the first time)
% save("poly_coeffs.mat","p"); % save the polynomial coefficients
% save("line_coeffs.mat", "ki", "ci"); % save the line coefficients

%% Estimation of polynomial coefficients for L(x) %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Analytical integration (without integration constant)
p_L = polyint(p);

% Evaluate the integrated polynomial
L_no_constant = polyval(p_L, x_exp);

% Estimate alpha = 1/R and beta = f/R
X = [L_no_constant(:), ones(length(x_exp), 1)];

theta = X \ tau(:); % pseudo-inverse

alpha = theta(1);
beta  = theta(2);

% Estimate resistance and integration constant
R_est = 1/alpha;
f_est = beta/alpha;

% Reconstruct inductance
dx = 0.0005; % [m]
x_vect = min(x_exp):dx:max(x_exp);

L_x = polyval(p_L, x_vect) + f_est;

% Reconstruct time constant
tau_x = L_x/R_est;

fprintf('\n--- Inductance Reconstruction ---\n');
fprintf('Estimated resistance: %.6f Ohm\n', R_est);
fprintf('Integration constant f: %.6e H\n', f_est);

p_L = [(1/5)*p(1), (1/4)*p(2), (1/3)*p(3), (1/2)*p(4), p(5), f_est];

% % Save the results (only the first time)
% save("L_poly_coeffs.mat", "p_L", "R_est");

%% PLOTS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
u_vect = model(th, D, x_vect);
u_line = linspace(0, max([u_exp(:); u_cal(:)]), 100);
dL_x = polyval(a, D.xi(x_vect));

i_exp = ki*u_exp + ci;
dL_exp = Fem ./ i_exp.^2;

L_exp = tau * R_est;

figure;
subplot(1, 2, 1);
plot(x_vect, dL_x, 'r-');
hold on;
plot(x_exp, dL_exp, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
ylabel('$\frac{\partial L}{\partial x}$ [H/m]');
title('Inductance Derivative');
legend('Analytical', 'Experimantal', 'Location', 'best');

subplot(1, 2, 2);
plot(x_vect, L_x, 'r-');
hold on;
plot(x_exp, L_exp, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
xlabel('$x$ [m]');
ylabel('$L(x)$ [H]');
title('Inductance');
ylim padded;
legend('Analytical', 'Experimantal', 'Location', 'best');

figure;
subplot(1, 2, 1);
plot(x_vect, u_vect, 'r-');
hold on;
plot(x_exp, u_exp, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
xlabel('$x$ [m]');
ylabel('$u$ [-]');
title('Control Action vs Space');
legend('Analytical', 'Experimental', 'Location', 'best');

subplot(1, 2, 2);
plot(u_line, ki*u_line + ci, 'r-');
hold on;
plot(u_cal, i_cal, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
xlabel('$u$ [-]');
ylabel('$i$ [A]');
title('Current vs Control Action');
legend('Analytical', 'Experimental', 'Location', 'best');

figure;
plot(u_cal, i_cal, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
xlabel('$u$ [-]');
ylabel('$i$ [A]');
title('Experimental data: Current vs Control Action');

figure;
plot(x_exp, dL_exp, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
grid on;
ylabel('$\frac{\partial L}{\partial x}$ [H/m]');
title('Experimental data: Inductance Derivative');

%% LOCAL FUNCTIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [u_mod, P] = model(th, D, x)
    % u(x) = (i(x) - c)/k  with  i(x) = sqrt(Fem / (dL(x)/dx))
    n = D.n;
    a = th(1:n+1);   k = th(n+2);   c = th(n+3);
    P = polyval(a, D.xi(x));
    u_mod = (sqrt(D.Fk ./ P) - c) / k;
end

function r = residuals(th, D)

    n = D.n;
    k = th(n+2);
    
    % Physical constraints: k > 0 and dL/dx > 0 on the whole interval
    if k <= 0 || any(polyval(th(1:n+1), D.xi(D.x_grid)) <= 0)
        r = 1e3 * ones(D.nres, 1);
        return
    end
    
    % Model prediction
    u_mod = model(th, D, D.x_exp);
    
    % Experimental residuals
    r_u = (u_mod(:) - D.u_exp(:)) / D.sig_u;
    r_i = (k*D.u_cal + th(n+3) - D.i_cal) / D.sig_i;
    
    r = [r_u; r_i];

end

