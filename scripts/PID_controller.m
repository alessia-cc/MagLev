clear all
close all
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

%% Data
m = 0.06158;          % (kg)
g = 9.81;             % (m/s^2)
h = 0.096;            % (m)
d = 0.061;            % (m)
xd = h - d;           % (m)

Ts = 0.001;           % [s]

% ki, ci
line_coeffs = load("Coefficients/line_coeffs.mat");
ki = line_coeffs.ki;
ci = line_coeffs.ci;

% Polynomial coefficients dL(x)/dx
poly_coeffs = load("Coefficients/poly_coeffs.mat");
p = poly_coeffs.p;

% Polynomial coefficients L(x) and resistance R
L_poly_coeffs = load("Coefficients/L_poly_coeffs.mat");
q = L_poly_coeffs.p_L;
R_circuit = L_poly_coeffs.R_est;

x1_min = 0;
x1_max = xd;
u_min = 0.06;
u_max = 1;

dL_dx_fcn = @(pos) p(1)*pos^4 + p(2)*pos^3 + p(3)*pos^2 + p(4)*pos + p(5);
curr_fcn = @(Fem, dL_dx) sqrt(Fem / dL_dx);

dx = 0.0005;
x_vect = (x1_min:dx:x1_max).';

%% Equilibrium points
x1 = [];
u1 = [];
i1 = [];

for k = 2:length(x_vect)-1
    dL_dx_k = dL_dx_fcn(x_vect(k));

    if dL_dx_k > 0
        i_temp = curr_fcn(2*m*g, dL_dx_k);
        u_temp = (i_temp - ci) / ki;
    end

    if u_temp <= u_max && u_temp >= u_min
        i1(end+1) = i_temp;
        u1(end+1) = u_temp;
        x1(end+1) = x_vect(k);
    end
end

x1 = x1(20:44)';
u1 = u1(20:44)';
i1 = i1(20:44)';
n_eq = length(x1);

%% Take-off point and equilibrium point
idx_eq = 9;
idx_start = 13;

x_eq = x1(idx_eq);
u_eq = u1(idx_eq);
i_eq = i1(idx_eq);

x_takeoff = x1(idx_start);
u_takeoff = u1(idx_start);
i_takeoff = ki*u_takeoff + ci;

%% Linearized model in idx_eq
[A, B, a21, a23, a33, b31] = lin_maglev(x_eq, i_eq, m, p, q, R_circuit, ki);
Kpl = a23 * b31;

%% Project parameters: desired poles in closed-loop
wn    = 40;     % [rad/s] natural frequency of the dominant couple
zeta  = 0.9;    % [-]     damping of the dominant couple
p_int = -8;     % [rad/s] pole referred to integral action
p_cur = -15;    % [rad/s] pole referred to current dynamics

%% Gain calculation
p_des = [wn*(-zeta + 1j*sqrt(1 - zeta^2));
         wn*(-zeta - 1j*sqrt(1 - zeta^2));
         p_int;
         p_cur];

e_coef = real(poly(p_des)); % [1 e3 e2 e1 e0]
e3 = e_coef(2);
e2 = e_coef(3);
e1 = e_coef(4);
e0 = e_coef(5);

% s*(s^2 - a21)*(s - a33c) + Kpl*(Kd*s^2 + Kp*s + Ki), a33c = a33 - b31*Kc
a33c = -e3;
Kc = (a33 - a33c) / b31;
Kd = (e2 + a21) / Kpl;
Kp = (e1 - a21*a33c) / Kpl;
Ki = e0 / Kpl;
p5 = [];

p_target = [p_des; p5];

%% Check: poles closed-loop
Plant = ss(A, B, eye(3), zeros(3, 1));  
Ctrl  = build_ctrl(Kp, Ki, Kd, Kc);
Acl   = cl_matrix(A, B, Ctrl);
p_cl  = eig(Acl);

err_poles = max(arrayfun(@(pp) min(abs(p_cl - pp)), p_target));
fprintf('Desired poles: %s\n', mat2str(p_target.', 4));
fprintf('Obtained poles: %s\n', mat2str(p_cl.', 4));
fprintf('Maximum error: %.2e rad/s\n\n', err_poles);

%% Plots
figure;
plot(real(p_cl), imag(p_cl), 'rx', 'MarkerSize', 10);
xline(0, 'k--', 'LineWidth', 1.5);
title(['Closed-loop poles at $x_{eq}$ = ', num2str(x_eq), ' m']);
xlabel('$\sigma$ [rad/s]');
ylabel('$j\omega$ [rad/s]');
grid on;

fprintf('Kp = %10.3f\nKi = %10.3f\nKd = %10.4f\nKc = %10.4f\n', Kp, Ki, Kd, Kc);

%% LOCAL FUNCTIONS
function [A, B, a21, a23, a33, b31] = lin_maglev(x, i, m, p, q, R_circuit, ki)
    a21 = (i^2 * (4*p(1)*x^3 + 3*p(2)*x^2 + 2*p(3)*x + p(4))) / (-2 * m);
    a23 = (i * (p(1)*x^4 + p(2)*x^3 + p(3)*x^2 + p(4)*x + p(5))) / (-m);
    Lx  = q(1)*x^5 + q(2)*x^4 + q(3)*x^3 + q(4)*x^2 + q(5)*x + q(6);
    a33 = -R_circuit / Lx;
    b31 = ki * R_circuit / Lx;

    A = [0   1   0;
         a21 0   a23;
         0   0   a33];
    
    B = [0; 0; b31];
end

function Ctrl = build_ctrl(Kp, Ki, Kd, Kc)
    Ac = 0;
    Bc = [-1 0 0];
    Cc = Ki;
    Dc = [-Kp, -Kd, -Kc];
    
    Ctrl = ss(Ac, Bc, Cc, Dc);
end

function Acl = cl_matrix(A, B, Ctrl)
   Acl = [A + B*Ctrl.D,  B*Ctrl.C;
          Ctrl.B,        Ctrl.A];
end