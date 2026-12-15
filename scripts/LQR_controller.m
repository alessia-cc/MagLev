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
% System parameters
m = 0.06158;          % (kg) ---> measured
g = 9.81;             % (m/s^2)
h = 0.096;            % (m) ---> measured
d = 0.061;            % (m) ---> measured
xd = h - d;           % (m)

Ts = 0.01; % [s]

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

% Experiments for u take-off
x_exp = [0.01 0.014 0.016 0.018 0.022];
u_exp = [0.415 0.555 0.63 0.68 0.8];

% Boundaries
x1_min = 0;           % (m)
x1_max = xd;          % (m)
u_min = 0.06;         % (-) ---> from experiments
u_max = 1;            % (-)

% Anonymous functions (these are the equilibrium of the forces)
Fem_fcn = @(pos, curr) 0.5 * curr^2 * (p(1)*pos^4 + p(2)*pos^3 + p(3)*pos^2 + p(4)*pos + p(5));
dL_dx_fcn = @(pos) p(1)*pos^4 + p(2)*pos^3 + p(3)*pos^2 + p(4)*pos + p(5);
curr_fcn = @(Fem, dL_dx) sqrt(Fem / dL_dx);

% Definition of the vector to be used to find static solution
dx = 0.0005; % resolution
x_vect = (x1_min:dx:x1_max).';

%% Equilibrium points 1 electromagnet (upper one)
x1 = [];
u1 = [];
i1 = [];

for i = 2:length(x_vect)-1 % exclude contact points with solenoids ; for every point of the x interval

    dL_dx_k = dL_dx_fcn(x_vect(i));

    if dL_dx_k > 0 % it is needed for the sqrt.

        i_temp = curr_fcn(2*m*g, dL_dx_k);
        u_temp = (i_temp - ci) / ki;
    end

    if u_temp <= u_max && u_temp >= u_min % consider only the interval of our interest.

        i1(end+1) = i_temp;
        u1(end+1) = u_temp;
        x1(end+1) = x_vect(i);
    end
end

% Constraints: interval [0.01 0.022] m
x1 = x1(20:44)';
u1 = u1(20:44)';
i1 = i1(20:44)';

% Number of equilibrium points
n_eq = length(x1); 
fprintf('Trovati %d / %d punti di equilibrio nell''intervallo [0, xd].\n', n_eq, length(x_vect));

% Create index vector
idx = (1:numel(x1))';

% Create table
T = table(idx, x1, u1, 'VariableNames', {'Idx', 'x [m]', 'u [-]'});

% Display table
disp(T);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SECTION DEFINING THE STARTING POSITION OF THE BALL (RESTING ON THE SUPPORT)
% To determine the index, refer to the table generated in the command window.
% In general, do not exceed 0.017 m from the top (index 15), as this is the maximum distance that can be measured by the optical sensor.

x_takeoff = x1(13); % (m) from the top
u_takeoff = u1(13);
i_takeoff = ki*u_takeoff + ci;

disp(x_takeoff);
% NB: To determine the equilibrium point at which the ball will float, define it directly within the Simulink Step block.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% EXTENDED KALMAN FILTER
data_noise = load("Noise_measurements\sensor_noise2.mat");
data_noise = data_noise.ans(:, 2:end);
time = data_noise(1, :);
position_noise = data_noise(2, :);
velocity_noise = data_noise(3, :);
current_noise = data_noise(4, :);

% Process noise covariance
W = diag([1e-11, 2.5e-7, 4e-6]);

% Measurement noise covariance
M11 = cov(position_noise);
M22 = cov(velocity_noise);
M33 = cov(current_noise);
M = diag([M11 M22 M33]);

% Only position measurement: H = [1 0 0];  M = M11;
H = [1 0 0];

% Define the initial state and covariance matrix of the states
x0 = [x_takeoff; 0; i_takeoff];
P0 = diag([(1e-4)^2, (1e-3)^2, (0.03)^2]);

%% Calculation of A = df_dx and B = df_du and LQR for every equilibrium point (1 Electromagnet)
num_states = 3;
num_poles_cl = 3;

% Open loop and closed loop poles
poles_ol = zeros(n_eq, num_states);
poles_cl = zeros(n_eq, num_poles_cl);

% Cross-over frequency
wc_vect = zeros(n_eq, 1);

% Controllability and observability matrices
Co_rank = zeros(n_eq, 1);
Ob_rank = zeros(n_eq, 1);

% Initialize the cells on which we store the matrices and the gain matrix K
A_cell = cell(n_eq, 1);
B_cell = cell(n_eq, 1);
K_cell = cell(n_eq, 1);

% Define the components of the gain matrix associated to the equilibrium
K_mat = zeros(n_eq, 3); 

% Define weighting matrices 

% Associated to the states (x1: pos [m], x2: vel [m/s], x3: curr [A])
Q = diag([1/(x1_max^2), 1/(0.09^2), 1/(2.37^2)]);

% Associated to the input
R = 1 / (u_max^2);

for i = 1:n_eq
    a21 = (i1(i)^2 * (4*p(1)*x1(i)^3 + 3*p(2)*x1(i)^2 + 2*p(3)*x1(i) + p(4))) / (-2 * m);
    a23 = (i1(i) * (p(1)*x1(i)^4 + p(2)*x1(i)^3 + p(3)*x1(i)^2 + p(4)*x1(i) + p(5))) / (-m);
    a33 = (-R_circuit) / (q(1)*x1(i)^5 + q(2)*x1(i)^4 + q(3)*x1(i)^3 + q(4)*x1(i)^2 + q(5)*x1(i) + q(6));
    b31 = (ki * R_circuit) / (q(1)*x1(i)^5 + q(2)*x1(i)^4 + q(3)*x1(i)^3 + q(4)*x1(i)^2 + q(5)*x1(i) + q(6));

    A = [0   1   0;
         a21 0   a23;
         0   0   a33];
    B = [0; 0; b31];
    C = [1 0 0];
    D = 0;

    % Sistema locale linearizzato e funzione di trasferimento
    sys_k = ss(A, B, C, D);
    G_k{i} = tf(sys_k);

    % Open-loop poles
    poles_ol(i, :) = pole(G_k{i});

    % Controllability
    Co = ctrb(A, B); 
    Co_rank(i) = rank(Co);

    % Observability
    Ob = obsv(A, C); 
    Ob_rank(i) = rank(Ob);

    % Store matrices in cell arrays
    A_cell{i} = A;
    A_tens(:, :, i) = A;
    B_cell{i} = B;
    B_tens(:, :, i) = B;

    K = lqr(A, B, Q, R);

    K_cell{i} = K;
    K_mat(i, :) = K;

    % Matrice del sistema in anello chiuso: A_cl = A - B*K
    A_cl = A - B * K;

    % Calcolo degli autovalori (i poli del sistema)
    poles_cl(i, :) = eig(A_cl);

    % Define the value L(s) = - K * inv(sI-A) * B
    [mag, phase, w] = bode(ss(A, B, K, 0)); 
    mag = squeeze(mag);

    % Find the frequency for which mag = 1 (0 dB)
    [~, idx_wc] = min(abs(mag - 1));
    wc_vect(i) = w(idx_wc);
end

% Determine which equilibrium point is stable (1) or unstable (0)
stable_eq_ol = all(real(poles_ol) < 0, 2);
stable_eq_cl = all(real(poles_cl) < 0, 2);

% Determine which equilibrium point is controllable (1) or not (0)
contr_eq = Co_rank == num_states;

% Determine which equilibrium point is observable (1) or not (0)
observ_eq = Ob_rank == num_states;

% Polynomial fitting of the Crossover Frequency
degree = 1;
s = polyfit(x1, wc_vect, degree);
wc_fit = polyval(s, x1);
wc_mean = mean(wc_vect);

%% LUENBERGER OBSERVER
% Observer poles
obs_poles = [-40 -50 -60]; % [rad/s]

% Linearization around take-off position
[~, k_obs] = min(abs(x1 - x_takeoff));
Ad_obs = eye(3) + Ts*A_cell{k_obs}; % Euler discretization
C_obs  = [1 0 0];

% Pole placement
L_obs = place(Ad_obs.', C_obs.', exp(obs_poles*Ts)).';

% Check: convergence of the error in all points (|z| < 1)
rho_obs = zeros(n_eq, 1);
for k = 1:n_eq
    rho_obs(k) = max(abs(eig(eye(3) + Ts*A_cell{k} - L_obs*C_obs)));
end
fprintf('\n[Luenberger] L_obs = [%.4f; %.4f; %.4f]\n', L_obs);
fprintf('[Luenberger] max |z| errore di stima su %d punti = %.4f (stabile se < 1)\n', n_eq, max(rho_obs));

%% Plots
% Plot of the equilibrium points against the whole free space
matrice_grafico = ones(length(x_vect), 3);
matrice_grafico(:, 2) = matrice_grafico(:, 2)*1.2;
matrice_grafico(:, 3) = matrice_grafico(:, 3)*0.8;

figure;
plot(x_vect, matrice_grafico(:, 1), 'k.', 'MarkerSize', 8);
hold on;
plot(x_vect, matrice_grafico(:, 2), 'k.', 'MarkerSize', 8);
hold on;
plot(x_vect, matrice_grafico(:, 3), 'k.', 'MarkerSize', 8);
hold on;
plot(x1, ones(length(x1), 1), 'ko', 'MarkerEdgeColor', 'black', 'MarkerSize', 8);
hold on;
plot(x1(contr_eq == 1), ones(length(x1(contr_eq == 1)), 1)*1.2, "square", 'MarkerFaceColor', [0 0 0.7], 'MarkerEdgeColor', [0 0 0.7], 'MarkerSize', 8);
hold on;
plot(x1(contr_eq == 1), ones(length(x1(contr_eq == 1)), 1)*0.8, "square", 'MarkerFaceColor', [0 0.7 0], 'MarkerEdgeColor', [0 0.7 0], 'MarkerSize', 8);
hold on;
plot(x1(stable_eq_ol == 0), ones(length(x1(stable_eq_ol == 0)), 1), 'rx', 'MarkerEdgeColor', 'red', 'MarkerSize', 8);

title(['Equilibrium points in the space interval [0, ', num2str(xd), '] m']);
xlabel('$x$ [m]');
xticks(0:2*dx:xd);
yticks([]);
ylim([0 2]);
grid on;
legend('Space discretization', '', '', 'Equilibrium points', 'Controllable points', 'Observable points', 'Unstable points', Location='best');

% Plot if u_exp is overlapped by u_analytical
figure;
plot(x1, u1, 'ro', 'MarkerFaceColor', 'red');
hold on;
plot(x_exp, u_exp, 'bo', 'MarkerFaceColor', 'blue');
title('Control action for equilibrium');
xlabel('$x$ [m]');
ylabel('$u$ [-]');
xlim tight;
ylim padded;
legend('Analytical', 'Experimental', Location='best');
grid on;

% Plot of the open-loop poles
figure;
hold on;

cmap = turbo(n_eq);

for i = 1:n_eq
    re = real(poles_ol(i, :));
    im = imag(poles_ol(i, :));

    plot(re, im, 'x', 'Color', cmap(i, :), 'MarkerSize', 8, 'LineWidth', 2);
end
hold on;
xline(0, 'k--', 'LineWidth', 1.5);

title('Open-loop poles');
xlabel('$\sigma$ [rad/s]');
ylabel('$j\omega$ [rad/s]');

colormap(cmap);
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = 'Equilibrium position $x_{eq}$ [m]';

caxis([min(x1), max(x1)]);
grid on;

% Plot of the LQR Gains along the levitation range
figure;
subplot(3,1,1);
plot(x1, K_mat(:, 1), 'o', 'Color',  [0.7 0 0], 'MarkerFaceColor', [0.7 0 0]);
title('LQR Gain $K_1$ (Position State)');
ylabel('$K_1$');
xlim tight;
ylim padded;
grid on;

subplot(3,1,2);
plot(x1, K_mat(:, 2), 'o', 'Color',  [0 0.7 0], 'MarkerFaceColor', [0 0.7 0]);
title('LQR Gain $K_2$ (Velocity State)');
ylabel('$K_2$');
xlim tight;
ylim padded;
grid on;

subplot(3,1,3);
plot(x1, K_mat(:, 3), 'o', 'Color', [0 0 0.7], 'MarkerFaceColor', [0 0 0.7]);
title('LQR Gain $K_3$ (Current State)');
xlabel('$x$ [m]');
ylabel('$K_3$');
xlim tight;
ylim padded;
grid on;

% Plot the closed-loop poles
figure;
hold on;
cmap = turbo(n_eq);

for i = 1:n_eq
    re = real(poles_cl(i, :));
    im = imag(poles_cl(i, :));

    plot(re, im, 'x', 'Color', cmap(i, :), 'MarkerSize', 8, 'LineWidth', 2);
end
hold on;
xline(0, 'k--', 'LineWidth', 1.5);

title('Closed-loop poles');
xlabel('$\sigma$ [rad/s]');
ylabel('$j\omega$ [rad/s]');

colormap(cmap);
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = 'Equilibrium position $x_{eq}$ [m]';

caxis([min(x1), max(x1)]);
grid on;

% Plot delle Crossover Frequencies con il Fitting
figure;
plot(x1, wc_vect, 'bo', 'MarkerFaceColor', 'b');
hold on;
plot(x1, wc_fit, 'r-');
hold on;
yline(wc_mean, 'k--', 'LineWidth', 2);
title('Cross-over frequency of the system');
xlabel('$x$ [m]');
ylabel('$\omega_c$ [rad/s]');
xticks(x1);
xlim tight;
ylim padded;
legend('$\omega_c$', 'Polynomial fitting', 'Mean value', 'Location', 'best');
grid on;

