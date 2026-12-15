close all;
clear all;
clc;

%% 1. Load dataset
data = load("Noise_measurements\sensor_noise3.mat");

time = data.ans(1, :);
pos  = data.ans(2, :);
N    = length(pos);

%% 2. Statistical parameters
MAX  = max(pos);
MIN  = min(pos);
MEAN = mean(pos);
STD  = std(pos);
RMS  = sqrt(mean(pos.^2));
PP   = MAX - MIN;

fprintf('Sensor Noise Statistical Analysis (N = %d)\n', N);
fprintf('Min       : %.6f m\n', MIN);
fprintf('Max       : %.6f m\n', MAX);
fprintf('Peak-to-Pk: %.6f m\n', PP);
fprintf('Mean      : %.6f m\n', MEAN);
fprintf('Std (N-1) : %.6f m\n', STD);
fprintf('RMS       : %.6f m\n', RMS);

%% 3. Time-domain plot
figure('Name', 'Sensor Noise Analysis - Time Domain', 'Color', 'w');
plot(time, pos, 'LineWidth', 1.1, 'Color', [0 0.4470 0.7410]); hold on;
yline(MIN,  'g--', 'LineWidth', 1.2);
yline(MAX,  'm--', 'LineWidth', 1.2);
yline(MEAN, 'k-',  'LineWidth', 1.2);
yline(RMS,  'y-',  'LineWidth', 1.5);

xlabel('Time $t$ (s)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Position $p$ (m)', 'Interpreter', 'latex', 'FontSize', 12);
title('Position Sensor Noise in Time Domain', 'Interpreter', 'latex', 'FontSize', 14);

legend('Position signal', ...
    sprintf('Min: %.4f m', MIN), ...
    sprintf('Max: %.4f m', MAX), ...
    sprintf('Mean: %.4f m', MEAN), ...
    sprintf('RMS: %.4f m', RMS), ...
    'Interpreter', 'latex', 'Location', 'best');
grid on;
hold off;

%% 4. Frequency-domain analysis (FFT + Welch PSD)
Ts = mean(diff(time));
Fs = 1 / Ts;
fprintf('Estimated Ts = %.6e s -> Fs = %.2f Hz\n', Ts, Fs);

% Detrend the signal
pos_ac = pos - MEAN;

% Single-sided amplitude spectrum via FFT
nfft = 2^nextpow2(N);
Y    = fft(pos_ac, nfft);
P2   = abs(Y) / nfft;
P1   = P2(1:nfft/2 + 1);
P1(2:end-1) = 2 * P1(2:end-1);
f_fft = Fs * (0:(nfft/2)) / nfft;

figure('Name', 'Sensor Noise Analysis - Frequency Domain', 'Color', 'w');
subplot(2,1,1);
plot(f_fft, P1, 'LineWidth', 1.1, 'Color', 'b');
xlim([0, min(100, Fs/2)]);
xlabel('Frequency $f$ (Hz)', 'Interpreter', 'latex', 'FontSize', 11);
ylabel('Amplitude $|P(f)|$ (m)', 'Interpreter', 'latex', 'FontSize', 11);
title('Amplitude Spectrum (FFT)', 'Interpreter', 'latex', 'FontSize', 13);
grid on;

% Welch PSD
subplot(2,1,2);
win = hann(min(1024, floor(N/4)));
[pxx, f_psd] = pwelch(pos_ac, win, [], [], Fs);
plot(f_psd, 10*log10(pxx), 'LineWidth', 1.1, 'Color', [0.8500 0.3250 0.0980]);
xlim([0, min(100, Fs/2)]);
xlabel('Frequency $f$ (Hz)', 'Interpreter', 'latex', 'FontSize', 11);
ylabel('PSD (dB $\mathrm{m}^2/\mathrm{Hz}$)', 'Interpreter', 'latex', 'FontSize', 11);
title('Power Spectral Density', 'Interpreter', 'latex', 'FontSize', 13);
grid on;

dt = diff(time);
Ts = mean(dt);
Fs = 1 / Ts;

fprintf('Fs stimata : %.2f Hz (Nyquist Fs/2 = %.2f Hz)\n', Fs, Fs/2);
fprintf('Min dt     : %.6e s | Max dt: %.6e s\n', min(dt), max(dt));
fprintf('Durata tot : %.3f s | Campioni N: %d\n', time(end) - time(1), length(time));

%% 5. Gaussianity check
mu_ac    = mean(pos_ac);
sigma_ac = std(pos_ac);

try
    sk = skewness(pos_ac);
    ku = kurtosis(pos_ac);
    fprintf('Skewness : %.3f (ideal Gaussian = 0.000)\n', sk);
    fprintf('Kurtosis : %.3f (ideal Gaussian = 3.000)\n', ku);
catch
    warning('skewness/kurtosis require the Statistics and Machine Learning Toolbox.');
end
fprintf('Mean AC  : %.3e m | Std AC: %.3e m\n', mu_ac, sigma_ac);

figure('Name', 'Sensor Noise Analysis - Gaussianity Check', 'Color', 'w');

% 1. Histogram normalized to PDF + theoretical Gaussian curve
subplot(1, 2, 1);
histogram(pos_ac, 'Normalization', 'pdf', ...
    'FaceColor', [0.2 0.45 0.75], 'EdgeColor', 'none');
hold on;
x_grid    = linspace(min(pos_ac), max(pos_ac), 300);
pdf_gauss = (1 / (sigma_ac * sqrt(2*pi))) * exp(-0.5 * ((x_grid - mu_ac) / sigma_ac).^2);
plot(x_grid, pdf_gauss, 'r-', 'LineWidth', 1.8);
grid on;
xlabel('Zero-mean noise $e$ (m)', 'Interpreter', 'latex', 'FontSize', 11);
ylabel('Probability density', 'Interpreter', 'latex', 'FontSize', 11);
title('Histogram vs. Gaussian PDF', 'Interpreter', 'latex', 'FontSize', 13);
legend('Empirical noise', 'Gaussian fit', 'Interpreter', 'latex', 'Location', 'best');

