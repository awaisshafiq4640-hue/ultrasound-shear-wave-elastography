
%% Experiment 3: RF-to-IQ Demodulation

clear; clc; close all;

% Load Experiment 1 data
load('results/01_RF_Data.mat');

%% Complex demodulation

% Mix RF signal with complex reference oscillator
mixed = 2*rf .* exp(-1j*2*pi*fc*t);

% Frequency axis
N = length(mixed);
f = (-floor(N/2):ceil(N/2)-1)*(fs/N);

% Transform mixed signal to frequency domain
mixed_fft = fftshift(fft(mixed));

%% Low-pass filtering

% Low-pass cutoff frequency (Hz)
cutoff = 1.5e6;

% Ideal low-pass filter
H = double(abs(f) <= cutoff);

% Apply filter
IQ_fft = mixed_fft .* H;

% Return to time domain
IQ = ifft(ifftshift(IQ_fft));

%% Extract amplitude and phase

% In-phase and quadrature components
I = real(IQ);
Q = imag(IQ);

% Recovered envelope
envelope_est = abs(IQ);

% Recovered phase
phase_est = angle(IQ);

%% Quantitative validation

% Region containing the main echo
roi = envelope >= 0.05*max(envelope);

% Envelope recovery RMSE
rmse_env = sqrt(mean( ...
    (envelope_est(roi)-envelope(roi)).^2));

% Estimate reflector depth from recovered envelope
[~, idx] = max(envelope_est);

t_est = t(idx);
d_est = c*t_est/2;

% Absolute depth error in mm
depth_error = abs(d_est-d)*1e3;

% Display results
fprintf('--- Experiment 3: IQ Demodulation ---\n');
fprintf('True depth: %.4f mm\n', d*1e3);
fprintf('Estimated depth: %.4f mm\n', d_est*1e3);
fprintf('Depth error: %.4f mm\n', depth_error);
fprintf('Envelope RMSE: %.6f\n', rmse_env);

%% Visualization

fig3 = figure('Color','w');

subplot(2,2,1);
plot(t*1e6, rf, 'b', 'LineWidth', 1.2);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Original RF Signal');
xlim((t0+[-3 3]*1e-6)*1e6);
grid on;

subplot(2,2,2);
plot(t*1e6, I, 'b', 'LineWidth', 1.5);
hold on;
plot(t*1e6, Q, 'r', 'LineWidth', 1.5);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Recovered I and Q Components');
legend('I','Q');
xlim((t0+[-3 3]*1e-6)*1e6);
grid on;

subplot(2,2,3);
plot(t*1e6, envelope, 'k--', 'LineWidth', 2);
hold on;
plot(t*1e6, envelope_est, 'b', 'LineWidth', 1.3);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Envelope Recovery');
legend('Ground truth','Recovered');
xlim((t0+[-3 3]*1e-6)*1e6);
grid on;

subplot(2,2,4);
plot(depth*1e3, envelope_est, ...
    'b', 'LineWidth', 1.5);
hold on;
xline(d*1e3, 'r--', 'True depth');
xlabel('Depth (mm)');
ylabel('Amplitude');
title('Echo Localization Using IQ Data');
xlim([25 35]);
grid on;

%% Save Experiment 3 Results

exportgraphics(fig3, 'results/03_IQ_Demodulation.png', ...
    'Resolution', 300);

savefig(fig3, 'results/03_IQ_Demodulation.fig');

save('results/03_IQ_Data.mat', ...
    't', 'IQ', 'I', 'Q', ...
    'envelope_est', 'phase_est', ...
    'rmse_env', 'd_est', 'depth_error', ...
    'fc', 'fs', 'c');

fprintf('\nExperiment 3 completed successfully.\n');
