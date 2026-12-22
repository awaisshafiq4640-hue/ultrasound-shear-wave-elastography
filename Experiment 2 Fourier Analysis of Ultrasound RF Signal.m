
%% Experiment 2: Fourier Analysis of Ultrasound RF Signal

clear; clc; close all;

% Load previously saved Experiment 1 data
load('results/01_RF_Data.mat');

% Number of signal samples
N = length(rf);

% Zero-padding for finer frequency grid
Nfft = 2^nextpow2(8*N);

% Compute centred FFT
RF_fft = fftshift(fft(rf, Nfft));

% Frequency axis (Hz)
f = (-Nfft/2:Nfft/2-1)*(fs/Nfft);

% Normalized amplitude spectrum
RF_mag = abs(RF_fft);
RF_mag = RF_mag/max(RF_mag);

% Extract positive frequencies
positive = f >= 0;
f_pos = f(positive);
mag_pos = RF_mag(positive);

% Estimate dominant frequency
[~, idx] = max(mag_pos);
fc_est = f_pos(idx);

% Calculate relative error
error_fc = abs(fc_est-fc)/fc*100;

% Display numerical results
fprintf('--- Experiment 2: Fourier Analysis ---\n');
fprintf('True frequency: %.4f MHz\n', fc/1e6);
fprintf('Estimated frequency: %.4f MHz\n', fc_est/1e6);
fprintf('Relative error: %.4f %%\n', error_fc);

%% Visualization

fig2 = figure('Color','w');

subplot(2,1,1);
plot(f/1e6, RF_mag, 'b', 'LineWidth', 1.5);
xlabel('Frequency (MHz)');
ylabel('Normalized amplitude');
title('Two-Sided RF Frequency Spectrum');
xlim([-6 6]);
grid on;

subplot(2,1,2);
plot(f_pos/1e6, mag_pos, 'b', 'LineWidth', 1.5);
hold on;
xline(fc/1e6, 'r--', 'True frequency');
plot(fc_est/1e6, mag_pos(idx), 'ko', ...
    'MarkerFaceColor','k');
xlabel('Frequency (MHz)');
ylabel('Normalized amplitude');
title('Positive-Frequency RF Spectrum');
xlim([0 6]);
grid on;

%% Save Experiment 2 Results

exportgraphics(fig2, 'results/02_RF_Spectrum.png', ...
    'Resolution', 300);

savefig(fig2, 'results/02_RF_Spectrum.fig');

save('results/02_Frequency_Data.mat', ...
    'f', 'RF_mag', 'f_pos', 'mag_pos', ...
    'fc_est', 'error_fc');

fprintf('\nExperiment 2 completed successfully.\n');
