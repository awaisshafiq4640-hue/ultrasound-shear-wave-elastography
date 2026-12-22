
%% Experiment 4: IQ-Based Tissue Displacement Estimation

clear; clc; close all;

% Load Experiment 1 data
load('results/01_RF_Data.mat');

% Load reference IQ signal from Experiment 3
% Generate reference IQ signal directly from RF data

N = length(rf);

f = (-floor(N/2):ceil(N/2)-1)*(fs/N);

cutoff = 1.5e6;
H = double(abs(f) <= cutoff);

% Complex demodulation
mixed_ref = 2*rf .* exp(-1j*2*pi*fc*t);

% Frequency-domain low-pass filtering
mixed_ref_fft = fftshift(fft(mixed_ref));

% Reference IQ signal
IQ_ref = ifft(ifftshift(mixed_ref_fft .* H));

%% Simulation parameters

% Known tissue displacements (m)
displacement_true = (-100:10:100)*1e-6;

% Allocate arrays
displacement_est = zeros(size(displacement_true));
phase_shift = zeros(size(displacement_true));

% Low-pass filter parameters
N = length(t);
f = (-floor(N/2):ceil(N/2)-1)*(fs/N);

cutoff = 1.5e6;
H = double(abs(f) <= cutoff);

% Select main echo region
roi = abs(IQ_ref) >= 0.1*max(abs(IQ_ref));

%% Simulate and estimate tissue displacement

for k = 1:length(displacement_true)

    % New reflector position
    d_new = d + displacement_true(k);

    % New round-trip time
    t_new = 2*d_new/c;

    % Generate displaced RF echo
    envelope_new = exp(-(t-t_new).^2/(2*sigma^2));

    rf_new = envelope_new .* ...
        cos(2*pi*fc*(t-t_new));

    % Complex demodulation
    mixed_new = 2*rf_new .* ...
        exp(-1j*2*pi*fc*t);

    % Low-pass filtering
    mixed_fft = fftshift(fft(mixed_new));
    IQ_new = ifft(ifftshift(mixed_fft .* H));

    % Estimate phase difference using complex correlation
    phase_shift(k) = angle(sum( ...
        conj(IQ_ref(roi)) .* IQ_new(roi)));

    % Convert phase difference to axial displacement
    displacement_est(k) = ...
        -c*phase_shift(k)/(4*pi*fc);

end

%% Quantitative validation

% Convert results to micrometres
true_um = displacement_true*1e6;
est_um = displacement_est*1e6;

% Estimation errors
error_um = est_um - true_um;

% Root mean square error
rmse_disp = sqrt(mean(error_um.^2));

% Mean absolute error
mae_disp = mean(abs(error_um));

% Maximum absolute error
max_error = max(abs(error_um));

% Display results
fprintf('--- Experiment 4: Displacement Estimation ---\n');
fprintf('RMSE: %.6f micrometres\n', rmse_disp);
fprintf('MAE: %.6f micrometres\n', mae_disp);
fprintf('Maximum error: %.6f micrometres\n', max_error);

% Unambiguous displacement limit
lambda = c/fc;
limit_um = lambda/4*1e6;

fprintf('Unambiguous range: +/- %.2f micrometres\n', ...
    limit_um);

%% Visualization

fig4 = figure('Color','w');

subplot(2,2,1);
plot(true_um, phase_shift, 'bo-', ...
    'LineWidth', 1.5);
xlabel('True displacement (\mum)');
ylabel('Phase difference (rad)');
title('Phase-Displacement Relationship');
grid on;

subplot(2,2,2);
plot(true_um, true_um, 'k--', 'LineWidth', 1.5);
hold on;
plot(true_um, est_um, 'bo', 'LineWidth', 1.5);
xlabel('True displacement (\mum)');
ylabel('Estimated displacement (\mum)');
title('Displacement Estimation');
legend('Ideal agreement','Estimated');
axis equal;
grid on;

subplot(2,2,3);
plot(true_um, error_um, 'ro-', ...
    'LineWidth', 1.5);
xlabel('True displacement (\mum)');
ylabel('Estimation error (\mum)');
title('Displacement Estimation Error');
yline(0, 'k--');
grid on;

subplot(2,2,4);
bar([true_um(:), est_um(:)]);
xlabel('Displacement case');
ylabel('Displacement (\mum)');
title('Ground Truth versus Estimated');
legend('Ground truth','Estimated','Location','best');
grid on;

%% Save Experiment 4 Results

exportgraphics(fig4, ...
    'results/04_Displacement_Estimation.png', ...
    'Resolution', 300);

savefig(fig4, ...
    'results/04_Displacement_Estimation.fig');

save('results/04_Displacement_Data.mat', ...
    'displacement_true', 'displacement_est', ...
    'phase_shift', 'error_um', 'rmse_disp', ...
    'mae_disp', 'max_error', 'limit_um');

fprintf('\nExperiment 4 completed successfully.\n');
