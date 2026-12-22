
%% Experiment 1: Ultrasound RF Signal Simulation
clear; clc; close all;

% Physical and acquisition parameters
fc = 2.75e6;        % Central frequency (Hz)
fs = 40e6;          % RF sampling frequency (Hz)
c = 1540;           % Sound velocity (m/s)
d = 30e-3;          % Reflector depth (m)
A0 = 1;             % Echo amplitude
sigma = 0.45e-6;    % Gaussian pulse width (s)

% Time vector
T = 80e-6;
t = 0:1/fs:T;

% Round-trip propagation time
t0 = 2*d/c;

% Gaussian envelope
envelope = A0 * exp(-(t-t0).^2/(2*sigma^2));

% Ultrasound RF signal
rf = envelope .* cos(2*pi*fc*(t-t0));

% Convert time to imaging depth
depth = c*t/2;

% Display results
fprintf('Echo arrival time: %.2f microseconds\n', t0*1e6);
fprintf('Reflector depth: %.2f mm\n', d*1e3);

% Plot RF signal and envelope
figure('Color','w');

subplot(2,1,1);
plot(t*1e6, rf, 'b', 'LineWidth', 1.2);
hold on;
plot(t*1e6, envelope, 'r--', 'LineWidth', 1.5);
plot(t*1e6, -envelope, 'r--', 'LineWidth', 1.5);
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Simulated Ultrasound RF Echo');
legend('RF signal','Gaussian envelope');
xlim((t0 + [-3 3]*1e-6)*1e6);
grid on;

subplot(2,1,2);
plot(depth*1e3, rf, 'b', 'LineWidth', 1.2);
xlabel('Depth (mm)');
ylabel('Amplitude');
title('RF Signal in the Depth Domain');
xlim([25 35]);
xlim([25 35]);
grid on;

%% Save Experiment 1 Results

if ~exist('results', 'dir')
    mkdir('results');
end

exportgraphics(gcf, 'results/01_RF_Signal.png', ...
    'Resolution', 300);

savefig(gcf, 'results/01_RF_Signal.fig');

save('results/01_RF_Data.mat', ...
    't', 'rf', 'envelope', 'depth', ...
    'fc', 'fs', 'c', 'd', 't0', 'sigma');
%The simulated RF signal exhibits a Gaussian-modulated oscillatory waveform centred at approximately 38.96 μs. Conversion from propagation time to depth accurately positions the echo at the predefined reflector depth of 30 mm, demonstrating consistency with the pulse-echo propagation model under ideal conditions.