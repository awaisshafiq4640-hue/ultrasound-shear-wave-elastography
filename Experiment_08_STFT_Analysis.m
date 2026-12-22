
%% Experiment 8: STFT-Based Tissue Motion Analysis

clear; clc; close all;

rng(42);

%% Acquisition parameters

fps = 4000;
dt = 1/fps;

t = 0:dt:0.24;

% Spatial positions (m)
x = (0:1:20)*1e-3;

Nx = length(x);

%% Synthetic tissue displacement parameters

f_global = 2;        % Global motion frequency (Hz)
f_local = 80;        % Local event frequency (Hz)

A_global = 0.7e-6;   % Global amplitude (m)
A_local = 5e-6;      % Local amplitude (m)

sigma_t = 15e-3;    % Temporal envelope width (s)
noise_std = 0.4e-6; % Noise amplitude (m)

v_event = 0.5;      % Simulated propagation speed (m/s)

% True mechanical event centre at each position
t_true = 80e-3 + x/v_event;

U = zeros(Nx,length(t));

%% Generate synthetic displacement signals

for m = 1:Nx

    % Low-frequency global motion
    global_motion = A_global*sin(2*pi*f_global*t);

    % Time-localized mechanical event
    local_envelope = exp( ...
        -(t-t_true(m)).^2/(2*sigma_t^2));

    local_motion = A_local*local_envelope .* ...
        cos(2*pi*f_local*(t-t_true(m)));

    % Add random measurement noise
    noise = noise_std*randn(size(t));

    U(m,:) = global_motion + local_motion + noise;

end

%% STFT parameters

window_duration = 40e-3;

Nw = round(window_duration*fps);

hop = round(1e-3*fps);

Nfft = 1024;

% Hann window without additional toolboxes
w = 0.5 - 0.5*cos(2*pi*(0:Nw-1)/(Nw-1));

% Sliding-window starting positions
starts = 1:hop:(length(t)-Nw+1);

% Window-centre times
t_stft = (starts-1+(Nw-1)/2)/fps;

% Positive-frequency axis
f = (0:Nfft/2)*fps/Nfft;

% Frequency band associated with local motion
band = f >= 45 & f <= 120;

%% STFT analysis

t_est = zeros(1,Nx);

band_power = zeros(Nx,length(starts));

% Select middle position for spectrogram
selected = ceil(Nx/2);

for m = 1:Nx

    S = zeros(length(f),length(starts));

    for k = 1:length(starts)

        indices = starts(k):starts(k)+Nw-1;

        segment = U(m,indices);

        % Apply Hann window
        segment = segment .* w;

        % FFT of windowed segment
        spectrum = fft(segment,Nfft);

        % Positive-frequency power spectrum
        S(:,k) = abs(spectrum(1:Nfft/2+1)).^2;

    end

    % Measure spectral energy in the selected band
    band_power(m,:) = sum(S(band,:),1);

    % Estimate mechanical event centre
    [~,idx] = max(band_power(m,:));

    t_est(m) = t_stft(idx);

    % Save spectrogram for selected position
    if m == selected
        S_selected = S;
    end

end

%% Quantitative validation

error_ms = (t_est-t_true)*1000;

rmse_time = sqrt(mean(error_ms.^2));

mae_time = mean(abs(error_ms));

% Estimate event propagation speed
p = polyfit(t_est,x,1);

v_est = p(1);

v_error = abs(v_est-v_event)/v_event*100;

%% Display results

fprintf('--- Experiment 8: STFT Analysis ---\n');

fprintf('Timing RMSE: %.4f ms\n',rmse_time);

fprintf('Timing MAE: %.4f ms\n',mae_time);

fprintf('True event velocity: %.4f m/s\n',v_event);

fprintf('Estimated velocity: %.4f m/s\n',v_est);

fprintf('Relative velocity error: %.4f %%\n',v_error);

%% Visualization

fig8 = figure('Color','w');

% Synthetic tissue displacement signal
subplot(2,2,1);

plot(t*1000,U(selected,:)*1e6,'b', ...
    'LineWidth',1.2);

hold on;

xline(t_true(selected)*1000,'k--','True time');
xline(t_est(selected)*1000,'r--','Estimated time');

xlabel('Time (ms)');
ylabel('Displacement (\mum)');
title('Synthetic Tissue Displacement');
grid on;

% STFT spectrogram
subplot(2,2,2);

S_norm = S_selected/max(S_selected(:));

S_dB = 10*log10(S_norm+eps);

imagesc(t_stft*1000,f,S_dB);

axis xy;
ylim([0 200]);
caxis([-45 0]);
colorbar;

hold on;
yline(f_local,'w--');

xlabel('Time (ms)');
ylabel('Frequency (Hz)');
title('STFT Spectrogram');

% Spatiotemporal map of band power
subplot(2,2,3);

P_norm = band_power/max(band_power(:));

imagesc(t_stft*1000,x*1000,P_norm);

axis xy;
colorbar;

hold on;

plot(t_true*1000,x*1000,'w--', ...
    'LineWidth',1.5);

plot(t_est*1000,x*1000,'r.', ...
    'MarkerSize',12);

xlabel('Time (ms)');
ylabel('Position (mm)');
title('Mechanical Event Propagation');

% True versus estimated event times
subplot(2,2,4);

plot(x*1000,t_true*1000,'k--', ...
    'LineWidth',1.5);

hold on;

plot(x*1000,t_est*1000,'bo', ...
    'LineWidth',1.5);

xlabel('Position (mm)');
ylabel('Event time (ms)');
title('Ground Truth versus Estimated');
legend('Ground truth','STFT estimate', ...
    'Location','best');
grid on;

%% Save results

outdir = fullfile(pwd,'results');

if ~isfolder(outdir)
    mkdir(outdir);
end

exportgraphics(fig8, ...
    fullfile(outdir,'08_STFT_Analysis.png'), ...
    'Resolution',300);

savefig(fig8, ...
    fullfile(outdir,'08_STFT_Analysis.fig'));

save(fullfile(outdir,'08_STFT_Data.mat'), ...
    'x','t','U','f','t_stft', ...
    'S_selected','band_power', ...
    't_true','t_est','error_ms', ...
    'rmse_time','mae_time','v_event', ...
    'v_est','v_error');

fprintf('\nExperiment 8 completed successfully.\n');
