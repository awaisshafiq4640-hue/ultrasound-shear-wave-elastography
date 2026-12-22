
%% Experiment 7: Monte Carlo Noise Sensitivity Analysis

clear; clc; close all;

% Reproducible random numbers
rng(42);

%% Physical parameters

rho = 1000;

mu_true = [1.7e3, 7.9e3];

cs_true = sqrt(mu_true/rho);

fps = 5000;
dt = 1/fps;

time = (0:29)*dt;

dx = 0.1e-3;
x = 0:dx:24e-3;

[X,T] = meshgrid(x,time);

A = 20e-6;
sigma_x = 0.65e-3;
x0 = 2e-3;

%% Generate ideal displacement maps

U = zeros(length(time),length(x),2);

for m = 1:2

    U(:,:,m) = A*exp( ...
        -(X-x0-cs_true(m)*T).^2/(2*sigma_x^2));

end

%% Monte Carlo parameters

noise_um = [0 1 2 4 6 8];

noise_levels = noise_um*1e-6;

N_trials = 200;

N_noise = length(noise_levels);

% Dimensions:
% Noise level, trial, tissue model, method
mu_trials = zeros(N_noise,N_trials,2,2);

%% Gaussian spatial filter

filter_sigma = 0.25e-3;

radius = ceil(3*filter_sigma/dx);

kernel_x = (-radius:radius)*dx;

g = exp(-kernel_x.^2/(2*filter_sigma^2));

% Normalize Gaussian kernel
g = g/sum(g);

%% Monte Carlo simulation

for m = 1:2

    for n = 1:N_noise

        for trial = 1:N_trials

            % Add Gaussian measurement noise
            U_noisy = U(:,:,m) + ...
                noise_levels(n)*randn(size(U(:,:,m)));

            % Method 1: Direct peak detection
            [~,idx_raw] = max(U_noisy,[],2);

            x_raw = reshape(x(idx_raw),1,[]);

            p_raw = polyfit(time,x_raw,1);

            v_raw = p_raw(1);

            mu_trials(n,trial,m,1) = rho*v_raw^2;

            % Method 2: Gaussian spatial filtering
            U_filtered = conv2(U_noisy,g,'same');

            [~,idx_filtered] = ...
                max(U_filtered,[],2);

            x_filtered = ...
                reshape(x(idx_filtered),1,[]);

            p_filtered = polyfit(time,x_filtered,1);

            v_filtered = p_filtered(1);

            mu_trials(n,trial,m,2) = rho*v_filtered^2;

        end

    end

end

%% Calculate stiffness RMSE and bias

rmse_mu = zeros(N_noise,2,2);
bias_mu = zeros(N_noise,2,2);

for n = 1:N_noise

    for m = 1:2

        for method = 1:2

            estimates = squeeze( ...
                mu_trials(n,:,m,method))/1000;

            errors = estimates - mu_true(m)/1000;

            rmse_mu(n,m,method) = ...
                sqrt(mean(errors.^2));

            bias_mu(n,m,method) = mean(errors);

        end

    end

end

%% Example noisy and filtered displacement maps

example_noise = 4e-6;

U_example = U(:,:,2) + ...
    example_noise*randn(size(U(:,:,2)));

U_example_filtered = conv2(U_example,g,'same');

%% Visualization

fig7 = figure('Color','w');

subplot(2,2,1);

imagesc(x*1e3,time*1e3,U_example*1e6);

axis xy;
colorbar;
caxis([-10 30]);

xlabel('Lateral position (mm)');
ylabel('Time (ms)');
title('Noisy Map: HCM-Like Tissue');

subplot(2,2,2);

imagesc(x*1e3,time*1e3,U_example_filtered*1e6);

axis xy;
colorbar;
caxis([-10 30]);

xlabel('Lateral position (mm)');
ylabel('Time (ms)');
title('Gaussian-Filtered Map');

subplot(2,2,3);

plot(noise_um,rmse_mu(:,1,1),'ro-', ...
    'LineWidth',1.8);
hold on;

plot(noise_um,rmse_mu(:,1,2),'bs-', ...
    'LineWidth',1.8);

xlabel('Noise standard deviation (\mum)');
ylabel('Stiffness RMSE (kPa)');
title('Healthy-Like Tissue');
legend('Direct detection','Gaussian filtering', ...
    'Location','best');
grid on;

subplot(2,2,4);

plot(noise_um,rmse_mu(:,2,1),'ro-', ...
    'LineWidth',1.8);
hold on;

plot(noise_um,rmse_mu(:,2,2),'bs-', ...
    'LineWidth',1.8);

xlabel('Noise standard deviation (\mum)');
ylabel('Stiffness RMSE (kPa)');
title('HCM-Like Tissue');
legend('Direct detection','Gaussian filtering', ...
    'Location','best');
grid on;

%% Numerical results table

fprintf('--- Experiment 7: Monte Carlo Analysis ---\n');

fprintf('\nHealthy-like tissue:\n');

disp(table(noise_um(:), ...
    rmse_mu(:,1,1),rmse_mu(:,1,2), ...
    'VariableNames',{'Noise_um', ...
    'Raw_RMSE_kPa','Filtered_RMSE_kPa'}));

fprintf('\nHCM-like tissue:\n');

disp(table(noise_um(:), ...
    rmse_mu(:,2,1),rmse_mu(:,2,2), ...
    'VariableNames',{'Noise_um', ...
    'Raw_RMSE_kPa','Filtered_RMSE_kPa'}));

%% Save results

outdir = fullfile(pwd,'results');

if ~isfolder(outdir)
    mkdir(outdir);
end

exportgraphics(fig7, ...
    fullfile(outdir,'07_Monte_Carlo_Noise.png'), ...
    'Resolution',300);

savefig(fig7, ...
    fullfile(outdir,'07_Monte_Carlo_Noise.fig'));

save(fullfile(outdir,'07_Monte_Carlo_Data.mat'), ...
    'noise_um','noise_levels','N_trials', ...
    'mu_trials','rmse_mu','bias_mu', ...
    'mu_true','cs_true','filter_sigma');

fprintf('\nExperiment 7 completed successfully.\n');
