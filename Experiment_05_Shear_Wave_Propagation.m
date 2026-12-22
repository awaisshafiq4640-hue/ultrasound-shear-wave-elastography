
%% Experiment 5: Shear-Wave Propagation Simulation

clear; clc; close all;

% Create results directory if necessary
if ~exist('results','dir')
    mkdir('results');
end

%% Physical parameters

rho = 1000;           % Tissue density (kg/m^3)

mu_healthy = 1.7e3;   % Shear modulus (Pa)
mu_hcm = 7.9e3;       % Shear modulus (Pa)

% Theoretical shear-wave velocities
cs_healthy = sqrt(mu_healthy/rho);
cs_hcm = sqrt(mu_hcm/rho);

%% Spatial and temporal sampling

fps = 5000;           % Imaging frame rate
dt = 1/fps;           % Time interval (s)
Nt = 30;              % Number of frames

time = (0:Nt-1)*dt;

dx = 0.1e-3;          % Spatial sampling (m)
x = 0:dx:24e-3;       % Lateral position (m)

% Space-time coordinate grids
[X,T] = meshgrid(x,time);

%% Displacement pulse parameters

A = 20e-6;            % Maximum displacement (m)
sigma_x = 0.65e-3;    % Spatial pulse width (m)
x0 = 2e-3;            % Initial position (m)

%% Simulate shear-wave propagation

% Healthy-like tissue
U_healthy = A * exp( ...
    -(X-x0-cs_healthy*T).^2/(2*sigma_x^2));

% HCM-like tissue
U_hcm = A * exp( ...
    -(X-x0-cs_hcm*T).^2/(2*sigma_x^2));

%% Display theoretical results

fprintf('--- Experiment 5: Shear-Wave Propagation ---\n');

fprintf('Healthy-like tissue stiffness: %.2f kPa\n', ...
    mu_healthy/1000);

fprintf('Healthy-like wave speed: %.4f m/s\n', ...
    cs_healthy);

fprintf('HCM-like tissue stiffness: %.2f kPa\n', ...
    mu_hcm/1000);

fprintf('HCM-like wave speed: %.4f m/s\n', ...
    cs_hcm);

fprintf('Frame interval: %.2f ms\n', dt*1000);

%% Visualization

fig5 = figure('Color','w');

% Healthy-like tissue: space-time map
subplot(2,2,1);

imagesc(x*1e3,time*1e3,U_healthy*1e6);

axis xy;
colorbar;
caxis([0 20]);

xlabel('Lateral position (mm)');
ylabel('Time (ms)');
title('Healthy-Like Tissue');

% HCM-like tissue: space-time map
subplot(2,2,2);

imagesc(x*1e3,time*1e3,U_hcm*1e6);

axis xy;
colorbar;
caxis([0 20]);

xlabel('Lateral position (mm)');
ylabel('Time (ms)');
title('HCM-Like Tissue');

colormap(parula);

%% Plot displacement profiles

frames = [1 11 21 30];
colors = lines(length(frames));

subplot(2,2,3);
hold on;

for k = 1:length(frames)

    n = frames(k);

    plot(x*1e3,U_healthy(n,:)*1e6, ...
        'Color',colors(k,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('%.1f ms',time(n)*1e3));

end

xlabel('Lateral position (mm)');
ylabel('Displacement (\mum)');
title('Healthy-Like Wave Propagation');
legend('Location','best');
grid on;
ylim([0 22]);

subplot(2,2,4);
hold on;

for k = 1:length(frames)

    n = frames(k);

    plot(x*1e3,U_hcm(n,:)*1e6, ...
        'Color',colors(k,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('%.1f ms',time(n)*1e3));

end

xlabel('Lateral position (mm)');
ylabel('Displacement (\mum)');
title('HCM-Like Wave Propagation');
legend('Location','best');
grid on;
ylim([0 22]);

%% Save results

exportgraphics(fig5, ...
    'results/05_Shear_Wave_Propagation.png', ...
    'Resolution',300);

savefig(fig5, ...
    'results/05_Shear_Wave_Propagation.fig');

save('results/05_Shear_Wave_Data.mat', ...
    'x','time','X','T','U_healthy','U_hcm', ...
    'rho','mu_healthy','mu_hcm', ...
    'cs_healthy','cs_hcm','fps','dt','dx', ...
    'x0','A','sigma_x');

fprintf('\nExperiment 5 completed successfully.\n');
