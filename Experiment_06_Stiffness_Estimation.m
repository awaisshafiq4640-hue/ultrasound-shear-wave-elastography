
%% Experiment 6: Shear-Wave Velocity and Stiffness Estimation

clear; clc; close all;

% Load Experiment 5 results
% Create results directory if necessary
if ~exist('results','dir')
    mkdir('results');
end

% Load Experiment 5 data if available
if exist('results/05_Shear_Wave_Data.mat','file')

    load('results/05_Shear_Wave_Data.mat');

else

    % Regenerate Experiment 5 simulation
    rho = 1000;

    mu_healthy = 1.7e3;
    mu_hcm = 7.9e3;

    cs_healthy = sqrt(mu_healthy/rho);
    cs_hcm = sqrt(mu_hcm/rho);

    fps = 5000;
    dt = 1/fps;
    Nt = 30;

    time = (0:Nt-1)*dt;

    dx = 0.1e-3;
    x = 0:dx:24e-3;

    [X,T] = meshgrid(x,time);

    A = 20e-6;
    sigma_x = 0.65e-3;
    x0 = 2e-3;

    U_healthy = A*exp( ...
        -(X-x0-cs_healthy*T).^2/(2*sigma_x^2));

    U_hcm = A*exp( ...
        -(X-x0-cs_hcm*T).^2/(2*sigma_x^2));

    % Save regenerated simulation data
    if ~isfolder('results')
        mkdir('results');
    end
    save('results/05_Shear_Wave_Data.mat', ...
        'x','time','X','T','U_healthy','U_hcm', ...
        'rho','mu_healthy','mu_hcm', ...
        'cs_healthy','cs_hcm','fps','dt','dx', ...
        'x0','A','sigma_x');

    fprintf('Experiment 5 data regenerated.\n');

end

%% Detect wave peak positions

% Find maximum displacement in each time frame
[~, idx_healthy] = max(U_healthy,[],2);
[~, idx_hcm] = max(U_hcm,[],2);

% Convert peak indices into spatial positions
x_peak_healthy = reshape(x(idx_healthy),1,[]);
x_peak_hcm = reshape(x(idx_hcm),1,[]);

%% Linear regression

% Fit position versus time: x = velocity*t + intercept
p_healthy = polyfit(time,x_peak_healthy,1);
p_hcm = polyfit(time,x_peak_hcm,1);

% Estimated shear-wave velocities
v_est_healthy = p_healthy(1);
v_est_hcm = p_hcm(1);

% Fitted trajectories
x_fit_healthy = polyval(p_healthy,time);
x_fit_hcm = polyval(p_hcm,time);

%% Reconstruct shear modulus

mu_est_healthy = rho*v_est_healthy^2;
mu_est_hcm = rho*v_est_hcm^2;

%% Quantitative validation

% Relative velocity errors (%)
v_error_healthy = ...
    abs(v_est_healthy-cs_healthy)/cs_healthy*100;

v_error_hcm = ...
    abs(v_est_hcm-cs_hcm)/cs_hcm*100;

% Relative stiffness errors (%)
mu_error_healthy = ...
    abs(mu_est_healthy-mu_healthy)/mu_healthy*100;

mu_error_hcm = ...
    abs(mu_est_hcm-mu_hcm)/mu_hcm*100;

% Regression coefficients of determination
R2_healthy = 1 - ...
    sum((x_peak_healthy-x_fit_healthy).^2) / ...
    sum((x_peak_healthy-mean(x_peak_healthy)).^2);

R2_hcm = 1 - ...
    sum((x_peak_hcm-x_fit_hcm).^2) / ...
    sum((x_peak_hcm-mean(x_peak_hcm)).^2);

%% Display results

fprintf('--- Experiment 6: Stiffness Estimation ---\n');

fprintf('\nHealthy-like tissue:\n');
fprintf('True velocity: %.4f m/s\n',cs_healthy);
fprintf('Estimated velocity: %.4f m/s\n',v_est_healthy);
fprintf('Velocity error: %.4f %%\n',v_error_healthy);
fprintf('True stiffness: %.4f kPa\n',mu_healthy/1000);
fprintf('Estimated stiffness: %.4f kPa\n',mu_est_healthy/1000);
fprintf('Stiffness error: %.4f %%\n',mu_error_healthy);
fprintf('R-squared: %.6f\n',R2_healthy);

fprintf('\nHCM-like tissue:\n');
fprintf('True velocity: %.4f m/s\n',cs_hcm);
fprintf('Estimated velocity: %.4f m/s\n',v_est_hcm);
fprintf('Velocity error: %.4f %%\n',v_error_hcm);
fprintf('True stiffness: %.4f kPa\n',mu_hcm/1000);
fprintf('Estimated stiffness: %.4f kPa\n',mu_est_hcm/1000);
fprintf('Stiffness error: %.4f %%\n',mu_error_hcm);
fprintf('R-squared: %.6f\n',R2_hcm);

%% Visualization

fig6 = figure('Color','w');

% Healthy-like tissue regression
subplot(2,2,1);

plot(time*1e3,x_peak_healthy*1e3,'bo');
hold on;
plot(time*1e3,x_fit_healthy*1e3,'r-', ...
    'LineWidth',1.5);

xlabel('Time (ms)');
ylabel('Peak position (mm)');
title('Healthy-Like Wave Trajectory');
legend('Detected peak','Linear fit','Location','best');
grid on;

% HCM-like tissue regression
subplot(2,2,2);

plot(time*1e3,x_peak_hcm*1e3,'bo');
hold on;
plot(time*1e3,x_fit_hcm*1e3,'r-', ...
    'LineWidth',1.5);

xlabel('Time (ms)');
ylabel('Peak position (mm)');
title('HCM-Like Wave Trajectory');
legend('Detected peak','Linear fit','Location','best');
grid on;

% Velocity comparison
subplot(2,2,3);

velocities = [
    cs_healthy, v_est_healthy;
    cs_hcm, v_est_hcm
];

bar(velocities);

set(gca,'XTickLabel',{'Healthy-like','HCM-like'});
ylabel('Shear-wave velocity (m/s)');
title('True versus Estimated Velocity');
legend('Ground truth','Estimated','Location','best');
grid on;

% Stiffness comparison
subplot(2,2,4);

stiffness = [
    mu_healthy, mu_est_healthy;
    mu_hcm, mu_est_hcm
]/1000;

bar(stiffness);

set(gca,'XTickLabel',{'Healthy-like','HCM-like'});
ylabel('Shear modulus (kPa)');
title('True versus Estimated Stiffness');
legend('Ground truth','Estimated','Location','best');
grid on;

%% Save results

exportgraphics(fig6, ...
    'results/06_Stiffness_Estimation.png', ...
    'Resolution',300);

savefig(fig6, ...
    'results/06_Stiffness_Estimation.fig');

save('results/06_Stiffness_Data.mat', ...
    'v_est_healthy','v_est_hcm', ...
    'mu_est_healthy','mu_est_hcm', ...
    'v_error_healthy','v_error_hcm', ...
    'mu_error_healthy','mu_error_hcm', ...
    'R2_healthy','R2_hcm', ...
    'x_peak_healthy','x_peak_hcm', ...
    'x_fit_healthy','x_fit_hcm');

fprintf('\nExperiment 6 completed successfully.\n');
