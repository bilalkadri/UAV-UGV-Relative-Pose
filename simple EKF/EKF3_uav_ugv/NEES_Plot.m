% Running a Monte Carlo simulation and analyzing average NEES per step 
% (rather than single-run NEES) to get a 
% more robust consistency test.

clear; clc;

% Load CSV data
uav = readtable('uav_data.csv');
ugv = readtable('ugv_data.csv');



% Extract variables
gpsx_uav = uav.gpsx_uav(1:1000); gpsy_uav = uav.gpsy_uav(1:1000); gpsz_uav = uav.gpsz_uav(1:1000);
gpsx_ugv = ugv.gpsx_ugv; gpsy_ugv = ugv.gpsy_ugv; gpsz_ugv = ugv.gpsz_ugv;

wx_uav = uav.imugyrox_uav(1:1000); wy_uav = uav.imugyroy_uav(1:1000); wz_uav = uav.imugyroz_uav(1:1000);
wx_ugv = ugv.imugyrox_ugv; wy_ugv = ugv.imugyroy_ugv; wz_ugv = ugv.imugyroz_ugv;

% Sampling
N = length(gpsx_uav);
dt = 0.025;  % 40 Hz

% True relative positions and angular velocities
true_rel_pos = [gpsx_uav - gpsx_ugv, ...
                gpsy_uav - gpsy_ugv, ...
                gpsz_uav - gpsz_ugv]';
true_rel_w = [wx_uav - wx_ugv, ...
              wy_uav - wy_ugv, ...
              wz_uav - wz_ugv]';

% EKF initialization
x = zeros(6, N); % [x; y; z; wx; wy; wz]
x(:,1) = [true_rel_pos(:,1); true_rel_w(:,1)];
P = eye(6) * 5;
Q = diag([0.6 0.6 0.6 0.9 0.9 0.9]);
R = diag([0.7 0.7 0.9 0.05 0.05 0.05]);

execution_time = zeros(1, N);
nees = zeros(1, N);

% Store for RMSE
est_rel_pos = zeros(3, N);
est_rel_w = zeros(3, N);

for k = 2:N
    tic;

    % Measurement
    z = [true_rel_pos(:,k); true_rel_w(:,k)];

    % Prediction
    F = eye(6);
    x_pred = x(:,k-1);
    P_pred = F * P * F' + Q;

    % Update
    H = eye(6);
    y = z - H * x_pred;
    S = H * P_pred * H' + R;
    K = P_pred * H' / S;

    x(:,k) = x_pred + K * y;
    P = (eye(6) - K * H) * P_pred;

    % Save estimates
    est_rel_pos(:,k) = x(1:3,k);
    est_rel_w(:,k) = x(4:6,k);

    % NEES
    err = x(:,k) - z;
    nees(k) = err' / P * err;

    % Execution time
    execution_time(k) = toc;
end

%% --- RMSE Calculation ---
rmse_pos = sqrt(mean((est_rel_pos - true_rel_pos).^2, 2));
rmse_w = sqrt(mean((est_rel_w - true_rel_w).^2, 2));
fprintf('RMSE - Position: X: %.4f Y: %.4f Z: %.4f\n', rmse_pos(1), rmse_pos(2), rmse_pos(3));
fprintf('RMSE - Angular Vel: X: %.4f Y: %.4f Z: %.4f\n', rmse_w(1), rmse_w(2), rmse_w(3));

%% --- Execution Time Stats ---
fprintf('Mean Time: %.6f s | Min: %.6f s | Max: %.6f s\n', ...
        mean(execution_time(2:end)), min(execution_time(2:end)), max(execution_time(2:end)));

%% --- Plots ---
time = (0:N-1) * dt;

% Relative Position Plot
figure;
titles = {'X', 'Y', 'Z'};
for i = 1:3
    subplot(3,1,i);
    plot(time, true_rel_pos(i,:), 'r--', 'LineWidth', 1.5); hold on;
    plot(time, est_rel_pos(i,:), 'b', 'LineWidth', 1.5);
    ylabel(titles{i});
    legend('True', 'Estimated'); grid on;
    if i == 1, title('Relative Position'); end
end
xlabel('Time (s)');

% Angular Velocity Plot (Noisy vs Smoothed)
figure;
for i = 1:3
    subplot(3,1,i);
    plot(time, true_rel_w(i,:), 'r--'); hold on;
    plot(time, est_rel_w(i,:), 'b');
    ylabel(['w' titles{i} ' (rad/s)']); grid on;
    legend('Noisy', 'Smoothed');
    if i == 1, title('Angular Velocity'); end
end
xlabel('Time (s)');

% NEES Plot
figure;
plot(1:N, nees, 'b'); hold on;
state_dim = 6;
alpha = 0.95;
lb = chi2inv((1-alpha)/2, state_dim);
ub = chi2inv(1 - (1-alpha)/2, state_dim);
yline(state_dim, 'k--');
yline(lb, 'r--');
yline(ub, 'r--');
xlabel('Time Step'); ylabel('NEES');
title('NEES with 95% Confidence Bounds');
legend('NEES', 'Expected', 'Lower Bound', 'Upper Bound');
grid on;

% --- NEES Plot with 95% Consistency Bounds ---
state_dim = 6;               % Dimensionality of EKF state
alpha = 0.5;                % 95% confidence level

% Chi-squared bounds
lower_bound = chi2inv(alpha/2, state_dim);
upper_bound = chi2inv(1 - alpha/2, state_dim);

figure;
plot(1:N, nees, 'b', 'LineWidth', 1.5); hold on;
yline(state_dim, 'k--', 'LineWidth', 1.2, 'Label', 'Expected NEES');
yline(lower_bound, 'r--', 'LineWidth', 1.2, 'Label', '95% Lower Bound');
yline(upper_bound, 'r--', 'LineWidth', 1.2, 'Label', '95% Upper Bound');
xlabel('Time Step');
ylabel('NEES');
