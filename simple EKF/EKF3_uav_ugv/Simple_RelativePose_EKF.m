clear; clc;

% Load data
load('ugv_ekf.mat'); % Variables: vx_ugv, vy_ugv, vz_ugv, wx_ugv, ..., gpsx_ugv, ...
load('uav_ekf.mat'); % Variables: vx_uav, vy_uav, vz_uav, wx_uav, ..., gpsx_uav, ...

% Sampling parameters
N = length(vx_ugv);
dt = 0.025;  % 40 Hz

% Initialize EKF variables
x = zeros(6, N);    % state: [xr; yr; zr; wxr; wyr; wzr]
P = eye(6) * 0.1;
Q = diag([0.01, 0.01, 0.01, 0.001, 0.001, 0.001]);  % process noise
R = diag([0.5, 0.5, 0.5, 0.05, 0.05, 0.05]);        % measurement noise

execution_time = zeros(1, N);
nees = zeros(1, N);

% Store measured relative pose
rel_pose_meas = zeros(3, N);

for k = 2:N
    tic;

    % Measured relative pose
    rel_pose_meas(:,k) = [gpsx_uav(k) - gpsx_ugv(k);
                          gpsy_uav(k) - gpsy_ugv(k);
                          gpsz_uav(k) - gpsz_ugv(k)];

    % Measured relative angular velocity
    z = [rel_pose_meas(:,k);
         wx_uav(k) - wx_ugv(k);
         wy_uav(k) - wy_ugv(k);
         wz_uav(k) - wz_ugv(k)];

    % EKF Prediction
    F = eye(6); % constant model
    x_pred = x(:,k-1);
    P_pred = F * P * F' + Q;

    % Update step
    H = eye(6); % direct measurement
    y = z - H * x_pred;
    S = H * P_pred * H' + R;
    K = P_pred * H' / S;

    x(:,k) = x_pred + K * y;
    P = (eye(6) - K * H) * P_pred;

    % NEES
    nees(k) = x(:,k)' / P * x(:,k);

    % Execution time
    execution_time(k) = toc;
end

% Stats
fprintf('Mean Execution Time: %.6f s\n', mean(execution_time(2:end)));
fprintf('Min Execution Time: %.6f s\n', min(execution_time(2:end)));
fprintf('Max Execution Time: %.6f s\n', max(execution_time(2:end)));

% --- Plot Measured vs Estimated Relative Pose ---
time = (0:N-1) * dt;

figure;
subplot(3,1,1);
plot(time, rel_pose_meas(1,:), 'r--', 'LineWidth', 1.5); hold on;
plot(time, x(1,:), 'b', 'LineWidth', 1.5);
ylabel('x (m)');
legend('Measured', 'Estimated');
title('Relative Pose Estimation');
grid on;

subplot(3,1,2);
plot(time, rel_pose_meas(2,:), 'r--', 'LineWidth', 1.5); hold on;
plot(time, x(2,:), 'b', 'LineWidth', 1.5);
ylabel('y (m)');
legend('Measured', 'Estimated');
grid on;

subplot(3,1,3);
plot(time, rel_pose_meas(3,:), 'r--', 'LineWidth', 1.5); hold on;
plot(time, x(3,:), 'b', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('z (m)');
legend('Measured', 'Estimated');
grid on;

% --- NEES Plot ---
figure;
plot(1:N, nees, 'b'); hold on;
line([1 N], [6 6], 'Color', 'r', 'LineStyle', '--');
xlabel('Time Step');
ylabel('NEES');
title('Normalized Estimation Error Squared (NEES)');
grid on;

%% Nees Plot

% --- NEES Plot with 95% Consistency Bounds ---
state_dim = 6;               % Dimensionality of your EKF state vector
alpha = 0.05;                % 95% confidence level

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
title('NEES with 95% Confidence Bounds');
legend('NEES', 'Expected', '95% Bounds');
grid on;

