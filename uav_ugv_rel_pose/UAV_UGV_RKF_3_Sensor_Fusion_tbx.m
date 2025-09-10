clc; clear;

%% Load Data
load('uav_ekf_output.mat');  % Should contain: v_uav (Nx3), omega_uav (Nx3) [optional]
load('ugv_ekf_output.mat');  % Should contain: v_ugv (Nx3), omega_ugv (Nx3) [optional]
tags = readtable('noisy_apriltag_data.csv');  % Should contain: rel_x, rel_y, rel_z

% Extract AprilTag position measurements
z_meas = [tags.rel_x, tags.rel_y, tags.rel_z];

% Time step (assumed 40 Hz sampling)
dt = 0.025;
N = size(z_meas, 1);  % Total time steps

%% Define State Transition and Measurement Functions
% State vector: x = [pos_x; pos_y; pos_z; vel_x; vel_y; vel_z]
% Control input: relative velocity = v_ugv - v_uav

% f(x, u, dt): motion model
fState = @(x, dt, u) [x(1:3) + x(4:6)*dt; u(:)];

% h(x): measurement model (only position is measured)
hMeas = @(x) x(1:3);

%% Create EKF object
ekf = trackingEKF( ...
    StateTransitionFcn = fState, ...
    MeasurementFcn = hMeas, ...
    State = zeros(6,1), ...
    StateCovariance = diag([1, 1, 1, 1, 1, 1]), ...
    ProcessNoise = diag([0.01, 0.01, 0.01, 0.1, 0.1, 0.1]), ...
    MeasurementNoise = diag([0.05, 0.05, 0.05]));

%% Run EKF over data
x_est = zeros(6, N);
v_ugv = [vx_ugv, vy_ugv,zeros(1000,1)];
v_uav = [vx_uav',vy_uav',vz_uav'];
tic
for k = 1:N
    % Compute relative velocity: UGV - UAV
    rel_v = v_ugv(k,:) - v_uav(k,:);

    % Predict next state
    predict(ekf, dt, rel_v);

    % Correct using AprilTag measurement
    correct(ekf, z_meas(k,:)');

    % Save estimate
    x_est(:,k) = ekf.State;
end
ex_time = toc

%% Plot Estimated vs Measured Position
time = (0:N-1)*dt;

figure;
subplot(3,1,1);
plot(time, x_est(1,:), 'r', time, z_meas(:,1), 'k--');
ylabel('Relative X [m]'); legend('EKF', 'AprilTag');

subplot(3,1,2);
plot(time, x_est(2,:), 'g', time, z_meas(:,2), 'k--');
ylabel('Relative Y [m]'); legend('EKF', 'AprilTag');

subplot(3,1,3);
plot(time, x_est(3,:), 'b', time, z_meas(:,3), 'k--');
xlabel('Time [s]'); ylabel('Relative Z [m]'); legend('EKF', 'AprilTag');

%% Compute RMSE
x_est_pos = x_est(1:3, :)';  % Nx3
rmse = sqrt(mean((x_est_pos - z_meas).^2));
fprintf('RMSE [x y z] = [%.4f %.4f %.4f] meters\n', rmse(1), rmse(2), rmse(3));

%% %% Compute Estimation Errors
x_est_pos = x_est(1:3, :)';  % Estimated position: Nx3
errors = x_est_pos - z_meas;  % Error = Estimate - Ground Truth

%% RMSE
rmse = sqrt(mean(errors.^2));
fprintf('RMSE [x y z] = [%.4f %.4f %.4f] meters\n', rmse(1), rmse(2), rmse(3));

%% Mean Error
mean_err = mean(errors);
fprintf('Mean Error [x y z] = [%.4f %.4f %.4f] meters\n', mean_err(1), mean_err(2), mean_err(3));

%% Standard Deviation of Error
std_err = std(errors);
fprintf('Std Dev [x y z] = [%.4f %.4f %.4f] meters\n', std_err(1), std_err(2), std_err(3));

%% Median Error
med_err = median(errors);
fprintf('Median Error [x y z] = [%.4f %.4f %.4f] meters\n', med_err(1), med_err(2), med_err(3));

