clc; clear;

%% Load Data
load('uav_ekf_output.mat');  % Should contain: v_uav, omega_uav
load('ugv_ekf_output.mat');  % Should contain: v_ugv, omega_ugv
tags = readtable('noisy_apriltag_data.csv');

v_ugv = [vx_ugv, vy_ugv,zeros(1000,1)];
v_uav = [vx_uav',vy_uav',vz_uav'];

% Extract measurements
z_meas = [tags.rel_x, tags.rel_y, tags.rel_z];

% Time step (assumed constant)
dt = 0.025;  % 40 Hz sampling

% Data length
N = size(z_meas, 1);

%% EKF Initialization
x_est = zeros(6, N);          % [x, y, z, vx, vy, vz]
P = eye(6);                   % Initial state covariance

% Process noise covariance (Q)
Q = diag([0.01, 0.01, 0.01, 0.1, 0.1, 0.1]);

% Measurement noise covariance (R)
R = diag([0.05, 0.05, 0.05]);   % Tuned for AprilTag noise

% State transition matrix (linearized)
F = [eye(3), dt * eye(3);
     zeros(3), eye(3)];

% Observation model (H)
H = [eye(3), zeros(3)];

tic
%% EKF Loop
for k = 2:N-1
    % Relative velocity = ugv - uav
    rel_v = v_ugv(k, :) - v_uav(k, :);
    
    %% Prediction Step
    x_pred = F * x_est(:, k-1);
    x_pred(4:6) = rel_v';  % Update velocity directly from inputs
    P_pred = F * P * F' + Q;
    
    %% Measurement Update
    z = z_meas(k, :)';
    z_pred = H * x_pred;
    y = z - z_pred;                         % Innovation
    S = H * P_pred * H' + R;                % Innovation covariance
    K = P_pred * H' / S;                    % Kalman gain

    x_est(:, k) = x_pred + K * y;           % State update
    P = (eye(6) - K * H) * P_pred;          % Covariance update
end
ex_time = toc
%% Plot Results
time = (0:N-1) * dt;
time = (0:N-1);

figure;

plot(time, x_est(1,:), 'r-', time, z_meas(:,1), 'b--');grid on,
ylabel('Relative X [m]'); legend('EKF', 'AprilTag');
xlabel('Time');
ylim([-30 25]);


figure,
plot(time, x_est(2,:), 'r-', time, z_meas(:,2), 'b--');grid on,
ylabel('Relative Y [m]'); legend('EKF', 'AprilTag');
xlabel('Time');
ylim([-25 20]);

figure,
plot(time, x_est(3,:), 'r-', time, z_meas(:,3), 'b--');grid on,
ylabel('Relative Z [m]'); legend('EKF', 'AprilTag');
xlabel('Time');
ylim([-10 10]);