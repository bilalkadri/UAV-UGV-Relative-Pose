% Extended Kalman Filter for UGV velocity and angular velocity estimation
% Data file: ugv_data_with_accelerations.csv

clear; clc; close all;

%% Load data
data = readtable('ugv_data_with_accelerations_v5.csv');

% Extract variables
gyro = [data.imugyrox, data.imugyroy, data.imugyroz];  % rad/s
acc  = [data.imuax, data.imuay, data.imuaz];           % m/s^2
wheel_slip = data.encoder_velocity_slip;                  % m/s (x-direction velocity)

dt = 0.1;  % Sampling time (adjust if needed)
N  = height(data);

%% State vector: [vx; vy; vz; wx; wy; wz]
x_est = zeros(6, N);  % state estimates
P     = eye(6) * 0.1; % initial covariance

% Process noise covariance (tune for performance)
Q = diag([0.05 1e-6 1e-6  0.0001 0.0001 0.0001]);

% Measurement noise covariance (tune carefully)
% We'll measure:
%  - accel_x → indirectly affects vx
%  - wheel_encoder_x velocity
%  - gyro_x, gyro_y, gyro_z
R = diag([2e-6, 100,  0.5, 0.5, 0.5]);  
%   accel_x  wheel_x  gyro_x  gyro_y  gyro_z

%% EKF Loop
for k = 2:N
    % ---------------- Prediction ----------------
    % Previous state
    x_prev = x_est(:, k-1);

    % State transition model:
    % Velocity update from accelerometer
    vx_pred = x_prev(1) + acc(k-1,1) * dt;  % vx
    vy_pred = x_prev(2) + acc(k-1,2) * dt;  % vy
    vz_pred = x_prev(3) + acc(k-1,3) * dt;  % vz
    
    % Angular velocity assumed constant over dt
    wx_pred = x_prev(4);
    wy_pred = x_prev(5);
    wz_pred = x_prev(6);

    x_pred = [vx_pred; vy_pred; vz_pred; wx_pred; wy_pred; wz_pred];

    % State transition Jacobian (F)
    F = eye(6);

    % Predicted covariance
    P_pred = F * P * F' + Q;

    % ---------------- Update ----------------
    % Measurement vector:
    %  z = [accel_x; wheel_encoder_x; gyro_x; gyro_y; gyro_z]
    z = [acc(k,1);
         wheel_slip(k);
         gyro(k,1);
         gyro(k,2);
         gyro(k,3)];

    % Measurement prediction:
    % accel_x = (vx - vx_prev) / dt → but here we use directly acc_x as given
    % wheel_x = vx
    % gyro_x/y/z = wx/wy/wz
    H = [0 0 0 0 0 0;   % placeholder for accel_x row
         1 0 0 0 0 0;   % wheel_x
         0 0 0 1 0 0;   % gyro_x
         0 0 0 0 1 0;   % gyro_y
         0 0 0 0 0 1];  % gyro_z
    
    % For accel_x row: derivative of vx wrt itself is ~1/dt if we were estimating from velocity
    % but since acc_x is given, it's not directly linked to states without position
    % We'll simply leave it as zero and fuse wheel_x for vx correction
    % This keeps accel_x influencing vx in the prediction, wheel encoder in update.

    z_pred = [acc(k,1);
              x_pred(1);
              x_pred(4);
              x_pred(5);
              x_pred(6)];

    % Innovation
    y = z - z_pred;

    % Kalman gain
    S = H * P_pred * H' + R;
    K = P_pred * H' / S;

    % Update state
    x_est(:,k) = x_pred + K * y;

    % Update covariance
    P = (eye(6) - K * H) * P_pred;
end

%% Plot results
t = (0:N-1) * dt;

figure;
subplot(3,1,1);
plot(t, x_est(1,:), 'r', 'LineWidth', 1.5); hold on;
plot(t, wheel_slip, 'k--');
ylabel('Vx (m/s)');
legend('EKF estimate','Wheel encoder');
grid on;

subplot(3,1,2);
plot(t, x_est(2,:), 'g', 'LineWidth', 1.5);
ylabel('Vy (m/s)');
grid on;

subplot(3,1,3);
plot(t, x_est(3,:), 'b', 'LineWidth', 1.5);
ylabel('Vz (m/s)');
xlabel('Time (s)');
grid on;

figure;
plot(t, x_est(4,:), 'r', 'LineWidth', 1.5); hold on;
plot(t, x_est(5,:), 'g', 'LineWidth', 1.5);
plot(t, x_est(6,:), 'b', 'LineWidth', 1.5);
ylabel('Angular velocity (rad/s)');
legend('\omega_x','\omega_y','\omega_z');
grid on;
xlabel('Time (s)');
ylim([-0.02 0.05]);
