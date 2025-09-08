% Improved EKF for UGV velocity & angular velocity estimation
% Fuses accelerometer and wheel encoder for vx in measurement model

clear; clc; close all;

%% Load data
data = readtable('ugv_data_with_accelerations.csv');

gyro = [data.imugyrox, data.imugyroy, data.imugyroz]; % rad/s
acc  = [data.imuax, data.imuay, data.imuaz];          % m/s^2
wheel_slip = data.encoder_velocity_slip;                 % m/s

dt = 0.1; 
N  = height(data);

%% State: [vx; vy; vz; wx; wy; wz]
x_est = zeros(6, N);
P = eye(6) * 0.1;

% Process noise (tuned)
Q = diag([0.05 0.005 0.005  0.001 0.001 0.001]);

% Measurement noise (tuned)
% [acc_x, wheel_vx, gyro_x, gyro_y, gyro_z]
R = diag([0.15, 55, 0.005, 0.005, 0.005]);

for k = 2:N
    % ---------- Prediction ----------
    x_prev = x_est(:, k-1);

    % Predict velocities
    vx_pred = x_prev(1) + acc(k-1,1)*dt;
    vy_pred = x_prev(2) + acc(k-1,2)*dt;
    vz_pred = x_prev(3) + acc(k-1,3)*dt;

    % Angular velocities (gyro drift handled in update)
    wx_pred = x_prev(4);
    wy_pred = x_prev(5);
    wz_pred = x_prev(6);

    x_pred = [vx_pred; vy_pred; vz_pred; wx_pred; wy_pred; wz_pred];

    % State transition matrix
    F = eye(6);

    % Predicted covariance
    P_pred = F*P*F' + Q;

    % ---------- Update ----------
    % Measurement vector
    z = [acc(k,1);
         wheel_slip(k);
         gyro(k,1);
         gyro(k,2);
         gyro(k,3)];

    % Measurement model:
    % acc_x ≈ (vx - vx_prev)/dt
    H = [1/dt 0 0 0 0 0;   % accel_x from vx change
         1     0 0 0 0 0;  % wheel encoder vx
         0     0 0 1 0 0;  % gyro_x
         0     0 0 0 1 0;  % gyro_y
         0     0 0 0 0 1]; % gyro_z

    z_pred = [(x_pred(1)-x_prev(1))/dt;
              x_pred(1);
              x_pred(4);
              x_pred(5);
              x_pred(6)];

    % Innovation
    y = z - z_pred;

    % Kalman gain
    S = H*P_pred*H' + R;
    K = P_pred*H'/S;

    % State update
    x_est(:,k) = x_pred + K*y;

    % Covariance update
    P = (eye(6)-K*H)*P_pred;
end

%% Plots
t = (0:N-1)*dt;

figure;
subplot(3,1,1);
plot(t, x_est(1,:), 'r', 'LineWidth', 1.5); hold on;
plot(t, wheel_slip, 'k--');
ylabel('Vx (m/s)');
legend('EKF', 'Wheel encoder');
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
