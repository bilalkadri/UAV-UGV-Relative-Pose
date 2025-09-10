% EKF for UAV velocity estimation using IMU and barometer
clear; clc;

% Load data
data = readtable('uav_data.csv');
dt = 0.01; % sampling interval (adjust if needed)

% Extract sensor data
a_x = data.a_xu;
a_y = data.a_yu;
a_z = data.a_zu;
omega_x = data.omega_xu;
omega_y = data.omega_yu;
omega_z = data.omega_zu;
baro_height = data.baro_height;

N = length(a_x);

% Initialize state [v_x; v_y; v_z; omega_x; omega_y; omega_z]
x_est = zeros(6, N);
x = zeros(6, 1); % initial state

% Initialize covariance matrices
P = eye(6) * 0.1;            % initial error covariance
Q = diag([0.2 0.2 0.2 0.01 0.01 0.01]);  % process noise
R = 2;                       % measurement noise (for barometer)

g = 9.81;  % gravity compensation if needed

for k = 2:N
    %---------- Prediction Step ----------
    % State transition (assuming constant acceleration and angular velocity)
    A = eye(6);
    A(1,1) = 1; A(2,2) = 1; A(3,3) = 1;

    % Control input from accelerometer and gyroscope
    u = [a_x(k); a_y(k); a_z(k) - g; omega_x(k); omega_y(k); omega_z(k)];

    % Predict next state
    x = x + dt * u;

    % Predict covariance
    P = A * P * A' + Q;

    %---------- Update Step ----------
    % Measurement from barometer (height rate)
    if k > 1
        dz = (baro_height(k) - baro_height(k-1)) / dt; % estimated z velocity
    else
        dz = 0;
    end

    % Measurement model: only z velocity is observed
    H = [0 0 1 0 0 0];
    z = dz;

    % Kalman gain
    S = H * P * H' + R;
    K = P * H' / S;

    % Update state
    x = x + K * (z - H * x);

    % Update covariance
    P = (eye(6) - K * H) * P;

    % Store estimate
    x_est(:,k) = x;
end

% Plot results
time = data.time;
figure;

subplot(311)
plot(time, x_est(1,:), 'r');
legend('v_x');grid on,
subplot(312)
plot(time, x_est(2,:), 'g');
legend('v_y');grid on,
subplot(313)
plot(time, x_est(3,:), 'b');
legend('v_z');grid on,
title('Estimated Linear Velocities');

figure,
plot(time, x_est(4,:), 'r'); hold on;
plot(time, x_est(5,:), 'g');
plot(time, x_est(6,:), 'b');
legend('\omega_x','\omega_y','\omega_z');
title('Estimated Angular Velocities');

figure,
plot(time, baro_height);
title('Barometer Height');

