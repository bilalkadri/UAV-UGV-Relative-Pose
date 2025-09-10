clear; clc;

% Load data
data = readtable('uav_data.csv');
dt = 0.01; % sample time (adjust as needed)

% Extract sensor data
a_x = data.a_xu;
a_y = data.a_yu;
a_z = data.a_zu;
omega_x = data.omega_xu;
omega_y = data.omega_yu;
omega_z = data.omega_zu;
baro = data.baro_height;

N = length(a_x);

% Low-pass filter barometer using moving average
baro_filt = movmean(baro, 10);
baro_vel = [0; diff(baro_filt) / dt];  % estimated vertical velocity

% State: [vx; vy; vz; omega_x; omega_y; omega_z; bgx; bgy; bgz]
x = zeros(9, 1);
x_est = zeros(9, N);

% Initialize covariance
P = eye(9) * 0.1;

% Process noise covariance
Q = diag([0.1 0.1 0.1 0.01 0.01 0.01 0.001 0.001 0.001]);

% Measurement noise (baro-derived vz)
R = 1.5;

g = 9.81;  % gravity

for k = 2:N
    % ---------- Prediction ----------
    % Control input (IMU)
    acc = [a_x(k); a_y(k); a_z(k) - g];
    gyro = [omega_x(k); omega_y(k); omega_z(k)];

    % Remove estimated gyro bias
    omega_unbiased = gyro - x(7:9);

    % State update: x(k+1) = x(k) + dt * f(x,u)
    x(1:3) = x(1:3) + dt * acc;              % integrate acceleration
    x(4:6) = omega_unbiased;                 % angular velocity directly from gyro
    % Gyro bias assumed constant (no update)

    % Jacobian A (simplified for linear motion)
    A = eye(9);
    A(1:3, 1:3) = eye(3);
    A(4:6, 7:9) = -eye(3);  % how biases affect omega

    % Covariance prediction
    P = A * P * A' + Q;

    % ---------- Update ----------
    % Measurement: baro-derived vertical velocity
    H = [0 0 1 0 0 0 0 0 0];  % we only observe vz
    z = baro_vel(k);

    % Kalman gain
    S = H * P * H' + R;
    K = P * H' / S;

    % Update state
    x = x + K * (z - H * x);

    % Update covariance
    P = (eye(9) - K * H) * P;

    % Store
    x_est(:,k) = x;
end

% Time
time = data.time;

% ----- Plotting -----
figure;
subplot(3,1,1);
plot(time, x_est(1,:), 'r'); hold on;
plot(time, x_est(2,:), 'g');
plot(time, x_est(3,:), 'b');
legend('v_x','v_y','v_z');
title('Estimated Linear Velocities');

subplot(3,1,2);
plot(time, x_est(4,:), 'r'); hold on;
plot(time, x_est(5,:), 'g');
plot(time, x_est(6,:), 'b');
legend('\omega_x','\omega_y','\omega_z');
title('Estimated Angular Velocities (Bias-Corrected)');

subplot(3,1,3);
plot(time, x_est(7,:), 'r'); hold on;
plot(time, x_est(8,:), 'g');
plot(time, x_est(9,:), 'b');
legend('bias\_gx','bias\_gy','bias\_gz');
title('Estimated Gyroscope Biases');

% save variables

vx_uav = x_est(1,:);
vy_uav = x_est(2,:);
vz_uav = x_est(3,:);

wx_uav = x_est(4,:);
wy_uav = x_est(5,:);
wz_uav = x_est(6,:);

save('uav_ekf_output.mat','vx_uav','vy_uav','vz_uav','wx_uav','wy_uav','wz_uav');
