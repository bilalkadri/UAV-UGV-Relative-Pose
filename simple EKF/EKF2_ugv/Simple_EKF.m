% Load noisy data
data = readtable('ugv_data_noisy.csv');

% Time settings
N = height(data);
dt = 0.001;  % Sampling time in seconds (adjust if needed)

% Gravity compensation on Z-axis
gravity = 9.81;  % m/s^2
accZ_corrected = data.imuaccz - gravity;

% State vector: [vx; vy; vz; wx; wy; wz]
x_est = zeros(6, N);
P = eye(6);  % Initial covariance

% Process noise (Q) and Measurement noise (R)
Q = 0.01 * eye(6);  % Process noise covariance
Q(1,1)=6e-10;
R = diag([6, 0.2, 0.2, 0.9, 0.9, 0.9]);  % Measurement noise for acc + gyro

% Initial state
x = zeros(6, 1);

for k = 2:N
    % --- Sensor Inputs ---
    acc = [data.imuaccx(k); data.imuaccy(k); accZ_corrected(k)];  % gravity compensated
    gyro = [data.imugyrox(k); data.imugyroy(k); data.imugyroz(k)];

    % --- Prediction Step ---
    x_pred = x;
    x_pred(1:3) = x(1:3) + acc * dt;  % Integrate acceleration for velocity
    x_pred(4:6) = gyro;               % Angular velocity from gyro

    % State transition matrix (Jacobian F)
    F = eye(6);

    % Predict covariance
    P = F * P * F' + Q;

    % --- Measurement Update ---
    z = [acc; gyro];  % measurement vector
    h = [x_pred(1:3) - x(1:3); x_pred(4:6)];  % expected measurement
    H = eye(6);  % Measurement matrix

    % Kalman gain
    S = H * P * H' + R;
    K = P * H' / S;

    % Update state
    x = x_pred + K * (z - h);
    
    % Override vx with encoder slip velocity (assumed forward velocity)
    x(1) = data.encoder_velocity_slip(k);  % fuse encoder data

    % Update covariance
    P = (eye(6) - K * H) * P;

    % Save estimate
    x_est(:, k) = x;
end

% --- Plot Results ---
%time = (0:N-1)*dt;

% Linear velocities
figure;
plot(1:800, x_est(1,1:800), 'r',1:800 , x_est(2,1:800), 'g', 1:800, x_est(3,1:800), 'b');
xlabel('Time (s)'); ylabel('Velocity (m/s)');
legend('v_x', 'v_y', 'v_z');
title('Estimated Linear Velocities'); grid on;
ylim([-5 5])

% Angular velocities
figure;
plot(1:800, x_est(4,1:800), 'r--', 1:800, x_est(5,1:800), 'g--', 1:800, x_est(6,1:800), 'b--');
xlabel('Time (s)'); ylabel('Angular Velocity (rad/s)');
legend('\omega_x', '\omega_y', '\omega_z');
title('Estimated Angular Velocities'); grid on;
ylim([-0.1 0.1])
