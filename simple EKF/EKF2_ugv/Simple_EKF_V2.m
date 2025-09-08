% Load noisy data
data = readtable('ugv_data_noisy.csv');

% Time settings
N = height(data);
dt = 0.01;  % Sampling time in seconds (adjust if needed)

% Gravity compensation on Z-axis
gravity = 9.81;  % m/s^2
accZ_corrected = data.imuaccz - gravity;

% State vector: [vx; vy; vz; wx; wy; wz]
x_est = zeros(6, N);
P = eye(6);  % Initial covariance

% Process noise (Q) and Measurement noise (R)
Q = diag([0.001, 0.01, 0.01, 0.01, 0.01, 0.01]);  % Less process noise for vx
R = diag([0.2, 0.2, 0.2, 0.05, 0.05, 0.05]);      % Measurement noise

% Initial state
x = zeros(6, 1);

% Smoothing parameter (for fusing encoder vx)
alpha = 0.9;  % 0 = all encoder, 1 = all EKF; adjust for smoothness

for k = 2:N
    % --- Sensor Inputs ---
    acc = [data.imuaccx(k); data.imuaccy(k); accZ_corrected(k)];
    gyro = [data.imugyrox(k); data.imugyroy(k); data.imugyroz(k)];

    % --- Prediction Step ---
    x_pred = x;
    x_pred(1:3) = x(1:3) + acc * dt;
    x_pred(4:6) = gyro;

    F = eye(6);
    P = F * P * F' + Q;

    % --- Measurement Update ---
    z = [acc; gyro];
    h = [x_pred(1:3) - x(1:3); x_pred(4:6)];
    H = eye(6);
    S = H * P * H' + R;
    K = P * H' / S;
    x = x_pred + K * (z - h);
    P = (eye(6) - K * H) * P;

    % Smoothly fuse encoder slip velocity into vx
    encoder_vx = data.encoder_velocity_slip(k);
    x(1) = alpha * x(1) + (1 - alpha) * encoder_vx;

    % Save estimate
    x_est(:, k) = x;
end

% Optional: low-pass filter vx to further smooth
vx_smoothed = smoothdata(x_est(1,:), 'movmean', 15);

% --- Plot Results ---
time = (0:N-1)*dt;

% Linear velocities
figure;
plot(time, x_est(1,:), 'g-', time, vx_smoothed, 'r', ...
     time, x_est(2,:), 'm', time, x_est(3,:), 'b');
xlabel('Time (s)'); ylabel('Velocity (m/s)');
legend('v_x (raw)', 'v_x (smoothed)', 'v_y', 'v_z');
title('Smoothed Linear Velocities'); grid on;
ylim([-1.5 1.5])

% Angular velocities
figure;
plot(time, x_est(4,:), 'r--', time, x_est(5,:), 'g--', time, x_est(6,:), 'b--');
xlabel('Time (s)'); ylabel('Angular Velocity (rad/s)');
legend('\omega_x', '\omega_y', '\omega_z');
title('Estimated Angular Velocities'); grid on;
ylim([-0.3 0.3])

%% save estimations in a .mat file

vx_ugv = vx_smoothed;
vy_ugv = x_est(2,:);
vz_ugv = x_est(3,:);

wx_ugv = x_est(4,:);
wy_ugv = x_est(5,:);
wz_ugv = x_est(6,:);

gpsx_ugv = data.gpsx';
gpsy_ugv = data.gpsy';
gpsz_ugv = data.gpsz';

% save 9 variables
save('ugv_ekf.mat','vx_ugv','vy_ugv','vz_ugv',...
                    'wx_ugv', 'wy_ugv','wz_ugv',...
                    'gpsx_ugv','gpsy_ugv','gpsz_ugv');
