% Load the CSV file
data = readtable('ugv_data.csv');

% Extract data
time = data.time;
a_xg = data.a_xg;
a_yg = data.a_yg;
omega_zg = data.omega_zg;
encoder_r = data.wheel_encoder_r;
encoder_l = data.wheel_encoder_l;

% Time step (assume constant if NaN)
dt = [0.1; diff(time)];

% Parameters
wheel_radius = 0.05;    % in meters
axle_length = 0.3;      % in meters

% Initialize state [vx; vy; yaw]
x = zeros(3, 1);
P = eye(3) * 0.1;

% Process and measurement noise
Q = diag([0.05, 0.05, 0.01]);   % process noise
R = diag([0.1, 0.1]);           % measurement noise

% Logging
vx_est = zeros(length(time),1);
vy_est = zeros(length(time),1);

for i = 1:length(time)
    % Prediction
    yaw = x(3);
    F = eye(3);
    B = [dt(i)*cos(yaw), 0;
         dt(i)*sin(yaw), 0;
         0,              dt(i)];
     
    u = [a_xg(i); omega_zg(i)];
    x_pred = x + B * u;
    P_pred = F * P * F' + Q;

    % Measurement from encoders
    v_enc = wheel_radius * (encoder_r(i) + encoder_l(i)) / 2;
    z = [v_enc * cos(x(3));
         v_enc * sin(x(3))];

    H = [1, 0, -v_enc * sin(x(3));
         0, 1,  v_enc * cos(x(3))];

    y_meas = z - H * x_pred;
    S = H * P_pred * H' + R;
    K = P_pred * H' / S;

    x = x_pred + K * y_meas;
    P = (eye(3) - K * H) * P_pred;

    % Store estimates
    vx_est(i) = x(1);
    vy_est(i) = x(2);
end

% Plot results
figure;
plot(vx_est, 'b', 'DisplayName', 'Estimated v_x'); hold on;
plot(vy_est, 'r', 'DisplayName', 'Estimated v_y');
xlabel('Time Step');
ylabel('Velocity (m/s)');
title('Estimated UGV Velocities via EKF');
legend;
grid on;
ylim([-1, 1]);  % Optional: set y-axis limits


figure;
plot(time, data.a_xg, 'r', 'DisplayName', 'a_xg'); hold on;
plot(time, data.a_yg, 'g', 'DisplayName', 'a_yg');
plot(time, data.a_zg, 'b', 'DisplayName', 'a_zg');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('Accelerometer Data');
legend;
grid on;
ylim([-0.6 0.6]);

figure;
plot(time, data.omega_xg, 'r', 'DisplayName', '\omega_xg'); hold on;
plot(time, data.omega_yg, 'g', 'DisplayName', '\omega_yg');
plot(time, data.omega_zg, 'b', 'DisplayName', '\omega_zg');
xlabel('Time (s)');
ylabel('Angular Velocity (rad/s)');
title('Gyroscope Angular Velocity Data');
legend;
grid on;
ylim([-0.6 0.6]);

% save variables

vx_ugv = vx_est;
vy_ugv  = vy_est;

wx_ugv = data.omega_xg;
wy_ugv = data.omega_yg;
wz_ugv = data.omega_zg;

save('ugv_ekf_output.mat','vx_ugv','vy_ugv','wx_ugv','wy_ugv','wz_ugv');







