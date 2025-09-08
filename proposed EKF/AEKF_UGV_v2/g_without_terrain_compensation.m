% Improved EKF for UGV velocity & angular velocity estimation
% Make vy and vz smoother

clear; clc; close all;

%% Load data
data = readtable('ugv_data_with_accelerations.csv');

gyro = [data.imugyrox, data.imugyroy, data.imugyroz]; % rad/s
acc  = [data.imuax, data.imuay, data.imuaz];          % m/s^2
wheel_slip = data.encoder_velocity_slip;              % m/s

dt = 0.1; 
N  = height(data);

%% State: [vx; vy; vz; wx; wy; wz]
x_est = zeros(6, N);
P = eye(6) * 0.1;

% Process noise (tuned: smaller for vy, vz for smoothness)
Q = diag([0.05 0.00002 0.00002  0.000001 0.000001 0.000001]);

% Measurement noise (tuned)
% [acc_x, wheel_vx, gyro_x, gyro_y, gyro_z]
R = diag([0.15, 55, 0.005, 0.005, 0.005]);

for k = 2:N
    % ---------- Prediction ----------
    x_prev = x_est(:, k-1);

    vx_pred = x_prev(1) + acc(k-1,1)*dt;
    vy_pred = x_prev(2) + acc(k-1,2)*dt;
    vz_pred = x_prev(3) + acc(k-1,3)*dt;

    wx_pred = x_prev(4);
    wy_pred = x_prev(5);
    wz_pred = x_prev(6);

    x_pred = [vx_pred; vy_pred; vz_pred; wx_pred; wy_pred; wz_pred];

    F = eye(6);
    P_pred = F*P*F' + Q;

    % ---------- Update ----------
    z = [acc(k,1);
         wheel_slip(k);
         gyro(k,1);
         gyro(k,2);
         gyro(k,3)];

    H = [1/dt 0 0 0 0 0;   
         1     0 0 0 0 0;  
         0     0 0 1 0 0;  
         0     0 0 0 1 0;  
         0     0 0 0 0 1]; 

    z_pred = [(x_pred(1)-x_prev(1))/dt;
              x_pred(1);
              x_pred(4);
              x_pred(5);
              x_pred(6)];

    y = z - z_pred;

    S = H*P_pred*H' + R;
    K = P_pred*H'/S;

    x_est(:,k) = x_pred + K*y;

    P = (eye(6)-K*H)*P_pred;
end

%% --- Post-process smoothing for vy, vz ---
window = 11; % odd number
polyOrder = 3;
vy_smooth = sgolayfilt(x_est(2,:), polyOrder, window);
vz_smooth = sgolayfilt(x_est(3,:), polyOrder, window);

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
%plot(t, x_est(2,:), 'g--', 'LineWidth', 1); hold on;
plot(t, vy_smooth, 'g', 'LineWidth', 1.5);
ylabel('Vy (m/s)');
legend('EKF smooth');
grid on;
ylim([-0.05 0.3]);

subplot(3,1,3);
%plot(t, x_est(3,:), 'b--', 'LineWidth', 1); hold on;
plot(t, vz_smooth, 'b', 'LineWidth', 1.5);
ylabel('Vz (m/s)');
legend('EKF smooth');
xlabel('Time (s)');
grid on;
ylim([-0.2 0.3]);

figure;
plot(t, x_est(4,:), 'r', 'LineWidth', 1.5); hold on;
plot(t, x_est(5,:), 'g', 'LineWidth', 1.5);
plot(t, x_est(6,:), 'b', 'LineWidth', 1.5);
ylabel('Angular velocity (rad/s)');
legend('\omega_x','\omega_y','\omega_z');
grid on;
xlabel('Time (s)');
ylim([-0.019 0.05])
