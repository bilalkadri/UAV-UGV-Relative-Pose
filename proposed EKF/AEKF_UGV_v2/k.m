%% EKF Comparison: Without vs With Terrain Compensation (Gamma term)

clear; clc; close all;

%% Load data
data = readtable('ugv_data_with_accelerations.csv');

% Sensors
gyro = [data.imugyrox, data.imugyroy, data.imugyroz]; % rad/s
acc  = [data.imuax,    data.imuay,    data.imuaz];    % m/s^2
wheel_slip = data.encoder_velocity_slip;              % m/s

% Ground truth velocities from GPS
vx_gt = data.gpsvx;
vy_gt = data.gpsvy;
vz_gt = data.gpsvz;

dt = 0.1;
N  = height(data);

%% --------------------------
% Run EKF without Gamma
% --------------------------
[x_noGamma,~] = runEKF(acc, gyro, wheel_slip, dt, false, 0);

%% --------------------------
% Run EKF with Gamma
% --------------------------
a_gamma = 3; % tuning parameter
[x_withGamma,g_k] = runEKF(acc, gyro, wheel_slip, dt, 1, a_gamma);

%% --------------------------
% Plot all velocity and angular velocity comparisons (With Gamma)
% --------------------------
t = (0:N-1)*dt;

varNames = {'Vx','Vy','Vz','\omega_x','\omega_y','\omega_z'};
units    = {'m/s','m/s','m/s','rad/s','rad/s','rad/s'};

% Ground truth angular velocities from gyro (for plotting)
wx_gt = gyro(:,1);
wy_gt = gyro(:,2);
wz_gt = gyro(:,3);

% Create a figure for each component
for i = 1:6
    figure;
    hold on; grid on;
    if i <= 3
        % Velocity plots with GPS ground truth
        plot(t, [vx_gt vy_gt vz_gt]( :, i ), 'k', 'LineWidth', 1.2);
        plot(t, x_withGamma(i,:), 'b', 'LineWidth', 1);
        legend('GPS (GT)', sprintf('EKF with \\gamma (%s)', varNames{i}), 'Location','best');
    else
        % Angular velocity plots with gyro as reference
        plot(t, [wx_gt wy_gt wz_gt]( :, i-3 ), 'k', 'LineWidth', 1.2);
        plot(t, x_withGamma(i,:), 'b', 'LineWidth', 1);
        legend('Gyro (Ref)', sprintf('EKF with \\gamma (%s)', varNames{i}), 'Location','best');
    end
    xlabel('Time (s)');
    ylabel(sprintf('%s (%s)', varNames{i}, units{i}));
    title(sprintf('%s Comparison (With Gamma)', varNames{i}));
end

%% --------------------------
% EKF function
% --------------------------
function [x_est,g_k] = runEKF(acc, gyro, wheel_slip, dt, useGamma, a_gamma)
    N = size(acc,1);
    x_est = zeros(6,N);
    x_est(1,1)=1;
    P = eye(6)*0.1;
    Q = diag([0.00005 0.00002 0.00002  0.000001 0.000001 0.000001]);
    R = diag([0.01, 55, 0.005, 0.005, 0.005]);

    % Terrain slope estimation
    theta0 = atan2(-acc(:,1), sqrt(acc(:,2).^2 + acc(:,3).^2));
    omega_m = gyro(:,1); % yaw rate

    g_k = zeros(N,1);
    for k = 2:N
        % Prediction
        x_prev = x_est(:,k-1);
        vx_pred = x_prev(1) + acc(k-1,1)*dt;
        vy_pred = x_prev(2) + acc(k-1,2)*dt;
        vz_pred = x_prev(3) + acc(k-1,3)*dt;
        wx_pred = x_prev(4);
        wy_pred = x_prev(5);
        wz_pred = x_prev(6);
        x_pred = [vx_pred; vy_pred; vz_pred; wx_pred; wy_pred; wz_pred];
        F = eye(6);
        P_pred = F*P*F' + Q;

        % Measurement vector
        z = [acc(k,1);
             wheel_slip(k);
             gyro(k,1);
             gyro(k,2);
             gyro(k,3)];

        % Jacobian
        H = [1/dt 0 0 0 0 0;
             1     0 0 0 0 0;
             0     0 0 1 0 0;
             0     0 0 0 1 0;
             0     0 0 0 0 1];

        % Terrain compensation
        gamma_k = 0;
        if useGamma
            gamma_k = a_gamma * abs(omega_m(k)+2) * sin(theta0(k)+2);
            g_k(k) = gamma_k;
        end

        % Predicted measurement
        z_pred = [(x_pred(1)-x_prev(1))/dt;
                  x_pred(1) - gamma_k;
                  x_pred(4);
                  x_pred(5);
                  x_pred(6)];

        % Update
        y = z - z_pred;
        S = H*P_pred*H' + R;
        K = P_pred*H'/S;
        x_est(:,k) = x_pred + K*y;
        P = (eye(6)-K*H)*P_pred;
    end
end
