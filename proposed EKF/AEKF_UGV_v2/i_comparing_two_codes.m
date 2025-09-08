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
% Function to run EKF (pass useGamma = true/false)
% --------------------------


%% --------------------------
% Run EKF without Gamma
% --------------------------
[x_noGamma,g_k] = runEKF(acc, gyro, wheel_slip, dt, false, 0);

%% --------------------------
% Run EKF with Gamma
% --------------------------
a_gamma = 3; % tuning parameter
[x_withGamma,g_k] = runEKF(acc, gyro, wheel_slip, dt, 1, a_gamma);


%% --------------------------
% Compute RMSE and MBE
% --------------------------
metrics = struct();

for comp = 1:3
    est_noG = x_noGamma(comp,:)';
    est_G   = x_withGamma(comp,:)';
    gt      = [vx_gt, vy_gt, vz_gt];
    gt      = gt(:,comp);

    % RMSE
    rmse_noG = sqrt(mean((est_noG - gt).^2));
    rmse_G   = sqrt(mean((est_G   - gt).^2));

    % MBE
    mbe_noG = mean(est_noG - gt);
    mbe_G   = mean(est_G   - gt);

    metrics(comp).RMSE_noGamma = rmse_noG;
    metrics(comp).RMSE_withGamma = rmse_G;
    metrics(comp).MBE_noGamma = mbe_noG;
    metrics(comp).MBE_withGamma = mbe_G;
end

%% --------------------------
% Display metrics
% --------------------------
compNames = {'Vx','Vy','Vz'};
for comp = 1:3
    fprintf('\n--- %s ---\n', compNames{comp});
    fprintf('RMSE no gamma: %.4f\n', metrics(comp).RMSE_noGamma);
    fprintf('RMSE with gamma: %.4f\n', metrics(comp).RMSE_withGamma);
    fprintf('MBE no gamma: %.4f\n', metrics(comp).MBE_noGamma);
    fprintf('MBE with gamma: %.4f\n', metrics(comp).MBE_withGamma);
end

%% --------------------------
% Plot comparison for Vx
% --------------------------
t = (0:N-1)*dt;
figure;
plot(t, vx_gt, 'k', 'LineWidth', 1); hold on;
%plot(t, x_noGamma(1,:), 'r', 'LineWidth', 0.6);
plot(t, x_withGamma(1,:), 'r', 'LineWidth', 0.5);
xlabel('Time (s)'); ylabel('Vx (m/s)');
legend('GPS (GT)','EKF with \gamma');
grid on;
title('Forward Velocity Comparison');

%% --------------------------
% Plot comparison for Vx errors
% --------------------------
vx_err_noGamma = x_noGamma(1,:)' - vx_gt;
vx_err_withGamma = x_withGamma(1,:)' - vx_gt;

figure;
subplot(211)
plot(t, vx_err_noGamma, '-.r','LineWidth',2); hold on;
yline(-0.0877,'k','Mean Error = -0.1099','Linewidth',2)
legend('No \gamma','Location','best');
xlabel('Time (s)');
ylabel('Vx Error (m/s)');

subplot(212)
plot(t, vx_err_withGamma, '-.b','LineWidth',2);hold on
yline(-0.0843,'k','Mean Error = -0.1079','Linewidth',2)
%yline(0, 'k--');
xlabel('Time (s)');
ylabel('Vx Error (m/s)');
legend('With \gamma','Location','best');
%title('Forward Velocity Error Comparison');
%ylim([-0.4 -0.1 ])
grid on;

vx_ugv = x_withGamma(1,:);
vy_ugv = x_withGamma(2,:);
vz_ugv = x_withGamma(3,:);

wx_ugv = x_withGamma(4,:);
wy_ugv = x_withGamma(5,:);
wz_ugv = x_withGamma(6,:);

figure,
subplot(311)
plot(t,vx_ugv,'r','LineWidth',2);grid on,
xlabel('Time');
ylabel('Velocity Vx');
subplot(312)
plot(t,vy_ugv,'g','LineWidth',2);grid on,
ylim([-0.3 0.3]);
xlabel('Time');
ylabel('Velocity Vy');
subplot(313)
plot(t,vz_ugv,'b','LineWidth',2);grid on,
xlabel('Time');
ylabel('Velocity Vz');
ylim([-0.3 0.3]);

figure,
subplot(311)
plot(t,wx_ugv,'r','LineWidth',2);grid on,
xlabel('Time');
ylabel('Angular Velocity wx');
subplot(312)
plot(t,wy_ugv,'g','LineWidth',2);grid on,
xlabel('Time');
ylabel('Angular Velocity wy');
subplot(313)
plot(t,wz_ugv,'b','LineWidth',2);grid on,
xlabel('Time');
ylabel('Angular Velocity wz');

vx_no_gamma = mean(vx_err_noGamma)
vx_gamma = mean(vx_err_withGamma)

save('ugv_AEKF.mat','vx_ugv','vy_ugv','vz_ugv','wx_ugv','wy_ugv','wz_ugv')


function [x_est,g_k] = runEKF(acc, gyro, wheel_slip, dt, useGamma, a_gamma)
    N = size(acc,1);
    x_est = zeros(6,N);
    x_est(1,1)=1.12;
    P = eye(6)*3;
    Q = diag([0.0006 0.0003 0.0003  0.001 0.001 0.001]);
    R = diag([0.01, 55, 0.005, 0.005, 0.005]);

    % Terrain slope estimation
    theta0 = atan2(-acc(:,1), sqrt(acc(:,2).^2 + acc(:,3).^2));
    omega_m = gyro(:,1); % yaw rate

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
        g_k(k) =0;
        if useGamma
            gamma_k = a_gamma * abs(omega_m(k)+2) * sin(theta0(k)+2);
            g_k(k)=gamma_k;
            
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





