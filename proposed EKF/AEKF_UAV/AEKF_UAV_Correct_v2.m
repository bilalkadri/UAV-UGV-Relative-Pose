% ekf_imu_velocity_angular_estimation_smooth.m
% Extended Kalman Filter (EKF) to estimate linear velocities (vx,vy,vz)
% and angular velocities (wx,wy,wz) and altitude z using only IMU
% accelerometer, gyroscope and barometer measurements.
% Q is adaptively tuned using IMU noise variance computed via a
% sliding window as described in the provided IMU variance notes.

clear; close all; clc;

%% ---- load data ------------------------------------------------------
csvFile = 'gps_data_noisy.csv';
T = readtable(csvFile);

% Expected column names:
% gpsx,gpsy,gpsz,gpsvx,gpsvy,gpsvz,imuaccx,imuaccy,imuaccz,
% imugyrox,imugyroy,imugyroz,barometer
acc  = [T.gpsax, T.gpsay, T.gpsaz];
gyro = [T.imugyrox, T.imugyroy, T.imugyroz];
baro = T.barometer;

Nsamples = height(T);

%% ---- sampling ------------------------------------------------------
fs = 40;            
dt = 1/fs;
time = (0:Nsamples-1)'*dt;

%% ---- EKF state definition ------------------------------------------
% state x = [vx; vy; vz; wx; wy; wz; z]
nx = 7;

% initialize state and covariance
x = zeros(nx,1);
x(7) = baro(1);            
P = diag([10 1 1 0.1 0.1 0.1 1]);

% baseline Q (Q_base) - tuned smaller for smoother velocities
Q_base = diag([1e-6, 1e-6, 1e-6, ...   % vx, vy, vz
               1e-4, 1e-4, 1e-4, ...   % wx, wy, wz
               1e-8]);                 % z

% Measurement model: z = [wx; wy; wz; z]
H = zeros(4,nx);
H(1,4) = 1; H(2,5) = 1; H(3,6) = 1; H(4,7) = 1;

%% ---- measurement noise R -------------------------------------------
initW = min(20, Nsamples);
gyro_var_init = var(gyro(1:initW,:),1,1);
baro_var_init = var(baro(1:initW),1);

R = diag([max(gyro_var_init(1),1e-8), ...
          max(gyro_var_init(2),1e-8), ...
          max(gyro_var_init(3),1e-8), ...
          max(baro_var_init,1e-8)]);

%% ---- IMU variance tuning parameters -------------------------------
Nwindow = 30;    
alpha   = 0.2;    % much smaller than before for smoother Q scaling
max_scale = 5.0; 

hover_acc_var = var(acc(1:Nwindow,:),1,1);
hover_gyro_var = var(gyro(1:Nwindow,:),1,1);
hover_acc_var(hover_acc_var==0)   = 1e-8;    
hover_gyro_var(hover_gyro_var==0) = 1e-8;

%% ---- prepare storage -----------------------------------------------
estimates = zeros(Nsamples,nx);
Q_history = zeros(Nsamples,1);
imu_ratio_history = zeros(Nsamples,1);

%% ---- process model -------------------------------------------------
process_model = @(x_in, acc_in, dt) [ ...
    x_in(1) + acc_in(1)*dt;  ... % vx
    x_in(2) + acc_in(2)*dt;  ... % vy
    x_in(3) + acc_in(3)*dt;  ... % vz
    x_in(4);                 ... % wx
    x_in(5);                 ... % wy
    x_in(6);                 ... % wz
    x_in(7) + x_in(3)*dt     ... % z
    ];

%% ---- EKF main loop -------------------------------------------------
for k = 1:Nsamples
    % --- compute sliding window variance ---
    start_idx = max(1, k-Nwindow+1);
    acc_win  = acc(start_idx:k,:);
    gyro_win = gyro(start_idx:k,:);
    var_acc  = var(acc_win,1,1);
    var_gyro = var(gyro_win,1,1);

    % compute ratios normalized by hover baseline
    R_acc = sum(var_acc)./sum(hover_acc_var);
    R_gyro = sum(var_gyro)./sum(hover_gyro_var);
    imu_ratio = max(R_acc, R_gyro);
    imu_ratio = min(imu_ratio, max_scale);    
    imu_ratio_history(k) = imu_ratio;

    % adaptive process noise
    Qk = Q_base * (1 + alpha*(imu_ratio - 1));
    Q_history(k) = mean(diag(Qk));

    % ---------- Predict ----------
    u_acc = acc(k,:);
    F = compute_F(dt);
    x_prior = process_model(x, u_acc, dt);
    P_prior = F*P*F' + Qk;

    % ---------- Update ----------
    z_meas = [gyro(k,1); gyro(k,2); gyro(k,3); baro(k)];
    y = z_meas - H*x_prior;
    S = H*P_prior*H' + R;
    K = P_prior*H'/S;
    x = x_prior + K*y;
    P = (eye(nx) - K*H)*P_prior;

    % ---------- Smooth velocities ----------
    beta = 0.9;   % smoothing factor
    if k > 1
        x(1:3) = beta * estimates(k-1,1:3)' + (1-beta) * x(1:3);
    end

    estimates(k,:) = x';
end

%% ---- plotting ------------------------------------------------------
figure('Name','Estimated Velocities');
subplot(3,1,1); plot(time, estimates(:,1),'b','Linewidth',2); grid on; ylabel('vx (m/s)'); title('Estimated vx');
subplot(3,1,2); plot(time, estimates(:,2),'g','Linewidth',2); grid on; ylabel('vy (m/s)'); title('Estimated vy');
subplot(3,1,3); plot(time, estimates(:,3),'r','Linewidth',2); grid on; xlabel('Time (s)'); ylabel('vz (m/s)'); title('Estimated vz');

figure('Name','Estimated Angular Velocities');
subplot(3,1,1); plot(time, estimates(:,4),'b','Linewidth',2); grid on; ylabel('wx (rad/s)'); title('Estimated wx');
subplot(3,1,2); plot(time, estimates(:,5),'g','Linewidth',2); grid on; ylabel('wy (rad/s)'); title('Estimated wy');
subplot(3,1,3); plot(time, estimates(:,6),'r','Linewidth',2); grid on; xlabel('Time (s)'); ylabel('wz (rad/s)'); title('Estimated wz');

% optional: plot IMU ratio history
figure('Name','IMU Variance Ratio and Q scaling');
subplot(2,1,1); plot(time, imu_ratio_history,'b','Linewidth',2); grid on; ylabel('IMU ratio'); title('IMU Variance Ratio');
subplot(2,1,2); plot(time, Q_history,'r','Linewidth',2); grid on; ylabel('mean(Q)'); xlabel('Time (s)'); title('Mean of Q over time');

%% ---- save results --------------------------------------------------
outT = array2table(estimates, 'VariableNames', {'vx','vy','vz','wx','wy','wz','z'});
outT.time = time;
writetable(outT, 'ekf_estimates_matlab.csv');
fprintf('EKF finished. Estimates saved to ekf_estimates_matlab.csv\n');

%% ---- comparison with true velocities -------------------------------
csvFile_true = 'gps_acc.csv';
Ttrue = readtable(csvFile_true);

acc_true  = [Ttrue.gpsax, Ttrue.gpsay, Ttrue.gpsaz];

vel = zeros(size(acc_true));
for i = 2:length(acc_true)
    vel(i,:) = vel(i-1,:) + acc_true(i,:) * dt;
end

figure;
subplot(311)
plot(time,vel(:,1), 'r','Linewidth',2);hold on,
plot(time, estimates(:,1),'b','Linewidth',2); grid on; ylabel('vx (m/s)');
legend('Actual vx', 'Estimated vx')
subplot(312)
plot(time,vel(:,2),'r','Linewidth',2);hold on,
plot(time, estimates(:,2),'b','Linewidth',2); grid on; ylabel('vy (m/s)');
legend('Actual vy', 'Estimated vy')
subplot(313)
plot(time,vel(:,3),'r','Linewidth',2);hold on,
plot(time, estimates(:,3),'b','Linewidth',2); grid on; ylabel('vz (m/s)');
legend('Actual vz', 'Estimated vz')

%% ---- Jacobian F ----------------------------------------------------
function F = compute_F(dt)
    F = eye(7);
    F(7,3) = dt; % dz/dvz
end
