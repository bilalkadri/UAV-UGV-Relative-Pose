% ekf_imu_velocity_angular_estimation.m
% Extended Kalman Filter (EKF) to estimate linear velocities (vx,vy,vz)
% and angular velocities (wx,wy,wz) and altitude z using only IMU
% accelerometer, gyroscope and barometer measurements.
% Q is adaptively tuned using IMU noise variance computed via a
% sliding window as described in the provided IMU variance notes.
% alpha = 0.1

clear; close all; clc;

%% ---- load data ------------------------------------------------------
% Path to CSV (assumes file is in working directory)
csvFile = 'gps_data_noisy.csv';
T = readtable(csvFile);

% Expected column names (from your CSV):
% gpsx,gpsy,gpsz,gpsvx,gpsvy,gpsvz,imuaccx,imuaccy,imuaccz,imugyrox,imugyroy,imugyroz,barometer
acc = [T.gpsax, T.gpsay, T.gpsaz];
gyro = [T.imugyrox, T.imugyroy, T.imugyroz];
baro = T.barometer;

Nsamples = height(T);

%% ---- sampling ------------------------------------------------------
fs = 40;            % assumed IMU sampling frequency (Hz)
dt = 1/fs;

time = (0:Nsamples-1)'*dt;

%% ---- EKF state definition -------------------------------------------
% state x = [vx; vy; vz; wx; wy; wz; z]
nx = 7;

% initialize state and covariance
x = zeros(nx,1);
x(7) = baro(1);            % initialize altitude to first barometer reading
P = diag([10 1 1 0.1 0.1 0.1 1]);

% baseline Q (Q_base) - tune as needed
Q_base = diag([5e-9, 0.0001, 0.1,...    
               0.0001,0.0001,0.1,...    
               0.0000001]);   
           
           Q_base = diag([5e-9, 1e-6, 0.1,...    
               0.0001,0.0001,0.1,...    
               0.0000001]);    

% Measurement model: z = [wx; wy; wz; z]
H = zeros(4,nx);
H(1,4) = 1; H(2,5) = 1; H(3,6) = 1; H(4,7) = 1;

%% ---- measurement noise R (estimated from initial window) ----------
initW = min(20, Nsamples);
acc_var_init = var(acc(1:initW,:),1,1);    % sample variance (normalizing by N)
gyro_var_init = var(gyro(1:initW,:),1,1);
baro_var_init = var(baro(1:initW),1);

% Build measurement noise covariance (for [wx wy wz z])
R = diag([max(gyro_var_init(1),1e-8), max(gyro_var_init(2),1e-8), ...
          max(gyro_var_init(3),1e-8), max(baro_var_init,1e-8)]);
      R = diag([max(gyro_var_init(1),1e-8), max(gyro_var_init(2),1e-8), ...
          1e-6, max(baro_var_init,1e-8)]);

%% ---- IMU variance tuning parameters --------------------------------
Nwindow = 30;    % sliding window size (samples)
alpha = 5;     % given
max_scale = 5.0; % clamp value

% Use first Nwindow samples as hover baseline
hover_acc_var = var(acc(1:Nwindow,:),1,1);
hover_gyro_var = var(gyro(1:Nwindow,:),1,1);
hover_acc_var(hover_acc_var==0) = 1e-8;    % avoid divide by zero
hover_gyro_var(hover_gyro_var==0) = 1e-8;

%% ---- prepare storage -----------------------------------------------
estimates = zeros(Nsamples,nx);
Q_history = zeros(Nsamples,1);
imu_ratio_history = zeros(Nsamples,1);

%% ---- helper functions (inline) -------------------------------------
% Process model: simple kinematic integration
process_model = @(x_in, acc_in, dt) [ ...
    x_in(1) + acc_in(1)*dt;  ... % vx <- vx + ax*dt
    x_in(2) + acc_in(2)*dt;  ... % vy
    x_in(3) + acc_in(3)*dt;  ... % vz
    x_in(4);                 ... % wx (random walk)
    x_in(5);                 ... % wy
    x_in(6);                 ... % wz
    x_in(7) + x_in(3)*dt     ... % z <- z + vz*dt
    ];



%% ---- EKF main loop -------------------------------------------------
for k = 1:Nsamples
    % compute sliding window variance
    start_idx = max(1, k-Nwindow+1);
    acc_win = acc(start_idx:k,:);
    gyro_win = gyro(start_idx:k,:);
    var_acc = var(acc_win,1,1);
    var_gyro = var(gyro_win,1,1);

    % compute ratios normalized by hover baseline sums
    R_acc = sum(var_acc)./sum(hover_acc_var);
    R_gyro = sum(var_gyro)./sum(hover_gyro_var);
    imu_ratio = max(R_acc, R_gyro);
    imu_ratio = min(imu_ratio, max_scale);    % clamp
    imu_ratio_history(k) = imu_ratio;

    % adaptive process noise
    Qk = Q_base * (1 + alpha*(imu_ratio - 1));
    Q_history(k) = mean(diag(Qk));

    % ---------- Predict ----------
    u_acc = acc(k,:); % accelerometer reading
    F = compute_F(dt);
    x_prior = process_model(x, u_acc, dt);
    P_prior = F*P*F' + Qk;

    % ---------- Update ----------
    z_meas = [gyro(k,1); gyro(k,2); gyro(k,3); baro(k)];
    y = z_meas - H*x_prior;                     % innovation
    S = H*P_prior*H' + R;                       % innovation covariance
    K = P_prior*H'/S;                           % Kalman gain (uses scalar division for 4x4 S)

    x = x_prior + K*y;                          % state update
    P = (eye(nx) - K*H)*P_prior;               % covariance update

    estimates(k,:) = x';
end

% % Jacobian F (df/dx) for our simple process model
% function F = compute_F(dt)
%     F = eye(7);
%     F(7,3) = dt; % dz/dvz
% end

%% ---- plotting -----------------------------------------------------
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

%% ---- save results -------------------------------------------------
outT = array2table(estimates, 'VariableNames', {'vx','vy','vz','wx','wy','wz','z'});
outT.time = time;
writetable(outT, 'ekf_estimates_matlab.csv');

fprintf('EKF finished. Estimates saved to ekf_estimates_matlab.csv\n');

vx_uav = estimates(:,1);
vy_uav = estimates(:,2);
vz_uav = estimates(:,3);

wx_uav = estimates(:,4);
wy_uav = estimates(:,5);
wz_uav = estimates(:,6);


%save('AEKF_uav.mat','vx_uav','vy_uav','vz_uav','wx_uav','wy_uav','wz_uav');

% comparison plot with true values
%% ---- load data ------------------------------------------------------
% Path to CSV (assumes file is in working directory)
csvFile_true = 'gps_acc.csv';
T = readtable(csvFile_true);

% Extract signals
acc = [T.gpsax, T.gpsay, T.gpsaz];
gyro = [T.imugyrox, T.imugyroy, T.imugyroz];
baro = T.barometer;

% Sampling rate (Hz) - adjust according to your dataset
fs = 40;            % Example: 40 Hz
dt = 1/fs;

% Initialize velocity
vel = zeros(size(acc));

% Integrate acceleration -> velocity
for i = 2:length(acc)
    vel(i,:) = vel(i-1,:) + acc(i,:) * dt;
end

% Add to table (optional)
T.velx = vel(:,1);
T.vely = vel(:,2);
T.velz = vel(:,3);

% Plot velocity
figure;
subplot(311)
plot(time,T.velx, 'r','Linewidth',2);hold on,
plot(time, estimates(:,1),'b','Linewidth',2); grid on; ylabel('vx (m/s)'); title('Estimated vx');
legend('Actual Velocity vx', 'Predicted Velocity vx')
xlabel('Time (sec)');
subplot(312)
plot(time,T.vely,'r','Linewidth',2);hold on,
plot(time, estimates(:,2),'b','Linewidth',2); grid on; ylabel('vy (m/s)'); title('Estimated vy');
legend('Actual Velocity vy', 'Predicted Velocity vy')
xlabel('Time (sec)');
subplot(313)
plot(time,T.velz,'r','Linewidth',2);hold on,
plot(time, estimates(:,3),'b','Linewidth',2); grid on; ylabel('vz (m/s)'); title('Estimated vz');
legend('Actual Velocity vz', 'Predicted Velocity vz')
xlabel('Time (sec)');
%ylim([0 600])

figure;
subplot(311)
plot(time,T.imugyrox, 'r','Linewidth',2);hold on,
plot(time, estimates(:,4),'b','Linewidth',2); grid on; ylabel('wx (rad/s)'); title('Estimated wx');
legend('Actual Angular Velocity wx', 'Predicted Angular Velocity wx')
xlabel('Time (sec)');
subplot(312)
plot(time,T.imugyroy,'r','Linewidth',2);hold on,
plot(time, estimates(:,5),'b','Linewidth',2); grid on; ylabel('wy (rad/s)'); title('Estimated wy');
legend('Actual Angular Velocity wy', 'Predicted Angular Velocity wy')
xlabel('Time (sec)');
subplot(313)
plot(time,T.imugyroz,'r','Linewidth',3);hold on,
plot(time, estimates(:,6),'b','Linewidth',2); grid on; ylabel('wz (rad/s)'); title('Estimated wz');
legend('Actual Angular Velocity wz', 'Predicted Angular Velocity wz');
xlabel('Time (sec)');
ylim([-5 5])


% Jacobian F (df/dx) for our simple process model
function F = compute_F(dt)
    F = eye(7);
    F(7,3) = dt; % dz/dvz
end

