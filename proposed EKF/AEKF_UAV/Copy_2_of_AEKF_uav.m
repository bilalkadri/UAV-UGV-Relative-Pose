% ekf_imu_velocity_angular_with_zupt.m
% EKF for [vx vy vz wx wy wz z] using IMU (acc, gyro) + barometer,
% plus ZUPT pseudo-measurements during detected hover to constrain velocities.

clear; close all; clc;

%% ---- load noisy IMU data used by EKF -------------------------------
csvFile = 'uav_data_noisy.csv';
Tnoisy = readtable(csvFile);

% Columns expected:
% gpsx,gpsy,gpsz,gpsvx,gpsvy,gpsvz,imuaccx,imuaccy,imuaccz,imugyrox,imugyroy,imugyroz,barometer
acc_noisy  = [Tnoisy.imuaccx, Tnoisy.imuaccy, Tnoisy.imuaccz];
gyro_noisy = [Tnoisy.imugyrox, Tnoisy.imugyroy, Tnoisy.imugyroz];
baro_noisy = Tnoisy.barometer;

Nsamples = height(Tnoisy);

%% ---- sampling -------------------------------------------------------
fs = 40;            % IMU sampling freq (Hz)
dt = 1/fs;
time = (0:Nsamples-1)' * dt;

%% ---- state and cov initialization ----------------------------------
% state x = [vx; vy; vz; wx; wy; wz; z]
nx = 7;
x = zeros(nx,1);
x(7) = baro_noisy(1);   % init altitude
P = diag([3^2, 3^2, 3^2, 0.3^2, 0.3^2, 0.3^2, 2^2]);

% Baseline process noise - tune for responsiveness
Q_base = diag([0.10, 0.10, 0.15, 5e-4, 5e-4, 8e-4, 0.01]);

% Measurement model for gyro+baro: z_gb = [wx; wy; wz; z]
H_gb = zeros(4, nx);
H_gb(1,4) = 1; H_gb(2,5) = 1; H_gb(3,6) = 1; H_gb(4,7) = 1;

%% ---- measurement noise R (initial estimate from first window) ------
initW = min(60, Nsamples);
acc_var_init  = var(acc_noisy(1:initW,:), 1, 1);
gyro_var_init = var(gyro_noisy(1:initW,:),1, 1);
baro_var_init = var(baro_noisy(1:initW), 1);

R_gb = diag([ max(gyro_var_init(1),1e-6), max(gyro_var_init(2),1e-6), ...
              max(gyro_var_init(3),1e-6), max(baro_var_init,1e-2) ]);

%% ---- adaptive IMU variance scaling ---------------------------------
Nwindow   = 30;
alpha     = 0.2;
max_scale = 5.0;

hover_acc_var  = var(acc_noisy(1:Nwindow,:), 1, 1);  hover_acc_var(hover_acc_var==0)=1e-8;
hover_gyro_var = var(gyro_noisy(1:Nwindow,:),1, 1);  hover_gyro_var(hover_gyro_var==0)=1e-8;

%% ---- ZUPT detection parameters -------------------------------------
g = 9.81;                     % assumed gravity magnitude (m/s^2)
acc_thresh  = 0.35;           % allowable deviation from g (m/s^2) -> adjust
gyro_thresh = 0.05;           % small rotational motion threshold (rad/s) -> adjust
min_zupt_samples = round(0.15 * fs); % require this many consecutive samples to confirm hover (e.g., 0.15s)

% ZUPT measurement model: z_zupt = [vx; vy; vz] ≈ [0;0;0]
H_zupt = zeros(3, nx);
H_zupt(1,1) = 1; H_zupt(2,2) = 1; H_zupt(3,3) = 1;
R_zupt = diag([0.05, 0.05, 0.05]);   % trust on-zero velocity during ZUPT (adjust)

%% ---- storage -------------------------------------------------------
estimates = zeros(Nsamples, nx);
Q_history = zeros(Nsamples,1);
imu_ratio_history = zeros(Nsamples,1);

zupt_counter = 0;
in_zupt = false;

%% ---- process model -------------------------------------------------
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
    % --- sliding-window IMU variance (for adaptive Q) -------------
    start_idx = max(1, k - Nwindow + 1);
    acc_win = acc_noisy(start_idx:k,:);
    gyro_win = gyro_noisy(start_idx:k,:);
    var_acc = var(acc_win,1,1);
    var_gyro = var(gyro_win,1,1);

    R_acc = sum(var_acc) ./ sum(hover_acc_var);
    R_gyro = sum(var_gyro) ./ sum(hover_gyro_var);
    imu_ratio = min(max(R_acc, R_gyro), max_scale);
    imu_ratio_history(k) = imu_ratio;

    Qk = Q_base * (1 + alpha*(imu_ratio - 1));
    Q_history(k) = mean(diag(Qk));

    % ---------- Predict -------------------------------------------
    u_acc = acc_noisy(k,:);
    F = compute_F(dt);
    x_prior = process_model(x, u_acc, dt);
    P_prior = F * P * F' + Qk;

    % ---------- Measurement Update: Gyro + Barometer -------------
    z_gb = [gyro_noisy(k,1); gyro_noisy(k,2); gyro_noisy(k,3); baro_noisy(k)];
    y_gb = z_gb - H_gb * x_prior;
    S_gb = H_gb * P_prior * H_gb' + R_gb;
    K_gb = (P_prior * H_gb') / S_gb;
    x_post = x_prior + K_gb * y_gb;
    P_post = (eye(nx) - K_gb * H_gb) * P_prior * (eye(nx) - K_gb * H_gb)' + K_gb * R_gb * K_gb'; % Joseph form

    % ---------- ZUPT detection (hover) ----------------------------
    acc_mag = norm(acc_noisy(k,:));
    gyro_mag = norm(gyro_noisy(k,:));

    if (abs(acc_mag - g) <= acc_thresh) && (gyro_mag <= gyro_thresh)
        zupt_counter = zupt_counter + 1;
    else
        zupt_counter = 0;
    end

    if zupt_counter >= min_zupt_samples
        % Confirmed ZUPT window: apply velocity pseudo-measurement
        in_zupt = true;
        z_zupt = [0;0;0];              % measured velocity ~ 0
        y_zupt = z_zupt - H_zupt * x_post;
        S_zupt = H_zupt * P_post * H_zupt' + R_zupt;
        K_zupt = (P_post * H_zupt') / S_zupt;
        x_post = x_post + K_zupt * y_zupt;
        P_post = (eye(nx) - K_zupt * H_zupt) * P_post * (eye(nx) - K_zupt * H_zupt)' + K_zupt * R_zupt * K_zupt';
    else
        in_zupt = false;
    end

    % Save results for next iteration
    x = x_post;
    P = P_post;

    estimates(k,:) = x.';
end

%% ---- save estimates ------------------------------------------------
outT = array2table(estimates, 'VariableNames', {'vx','vy','vz','wx','wy','wz','z'});
outT.time = time;
writetable(outT, 'ekf_estimates_zupt_matlab.csv');
fprintf('EKF+ZUPT finished. Estimates saved to ekf_estimates_zupt_matlab.csv\n');

%% ---- optional comparison with true data (integrated velocities) ---
% Load true data (noisy? or ground truth file)
csvFile_true = 'uav_data.csv';
Ttrue = readtable(csvFile_true);

acc_true = [Ttrue.imuaccx, Ttrue.imuaccy, Ttrue.imuaccz];
gyro_true = [Ttrue.imugyrox, Ttrue.imugyroy, Ttrue.imugyroz];
baro_true = Ttrue.barometer;

% Integrate acceleration to get "true" velocity (simple integration)
vel_true = zeros(size(acc_true));
for i = 2:size(acc_true,1)
    vel_true(i,:) = vel_true(i-1,:) + acc_true(i,:) * dt;
end

% Plot comparisons
figure('Name','Velocity comparison (ZUPT EKF)');
subplot(3,1,1)
plot(time, vel_true(:,1), 'r', 'LineWidth', 1.5); hold on;
plot(time, estimates(:,1), 'b', 'LineWidth', 1.5); grid on;
ylabel('vx (m/s)'); title('vx: True (red) vs EKF+ZUPT (blue)');
legend('True vx','EKF+ZUPT vx');

subplot(3,1,2)
plot(time, vel_true(:,2), 'r', 'LineWidth', 1.5); hold on;
plot(time, estimates(:,2), 'b', 'LineWidth', 1.5); grid on;
ylabel('vy (m/s)'); title('vy: True vs EKF+ZUPT');
legend('True vy','EKF+ZUPT vy');

subplot(3,1,3)
plot(time, vel_true(:,3), 'r', 'LineWidth', 1.5); hold on;
plot(time, estimates(:,3), 'b', 'LineWidth', 1.5); grid on;
ylabel('vz (m/s)'); xlabel('Time (s)'); title('vz: True vs EKF+ZUPT');
legend('True vz','EKF+ZUPT vz');

figure('Name','Angular rates and altitude');
subplot(3,1,1)
plot(time, gyro_true(:,1), 'r', 'LineWidth', 1.2); hold on;
plot(time, estimates(:,4), 'b', 'LineWidth', 1.2); grid on;
ylabel('wx (rad/s)'); title('wx: True gyro vs EKF');

subplot(3,1,2)
plot(time, gyro_true(:,2), 'r', 'LineWidth', 1.2); hold on;
plot(time, estimates(:,5), 'b', 'LineWidth', 1.2); grid on;
ylabel('wy (rad/s)'); title('wy: True gyro vs EKF');

subplot(3,1,3)
plot(time, baro_true, 'r', 'LineWidth', 1.2); hold on;
plot(time, estimates(:,7), 'b', 'LineWidth', 1.2); grid on;
ylabel('z (m)'); xlabel('Time (s)'); title('Altitude: barometer vs EKF z');

function F = compute_F(dt)
    F = eye(7);
    F(7,3) = dt; % dz/dvz
end
