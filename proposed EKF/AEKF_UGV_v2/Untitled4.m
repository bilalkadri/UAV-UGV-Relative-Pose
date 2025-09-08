% EKF_3D_velocity_angular.m
% Extended Kalman Filter to estimate 3D body-frame velocity (vx,vy,vz)
% and angular velocity (wx,wy,wz) from IMU (accel+gyro) and wheel encoder.
% Assumes CSV has columns:
% imugyrox, imugyroy, imugyroz, encoder_velocity, encoder_velocity_slip, imuax, imuay, imuaz
% Sampling time dt = 0.1 s
% -------------------------------------------------------------------------
clear; close all; clc;

%% === USER SETTINGS ===
csvfile = 'ugv_data_with_accelerations.csv';   % <- set your csv filename/path here
dt = 0.01;

% Base process noise magnitudes (tunable)
qv_base = 0.05;      % base variance for velocity states (m^2/s^4 scaled later)
qw_base = 1e-4;      % base variance for angular velocity states
qbg_base = 1e-6;     % base variance for gyro bias random walk

% Measurement noise covariances (tunable based on sensor specs)
R_enc = 0.5^2;       % variance of encoder velocity (m^2/s^2)
R_gyro = (0.01)^2;   % variance of gyro measurement (rad^2/s^2)

% Adaptive tuning gains (novelty)
alpha_slip = 5.0;    % scales how strongly encoder slip inflates process noise for velocity
beta_w = 10.0;       % scales how angular rate inflates process noise for angular velocity

%% === Read data ===
T = readtable(csvfile);
% support different possible column names (case-insensitive)
T.Properties.VariableNames = matlab.lang.makeValidName(T.Properties.VariableNames);
% Map names
gcol = @(n) find(contains(lower(T.Properties.VariableNames),lower(n), 'IgnoreCase', true),1);
igx = gcol('imugyrox'); igy = gcol('imugyroy'); igz = gcol('imugyroz');
enc = gcol('encoder_velocity'); enc_slip = gcol('encoder_velocity_slip');
axc = gcol('imuax'); ayc = gcol('imuay'); azc = gcol('imuaz');

if any(cellfun(@isempty,{igx,igy,igz,enc,enc_slip,axc,ayc,azc}))
    error('Could not find all required columns in CSV. Check column names.');
end

gyro = [T{:,igx}, T{:,igy}, T{:,igz}];   % rad/s
acc  = [T{:,axc}, T{:,ayc}, T{:,azc}];   % m/s^2 (assumed body frame)
enc_v = T{:,enc};
enc_slip_v = T{:,enc_slip};

N = size(gyro,1);

%% === State and Covariance Initialization ===
% State vector x = [vx; vy; vz; wx; wy; wz; bgx; bgy; bgz]
nx = 9;
x_est = zeros(nx, N);
P = eye(nx) * 0.1;    % initial covariance

% Initial state from first measurements
x = zeros(nx,1);
x(1:3) = [enc_v(1); 0; 0];   % initialize forward velocity from encoder, others zero
x(4:6) = gyro(1,:)';          % init angular velocity from first gyro sample
x(7:9) = 0;                   % initial gyro bias guess

x_est(:,1) = x;

%% Pre-allocate logs
xlog = zeros(nx,N);
xlog(:,1)=x;

% gravity in body frame assumption: sensor mounted flat so g along -z body
g_body = [0;0;9.81];

%% Main EKF loop
for k = 2:N
    % control input: measured accelerations (body frame)
    a_meas = acc(k,:)' ;
    gyro_meas = gyro(k,:)';
    enc_meas = enc_v(k);
    slip_k = abs(enc_slip_v(k));

    % --- Predict step ---
    % Process model  (discrete-time)
    % vx_{k+1} = vx_k + (a_x_meas) * dt
    % vy_{k+1} = vy_k + (a_y_meas) * dt
    % vz_{k+1} = vz_k + (a_z_meas - g) * dt   (assume accel includes gravity)
    % wx,wy,wz follow random walk (constant)
    % bgx,bgy,bgz follow random walk (bias)

    f = zeros(nx,1);
    f(1:3) = x(1:3) + (a_meas - g_body) * dt;   % body-frame velocity integration
    f(4:6) = x(4:6);                            % angular velocity random-walk
    f(7:9) = x(7:9);                            % gyro biases random-walk

    % Jacobian F = df/dx
    F = eye(nx);
    % derivative of velocity at next step wrt previous velocity is identity
    % no cross-terms here because accelerations are treated as input

    % Adaptive (time-varying) process noise Q (novelty)
    % Increase velocity process noise when encoder slip grows (less trust in wheel)
    qv_scale = 1 + alpha_slip * slip_k;   % >=1
    Qv = (qv_base == qv_base) * qv_scale * eye(3); %#ok<NASGU>
    % For readability, define Q blocks
    Q = zeros(nx);
    Q(1:3,1:3) = qv_base * qv_scale * eye(3);

    % Increase angular process noise when measured angular rates are large (fast maneuvers)
    w_mag = norm(gyro_meas);
    qw_scale = 1 + beta_w * (w_mag/10);  % normalize by 10 rad/s for scale
    Q(4:6,4:6) = qw_base * qw_scale * eye(3);

    % biases random walk
    Q(7:9,7:9) = qbg_base * eye(3);

    % Predict
    x = f;
    P = F*P*F' + Q;

    % --- Measurement update ---
    % Measurements: z = [gyro_meas; enc_meas]
    z = [gyro_meas; enc_meas];

    % Measurement model h(x):
    % gyro measurement = w + bg + noise
    % encoder measurement = vx + noise (assume encoder measures body x velocity)
    h = [ x(4)+x(7);
          x(5)+x(8);
          x(6)+x(9);
          x(1) ];

    % Jacobian H (4 x 9)
    H = zeros(4,nx);
    % gyro wrt w and bg
    H(1,4) = 1; H(1,7) = 1;
    H(2,5) = 1; H(2,8) = 1;
    H(3,6) = 1; H(3,9) = 1;
    % encoder wrt vx
    H(4,1) = 1;

    % Measurement noise R (4x4)
    R = zeros(4);
    R(1,1)=R_gyro; R(2,2)=R_gyro; R(3,3)=R_gyro; R(4,4)=R_enc;

    % Kalman gain
    S = H*P*H' + R;
    K = P*H'/S;

    % Update
    y = z - h;   % innovation
    x = x + K*y;
    P = (eye(nx) - K*H)*P;

    % Log
    xlog(:,k)=x;
end

%% === Plots ===
time = (0:N-1)' * dt;

% Plot velocities
figure('Name','Velocity Estimates','NumberTitle','off');
subplot(3,1,1);
plot(time, xlog(1,:)); hold on; plot(time, enc_v, ':'); grid on;
ylabel('vx (m/s)'); legend('est vx','encoder');
subplot(3,1,2);
plot(time, xlog(2,:)); grid on; ylabel('vy (m/s)'); legend('est vy');
subplot(3,1,3);
plot(time, xlog(3,:)); grid on; ylabel('vz (m/s)'); xlabel('time (s)'); legend('est vz');

% Plot angular velocities
figure('Name','Angular Velocity Estimates','NumberTitle','off');
subplot(3,1,1);
plot(time, xlog(4,:)); hold on; plot(time, gyro(:,1),':'); grid on; ylabel('wx (rad/s)'); legend('est','meas');
subplot(3,1,2);
plot(time, xlog(5,:)); hold on; plot(time, gyro(:,2),':'); grid on; ylabel('wy (rad/s)'); legend('est','meas');
subplot(3,1,3);
plot(time, xlog(6,:)); hold on; plot(time, gyro(:,3),':'); grid on; ylabel('wz (rad/s)'); xlabel('time (s)'); legend('est','meas');

% Plot gyro bias estimates
figure('Name','Estimated Gyro Biases','NumberTitle','off');
plot(time, xlog(7:9,:)'); grid on; xlabel('time (s)'); ylabel('bias (rad/s)'); legend('bgx','bgy','bgz');

%% === End ===
fprintf('EKF finished. Plots generated.\n');

% Notes:
% 1) If imu z includes g, we subtract g_body (9.81) before integrating. If your
%    accel data already had gravity removed, set g_body = [0;0;0].
% 2) Tuning knobs: qv_base, qw_base, qbg_base, R_enc, R_gyro, alpha_slip, beta_w.
% 3) Novelty: process noise Q is adaptively inflated when encoder slip increases
%    (we trust wheel odometry less) and when angular rates are large (allowing
%    more uncertain dynamics during aggressive maneuvers).
% 4) This filter assumes velocities are expressed in the sensor/body frame.
%    If you need inertial-frame velocities you must provide orientation (e.g., from AHRS).
