% ekf_relative_uav_ugv_velocity_noise.m
% EKF with different velocity noise levels
% Noise std: [0.01 0.05 0.1] added to relative velocity

clear; close all; clc;

alpha = 15;      
default_fs = 50;  
dt_default = 1/default_fs;

% -------------------------
% Load mat files (velocities & angular velocities)
% -------------------------
uav_mat = 'AEKF_uav.mat';
ugv_mat = 'ugv_AEKF.mat';

Su = load(uav_mat);
Sg = load(ugv_mat);

vx_uav = Su.vx_uav(:); vy_uav = Su.vy_uav(:); vz_uav = Su.vz_uav(:);
wx_uav = Su.wx_uav(:); wy_uav = Su.wy_uav(:); wz_uav = Su.wz_uav(:);

vx_ugv = Sg.vx_ugv(:); vy_ugv = Sg.vy_ugv(:); vz_ugv = Sg.vz_ugv(:);
wx_ugv = Sg.wx_ugv(:); wy_ugv = Sg.wy_ugv(:); wz_ugv = Sg.wz_ugv(:);

% -------------------------
% Load CSVs (GPS noisy)
% -------------------------
Tu = readtable('uav_data_noisy.csv');
Tg = readtable('ugv_data_noisy.csv');

gpsx_uav = Tu.gpsx_uav(:); gpsy_uav = Tu.gpsy_uav(:); gpsz_uav = Tu.gpsz_uav(:);
gpsx_ugv = Tg.gpsx_ugv(:); gpsy_ugv = Tg.gpsy_ugv(:); gpsz_ugv = Tg.gpsz_ugv(:);

dt = dt_default;
if any(strcmpi(Tu.Properties.VariableNames,'time'))
    tn = Tu.time; dt = median(diff(tn)); 
    if dt <= 0 || isnan(dt), dt = dt_default; end
end

% Build measurement arrays (relative position)
p_uav = [gpsx_uav, gpsy_uav, gpsz_uav];
p_ugv = [gpsx_ugv, gpsy_ugv, gpsz_ugv];
Nmeas = min(size(p_uav,1), size(p_ugv,1));

% Align velocity arrays
Nv = min([numel(vx_uav), numel(vx_ugv), Nmeas]);
vx_uav = vx_uav(1:Nv); vy_uav = vy_uav(1:Nv); vz_uav = vz_uav(1:Nv);
vx_ugv = vx_ugv(1:Nv); vy_ugv = vy_ugv(1:Nv); vz_ugv = vz_ugv(1:Nv);

wx_uav = wx_uav(1:Nv); wy_uav = wy_uav(1:Nv); wz_uav = wz_uav(1:Nv);
wx_ugv = wx_ugv(1:Nv); wy_ugv = wy_ugv(1:Nv); wz_ugv = wz_ugv(1:Nv);

N = Nv;
z_pos = (p_uav(1:N,:) - p_ugv(1:N,:))';  % 3xN

% Relative velocities and angular velocities (true, before adding noise)
v_rel_true = [ (vx_uav - vx_ugv)'; (vy_uav - vy_ugv)'; (vz_uav - vz_ugv)' ];  
w_rel_true = [ (wx_uav - wx_ugv)'; (wy_uav - wy_ugv)'; (wz_uav - wz_ugv)' ]; 

% Noise levels
noise_levels = [0.01, 0.05, 0.1];

% -------------------------
% Loop over noise cases
% -------------------------
for ns = 1:length(noise_levels)
    noise_std = noise_levels(ns);

    % Add Gaussian noise to velocity
    v_rel_noisy = v_rel_true + noise_std * randn(size(v_rel_true));

    % -------------------------
    % EKF Initialization
    % -------------------------
    x = zeros(6,1);
    x(1:3) = z_pos(:,1);
    x(4:6) = w_rel_true(:,1);   % angular velocity (no noise injected here)

    P = diag([10,10,1, 10,1,1]);
    Q0 = diag([0.1,0.1,0.1,0.0001,0.001,0.001]);

    R_pos = diag([1.8, 2.0, 1]);    
    R_w   = diag([0.0001, 0.0001, 0.0001]); 
    R = blkdiag(R_pos, R_w);

    H = eye(6);

    x_est = zeros(6,N);

    for k = 1:N
        % Process noise adaptivity
        omega_uav_norm = norm([wx_uav(k), wy_uav(k), wz_uav(k)]);
        Qk = Q0 .* (1 + alpha * omega_uav_norm);

        % Prediction (with noisy velocity)
        f = zeros(6,1);
        f(1:3) = v_rel_noisy(:,k);
        x_pred = x + dt * f;
        P_pred = P + Qk;

        % Measurement (true angular vel + GPS pos)
        z = [ z_pos(:,k); w_rel_true(:,k) ];
        y = z - H * x_pred;
        S = H * P_pred * H' + R;
        K = P_pred * H' / S;

        % Update
        x = x_pred + K*y;
        P = (eye(6)-K*H)*P_pred;

        x_est(:,k) = x;
    end

    % -------------------------
    % Load ground truth
    % -------------------------
    GTu = readtable('uav_data.csv');
    GTg = readtable('ugv_data.csv');

    gpsx_uavt = GTu.gpsx_uavt(1:N); gpsy_uavt = GTu.gpsy_uavt(1:N); gpsz_uavt = GTu.gpsz_uavt(1:N);
    gpsx_ugvt = GTg.gpsx_ugvt(1:N); gpsy_ugvt = GTg.gpsy_ugvt(1:N); gpsz_ugvt = GTg.gpsz_ugvt(1:N);

    wx_uavt = GTu.imugyrox_t(1:N); wy_uavt = GTu.imugyroy_t(1:N); wz_uavt = GTu.imugyroz_t(1:N);
    wx_ugvt = GTg.imugyrox_ut(1:N); wy_ugvt = GTg.imugyroy_ut(1:N); wz_ugvt = GTg.imugyroz_ut(1:N);

    p_rel_gt = [gpsx_uavt - gpsx_ugvt, gpsy_uavt - gpsy_ugvt, gpsz_uavt - gpsz_ugvt]';
    w_rel_gt = [wx_uavt - wx_ugvt, wy_uavt - wy_ugvt, wz_uavt - wz_ugvt]';

    % -------------------------
    % Compute RMSE
    % -------------------------
    err = x_est - [p_rel_gt; w_rel_gt];
    rmse_components = sqrt(mean(err.^2, 2)); % per state
    mean_rmse = mean(rmse_components);

    fprintf('\nNoise std = %.3f\n', noise_std);
    fprintf('RMSE components [dx dy dz dwx dwy dwz]:\n');
    disp(rmse_components');
    fprintf('Mean RMSE = %.6f\n', mean_rmse);
end
