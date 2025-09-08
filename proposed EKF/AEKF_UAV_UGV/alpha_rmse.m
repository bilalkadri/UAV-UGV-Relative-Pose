% ekf_relative_uav_ugv.m 
% Extended Kalman Filter estimating relative position and relative angular velocity
% between UAV and UGV using GPS relative position (from CSV files) and
% using velocity/angular velocity info from .mat files for the process model.
% Adaptive process noise Q: Q_k = Q0 * (1 + alpha * ||omega_uav||)

clear; close all; clc;
ticTotal = tic;

alpha = 15;      % default alpha (for single-run plots)
default_fs = 50;  % default sampling frequency (Hz)
dt_default = 1/default_fs;

% -------------------------
% Load mat files (velocities & angular velocities)
% -------------------------
uav_mat = 'AEKF_uav.mat';
ugv_mat = 'ugv_AEKF.mat';

if exist(uav_mat,'file')==2
    Su = load(uav_mat);
else
    error('File %s not found in current folder.', uav_mat);
end
if exist(ugv_mat,'file')==2
    Sg = load(ugv_mat);
else
    error('File %s not found in current folder.', ugv_mat);
end

try
    vx_uav = Su.vx_uav(:); vy_uav = Su.vy_uav(:); vz_uav = Su.vz_uav(:);
    wx_uav = Su.wx_uav(:); wy_uav = Su.wy_uav(:); wz_uav = Su.wz_uav(:);
catch
    error('Expected UAV vars not found.');
end
try
    vx_ugv = Sg.vx_ugv(:); vy_ugv = Sg.vy_ugv(:); vz_ugv = Sg.vz_ugv(:);
    wx_ugv = Sg.wx_ugv(:); wy_ugv = Sg.wy_ugv(:); wz_ugv = Sg.wz_ugv(:);
catch
    error('Expected UGV vars not found.');
end

% -------------------------
% Load CSVs (GPS noisy)
% -------------------------
Tu = readtable('uav_data_noisy.csv');
Tg = readtable('ugv_data_noisy.csv');

% UAV GPS
if any(strcmpi(Tu.Properties.VariableNames,'gpsx_uav'))
    gpsx_uav = Tu.gpsx_uav; gpsy_uav = Tu.gpsy_uav; gpsz_uav = Tu.gpsz_uav;
else
    nums = varfun(@isnumeric, Tu, 'OutputFormat','uniform');
    idx = find(nums,3);
    gpsx_uav = Tu{:, idx(1)}; gpsy_uav = Tu{:, idx(2)}; gpsz_uav = Tu{:, idx(3)};
end
% UGV GPS
if any(strcmpi(Tg.Properties.VariableNames,'gpsx_ugv'))
    gpsx_ugv = Tg.gpsx_ugv; gpsy_ugv = Tg.gpsy_ugv; gpsz_ugv = Tg.gpsz_ugv;
else
    nums = varfun(@isnumeric, Tg, 'OutputFormat','uniform');
    idx = find(nums,3);
    gpsx_ugv = Tg{:, idx(1)}; gpsy_ugv = Tg{:, idx(2)}; gpsz_ugv = Tg{:, idx(3)};
end

dt = dt_default;

% Build measurement arrays (relative position)
p_uav = [gpsx_uav(:), gpsy_uav(:), gpsz_uav(:)];
p_ugv = [gpsx_ugv(:), gpsy_ugv(:), gpsz_ugv(:)];
Nmeas = min(size(p_uav,1), size(p_ugv,1));
p_uav = p_uav(1:Nmeas,:); p_ugv = p_ugv(1:Nmeas,:);
z_pos = (p_uav - p_ugv)';   % 3 x Nmeas

Nv = min([numel(vx_uav), numel(vy_uav), numel(vz_uav), ...
          numel(vx_ugv), numel(vy_ugv), numel(vz_ugv), Nmeas]);
vx_uav = vx_uav(1:Nv); vy_uav = vy_uav(1:Nv); vz_uav = vz_uav(1:Nv);
vx_ugv = vx_ugv(1:Nv); vy_ugv = vy_ugv(1:Nv); vz_ugv = vz_ugv(1:Nv);
wx_uav = wx_uav(1:Nv); wy_uav = wy_uav(1:Nv); wz_uav = wz_uav(1:Nv);
wx_ugv = wx_ugv(1:Nv); wy_ugv = wy_ugv(1:Nv); wz_ugv = wz_ugv(1:Nv);

N = min(Nv, Nmeas);
z_pos = z_pos(:,1:N);

v_rel = [ (vx_uav(1:N) - vx_ugv(1:N))'; ...
          (vy_uav(1:N) - vy_ugv(1:N))'; ...
          (vz_uav(1:N) - vz_ugv(1:N))' ];
w_rel_meas = [ (wx_uav(1:N) - wx_ugv(1:N))'; ...
               (wy_uav(1:N) - wy_ugv(1:N))'; ...
               (wz_uav(1:N) - wz_ugv(1:N))' ];

% -------------------------
% EKF Initialization
% -------------------------
x = zeros(6,1);
x(1:3) = z_pos(:,1);
x(4:6) = w_rel_meas(:,1);

P = diag([10,10,1, 10,1,1]);
Q0 = diag([0.1,0.1,0.1, 0.0001,0.001,0.001]);

R_pos = diag([1.8,2.0,1]);
R_w   = diag([2e-9,0.07,0.05]);
R = blkdiag(R_pos, R_w);
H = [eye(3), zeros(3); zeros(3), eye(3)];

x_est = zeros(6,N);
P_trace = zeros(6,N);
z_store = zeros(6,N);
iter_times = zeros(N,1);

% --- arrays for plotting Qk vs omega_uav_norm
omega_norm_store = zeros(N,1);
Qk_diag_store = zeros(6,N);

gate_thresh = 13;

% -------------------------
% EKF loop (single run for alpha=15)
% -------------------------
for k = 1:N
    dt_k = dt;

    omega_uav_norm = norm([wx_uav(k), wy_uav(k), wz_uav(k)]);
    Qk = Q0 .* (1 + alpha * omega_uav_norm);

    omega_norm_store(k) = omega_uav_norm;
    Qk_diag_store(:,k) = diag(Qk);

    f = zeros(6,1);
    f(1:3) = v_rel(:,k);
    f(4:6) = 0;
    x_pred = x + dt_k * f;

    F = eye(6);
    P_pred = F*P*F' + Qk;

    z = [z_pos(:,k); w_rel_meas(:,k)];
    z_store(:,k) = z;

    y = z - H*x_pred;
    S = H*P_pred*H' + R;

    maha = real(y' / S * y);
    if maha > gate_thresh
        R_infl = R * (1 + 0.02*(maha/gate_thresh));
        S = H*P_pred*H' + R_infl;
    end

    K = P_pred * H' / S;
    x = x_pred + K*y;
    P = (eye(6)-K*H)*P_pred;

    x_est(:,k) = x;
    P_trace(:,k) = diag(P);
end

% -------------------------
% Plot mean(Qk) vs omega_uav_norm for different alpha values
% -------------------------
alpha_vals = [13,14,15,16,17];   % alpha values to test
Qk_means_all = zeros(length(alpha_vals), N);

figure; hold on;
colors = lines(length(alpha_vals)); % distinct colors

for a = 1:length(alpha_vals)
    alpha_test = alpha_vals(a);

    % recompute Qk for this alpha across time
    Qk_diag_store_tmp = zeros(6,N);
    for k = 1:N
        omega_uav_norm = omega_norm_store(k);
        Qk_tmp = Q0 .* (1 + alpha_test * omega_uav_norm);
        Qk_diag_store_tmp(:,k) = diag(Qk_tmp);
    end

    % mean across diagonals
    Qk_means_all(a,:) = mean(Qk_diag_store_tmp,1);

    % plot
    plot(omega_norm_store, Qk_means_all(a,:), '.', ...
        'Color', colors(a,:), 'DisplayName', sprintf('\\alpha = %d', alpha_test));
end

xlabel('||\omega_{uav}|| (rad/s)');
ylabel('mean(diag(Q_k))');
title('mean(Q_k) vs. UAV angular velocity norm for different \alpha');
grid on;
legend('show','Location','best');

% ==========================================================
% Compute mean RMSE of relative position for each alpha
% ==========================================================
rmse_vals = zeros(length(alpha_vals),1);

for a = 1:length(alpha_vals)
    alpha_test = alpha_vals(a);

    % Reinitialize EKF for each alpha
    x = zeros(6,1);
    x(1:3) = z_pos(:,1);
    x(4:6) = w_rel_meas(:,1);
    P = diag([10,10,1, 10,1,1]);

    x_est_tmp = zeros(6,N);

    for k = 1:N
        dt_k = dt;

        % Adaptive Q for this alpha
        omega_uav_norm = norm([wx_uav(k), wy_uav(k), wz_uav(k)]);
        Qk = Q0 .* (1 + alpha_test * omega_uav_norm);

        % Prediction
        f = zeros(6,1);
        f(1:3) = v_rel(:,k);
        f(4:6) = 0;
        x_pred = x + dt_k * f;

        F = eye(6);
        P_pred = F*P*F' + Qk;

        % Measurement update
        z = [z_pos(:,k); w_rel_meas(:,k)];
        y = z - H*x_pred;
        S = H*P_pred*H' + R;

        maha = real(y' / S * y);
        if maha > gate_thresh
            R_infl = R * (1 + 0.02*(maha/gate_thresh));
            S = H*P_pred*H' + R_infl;
        end

        K = P_pred * H' / S;
        x = x_pred + K*y;
        P = (eye(6)-K*H)*P_pred;

        x_est_tmp(:,k) = x;
    end

    % ---- Compute RMSE (only relative position x,y,z) ----
    pos_err = x_est_tmp(1:3,:) - z_pos(:,1:N);
    rmse = sqrt(mean(sum(pos_err.^2,1))); % root mean square of 3D error
    rmse_vals(a) = rmse;
end

% -------------------------
% Plot RMSE vs alpha
% -------------------------
figure;
plot(alpha_vals, rmse_vals,'b','LineWidth',1.8,'MarkerSize',8);
xlabel('\alpha'); ylabel('Mean RMSE of relative position (m)');
title('Mean 3D RMSE vs. \alpha');
grid on;
