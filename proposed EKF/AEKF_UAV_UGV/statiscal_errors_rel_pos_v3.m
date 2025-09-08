% ekf_relative_uav_ugv.m
% Extended Kalman Filter estimating relative position and relative angular velocity
% between UAV and UGV using GPS relative position (from CSV files) and
% using velocity/angular velocity info from .mat files for the process model.
% Adaptive process noise Q: Q_k = Q0 * (1 + alpha * ||omega_uav||), alpha=0.1

clear; close all; clc;
ticTotal = tic;

alpha = 15;      % adaptive Q tuning factor
default_fs = 50;  % default sampling frequency (Hz) if no timestamps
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
    error('Expected UAV variables not found.');
end
try
    vx_ugv = Sg.vx_ugv(:); vy_ugv = Sg.vy_ugv(:); vz_ugv = Sg.vz_ugv(:);
    wx_ugv = Sg.wx_ugv(:); wy_ugv = Sg.wy_ugv(:); wz_ugv = Sg.wz_ugv(:);
catch
    error('Expected UGV variables not found.');
end

% -------------------------
% Load CSVs (GPS noisy)
% -------------------------
uav_csv = 'uav_data_noisy.csv';
ugv_csv = 'ugv_data_noisy.csv';

if exist(uav_csv,'file')~=2 || exist(ugv_csv,'file')~=2
    error('CSV files not found.');
end

Tu = readtable(uav_csv);
Tg = readtable(ugv_csv);

try
    gpsx_uav = Tu{:, 'gpsx_uav'}; gpsy_uav = Tu{:, 'gpsy_uav'}; gpsz_uav = Tu{:, 'gpsz_uav'};
catch
    error('Could not extract UAV GPS columns.');
end
try
    gpsx_ugv = Tg{:, 'gpsx_ugv'}; gpsy_ugv = Tg{:, 'gpsy_ugv'}; gpsz_ugv = Tg{:, 'gpsz_ugv'};
catch
    error('Could not extract UGV GPS columns.');
end

dt = dt_default;
time_fields = {'time','t','timestamp','ts'};
if any(ismember(lower(Tu.Properties.VariableNames), time_fields))
    tn = Tu{:, find(ismember(lower(Tu.Properties.VariableNames), time_fields),1)};
    dt = median(diff(tn));
    if dt <= 0 || isnan(dt), dt = dt_default; end
end

p_uav = [gpsx_uav(:), gpsy_uav(:), gpsz_uav(:)];
p_ugv = [gpsx_ugv(:), gpsy_ugv(:), gpsz_ugv(:)];

Nmeas = min(size(p_uav,1), size(p_ugv,1));
p_uav = p_uav(1:Nmeas,:); p_ugv = p_ugv(1:Nmeas,:);
z_pos = (p_uav - p_ugv)';   % 3 x Nmeas

Nv = min([numel(vx_uav), numel(vy_uav), numel(vz_uav), numel(vx_ugv), numel(vy_ugv), numel(vz_ugv), Nmeas]);
vx_uav = vx_uav(1:Nv); vy_uav = vy_uav(1:Nv); vz_uav = vz_uav(1:Nv);
vx_ugv = vx_ugv(1:Nv); vy_ugv = vy_ugv(1:Nv); vz_ugv = vz_ugv(1:Nv);
wx_uav = wx_uav(1:Nv); wy_uav = wy_uav(1:Nv); wz_uav = wz_uav(1:Nv);
wx_ugv = wx_ugv(1:Nv); wy_ugv = wy_ugv(1:Nv); wz_ugv = wz_ugv(1:Nv);

N = min(Nv, Nmeas);
z_pos = z_pos(:,1:N);

v_rel = [ (vx_uav(1:N) - vx_ugv(1:N))'; (vy_uav(1:N) - vy_ugv(1:N))'; (vz_uav(1:N) - vz_ugv(1:N))' ];
w_rel_meas = [ (wx_uav(1:N) - wx_ugv(1:N))'; (wy_uav(1:N) - wy_ugv(1:N))'; (wz_uav(1:N) - wz_ugv(1:N))' ];

% -------------------------
% EKF Initialization
% -------------------------
x = zeros(6,1);
x(1:3) = z_pos(:,1);
x(4:6) = w_rel_meas(:,1);

P = diag([10,10,1, 10,1,1]);
Q0 = diag([0.1, 0.1, 0.1, 0.0001, 0.001, 0.001]);
R_pos = diag([1.8, 2.0, 1]);
R_w   = diag([0.000000002, 0.07, 0.05]);
R = blkdiag(R_pos, R_w);
H = [eye(3), zeros(3); zeros(3), eye(3)];

x_est = zeros(6,N);
P_trace = zeros(6,N);
z_store = zeros(6,N);
iter_times = zeros(N,1);

gate_thresh = 13;

% -------------------------
% EKF loop
% -------------------------
for k = 1:N
    t_iter = tic;
    dt_k = dt;
    
    omega_uav_norm = norm( [wx_uav(k), wy_uav(k), wz_uav(k)] );
    Qk = Q0 .* (1 + alpha * omega_uav_norm);
    
    f = zeros(6,1);
    f(1:3) = v_rel(:,k);
    f(4:6) = 0;
    
    x_pred = x + dt_k * f;
    F = eye(6);
    P_pred = F * P * F' + Qk;
    
    z = [ z_pos(:,k); w_rel_meas(:,k) ];
    z_store(:,k) = z;
    
    y = z - H * x_pred;
    S = H * P_pred * H' + R;
    
    maha = real(y' / S * y);
    if maha > gate_thresh
        R_infl = R * (1 + 0.02*(maha/gate_thresh));
        S = H * P_pred * H' + R_infl;
    end
    
    K = P_pred * H' / S;
    x = x_pred + K * y;
    P = (eye(6) - K * H) * P_pred;
    
    x_est(:,k) = x;
    P_trace(:,k) = diag(P);
    iter_times(k) = toc(t_iter);
end

total_time = toc(ticTotal);
fprintf('Total execution time: %.4f s\n', total_time);

% -------------------------
% Load ground truth data
% -------------------------
GTu = readtable('uav_data.csv');
GTg = readtable('ugv_data.csv');

gpsx_uavt = GTu.gpsx_uavt(:); gpsy_uavt = GTu.gpsy_uavt(:); gpsz_uavt = GTu.gpsz_uavt(:);
gpsx_ugvt = GTg.gpsx_ugvt(:); gpsy_ugvt = GTg.gpsy_ugvt(:); gpsz_ugvt = GTg.gpsz_ugvt(:);

wx_uavt = GTu.imugyrox_t(:); wy_uavt = GTu.imugyroy_t(:); wz_uavt = GTu.imugyroz_t(:);
wx_ugvt = GTg.imugyrox_ut(:); wy_ugvt = GTg.imugyroy_ut(:); wz_ugvt = GTg.imugyroz_ut(:);

Ngt = min([length(gpsx_uavt), length(gpsx_ugvt), N]);
gpsx_uavt = gpsx_uavt(1:Ngt); gpsy_uavt = gpsy_uavt(1:Ngt); gpsz_uavt = gpsz_uavt(1:Ngt);
gpsx_ugvt = gpsx_ugvt(1:Ngt); gpsy_ugvt = gpsy_ugvt(1:Ngt); gpsz_ugvt = gpsz_ugvt(1:Ngt);
wx_uavt = wx_uavt(1:Ngt); wy_uavt = wy_uavt(1:Ngt); wz_uavt = wz_uavt(1:Ngt);
wx_ugvt = wx_ugvt(1:Ngt); wy_ugvt = wy_ugvt(1:Ngt); wz_ugvt = wz_ugvt(1:Ngt);

p_rel_gt = [gpsx_uavt - gpsx_ugvt, gpsy_uavt - gpsy_ugvt, gpsz_uavt - gpsz_ugvt]';
w_rel_gt = [wx_uavt - wx_ugvt, wy_uavt - wy_ugvt, wz_uavt - wz_ugvt]';

% -------------------------
% Compute Errors & Stats
% -------------------------
pos_err = x_est(1:3,1:Ngt) - p_rel_gt(:,1:Ngt);
w_err   = x_est(4:6,1:Ngt) - w_rel_gt(:,1:Ngt);

rmse_pos = sqrt(mean(pos_err.^2, 2));
rmse_w   = sqrt(mean(w_err.^2, 2));

fprintf('\nRMSE (Relative Position) [dx, dy, dz] (m):\n');
disp(rmse_pos');
fprintf('RMSE (Relative Angular Velocity) [dwx, dwy, dwz] (rad/s):\n');
disp(rmse_w');

% Error statistics (mean, median, std)
stats_pos.mean   = [mean(pos_err(1,:)), mean(pos_err(2,:)), mean(pos_err(3,:))];
stats_pos.median = [median(pos_err(1,:)), median(pos_err(2,:)), median(pos_err(3,:))];
stats_pos.std    = [std(pos_err(1,:)), std(pos_err(2,:)), std(pos_err(3,:))];

stats_w.mean   = [mean(w_err(1,:)), mean(w_err(2,:)), mean(w_err(3,:))];
stats_w.median = [median(w_err(1,:)), median(w_err(2,:)), median(w_err(3,:))];
stats_w.std    = [std(w_err(1,:)), std(w_err(2,:)), std(w_err(3,:))];

fprintf('\nError Statistics (Relative Position):\n');
fprintf('Mean   [dx, dy, dz] (m):   %.4f  %.4f  %.4f\n', stats_pos.mean);
fprintf('Median [dx, dy, dz] (m):   %.4f  %.4f  %.4f\n', stats_pos.median);
fprintf('Std    [dx, dy, dz] (m):   %.4f  %.4f  %.4f\n', stats_pos.std);

fprintf('\nError Statistics (Relative Angular Velocity):\n');
fprintf('Mean   [dwx, dwy, dwz] (rad/s): %.4f  %.4f  %.4f\n', stats_w.mean);
fprintf('Median [dwx, dwy, dwz] (rad/s): %.4f  %.4f  %.4f\n', stats_w.median);
fprintf('Std    [dwx, dwy, dwz] (rad/s): %.4f  %.4f  %.4f\n', stats_w.std);

% -------------------------
% Save results
% -------------------------
save('ekf_rel_results.mat','x_est','P_trace','z_store','iter_times','total_time',...
    'rmse_pos','rmse_w','stats_pos','stats_w','-append');
