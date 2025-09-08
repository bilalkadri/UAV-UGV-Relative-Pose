% ekf_relative_uav_ugv.m
% Extended Kalman Filter estimating relative position and relative angular velocity
% between UAV and UGV using GPS relative position (from CSV files) and
% using velocity/angular velocity info from .mat files for the process model.
% Adaptive process noise Q: Q_k = Q0 * (1 + alpha * ||omega_uav||), alpha=0.1

clear; close all; clc;
ticTotal = tic;

alpha = 15;      % adaptive Q tuning factor (as requested)
default_fs = 50;  % default sampling frequency (Hz) if no timestamps (use dt = 1/40)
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

% Expecting variable names: vx_uav, vy_uav, vz_uav, wx_uav, wy_uav, wz_uav
% and vx_ugv, ...
% Try to find them robustly:
try
    vx_uav = Su.vx_uav(:);
    vy_uav = Su.vy_uav(:);
    vz_uav = Su.vz_uav(:);
    wx_uav = Su.wx_uav(:);
    wy_uav = Su.wy_uav(:);
    wz_uav = Su.wz_uav(:);
catch
    error('Expected velocity/angular variables not found in %s. Check variable names.', uav_mat);
end
try
    vx_ugv = Sg.vx_ugv(:);
    vy_ugv = Sg.vy_ugv(:);
    vz_ugv = Sg.vz_ugv(:);
    wx_ugv = Sg.wx_ugv(:);
    wy_ugv = Sg.wy_ugv(:);
    wz_ugv = Sg.wz_ugv(:);
catch
    error('Expected velocity/angular variables not found in %s. Check variable names.', ugv_mat);
end

% -------------------------
% Load CSVs (GPS noisy)
% -------------------------
uav_csv = 'uav_data_noisy.csv';
ugv_csv = 'ugv_data_noisy.csv';

if exist(uav_csv,'file')~=2 || exist(ugv_csv,'file')~=2
    error('CSV files not found. Make sure uav_data_noisy.csv and ugv_data_noisy.csv are in the folder.');
end

Tu = readtable(uav_csv);
Tg = readtable(ugv_csv);

% Helper: pick columns robustly
get_col = @(T, names, fallback_idx) ...
    (cell2mat(arrayfun(@(i) any(strcmpi(T.Properties.VariableNames, names{i})), 1:numel(names), 'UniformOutput', false))...
     * 0); % dummy to avoid syntax issue

% Extract gps columns (try known names, otherwise fallback to first 3 numeric columns)
try
    % UAV
    if any(strcmpi(Tu.Properties.VariableNames,'gpsx_uav'))
        gpsx_uav = Tu{:,'gpsx_uav'};
        gpsy_uav = Tu{:,'gpsy_uav'};
        gpsz_uav = Tu{:,'gpsz_uav'};
    else
        % fallback: first three numeric columns
        nums = varfun(@isnumeric, Tu, 'OutputFormat','uniform');
        idx = find(nums,3);
        gpsx_uav = Tu{:, idx(1)};
        gpsy_uav = Tu{:, idx(2)};
        gpsz_uav = Tu{:, idx(3)};
    end
catch
    error('Could not extract UAV GPS columns from %s.', uav_csv);
end

try
    if any(strcmpi(Tg.Properties.VariableNames,'gpsx_ugv'))
        gpsx_ugv = Tg{:,'gpsx_ugv'};
        gpsy_ugv = Tg{:,'gpsy_ugv'};
        gpsz_ugv = Tg{:,'gpsz_ugv'};
    else
        nums = varfun(@isnumeric, Tg, 'OutputFormat','uniform');
        idx = find(nums,3);
        gpsx_ugv = Tg{:, idx(1)};
        gpsy_ugv = Tg{:, idx(2)};
        gpsz_ugv = Tg{:, idx(3)};
    end
catch
    error('Could not extract UGV GPS columns from %s.', ugv_csv);
end

% If there's a time column, try to detect and compute dt; else use default dt
dt = dt_default;
% detect 'time' or similar
time_fields = {'time','t','timestamp','ts'};
if any(ismember(lower(Tu.Properties.VariableNames), time_fields)) && any(ismember(lower(Tg.Properties.VariableNames), time_fields))
    % try to read both and compute dt as median difference
    try
        tn = Tu{:, find(ismember(lower(Tu.Properties.VariableNames), time_fields),1)};
        tg = Tg{:, find(ismember(lower(Tg.Properties.VariableNames), time_fields),1)};
        % ensure same length, else fallback
        if numel(tn)==numel(gpsx_uav) && numel(tg)==numel(gpsx_ugv)
            % take dt as median diff of tn (assuming both sampled equally)
            dt = median(diff(tn));
            if dt <= 0 || isnan(dt)
                dt = dt_default;
            end
        end
    end
end

% Build measurement arrays (relative position)
p_uav = [gpsx_uav(:), gpsy_uav(:), gpsz_uav(:)];
p_ugv = [gpsx_ugv(:), gpsy_ugv(:), gpsz_ugv(:)];

Nmeas = min(size(p_uav,1), size(p_ugv,1));
p_uav = p_uav(1:Nmeas,:);
p_ugv = p_ugv(1:Nmeas,:);
z_pos = (p_uav - p_ugv)';   % 3 x Nmeas

% Align the velocity/angular arrays lengths to N steps as well
Nv = min([numel(vx_uav), numel(vy_uav), numel(vz_uav), numel(vx_ugv), numel(vy_ugv), numel(vz_ugv), Nmeas]);
vx_uav = vx_uav(1:Nv); vy_uav = vy_uav(1:Nv); vz_uav = vz_uav(1:Nv);
vx_ugv = vx_ugv(1:Nv); vy_ugv = vy_ugv(1:Nv); vz_ugv = vz_ugv(1:Nv);
wx_uav = wx_uav(1:Nv); wy_uav = wy_uav(1:Nv); wz_uav = wz_uav(1:Nv);
wx_ugv = wx_ugv(1:Nv); wy_ugv = wy_ugv(1:Nv); wz_ugv = wz_ugv(1:Nv);

% Final N to iterate:
N = min(Nv, Nmeas);
z_pos = z_pos(:,1:N);

% Precompute relative velocities and angular velocities to use in the process model & measurement
v_rel = [ (vx_uav(1:N) - vx_ugv(1:N))'; (vy_uav(1:N) - vy_ugv(1:N))'; (vz_uav(1:N) - vz_ugv(1:N))' ];  % 3 x N
w_rel_meas = [ (wx_uav(1:N) - wx_ugv(1:N))'; (wy_uav(1:N) - wy_ugv(1:N))'; (wz_uav(1:N) - wz_ugv(1:N))' ]; % 3 x N

% -------------------------
% EKF Initialization
% -------------------------
% State: x = [dx; dy; dz; dwx; dwy; dwz]  (6 x 1)
x = zeros(6,1);   % initialize near zero relative pos / ang vel (or set first measurement)
x(1:3) = z_pos(:,1);   % initialize position to first measured relative pos (helps convergence)
x(4:6) = w_rel_meas(:,1); % init angular vel to measured relative angular vel

%P = diag([10,10,1, 10,1,1]);  % initial covariance
P = diag([0.01,0.01,0.01, 0.01,0.01,0.01]);  % initial covariance
%P = diag([0.1,0.1,0.1, 0.1,0.1,0.1]);  % initial covariance
%P = diag([1,1,1,1,1,1]); % initial covariance


% Base process noise Q0 (tunable)
Q0 = diag([0.1, 0.1, 0.1, 0.0001, 0.001, 0.001]);  % baseline process noise

% Measurement noise R (for pos and angular vel)
R_pos = diag([1.8, 2.0, 1]);    % GPS relative measurement noise covariance (tune as needed)
R_w   = diag([0.000000002, 0.07, 0.05]); % relative angular velocity measurement noise (from mat) - low
R = blkdiag(R_pos, R_w);          % 6x6 measurement covariance for combined measurement

% Measurement: z = [pos_rel; w_rel_meas]  (6 x 1)
% H maps state to measurement: H = [I3 0; 0 I3]
H = [eye(3), zeros(3); zeros(3), eye(3)];

% Data storage
x_est = zeros(6,N);
P_trace = zeros(6,N);
z_store = zeros(6,N);

% Timing arrays
iter_times = zeros(N,1);

% Simple gating threshold for outlier rejection (for robustness)
gate_thresh = 13;  % threshold on Mahalanobis distance (tweakable)

% -------------------------
% EKF loop
% -------------------------
for k = 1:N
    t_iter = tic;
    % get dt (could be varied per iteration if timestamps are available)
    dt_k = dt;
    
    % Compute process noise Q_k adaptively using UAV angular speed norm (from image equation)
    omega_uav_norm = norm( [wx_uav(k), wy_uav(k), wz_uav(k)] );
    Qk = Q0 .* (1 + alpha * omega_uav_norm); % Q_k = Q0 * (1 + alpha * ||omega_uav||)
    
    % ---- Prediction ----
    % process model:
    % x_pos_dot = v_rel(:,k)
    % x_ang_dot = 0  (random walk)
    f = zeros(6,1);
    f(1:3) = v_rel(:,k);  % velocity-driven position derivative
    f(4:6) = 0;           % assume constant relative angular velocity (random walk)
    
    % state prediction (Euler integration)
    x_pred = x + dt_k * f;
    
    % Jacobian F ~ I (since f doesn't depend on state here) -> linearization yields F = I
    F = eye(6);
    
    % Pred covariance
    P_pred = F * P * F' + Qk;
    
    % ---- Measurement ----
    z = [ z_pos(:,k); w_rel_meas(:,k) ];  % 6x1 measurement (pos from GPS difference, w from mat files)
    z_store(:,k) = z;
    
    % Innovation
    y = z - H * x_pred;
    S = H * P_pred * H' + R;
    
    % Mahalanobis distance for robustness/outlier detection
    maha = real(y' / S * y);
    if maha > gate_thresh
        % inflate measurement covariance temporarily (less trust in measurement)
        R_infl = R * (1 + 0.02*(maha/gate_thresh));
        S = H * P_pred * H' + R_infl;
    else
        R_infl = 2*R;
    end
    
    % Kalman gain
    K = P_pred * H' / S;
    
    % Update
    x = x_pred + K * y;
    P = (eye(6) - K * H) * P_pred;
    
    % store
    x_est(:,k) = x;
    P_trace(:,k) = diag(P);
    
    iter_times(k) = toc(t_iter);
end

total_time = toc(ticTotal);
mean_iter = mean(iter_times);
min_iter = min(iter_times);
max_iter = max(iter_times);

fprintf('Total execution time: %.4f s\n', total_time);
fprintf('Per-iteration time: mean=%.6f s, min=%.6f s, max=%.6f s\n', mean_iter, min_iter, max_iter);

% -------------------------
% Plots
% -------------------------
tvec = (0:N-1) * dt;

% Plot relative positions: measured vs estimated
figure;
subplot(3,1,1);
plot(tvec, z_pos(1,1:N), 'k.', 'DisplayName','meas dx'); hold on;
plot(tvec, x_est(1,1:N), 'b-', 'LineWidth',1.2, 'DisplayName','est dx');
ylabel('dx (m)'); legend; grid on;

subplot(3,1,2);
plot(tvec, z_pos(2,1:N), 'k.', 'DisplayName','meas dy'); hold on;
plot(tvec, x_est(2,1:N), 'r-', 'LineWidth',1.2, 'DisplayName','est dy');
ylabel('dy (m)'); legend; grid on;

subplot(3,1,3);
plot(tvec, z_pos(3,1:N), 'k.', 'DisplayName','meas dz'); hold on;
plot(tvec, x_est(3,1:N), 'g-', 'LineWidth',1.2, 'DisplayName','est dz');
ylabel('dz (m)'); xlabel('Time (s)'); legend; grid on;
sgtitle('Relative position (measured vs estimated)');

% Plot relative angular velocity: measured vs estimated
figure;
subplot(3,1,1);
plot(tvec, w_rel_meas(1,1:N), 'k.', 'DisplayName','meas dwx'); hold on;
plot(tvec, x_est(4,1:N), 'b-', 'LineWidth',1.2, 'DisplayName','est dwx');
ylabel('dwx (rad/s)'); legend; grid on;

subplot(3,1,2);
plot(tvec, w_rel_meas(2,1:N), 'k.', 'DisplayName','meas dwy'); hold on;
plot(tvec, x_est(5,1:N), 'r-', 'LineWidth',1.2, 'DisplayName','est dwy');
ylabel('dwy (rad/s)'); legend; grid on;

subplot(3,1,3);
plot(tvec, w_rel_meas(3,1:N), 'k.', 'DisplayName','meas dwz'); hold on;
plot(tvec, x_est(6,1:N), 'g-', 'LineWidth',1.2, 'DisplayName','est dwz');
ylabel('dwz (rad/s)'); xlabel('Time (s)'); legend; grid on;
sgtitle('Relative angular velocities (measured vs estimated)');

% Plot iteration timing: bar for first 20 iterations
figure;
nBar = min(20, N);
bar(iter_times(7:nBar));
xlabel('Iteration'); ylabel('Iteration time (s)');
%title(sprintf('Per-iteration time (first %d iterations). Mean=%.6f s, min=%.6f s, max=%.6f s', nBar, mean_iter, min_iter, max_iter));
grid on;

% Save results to MAT
save('ekf_rel_results.mat','x_est','P_trace','z_store','iter_times','total_time','mean_iter','min_iter','max_iter','tvec');

disp('Saved ekf_rel_results.mat with results.');

% End

%% Results:

% -------------------------
% Load ground truth data
% -------------------------
gt_uav_csv = 'uav_data.csv';
gt_ugv_csv = 'ugv_data.csv';

if exist(gt_uav_csv,'file')~=2 || exist(gt_ugv_csv,'file')~=2
    error('Ground truth CSV files not found.');
end

GTu = readtable(gt_uav_csv);
GTg = readtable(gt_ugv_csv);

% Extract ground truth positions
gpsx_uavt = GTu.gpsx_uavt(:);
gpsy_uavt = GTu.gpsy_uavt(:);
gpsz_uavt = GTu.gpsz_uavt(:);

gpsx_ugvt = GTg.gpsx_ugvt(:);
gpsy_ugvt = GTg.gpsy_ugvt(:);
gpsz_ugvt = GTg.gpsz_ugvt(:);

% Extract ground truth angular velocities
wx_uavt = GTu.imugyrox_t(:);
wy_uavt = GTu.imugyroy_t(:);
wz_uavt = GTu.imugyroz_t(:);

wx_ugvt = GTg.imugyrox_ut(:);
wy_ugvt = GTg.imugyroy_ut(:);
wz_ugvt = GTg.imugyroz_ut(:);

% Limit to N samples for comparison
Ngt = min([length(gpsx_uavt), length(gpsx_ugvt), N]);
gpsx_uavt = gpsx_uavt(1:Ngt);
gpsy_uavt = gpsy_uavt(1:Ngt);
gpsz_uavt = gpsz_uavt(1:Ngt);

gpsx_ugvt = gpsx_ugvt(1:Ngt);
gpsy_ugvt = gpsy_ugvt(1:Ngt);
gpsz_ugvt = gpsz_ugvt(1:Ngt);

wx_uavt = wx_uavt(1:Ngt);
wy_uavt = wy_uavt(1:Ngt);
wz_uavt = wz_uavt(1:Ngt);

wx_ugvt = wx_ugvt(1:Ngt);
wy_ugvt = wy_ugvt(1:Ngt);
wz_ugvt = wz_ugvt(1:Ngt);

% -------------------------
% Compute ground truth relative pose & angular velocity
% -------------------------
p_rel_gt = [gpsx_uavt - gpsx_ugvt, ...
            gpsy_uavt - gpsy_ugvt, ...
            gpsz_uavt - gpsz_ugvt]';  % 3xN

w_rel_gt = [wx_uavt - wx_ugvt, ...
            wy_uavt - wy_ugvt, ...
            wz_uavt - wz_ugvt]';      % 3xN

% -------------------------
% Compute RMSE for each component
% -------------------------
pos_err = x_est(1:3,1:Ngt) - p_rel_gt(:,1:Ngt);
w_err   = x_est(4:6,1:Ngt) - w_rel_gt(:,1:Ngt);

rmse_pos = sqrt(mean(pos_err.^2, 2));  % 3x1 (dx,dy,dz)
rmse_w   = sqrt(mean(w_err.^2, 2));    % 3x1 (dwx,dwy,dwz)

fprintf('\nRMSE (Relative Position) [dx, dy, dz] (m):\n');
disp(rmse_pos');

fprintf('RMSE (Relative Angular Velocity) [dwx, dwy, dwz] (rad/s):\n');
disp(rmse_w');

% -------------------------
% Store RMSE in results file
% -------------------------
save('ekf_rel_results.mat','x_est','P_trace','z_store','iter_times','total_time',...
    'mean_iter','min_iter','max_iter','tvec','rmse_pos','rmse_w','-append');

figure,
plot(x_est(4,1:Ngt),'r');hold on,
plot(w_rel_gt(1,1:Ngt),'b');

pos_mean = mean(rmse_pos)
w_mean = mean(rmse_w)