% ekf_relative_uav_ugv_mc.m
% EKF with Monte Carlo simulation (30 runs) for relative position & angular velocity
% Noise is added at each iteration to the measurements, and error distribution is plotted.

clear; close all; clc;
rng('shuffle');   % ensure randomness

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

% Build measurement arrays (relative position)
p_uav = [gpsx_uav(:), gpsy_uav(:), gpsz_uav(:)];
p_ugv = [gpsx_ugv(:), gpsy_ugv(:), gpsz_ugv(:)];

Nmeas = min(size(p_uav,1), size(p_ugv,1));
p_uav = p_uav(1:Nmeas,:); p_ugv = p_ugv(1:Nmeas,:);
z_pos_base = (p_uav - p_ugv)';   % 3 x Nmeas

Nv = min([numel(vx_uav), numel(vy_uav), numel(vz_uav), ...
          numel(vx_ugv), numel(vy_ugv), numel(vz_ugv), Nmeas]);
vx_uav = vx_uav(1:Nv); vy_uav = vy_uav(1:Nv); vz_uav = vz_uav(1:Nv);
vx_ugv = vx_ugv(1:Nv); vy_ugv = vy_ugv(1:Nv); vz_ugv = vz_ugv(1:Nv);
wx_uav = wx_uav(1:Nv); wy_uav = wy_uav(1:Nv); wz_uav = wz_uav(1:Nv);
wx_ugv = wx_ugv(1:Nv); wy_ugv = wy_ugv(1:Nv); wz_ugv = wz_ugv(1:Nv);

N = min(Nv, Nmeas);
z_pos_base = z_pos_base(:,1:N);

v_rel = [ (vx_uav(1:N) - vx_ugv(1:N))'; ...
          (vy_uav(1:N) - vy_ugv(1:N))'; ...
          (vz_uav(1:N) - vz_ugv(1:N))' ];  
w_rel_base = [ (wx_uav(1:N) - wx_ugv(1:N))'; ...
               (wy_uav(1:N) - wy_ugv(1:N))'; ...
               (wz_uav(1:N) - wz_ugv(1:N))' ]; 

% -------------------------
% Ground truth (for error computation)
% -------------------------
GTu = readtable('uav_data.csv');
GTg = readtable('ugv_data.csv');

gpsx_uavt = GTu.gpsx_uavt(:); gpsy_uavt = GTu.gpsy_uavt(:); gpsz_uavt = GTu.gpsz_uavt(:);
gpsx_ugvt = GTg.gpsx_ugvt(:); gpsy_ugvt = GTg.gpsy_ugvt(:); gpsz_ugvt = GTg.gpsz_ugvt(:);

wx_uavt = GTu.imugyrox_t(:); wy_uavt = GTu.imugyroy_t(:); wz_uavt = GTu.imugyroz_t(:);
wx_ugvt = GTg.imugyrox_ut(:); wy_ugvt = GTg.imugyroy_ut(:); wz_ugvt = GTg.imugyroz_ut(:);

Ngt = min([length(gpsx_uavt), length(gpsx_ugvt), N]);
p_rel_gt = [gpsx_uavt(1:Ngt) - gpsx_ugvt(1:Ngt), ...
            gpsy_uavt(1:Ngt) - gpsy_ugvt(1:Ngt), ...
            gpsz_uavt(1:Ngt) - gpsz_ugvt(1:Ngt)]';
w_rel_gt = [wx_uavt(1:Ngt) - wx_ugvt(1:Ngt), ...
            wy_uavt(1:Ngt) - wy_ugvt(1:Ngt), ...
            wz_uavt(1:Ngt) - wz_ugvt(1:Ngt)]';

% -------------------------
% Monte Carlo Setup
% -------------------------
num_runs = 30;
errors_all = [];

for run = 1:num_runs
    % ---- EKF Initialization ----
    x = zeros(6,1);
    x(1:3) = z_pos_base(:,1);
    x(4:6) = w_rel_base(:,1);
    P = diag([10,10,1, 10,1,1]);
    Q0 = diag([0.1,0.1,0.1, 0.0001,0.001,0.001]);

    % Measurement noise (base covariances)
    R_pos = diag([1.8, 2.0, 1]);    
    R_w   = diag([0.000000002, 0.07, 0.05]); 
    H = eye(6);

    % Storage for errors this run
    errors_run = [];

    for k = 1:Ngt
        dt_k = dt;
        omega_uav_norm = norm([wx_uav(k), wy_uav(k), wz_uav(k)]);
        Qk = Q0 .* (1 + alpha * omega_uav_norm);

        % Prediction
        f = zeros(6,1);
        f(1:3) = v_rel(:,k);
        x_pred = x + dt_k*f;
        F = eye(6);
        P_pred = F*P*F' + Qk;

        % Measurement with added noise each iteration
        z_pos = z_pos_base(:,k) + mvnrnd([0 0 0], R_pos)'; 
        w_rel = w_rel_base(:,k) + mvnrnd([0 0 0], R_w)'; 
        z = [z_pos; w_rel];

        % Update
        S = H*P_pred*H' + blkdiag(R_pos,R_w);
        K = P_pred*H'/S;
        y = z - H*x_pred;
        x = x_pred + K*y;
        P = (eye(6)-K*H)*P_pred;

        % Store estimation error
        err = x - [p_rel_gt(:,k); w_rel_gt(:,k)];
        errors_run = [errors_run, err];
    end

    errors_all = [errors_all, errors_run];
end

% -------------------------
% Plot Histogram of Errors
% -------------------------
figure;
titles = {' X Error(m)','Y Error(m)','Z Error(m)'};
          %'dwx error (rad/s)','dwy error (rad/s)','dwz error (rad/s)'};
%for i = 1:6
for i=1:3
    subplot(3,1,i);
    histogram(errors_all(i,:),30,'Normalization','pdf','Facecolor','blue');
    xlabel(titles{i}); ylabel('PDF');
    grid on;
end
sgtitle(sprintf('Error Distribution over %d Monte Carlo Runs', num_runs));

figure,
histogram(errors_all(1,:),30,'Normalization','pdf');
xlabel(titles{1}); ylabel('PDF');
grid on;
