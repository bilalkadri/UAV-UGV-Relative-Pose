clc;
clear;

%% Load Data
load('uav_pf.mat'); % UAV variables
load('ugv_pf.mat'); % UGV variables

N = min(length(gpsx_uav), length(gpsx_ugv));

% Truncate all UAV and UGV signals to N
gpsx_uav = gpsx_uav(1:N);   gpsy_uav = gpsy_uav(1:N);   gpsz_uav = gpsz_uav(1:N);
vx_uav   = vx_uav(1:N);     vy_uav   = vy_uav(1:N);     vz_uav   = vz_uav(1:N);
wx_uav   = wx_uav(1:N);     wy_uav   = wy_uav(1:N);     wz_uav   = wz_uav(1:N);

gpsx_ugv = gpsx_ugv(1:N);   gpsy_ugv = gpsy_ugv(1:N);   gpsz_ugv = gpsz_ugv(1:N);
vx_ugv   = vx_ugv(1:N);     vy_ugv   = vy_ugv(1:N);     vz_ugv   = vz_ugv(1:N);
wx_ugv   = wx_ugv(1:N);     wy_ugv   = wy_ugv(1:N);     wz_ugv   = wz_ugv(1:N);

dt = 0.025; % 40Hz sampling

%% Ground Truth: Relative Pose and Angular Velocity
rel_pos = [gpsx_uav - gpsx_ugv, ...
           gpsy_uav - gpsy_ugv, ...
           gpsz_uav - gpsz_ugv];

rel_vel = [wx_uav - wx_ugv', ...
           wy_uav - wy_ugv', ...
           wz_uav - wz_ugv'];

true_state = [rel_pos, rel_vel]; % 6D state

%% PF Parameters
num_particles = 1500;
Q = diag([0.16 0.15 0.11 0.01 0.01 0.01]); 
R = diag([0.099 0.1 0.1 0.0001 0.0001 0.0001]);

num_runs = 30;
rmse_runs = zeros(num_runs, 6); 
all_errors = []; % Store all errors for distribution

%% Monte Carlo Simulation
for run = 1:num_runs
    fprintf('Running Monte Carlo simulation %d/%d...\n', run, num_runs);
    
    % Initial particles
    x_particles = repmat(true_state(1,:), num_particles, 1) + 0.1*randn(num_particles, 6);
    weights = ones(num_particles, 1) / num_particles;
    
    % Storage for estimates
    x_est = zeros(N, 6);
    
    for t = 1:N
        % Measurement with DIFFERENT noise each iteration
        noisy_gps = true_state(t,:) + mvnrnd(zeros(1,6), R);
        z = noisy_gps; 
        
        % Prediction
        for i = 1:num_particles
            x_particles(i,:) = x_particles(i,:) + mvnrnd(zeros(1,6), Q);
        end
        
        % Measurement likelihood
        for i = 1:num_particles
            diff = z - x_particles(i,:);
            weights(i) = exp(-0.5 * diff / R * diff') + 1e-99;
        end
        weights = weights / sum(weights);
        
        % Systematic Resampling
        edges = min([0 cumsum(weights)'],1);
        edges(end) = 1;
        u1 = rand/num_particles;
        [~, ind] = histc(u1:1/num_particles:1, edges);
        x_particles = x_particles(ind,:);
        weights = ones(num_particles,1)/num_particles;
        
        % Estimate
        x_est(t,:) = mean(x_particles,1);
    end
    
    % Store RMSE for this run
    errors = x_est - true_state;
    rmse_runs(run,:) = sqrt(mean(errors.^2));
    
    % Store all errors for distribution analysis
    all_errors = [all_errors; errors];
end

%% Display Results
mean_rmse = mean(rmse_runs, 1);
std_rmse  = std(rmse_runs, 0, 1);

fprintf('\n==== Monte Carlo Results (30 runs) ====\n');
fprintf('Mean RMSE (X Y Z Wx Wy Wz):\n');
disp(mean_rmse);
fprintf('Std RMSE (X Y Z Wx Wy Wz):\n');
disp(std_rmse);

%% Error Distribution Plot
figure;
histogram(all_errors(:), 100, 'Normalization', 'pdf', 'FaceColor', 'b');
xlabel('Error Value');
ylabel('Probability Density');
title('Error Distribution Curve (All States, All Runs)');
grid on;

%% Error Distribution: X-Position
figure;
subplot(311)
histogram(all_errors(:,1), 100, 'Normalization', 'pdf', 'FaceColor', 'g');
xlabel('X-Position Error (m)');
ylabel('PDF');
title('Error Distribution Curve (X-Position Only)');
grid on;
subplot(312)
histogram(all_errors(:,2), 100, 'Normalization', 'pdf', 'FaceColor', 'g');
xlabel('Y-Position Error (m)');
ylabel('PDF');
grid on;
subplot(313)
histogram(all_errors(:,3), 100, 'Normalization', 'pdf', 'FaceColor', 'g');
xlabel('Z-Position Error (m)');
ylabel('PDF');
grid on;
