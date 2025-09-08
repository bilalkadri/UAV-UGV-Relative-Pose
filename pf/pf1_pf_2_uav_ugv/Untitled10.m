clc;
clear;

%% Load Data
load('uav_pf.mat'); % UAV variables
load('ugv_pf.mat'); % UGV variables

%N = length(gpsx_uav); % Number of samples

N = min(length(gpsx_uav), length(gpsx_ugv));

% Truncate all UAV and UGV signals to N
gpsx_uav = gpsx_uav(1:N);   gpsy_uav = gpsy_uav(1:N);   gpsz_uav = gpsz_uav(1:N);
vx_uav   = vx_uav(1:N);     vy_uav   = vy_uav(1:N);     vz_uav   = vz_uav(1:N);
wx_uav   = wx_uav(1:N);     wy_uav   = wy_uav(1:N);     wz_uav   = wz_uav(1:N);

gpsx_ugv = gpsx_ugv(1:N);   gpsy_ugv = gpsy_ugv(1:N);   gpsz_ugv = gpsz_ugv(1:N);
vx_ugv   = vx_ugv(1:N);     vy_ugv   = vy_ugv(1:N);     vz_ugv   = vz_ugv(1:N);
wx_ugv   = wx_ugv(1:N);     wy_ugv   = wy_ugv(1:N);     wz_ugv   = wz_ugv(1:N);

dt = 0.025; % Assuming 40Hz sampling

%% Ground Truth: Relative Pose and Angular Velocity
rel_pos = [gpsx_uav - gpsx_ugv, ...
           gpsy_uav - gpsy_ugv, ...
           gpsz_uav - gpsz_ugv];

rel_vel = [wx_uav - wx_ugv', ...
           wy_uav - wy_ugv', ...
           wz_uav - wz_ugv'];

true_state = [rel_pos, rel_vel]; % 6D state

%% Particle Filter Setup
num_particles = 1500;
x_particles = repmat(true_state(1,:), num_particles, 1) + 0.1*randn(num_particles, 6); % Initial particles
weights = ones(num_particles, 1) / num_particles;

% Process Noise Covariance (Q) and Measurement Noise (R)
Q = diag([0.16 0.15 0.11 0.01 0.01 0.01]); % process noise
R = diag([0.099 0.1 0.1 0.0001 0.0001 0.0001]); % measurement noise

% Storage for estimates
x_est = zeros(N, 6);

% Timer stats
iteration_times = zeros(N, 1);

%% Particle Filter Loop
tic; % Total PF execution time
for t = 1:N
    t_start = tic;

    % Measurement at time t
    z = true_state(t,:) + mvnrnd(zeros(1,6), R); % add measurement noise
    %z = true_state(t,:);
    % Prediction
    for i = 1:num_particles
        x_particles(i,:) = x_particles(i,:) + mvnrnd(zeros(1,6), Q); % simple random walk
    end

    % Measurement likelihood
    for i = 1:num_particles
        diff = z - x_particles(i,:);
        weights(i) = exp(-0.5 * diff / R * diff') + 1e-99; % Robust likelihood
    end
    weights = weights / sum(weights);

    % Resampling (Systematic Resampling)
    edges = min([0 cumsum(weights)'],1);
    edges(end) = 1;
    u1 = rand/num_particles;
    [~, ind] = histc(u1:1/num_particles:1, edges);
    x_particles = x_particles(ind,:);
    weights = ones(num_particles,1)/num_particles;

    % Estimate
    x_est(t,:) = mean(x_particles,1);

    % Execution time
    iteration_times(t) = toc(t_start);
end
total_time = toc;

%% Evaluation
errors = x_est - true_state;
rmse = sqrt(mean(errors.^2));
mean_errors = mean(abs(errors));

% Timing stats
mean_time = mean(iteration_times);
max_time = max(iteration_times);
min_time = min(iteration_times);

%% Display RMSE and Timing Stats
fprintf('--- RMSE (Relative Position) ---\n');
fprintf('X: %.4f | Y: %.4f | Z: %.4f (meters)\n', rmse(1:3));
fprintf('--- RMSE (Angular Velocities) ---\n');
fprintf('Wx: %.4f | Wy: %.4f | Wz: %.4f (rad/s)\n', rmse(4:6));

fprintf('\n--- Mean Absolute Errors ---\n');
fprintf('Position: %.4f %.4f %.4f | Angular: %.4f %.4f %.4f\n', mean_errors);

fprintf('\n--- Execution Time Stats ---\n');
fprintf('Mean Time/Iter: %.6f s\n', mean_time);
fprintf('Max Time/Iter: %.6f s\n', max_time);
fprintf('Min Time/Iter: %.6f s\n', min_time);
fprintf('Total PF Execution Time: %.4f s\n', total_time);

%% Plotting Results
figure;
subplot(3,2,1);
plot(1:N, true_state(:,1), 'g', 1:N, x_est(:,1), 'b--');
title('Relative Position X'); legend('True', 'Estimated');

subplot(3,2,3);
plot(1:N, true_state(:,2), 'g', 1:N, x_est(:,2), 'b--');
title('Relative Position Y'); legend('True', 'Estimated');

subplot(3,2,5);
plot(1:N, true_state(:,3), 'g', 1:N, x_est(:,3), 'b--');
title('Relative Position Z'); legend('True', 'Estimated');

subplot(3,2,2);
plot(1:N, true_state(:,4), 'r', 1:N, x_est(:,4), 'b--');
title('Relative Angular Velocity X'); legend('True', 'Estimated');

subplot(3,2,4);
plot(1:N, true_state(:,5), 'r', 1:N, x_est(:,5), 'b--');
title('Relative Angular Velocity Y'); legend('True', 'Estimated');

subplot(3,2,6);
plot(1:N, true_state(:,6), 'r', 1:N, x_est(:,6), 'b--');
title('Relative Angular Velocity Z'); legend('True', 'Estimated');

%% Plot Execution Time for First 20 Iterations
%% Bar Chart: Execution Time for First 20 Iterations
figure;
bar(1:19, iteration_times(1:19), 'r'); % 'r' sets the bar color to red
xlabel('Iteration');
ylabel('Execution Time (seconds)');
title('Execution Time per Iteration (First 19 Iterations)');
grid on;


