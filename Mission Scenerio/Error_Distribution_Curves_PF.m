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

%% PF parameters
num_particles = 1500;
Q = diag([0.16 0.15 0.11 0.01 0.01 0.01]);
R = diag([0.099 0.1 0.1 0.0001 0.0001 0.0001]);

%% Storage for 30 runs
num_runs = 30;
all_errors = zeros(N * num_runs, 6); % for error distribution

%% Repeat PF for multiple runs
for run = 1:num_runs
    fprintf('Run %d/%d...\n', run, num_runs);

    % Initial particles
    x_particles = repmat(true_state(1,:), num_particles, 1) + 0.1*randn(num_particles, 6);
    weights = ones(num_particles, 1) / num_particles;
    x_est = zeros(N, 6);

    for t = 1:N
        % Measurement with noise
        z = true_state(t,:) + mvnrnd(zeros(1,6), R);

        % Prediction step
        for i = 1:num_particles
            x_particles(i,:) = x_particles(i,:) + mvnrnd(zeros(1,6), Q);
        end

        % Measurement likelihood
        for i = 1:num_particles
            diff = z - x_particles(i,:);
            weights(i) = exp(-0.5 * diff / R * diff') + 1e-99;
        end
        weights = weights / sum(weights);

        % Systematic resampling
        edges = min([0 cumsum(weights)'],1);
        edges(end) = 1;
        u1 = rand/num_particles;
        [~, ind] = histc(u1:1/num_particles:1, edges);
        x_particles = x_particles(ind,:);
        weights = ones(num_particles,1)/num_particles;

        % State estimate
        x_est(t,:) = mean(x_particles,1);
    end

    % Store errors for this run
    run_errors = x_est - true_state;
    all_errors((run-1)*N + 1 : run*N, :) = run_errors;
end

%% Error distribution analysis
pos_errors = sqrt(sum(all_errors(:,1).^2, 2)); % Euclidean position error
ang_errors = sqrt(sum(all_errors(:,1).^2, 2)); % Angular velocity error

%% Plot error distribution curves
figure;
subplot(2,1,1);
histogram(pos_errors, 50, 'Normalization', 'pdf', 'FaceColor', 'b');
title('Error Distribution - Relative Position');
xlabel('Error (meters)');
ylabel('Probability Density');
grid on;

subplot(2,1,2);
histogram(ang_errors, 50, 'Normalization', 'pdf', 'FaceColor', 'r');
title('Error Distribution - Relative Angular Velocity');
xlabel('Error (rad/s)');
ylabel('Probability Density');
grid on;

