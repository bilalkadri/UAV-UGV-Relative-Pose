clear;
close all;
clc;

% Load the data
data = readtable('ugv_data_noisy.csv');

% Extract relevant columns
accX = data.imuaccx;
accY = data.imuaccy;
accZ = data.imuaccz;
gyroX = data.imugyrox;
gyroY = data.imugyroy;
gyroZ = data.imugyroz;
encoder_v = data.encoder_velocity_slip;

% Time step
dt = 0.025;  % 40 Hz
N = length(accX);

% Particle Filter parameters
num_particles = 500;
particles = zeros(6, num_particles); % [vx; vy; vz; wx; wy; wz]
weights = ones(1, num_particles) / num_particles;

% Process noise covariance (Q) for [vx, vy, vz, wx, wy, wz]
Q = diag([0.01, 0.9, 0.1, 0.001, 0.001, 0.001]);

% Measurement noise covariance (R) for scalar speed
R = diag([0.5 0.3 0.3]);

% Store estimates
estimated_state = zeros(6, N);

% Particle filter loop
for t = 2:N
    %--- Prediction Step ---
    for i = 1:num_particles
        % Current state
        vx = particles(1,i);
        vy = particles(2,i);
        vz = particles(3,i);
        wx = particles(4,i);
        wy = particles(5,i);
        wz = particles(6,i);

        % Inputs from IMU
        ax = accX(t);
        ay = accY(t);
        az = accZ(t);
        gx = gyroX(t);
        gy = gyroY(t);
        gz = gyroZ(t);

        % Update linear velocities using acceleration
        vx = vx + ax * dt + sqrt(Q(1,1)) * randn;
        vy = vy + ay * dt + sqrt(Q(2,2)) * randn;
        vz = vz + az * dt + sqrt(Q(3,3)) * randn;

        % Use gyroscope data as angular velocity (with noise)
        wx = gx + sqrt(Q(4,4)) * randn;
        wy = gy + sqrt(Q(5,5)) * randn;
        wz = gz + sqrt(Q(6,6)) * randn;

        % Save updated state
        particles(:,i) = [vx; vy; vz; wx; wy; wz];
    end

    %--- Update Step ---
    for i = 1:num_particles
        predicted_speed = norm(particles(1:3,i)); % linear speed
        actual_speed = encoder_v(t);
        error = actual_speed - predicted_speed;

        % Gaussian likelihood
        likelihood = exp(-0.5 * (error^2) / R(1,1)) / sqrt(2*pi*R(1,1));
        weights(i) = likelihood;
    end

    % Normalize weights
    weights = weights / sum(weights + eps);

    %--- Resampling Step ---
    indices = randsample(1:num_particles, num_particles, true, weights);
    particles = particles(:, indices);
    weights = ones(1, num_particles) / num_particles;

    % Estimate state
    estimated_state(:,t) = mean(particles, 2);
end

%--- Plot Results ---
time = (0:N-1)*dt;

figure;
subplot(3,1,1);
plot(time, estimated_state(1,:), 'b', 'LineWidth', 1.5);
title('Estimated Velocity X');
xlabel('Time (s)'); ylabel('m/s');

subplot(3,1,2);
plot(time, estimated_state(2,:), 'r', 'LineWidth', 1.5);
title('Estimated Velocity Y');
xlabel('Time (s)'); ylabel('m/s');

subplot(3,1,3);
plot(time, estimated_state(3,:), 'g', 'LineWidth', 1.5);
title('Estimated Velocity Z');
xlabel('Time (s)'); ylabel('m/s');

% Estimated Angular Velocities
figure;
subplot(3,1,1);
plot(time, estimated_state(4,:), 'k', 'LineWidth', 1.5);
title('Estimated Angular Velocity X (ωx)');
xlabel('Time (s)'); ylabel('rad/s');

subplot(3,1,2);
plot(time, estimated_state(5,:), 'c', 'LineWidth', 1.5);
title('Estimated Angular Velocity Y (ωy)');
xlabel('Time (s)'); ylabel('rad/s');

subplot(3,1,3);
plot(time, estimated_state(6,:), 'm', 'LineWidth', 1.5);
title('Estimated Angular Velocity Z (ωz)');
xlabel('Time (s)'); ylabel('rad/s');

% save variables in a mat file
gpsx_ugv = data.gpsx;
gpsy_ugv = data.gpsy;
gpsz_ugv = data.gpsz;

vx_ugv = estimated_state(1,:);
vy_ugv = estimated_state(2,:);
vz_ugv = estimated_state(3,:);

wx_ugv = estimated_state(4,:);
wy_ugv = estimated_state(5,:);
wz_ugv = estimated_state(6,:);

% Save results
save('ugv_pf.mat', 'gpsx_ugv','gpsy_ugv','gpsz_ugv','vx_ugv',...
    'vy_ugv','vz_ugv','wx_ugv','wy_ugv','wz_ugv');


