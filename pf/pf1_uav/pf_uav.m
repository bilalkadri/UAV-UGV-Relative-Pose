% Load data
data = readtable('uav_data_noisy.csv');

% Extract sensor data
acc = [data.imuaccx, data.imuaccy, data.imuaccz];
gyro = [data.imugyrox, data.imugyroy, data.imugyroz];
baro = data.barometer;
gps_pos = [data.gpsx, data.gpsy, data.gpsz];

N = height(data);
dt = 0.025;  % 40 Hz sampling

% Initialize particle filter
num_particles = 1000;
particles = zeros(num_particles, 6); % [vx vy vz wx wy wz]
weights = ones(num_particles, 1) / num_particles;

% Define process noise covariance Q (6x6)
% [vx, vy, vz, wx, wy, wz]
Q = diag([0.002, 0.002, 0.001, 0.0005, 0.0005, 0.0005]);

% Define measurement noise covariance R (baro vertical velocity only)
R = 0.9;

% Gravity compensation
g = [0 0 9.81];

% Output storage
estimated_vel = zeros(N, 3);
estimated_angular_vel = zeros(N, 3);

% Barometer-based vertical velocity (finite difference)
baro_velocity = [0; diff(baro) / dt];

for t = 2:N
    acc_input = acc(t,:) - g;
    gyro_input = gyro(t,:);

    % Prediction step
    for i = 1:num_particles
        % Process noise: sample from multivariate Gaussian N(0, Q)
        noise = mvnrnd(zeros(1,6), Q);

        % State update using motion model and noise
        vx = particles(i,1) + acc_input(1)*dt + noise(1);
        vy = particles(i,2) + acc_input(2)*dt + noise(2);
        vz = particles(i,3) + acc_input(3)*dt + noise(3);

        wx = gyro_input(1) + noise(4);
        wy = gyro_input(2) + noise(5);
        wz = gyro_input(3) + noise(6);

        particles(i,:) = [vx vy vz wx wy wz];
    end

    % Measurement update (only vz from barometer-derived vertical velocity)
    for i = 1:num_particles
        vz_i = particles(i,3);
        error = vz_i - baro_velocity(t);
        weights(i) = exp(-0.5 * (error^2) / R);
    end

    % Normalize weights safely
    total_weight = sum(weights);
    if total_weight == 0 || any(isnan(weights))
        weights = ones(num_particles,1) / num_particles;
    else
        weights = weights / total_weight;
    end

    % Systematic resampling
    cdf = cumsum(weights);
    r = rand / num_particles;
    idx = zeros(num_particles, 1);
    i = 1; j = 1;
    while i <= num_particles
        while r > cdf(j)
            j = j + 1;
            if j > num_particles
                j = num_particles; % Clamp
                break;
            end
        end
        idx(i) = j;
        r = r + 1 / num_particles;
        i = i + 1;
    end

    particles = particles(idx, :);
    weights = ones(num_particles, 1) / num_particles;

    % Estimated state (mean of particles)
    state_mean = mean(particles, 1);
    estimated_vel(t,:) = state_mean(1:3);
    estimated_angular_vel(t,:) = state_mean(4:6);
end

% Plot results
figure;

subplot(3,2,1);
plot(1:N, estimated_vel(:,1), 'r'); title('Estimated Velocity X');

subplot(3,2,3);
plot(1:N, estimated_vel(:,2), 'r'); title('Estimated Velocity Y');

subplot(3,2,5);
plot(1:N, estimated_vel(:,3), 'r'); hold on;
plot(1:N, baro_velocity, 'b--'); title('Velocity Z'); legend('PF Estimate', 'Barometer');

subplot(3,2,2);
plot(1:N, estimated_angular_vel(:,1), 'r'); hold on;
plot(1:N, gyro(:,1), 'b--'); title('Angular Velocity X'); legend('PF', 'IMU');

subplot(3,2,4);
plot(1:N, estimated_angular_vel(:,2), 'r'); hold on;
plot(1:N, gyro(:,2), 'b--'); title('Angular Velocity Y'); legend('PF', 'IMU');

subplot(3,2,6);
plot(1:N, estimated_angular_vel(:,3), 'r'); hold on;
plot(1:N, gyro(:,3), 'b--'); title('Angular Velocity Z'); legend('PF', 'IMU');

% save variables in a mat file
gpsx_uav = data.gpsx;
gpsy_uav = data.gpsy;
gpsz_uav = data.gpsz;

vx_uav = estimated_vel(:,1);
vy_uav = estimated_vel(:,2);
vz_uav = estimated_vel(:,3);

wx_uav = estimated_angular_vel(:,1);
wy_uav = estimated_angular_vel(:,2);
wz_uav = estimated_angular_vel(:,3);

% Save results
save('uav_pf.mat', 'gpsx_uav','gpsy_uav','gpsz_uav','vx_uav',...
    'vy_uav','vz_uav','wx_uav','wy_uav','wz_uav');

