% Read CSV data
data = readtable('ugv_data_with_accelerations_v5.csv');

% Extract acceleration data
ax = data.imuax;  % Acceleration in X (m/s^2)
ay = data.imuay;  % Acceleration in Y (m/s^2)
az = data.imuaz;  % Acceleration in Z (m/s^2)

% Sampling time
dt = 0.01; % seconds

% Number of samples
N = length(ax);

% Initialize velocity arrays
vx = zeros(N, 1);
vy = zeros(N, 1);
vz = zeros(N, 1);

% Integrate accelerations to get velocities
for k = 2:N
    vx(k) = vx(k-1) + ax(k-1) * dt;
    vy(k) = vy(k-1) + ay(k-1) * dt;
    vz(k) = vz(k-1) + az(k-1) * dt;
end

% Create time vector
t = (0:N-1) * dt;

% Plot results
figure;
subplot(3,1,1);
plot(t, vx, 'r', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Velocity X (m/s)');
title('Estimated Velocity from imuax');
grid on;

subplot(3,1,2);
plot(t, vy, 'g', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Velocity Y (m/s)');
title('Estimated Velocity from imuay');
grid on;

subplot(3,1,3);
plot(t, vz, 'b', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Velocity Z (m/s)');
title('Estimated Velocity from imuaz');
grid on;
