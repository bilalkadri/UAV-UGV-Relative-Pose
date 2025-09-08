% velocity_from_noisy_acc.m
% Read noisy GPS acceleration data and compute velocities

% Step 1: Read the noisy CSV file
data = readtable('gps_data_noisy.csv');

% Step 2: Extract acceleration columns
ax = data.gpsax;
ay = data.gpsay;
az = data.gpsaz;

% Step 3: Define sampling time (seconds)
% Adjust according to your data acquisition rate
dt = 0.01;   % Example: 100 Hz

% Step 4: Compute velocities using trapezoidal integration
vx = cumtrapz(ax) * dt;
vy = cumtrapz(ay) * dt;
vz = cumtrapz(az) * dt;

% Step 5: Append velocity columns to table
data.vx = vx;
data.vy = vy;
data.vz = vz;

% Step 6: Save to new CSV file
writetable(data, 'gps_data_noisy_with_velocity.csv');

disp('Velocities computed and saved to gps_data_noisy_with_velocity.csv');

% Step 4: Plot velocities
figure;

subplot(3,1,1);
plot(t, vx, 'r', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Vx (m/s)');
title('Velocity in X');
grid on;

subplot(3,1,2);
plot(t, vy, 'g', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Vy (m/s)');
title('Velocity in Y');
grid on;

subplot(3,1,3);
plot(t, vz, 'b', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Vz (m/s)');
title('Velocity in Z');
grid on;

sgtitle('Noisy Velocity Components from Accelerometer Data');
