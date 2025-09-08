% velocity_from_acc.m
% Read accelerations from gps_acc.csv and compute velocities

% Step 1: Read the CSV file
data = readtable('gps_acc.csv');

% Step 2: Extract accelerations
ax = data.gpsax;
ay = data.gpsay;
az = data.gpsaz;

% Step 3: Define sampling time (seconds)
% Change this according to your dataset (e.g., 0.01 for 100 Hz sampling)
dt = 0.01;

% Step 4: Compute velocity using numerical integration
vx = cumtrapz(ax) * dt;
vy = cumtrapz(ay) * dt;
vz = cumtrapz(az) * dt;

% Step 5: Append velocities to table
data.vx = vx;
data.vy = vy;
data.vz = vz;

% Step 6: Save to new CSV file
writetable(data, 'gps_acc_with_velocity.csv');

disp('Velocities computed and saved to gps_acc_with_velocity.csv');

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

sgtitle('Velocity Components from Accelerometer Data');
