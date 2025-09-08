% Read the noisy UGV data
data = readtable('ugv_data_noisy.csv');
% data = readtable('ugv_data.csv');

% --- GPS Trajectory Plot (x-y) ---
figure;
%plot(data.gpsx, data.gpsy, 'r', 'LineWidth', 1.5);
plot(data.gpsx(1:800) ,'r', 'LineWidth', 1.5);
xlabel('Time');
ylabel('GPS X (m)');
title('GPS Trajectory');
grid on;
ylim([-10 20])

% --- IMU Accelerometer Data ---
figure;
subplot(3,1,1);
plot(data.imuaccx, 'r'); ylabel('Acc X (g)');
title('IMU Accelerometer');
grid on;

subplot(3,1,2);
plot(data.imuaccy, 'g'); ylabel('Acc Y (g)');
grid on;

subplot(3,1,3);
plot(data.imuaccz, 'b'); ylabel('Acc Z (g)');
xlabel('Sample');
grid on;

% --- IMU Gyroscope Data ---
figure;
subplot(3,1,1);
plot(data.imugyrox, 'r'); ylabel('Gyro X (rad/s)');
title('IMU Gyroscope');
grid on;

subplot(3,1,2);
plot(data.imugyroy, 'g'); ylabel('Gyro Y (rad/s)');
grid on;

subplot(3,1,3);
plot(data.imugyroz, 'b'); ylabel('Gyro Z (rad/s)');
xlabel('Sample');
grid on;

% --- Encoder Velocity and Slip ---
figure;
plot(data.encoder_velocity, 'k', 'LineWidth', 1.2);
hold on;
plot(data.encoder_velocity_slip, 'r--', 'LineWidth', 1.2);
xlabel('Sample');
ylabel('Velocity (m/s)');
legend('Encoder Velocity', 'Encoder Velocity with Slip');
title('Encoder Velocity vs Slip');
grid on;
