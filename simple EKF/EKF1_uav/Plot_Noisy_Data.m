data = readtable('uav_data_noisy.csv');

figure;
plot(data.gpsx, data.gpsy, 'b-', 'LineWidth', 1.5);
xlabel('GPS X Position (m)');
ylabel('GPS Y Position (m)');
grid on;
axis equal;

figure;
subplot(3,1,1);
plot(data.imuaccx, 'r'); ylabel('Acc X (g)');
grid on;

subplot(3,1,2);
plot(data.imuaccy, 'g'); ylabel('Acc Y (g)');
grid on;

subplot(3,1,3);
plot(data.imuaccz+1.2 * randn(size(data.imuaccz)), 'b'); ylabel('Acc Z (g)');
xlabel('Sample');
grid on;

figure;
subplot(3,1,1);
plot(data.imugyrox, 'r'); ylabel('Gyro X (°/s)');
grid on;

subplot(3,1,2);
plot(data.imugyroy, 'g'); ylabel('Gyro Y (°/s)');
grid on;

subplot(3,1,3);
plot(data.imugyroz, 'b'); ylabel('Gyro Z (°/s)');
xlabel('Sample');
grid on;

figure;
plot(data.barometer(), 'r', 'LineWidth', 1.2);
xlabel('Sample');
ylabel('Barometric Height (m)');
grid on;
