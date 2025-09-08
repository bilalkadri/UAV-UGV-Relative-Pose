% uav_velocity_from_acc.m
% Load the noisy UAV accelerometer data and compute velocity by integration

% Read the CSV file
T = readtable('uav_data_noisy_2.csv');

% Extract acceleration components
ax = T.imuaccx; 
ay = T.imuaccy; 
az = T.imuaccz;

T_2 = readtable('uav_data.csv');
ax_2=  T_2.imuaccx;
ay_2 = T_2.imuaccy;
az_2 = T_2.imuaccz;

% Define sampling frequency (adjust if known)
fs = 1;                 % 40 Hz (example, replace with your dataset frequency)
dt = 1/fs;               % time step

% Optional: Create time vector
t = (0:length(ax)-1)' * dt;

% Detrend accelerometer data to remove DC bias
ax = detrend(ax, 'constant');
ay = detrend(ay, 'constant');
az = detrend(az, 'constant');

% Integrate acceleration to get velocity
vx = cumtrapz(t, ax);
vy = cumtrapz(t, ay);
vz = cumtrapz(t, az);

% Accelerometer actual data:
vx_2 = cumtrapz(t, ax_2);
vy_2 = cumtrapz(t, ay_2);
vz_2 = cumtrapz(t, az_2);


% Plot results
figure;
subplot(3,1,1);
plot(t, vx, 'r'); grid on;hold on,
plot(t, vx_2, 'k'); grid on;hold on,
xlabel('Time (s)'); ylabel('Vx (m/s)'); title('Velocity from imuaccx');

subplot(3,1,2);
plot(t, vy, 'g'); grid on;hold on,
plot(t, vy_2, 'k'); grid on;hold on,
xlabel('Time (s)'); ylabel('Vy (m/s)'); title('Velocity from imuaccy');

subplot(3,1,3);
plot(t, vz, 'b'); grid on;hold on,
plot(t,vz_2,'k');grid on,
xlabel('Time (s)'); ylabel('Vz (m/s)'); title('Velocity from imuaccz');

% Combine velocity into table and save
VelocityTable = table(t, vx, vy, vz);
writetable(VelocityTable, 'uav_velocity_estimated.csv');
