data = readtable('uav_data_noisy.csv');

% Time step
dt = 0.025;

% Extract data
acc = [data.imuaccx, data.imuaccy, data.imuaccz];
gyro = [data.imugyrox, data.imugyroy, data.imugyroz];
baro = data.barometer;

N = height(data);

% State: [vx; vy; vz; ax; ay; az; wx; wy; wz]
x = zeros(9,1);
P = eye(9);

% Process noise
Q = diag([0.1 0.1 0.1 0.2 0.2 0.2 0.05 0.05 0.05]);

% Measurement noise: acc (3) + gyro (3) + baro (1)
R = diag([0.15 0.15 0.15  0.25 0.75 0.85 0.5]);

% Store history
X_hist = zeros(9,N);

for k = 2:N
    % Prediction step
    F = eye(9);
    F(1,4) = dt;  % vx += ax*dt
    F(2,5) = dt;  % vy += ay*dt
    F(3,6) = dt;  % vz += az*dt

    x_pred = F * x;
    P_pred = F * P * F' + Q;

    % Measurement vector
    z = [acc(k,:)'; gyro(k,:)'; baro(k)];

    % Measurement function h(x)
    h = [x_pred(4:6);     % predicted acc
         x_pred(7:9);     % predicted gyro
         baro(k-1) + dt * x_pred(3)]; % baro = baro(k-1) + vz*dt

    % Jacobian H
    H = zeros(7,9);
    H(1:3,4:6) = eye(3);       % acc measurements
    H(4:6,7:9) = eye(3);       % gyro measurements
    H(7,3) = dt;               % baro depends on vz

    % Kalman gain and update
    y = z - h;
    S = H * P_pred * H' + R;
    K = P_pred * H' / S;

    x = x_pred + K * y;
    P = (eye(9) - K * H) * P_pred;

    % Store result
    X_hist(:,k) = x;
end

time = (0:N-1)*dt;

% Plot estimated velocities
figure;
subplot(3,1,1);
plot(time, X_hist(1,:), 'r'); ylabel('v_x (m/s)'); grid on;
subplot(3,1,2);
plot(time, X_hist(2,:), 'g'); ylabel('v_y (m/s)'); grid on;
subplot(3,1,3);
plot(time, X_hist(3,:), 'b'); ylabel('v_z (m/s)'); xlabel('Time (s)'); grid on;

% Plot estimated accelerations
figure;
subplot(3,1,1);
plot(time, X_hist(4,:), 'r'); ylabel('a_x (m/s^2)'); grid on;
subplot(3,1,2);
plot(time, X_hist(5,:), 'g'); ylabel('a_y (m/s^2)'); grid on;
subplot(3,1,3);
plot(time, X_hist(6,:), 'b'); ylabel('a_z (m/s^2)'); xlabel('Time (s)'); grid on;

% Plot estimated angular velocities
figure;
subplot(3,1,1);
plot(time, X_hist(7,:), 'r'); ylabel('\omega_x (°/s)'); grid on;
subplot(3,1,2);
plot(time, X_hist(8,:), 'g'); ylabel('\omega_y (°/s)'); grid on;
subplot(3,1,3);
plot(time, X_hist(9,:), 'b'); ylabel('\omega_z (°/s)'); xlabel('Time (s)'); grid on;

%% save the data in a mat file

vx_uav = X_hist(1,1:1000);
vy_uav = X_hist(2,1:1000);
vz_uav = X_hist(3,1:1000);

wx_uav = X_hist(7,1:1000);
wy_uav = X_hist(8,1:1000);
wz_uav = X_hist(9,1:1000);

gpsx_uav = data.gpsx';
gpsy_uav = data.gpsy';
gpsz_uav = data.gpsz';

% save 9 variables
save('uav_ekf.mat','vx_uav','vy_uav','vz_uav',...
                    'wx_uav', 'wy_uav','wz_uav',...
                    'gpsx_uav','gpsy_uav','gpsz_uav');

