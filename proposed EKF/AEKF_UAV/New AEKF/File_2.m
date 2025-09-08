% reduce_drift_velocity_from_acc.m
% Estimate velocity from accelerometer with drift reduction:
% - high-pass filtering to remove DC/bias
% - stationary detection (ZUPT) with velocity resets
% - bias re-estimation during stationary periods

% --- USER SETTINGS ---
csvFile = 'uav_data_noisy_2.csv';
fs = 40;                    % Sampling rate (Hz) — set this to your true rate!
g  = 9.80665;               % Gravity (m/s^2)
dt = 1/fs;

% Stationary detection thresholds (tune as needed)
mag_tol = 0.15;             % |norm(a)| close to g -> stationary (m/s^2)
std_win = round(0.5*fs);    % window for moving std (0.5 s)
std_tol = 0.05;             % low variance -> stationary (m/s^2)

% High-pass filter to remove DC drift
hp_cut = 0.05;              % 0.05 Hz corner (very low) — tune if needed
hp_order = 2;

% --- LOAD DATA ---
T = readtable(csvFile);
ax = T.imuaccx(:);
ay = T.imuaccy(:);
az = T.imuaccz(:);
N  = numel(ax);
t  = (0:N-1)'*dt;

% --- OPTIONAL crude gravity compensation if platform is mostly level ---
% If you *know* z-axis is aligned with gravity (UAV mostly level), uncomment:
% az = az - mean(az);              % remove DC from z
% az = az - sign(mean(az))*g;      % subtract +/-g based on long-term mean

% --- HIGH-PASS FILTER (remove DC and slow bias) ---
[b,a] = butter(hp_order, hp_cut/(fs/2), 'high');
ax_hp = filtfilt(b,a,ax);
ay_hp = filtfilt(b,a,ay);
az_hp = filtfilt(b,a,az);

% --- STATIONARY DETECTION (ZUPT) ---
% 1) Magnitude close to g
amag   = sqrt(ax.^2 + ay.^2 + az.^2);
close2g = abs(amag - g) < mag_tol;

% 2) Low variability of accel (moving std small)
movstd_ax = movstd(ax, std_win, 0, 'omitnan');
movstd_ay = movstd(ay, std_win, 0, 'omitnan');
movstd_az = movstd(az, std_win, 0, 'omitnan');
lowVar = (movstd_ax < std_tol) & (movstd_ay < std_tol) & (movstd_az < std_tol);

stationary = close2g & lowVar;

% --- BIAS TRACKING DURING STATIONARY ---
% Estimate biases when stationary and subtract them before integration.
ax_corr = ax_hp; ay_corr = ay_hp; az_corr = az_hp;  % start with HP outputs
bias_ax = 0; bias_ay = 0; bias_az = 0;
alpha_bias = 0.02;  % slow IIR update for bias when stationary (tunable)

for i = 1:N
    if stationary(i)
        % Update bias estimates using raw accel (not HP), so we learn DC terms
        bias_ax = (1-alpha_bias)*bias_ax + alpha_bias*ax(i);
        bias_ay = (1-alpha_bias)*bias_ay + alpha_bias*ay(i);
        bias_az = (1-alpha_bias)*bias_az + alpha_bias*az(i);
    end
    % Apply bias removal to HP signals (gives robust combo)
    ax_corr(i) = ax_hp(i) - bias_ax;
    ay_corr(i) = ay_hp(i) - bias_ay;
    az_corr(i) = az_hp(i) - bias_az;
end

% --- INTEGRATE WITH ZUPT RESETS ---
vx = zeros(N,1); vy = zeros(N,1); vz = zeros(N,1);
for i = 2:N
    vx(i) = vx(i-1) + ax_corr(i)*dt;
    vy(i) = vy(i-1) + ay_corr(i)*dt;
    vz(i) = vz(i-1) + az_corr(i)*dt;

    % Zero the velocity during detected stationary periods
    if stationary(i)
        vx(i) = 0; vy(i) = 0; vz(i) = 0;
    end
end

% --- PLOTS ---
figure; 
% subplot(4,1,1); plot(t, ax, t, ay, t, az); grid on
% ylabel('a raw (m/s^2)'); title('Raw Acceleration'); legend('ax','ay','az')
% 
% subplot(4,1,2); plot(t, ax_corr, t, ay_corr, t, az_corr); grid on
% ylabel('a corr (m/s^2)'); title('Accel after HP + Bias Removal'); legend('ax','ay','az')
% 
% subplot(4,1,3); plot(t, stationary); ylim([-0.1 1.1]); grid on
% ylabel('Stationary'); title('ZUPT Detection (1=stationary)')

figure,
%subplot(4,1,4); 
subplot(311)
plot(t, vx); grid on
xlabel('Time (s)'); ylabel('v (m/s)'); title('Velocity with Drift Reduction'); legend('vx','vy','vz')
subplot(312)
plot(t, vy); grid on
xlabel('Time (s)'); ylabel('v (m/s)'); title('Velocity with Drift Reduction'); legend('vx','vy','vz')
subplot(313)
plot(t, vz); grid on
xlabel('Time (s)'); ylabel('v (m/s)'); title('Velocity with Drift Reduction'); legend('vx','vy','vz')
% --- SAVE RESULTS ---
VelocityTable = table(t, vx, vy, vz, stationary);
writetable(VelocityTable, 'uav_velocity_drift_reduced.csv');
disp('Saved: uav_velocity_drift_reduced.csv');
