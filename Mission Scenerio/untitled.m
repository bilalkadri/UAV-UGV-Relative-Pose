clc;
clear;
close all;


%% Simulation Parameters
dt = 0.01;             % Time step (s)
T = 50;               % Total time (s)
time = 0:dt:T;        % Time vector
N = numel(time);

%% UAV Scenario
scene = uavScenario("UpdateRate", 1/dt, "StopTime", T);
%platform = uavPlatform("UAV", scene, ...
    %"ReferenceFrame", "ENU", ...
    %"InitialPosition", [0 0 -10], ...
    %"InitialOrientation", eul2quat([0 0 0]));  % [yaw pitch roll]

%% way point 1 

 % uav

 % platform = uavPlatform("UAV", scene, "Trajectory", ...
 % waypointTrajectory([0 0 0; 100 0 0; 100 100 0;], "TimeOfArrival", [0 5 8], "AutoBank", true));


 platform = uavPlatform("UAV", scene, "Trajectory", ...
 waypointTrajectory([100 100 50; 100 0  0; 0 0 0;], "TimeOfArrival", [0 5 8], "AutoBank", true));





 % platform = uavPlatform("UAV", scene, "Trajectory", ...
 % waypointTrajectory([0 0 0; 100 0 20; 100 100 10;], "TimeOfArrival", [0 5 8], "AutoBank", true));

 % ugv 

 % plat_2 = uavPlatform("UGV",scene,ReferenceFrame="NED", ...
 % InitialPosition=[0,0,0],InitialOrientation=[1 0 0 0]);

  plat_2 = uavPlatform("UGV", scene, "Trajectory", ...
 waypointTrajectory([0 0 0; 10 0  0; 20 0 0;], "TimeOfArrival", [0 5 8], "AutoBank", true));

%% way point 2

% platform = uavPlatform("UAV", scene, ...
%     "Trajectory", waypointTrajectory( ...
%         [0   0   -10;    % Start point
%          100 0   -10;    % Move along X
%          100 50  -10;    % Move along Y
%          0   50  -10;    % Move opposite X
%          0   0   -10],  ... % Return to start (closing the rectangle)
%         "TimeOfArrival", [0 10 20 30 40], ...
%         "AutoBank", true));

%% way point 3
% platform = uavPlatform("UAV", scene, "Trajectory", ...
% waypointTrajectory([0 0 0; 100 0 0; 100 100 0;], "TimeOfArrival", [0 5 8], "AutoBank", true));

        
updateMesh(platform,"quadrotor", {4}, [1 0 0], eul2tform([0 0 pi]));
updateMesh(plat_2,"cuboid", {[5 2 1]},[1 0 0], eul2tform([0 0 pi]));% ugv
figure
ax = show3D(scene);
xlim([-20 300]);
ylim([-20 300]);

%% Sensors Configuration (Default Sensor)
% imu = imuSensor('SampleRate', 1/dt)  
% imu.Accelerometer
% imu.Gyroscope
% 
% Spec_Acc = accelparams( ...
%     'MeasurementRange',19.62, ...
%     'Resolution',0.00059875, ...
%     'ConstantBias',0.4905, ...
%     'AxesMisalignment',2, ...
%     'NoiseDensity',0.003924, ...
%     'BiasInstability',0, ...
%     'TemperatureBias', [0.34335 0.34335 0.5886], ...
%     'TemperatureScaleFactor', 0.02);
% 
% IMU.Accelerometer = Spec_Acc;
% 
% Spec_Gyro = gyroparams( ...
%     'MeasurementRange',250, ...
%     'Resolution',0.00059875, ...
%     'ConstantBias',0.4905, ...
%     'AxesMisalignment',2, ...
%     'NoiseDensity',0.00524, ...
%     'BiasInstability',0, ...
%     'TemperatureBias', [0.34335 0.34335 0.5886], ...
%     'TemperatureScaleFactor', 0.02);
% 
% IMU.Gyroscope = Spec_Gyro
% 
% imu

INS = insSensor

INS_2 = insSensor



%baro = barometerSensor(...
    %'SampleRate', 1/dt, ...
    %'NoiseDensity', 0.05);

gps = gpsSensor(...
    'SampleRate', 1/dt, ...
    'HorizontalPositionAccuracy', 3.0, ...
    'VerticalPositionAccuracy', 3.0, ...
    'VelocityAccuracy', 0.1);

gps_2 = gpsSensor(...
    'SampleRate', 1/dt, ...
    'HorizontalPositionAccuracy', 3.0, ...
    'VerticalPositionAccuracy', 3.0, ...
    'VelocityAccuracy', 0.1);


% Attach Sensor to UAV using UAVSensors Function

gps_attach = uavSensor("gps",platform,gps)
ins_attach= uavSensor("ins",platform,INS);
imu_attach =  uavSensor("IMU_2", platform, uavIMU(imuSensor));

% Attach Sensor to UAV using UAVSensors Function

gps_attach_ugv = uavSensor("gps_2",plat_2,gps_2)
ins_attach_ugv= uavSensor("ins_2",plat_2,INS_2);
imu_attach_ugv =  uavSensor("IMU_3", plat_2, uavIMU(imuSensor));


fn = fullfile(matlabroot,'toolbox','shared',...
    'positioning','positioningdata','generic.json');
%loadparams(imu.SensorModel,fn,"GenericLowCost9Axis");
imu = imuSensor('accel-gyro-mag', 'SampleRate', 100);

% Move the UAV
[ax,plotFrames] = show3D(scene);

setup(scene)







for k = 1:1001
   isRunning = advance(scene);

   %% for  uav

    % Read INS data (returns a struct)
   [isUpdated,dt,sensorReadings] = read(ins_attach);
   sensorReadings.Orientation;
   sensorReadings.Position;
   sensorReadings.Velocity;

  

% uav data logging from ins sensor position and velocity
x(k) =  sensorReadings.Position(1);
y(k) =  sensorReadings.Position(2);
z(k) =  sensorReadings.Position(3);
vx(k) =  sensorReadings.Velocity(1);
vy(k) =  sensorReadings.Velocity(2);
vz(k) =  sensorReadings.Velocity(3);

barometer_uav(k) = x(k)

% Read the GPS Data from UAV
    % Read INS data (returns a struct)
   [isUpdated,dt,GPSPosition,GPSVelocity] = read(gps_attach);
   GPS_x(k) = GPSPosition(1);
   GPS_y(k) = GPSPosition(2);
   GPS_z(k) = GPSPosition(3);
   GPSPosition

% Record IMU Readings

 [isUpdated,dt,IMUacc,IMUgyro] = read(imu_attach);
 IMUaccx (k) = IMUacc(1);
 IMUaccy (k) = IMUacc(2);
 IMUaccz (k) = IMUacc(3);

 IMUgyrox (k) = IMUgyro(1);
 IMUgyroy(k) = IMUgyro(2);
 IMUgyroz (k) = IMUgyro(3);

 %% for ugv
    % Read INS data (returns a struct)
   [isUpdated,dt,sensorReadingsugv] = read(ins_attach_ugv);
   sensorReadingsugv.Orientation;
   sensorReadingsugv.Position;
   sensorReadingsugv.Velocity;

  

% uav data logging from ins sensor position and velocity
xugv(k) =  sensorReadingsugv.Position(1);
yugv(k) =  sensorReadingsugv.Position(2);
zugv(k) =  sensorReadingsugv.Position(3);
vxugv(k) =  sensorReadingsugv.Velocity(1);
vyugv(k) =  sensorReadingsugv.Velocity(2);
vzugv(k) =  sensorReadingsugv.Velocity(3);

% Read the GPS Data from UAV
    % Read INS data (returns a struct)
   [isUpdated,dt,GPSPositionugv,GPSVelocityugv] = read(gps_attach_ugv);
   GPS_xugv(k) = GPSPositionugv(1);
   GPS_yugv(k) = GPSPositionugv(2);
   GPS_zugv(k) = GPSPositionugv(3);
   GPSPositionugv

% Record IMU Readings

 [isUpdated,dt,IMUaccugv,IMUgyrougv] = read(imu_attach_ugv);
 IMUaccxugv (k) = IMUaccugv(1);
 IMUaccyugv (k) = IMUaccugv(2);
 IMUacczugv (k) = IMUaccugv(3);

 IMUgyroxugv (k) = IMUgyrougv(1);
 IMUgyroyugv(k) = IMUgyrougv(2);
 IMUgyrozugv (k) = IMUgyrougv(3);
       if isUpdated
        % Use fast update to move platform visualization frames.
        show3D(scene,FastUpdate=true,Parent=ax);
        % Refresh all plot data and visualize.
        %refreshdata
        drawnow limitrate
    end

updateSensors(scene);
   

     

    
end

%% uav sensor plots :

figure,
subplot(311)
plot(x,'r','LineWidth',2);grid on,
xlabel('Time'); ylabel('x position (INS)')
subplot(312)
plot(y,'r','Linewidth',2);grid on,
xlabel('Time'); ylabel('y position (INS)')
subplot(313)
plot(z,'r','Linewidth',2);grid on,
xlabel('Time'); ylabel('z position (INS)')

figure,
subplot(311)
plot(vx,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('x velocity (INS)')
subplot(312)
plot(vy,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('y velocity (INS)')
subplot(313)
plot(vz,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('z velocity (INS)')

figure,
subplot(311)
plot(GPS_x,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('x position (GPS)')
subplot(312)
plot(GPS_y,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('y position (GPS)')
subplot(313)
plot(GPS_z,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('z position (GPS)')

figure,
subplot(311)
plot(IMUaccx,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration x direction (IMU)')
subplot(312)
plot(IMUaccy,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration y direction (IMU)')
subplot(313)
plot(IMUaccz,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration z direction (IMU)')

figure,
subplot(311)
plot(IMUgyrox,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')
subplot(312)
plot(IMUgyroy,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')
subplot(313)
plot(IMUgyroz,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')

%% ugv sensor plots

figure,
subplot(311)
plot(xugv,'b','LineWidth',2);grid on,
xlabel('Time'); ylabel('x position (INS)')
subplot(312)
plot(yugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('y position (INS)')
subplot(313)
plot(zugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('z position (INS)')

figure,
subplot(311)
plot(vxugv,'r','Linewidth',2);grid on,
xlabel('Time'); ylabel('x velocity (INS)')
subplot(312)
plot(vyugv,'r','Linewidth',2);grid on,
xlabel('Time'); ylabel('y velocity (INS)')
subplot(313)
plot(vzugv,'r','Linewidth',2);grid on,
xlabel('Time'); ylabel('z velocity (INS)')

figure,
subplot(311)
plot(GPS_xugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('x position (GPS)')
subplot(312)
plot(GPS_yugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('y position (GPS)')
subplot(313)
plot(GPS_zugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('z position (GPS)')

figure,
subplot(311)
plot(IMUaccxugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration x direction (IMU)')
subplot(312)
plot(IMUaccyugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration y direction (IMU)')
subplot(313)
plot(IMUacczugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Acceleration z direction (IMU)')

figure,
subplot(311)
plot(IMUgyroxugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')
subplot(312)
plot(IMUgyroyugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')
subplot(313)
plot(IMUgyrozugv,'b','Linewidth',2);grid on,
xlabel('Time'); ylabel('Angular Velocity in x direction (IMU)')

%% simulate wheelslip (ugv)

wheelRadius = 0.2
axleLength = 0.7
dt = 0.1

% Get ugv velocity from ugv gps position
% This is true velocity without slip
ugv_vel_x = diff(vxugv)/dt; % As the ugv moves in x direction

figure,
plot(ugv_vel_x,'b','LineWidth',2);grid on,
xlabel('Time');
ylabel('ugv Velocity')

% define the slip ratio

slip_ratio = 0.25;

ugv_vel_x_slip = ugv_vel_x*(1-slip_ratio);

figure,
plot(ugv_vel_x_slip,'r');grid on,
xlabel('Time');
ylabel('ugv Velocity with Slippage')

figure,
plot(barometer_uav,'r','LineWidth',2);grid on,
xlabel('Time');ylabel('Barometer Measurement');

%% Store Data in Separate csv files

DataUGV = table(xugv(1:1000)',yugv(1:1000)',zugv(1:1000)',vxugv(1:1000)',vyugv(1:1000)',vzugv(1:1000)',IMUaccxugv(1:1000)',IMUaccyugv(1:1000)',IMUacczugv(1:1000)',IMUgyroxugv(1:1000)',IMUgyroyugv(1:1000)',IMUgyrozugv(1:1000)',ugv_vel_x(1:1000)',ugv_vel_x_slip(1:1000)')

% write to csv file

writetable(DataUGV,'ugv_data.csv');

%% Store Data in Separate csv files

DataUAV = table(x',y',z',vx',vy',vz',IMUaccx',IMUaccy',IMUaccz',IMUgyrox',IMUgyroy',IMUgyroz',barometer_uav')

% write to csv file

writetable(DataUAV,'uav_data.csv');
