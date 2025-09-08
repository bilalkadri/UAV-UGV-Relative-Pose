% Read CSV file
data = readtable('ugv_data_noisy.csv');

% Extract GPS velocities
gpsvx = data.gpsvx;
gpsvy = data.gpsvy;
gpsvz = data.gpsvz;

% Time step assumption (if constant sampling rate)
% You can adjust dt based on your dataset's sampling frequency
%dt = 0.01; % 100 Hz sampling rate example v1
dt = 0.01;

% Calculate accelerations using numerical differentiation
gpsax = [0; diff(gpsvx) / dt];
gpsay = [0; diff(gpsvy) / dt];
gpsaz = [0; diff(gpsvz) / dt];

% Append new acceleration columns to the table
data.gpsax = gpsax;
data.gpsay = gpsay;
data.gpsaz = gpsaz;

% Save updated table to a new CSV file
writetable(data, 'ugv_data_with_accelerations_v5.csv');

disp('Accelerations calculated and saved to ugv_data_with_accelerations.csv');
