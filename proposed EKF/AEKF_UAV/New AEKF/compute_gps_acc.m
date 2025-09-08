% Script: compute_gps_acc_from_velocity.m
% This script loads UAV data, computes accelerations from GPS velocities,
% and saves them along with the original columns in a new CSV file.

% Read the data
data = readtable('uav_data.csv');

% Extract GPS velocities
gpsvx = data.gpsvx;
gpsvy = data.gpsvy;
gpsvz = data.gpsvz;

% Assume uniform sampling with Δt = 1 (replace with actual Δt if available)
dt = 1;

% Compute accelerations using finite differences
gpsax = [0; diff(gpsvx) / dt];
gpsay = [0; diff(gpsvy) / dt];
gpsaz = [0; diff(gpsvz) / dt];

% Add new columns to the table
data.gpsax = gpsax;
data.gpsay = gpsay;
data.gpsaz = gpsaz;

% Save to new CSV file
writetable(data, 'gps_acc.csv');

disp('New CSV file "gps_acc.csv" created successfully.');
