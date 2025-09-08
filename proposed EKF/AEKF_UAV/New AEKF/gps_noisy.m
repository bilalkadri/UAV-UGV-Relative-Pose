% add_noise_to_csv.m
% Read gps_acc.csv, add random noise, and save as gps_data_noisy.csv

% Step 1: Read the CSV file into a table
data = readtable('gps_acc.csv');

% Step 2: Convert table to array for noise addition
dataArray = table2array(data);

% Step 3: Define noise magnitude (very small, e.g., Gaussian noise)
noiseLevel = 0.3;   % adjust this (0.01 means small noise)

% Step 4: Add noise to each column
noisyData = dataArray + noiseLevel * randn(size(dataArray));

% Step 5: Convert back to table with original column names
dataNoisy = array2table(noisyData, 'VariableNames', data.Properties.VariableNames);

% Step 6: Save to new CSV file
writetable(dataNoisy, 'gps_data_noisy.csv');

disp('Noisy data saved to gps_data_noisy.csv');
