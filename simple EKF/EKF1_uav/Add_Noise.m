% Read original data
data = readtable('uav_data.csv');

% Set noise parameters (standard deviation)
noise_std = 0.07;  % You can adjust this value

% Convert table to array for noise addition
data_array = table2array(data);

% Add Gaussian noise to all values
noisy_data_array = data_array + noise_std * randn(size(data_array));

% Convert back to table with original column names
noisy_data = array2table(noisy_data_array, 'VariableNames', data.Properties.VariableNames);

% Write the noisy data to a new CSV file
writetable(noisy_data, 'uav_data_noisy.csv');
