% Read the data
data = readtable('ugv_data.csv');

% Convert table to array for processing
data_array = table2array(data);

% Define noise level (adjust std_dev as needed)
std_dev = 0.01;  % Standard deviation of the noise
noise = std_dev * randn(size(data_array));  % Gaussian noise

% Add noise to the data
noisy_data = data_array + noise;

% Convert back to table and keep original variable names
noisy_table = array2table(noisy_data, 'VariableNames', data.Properties.VariableNames);

% Write noisy data to new CSV file
writetable(noisy_table, 'ugv_data_noisy.csv');
