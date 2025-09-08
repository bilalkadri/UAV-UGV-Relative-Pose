% Read the original UAV data
T = readtable('uav_data.csv');

% Convert table to array for noise addition
data = table2array(T);
data(:,7)=data(:,7)+5;
data(:,8)=data(:,8)+1.8;

% Define small noise levels for each column
% (You can adjust these values depending on your data scale)
noise_levels = [0.01 0.01 0.01 ...   % gpsx, gpsy, gpsz
                0.01 0.01 0.01...
                0 0 0 ... % imuaccx, imuaccy, imuaccz
                0.001 0.001 0.001...
                0.01];                % barometer

% Initialize noisy data
data_noisy = data;

% Add Gaussian noise to each column
for i = 1:size(data,2)
    data_noisy(:,i) = data(:,i) + noise_levels(i)*randn(size(data(:,i)));
end

% Convert noisy data back to table with same column names
T_noisy = array2table(data_noisy, 'VariableNames', T.Properties.VariableNames);

% Save noisy data to new CSV file
writetable(T_noisy, 'uav_data_noisy_2.csv');

disp('Noisy UAV data saved to uav_data_noisy.csv');
