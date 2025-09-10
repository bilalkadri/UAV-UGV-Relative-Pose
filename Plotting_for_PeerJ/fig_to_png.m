% Input and output folder
inputFolder = 'Matlab_figures';
outputFolder = fullfile(inputFolder, 'PNG_Output');
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% Process Fig_3.fig to Fig_17.fig
for k = 3:17
    figName = sprintf('Fig_%d.fig', k);
    figPath = fullfile(inputFolder, figName);
    
    if exist(figPath, 'file')
        % Open figure invisibly
        fig = openfig(figPath, 'invisible');
        
        % Set figure size (1500x900 pixels at 300 dpi)
        width_inch  = 1200 / 300;  % 3 inches
        height_inch = 900 / 300;  % 3 inches
        set(fig, 'Units', 'inches', 'Position', [1 1 width_inch height_inch]);

        % Adjust paper size for export
        set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 width_inch height_inch]);

        % Output filename
        outFile = fullfile(outputFolder, sprintf('Fig_%d.png', k));
        
        % Save as PNG (300 dpi)
        print(fig, outFile, '-dpng', '-r300');
        
        % Close figure
        close(fig);
    else
        fprintf('Warning: %s not found.\n', figName);
    end
end

disp('✅ Conversion complete! All .fig files saved as .png.');
