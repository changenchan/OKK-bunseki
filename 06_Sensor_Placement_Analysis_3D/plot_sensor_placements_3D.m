
%% 04_plot_sensor_placements_3D.m
%
% Visualize 3-axis sensitivity distributions and GA sensor placements.
%
% Plotting style follows:
%   plot_selected_sensor_placements.m
%
% Input:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/sensor_coordinates.csv
%   ../05_Sensor_Placement_3D/Results/weighted_objective/*.csv
%
% Output:
%   21 PNG figures (lambda = 0:0.05:1)
%
% Each figure:
%   X-axis sensitivity + 40 sensors
%   Y-axis sensitivity + 40 sensors
%   Z-axis sensitivity + 40 sensors
%
% Each figure displays:
%   lambda, Cx, Rx, Cy, Ry, Cz, Rz
%
% No GA optimization is performed.

clear;
clc;
close all;

%% =========================================================
%  1. User settings
% ==========================================================

% Number of selected sensors
N_select = 40;

% GA axis weights
wx = 1/3;
wy = 1/3;
wz = 1/3;

% Select GA CSV manually
useFileDialog = false;

% Figure output
saveFigures = true;
closeAfterSaving = true;
imageResolution = 300;

% Prevent overwriting existing images
avoidOverwrite = true;

% Figure size
figurePosition = [50 80 1800 750];

% Sensitivity scatter settings
% Same as the reference script
baseSize  = 6;
smallSize = baseSize / 3;
weakThr   = 0.015;

% Selected sensor marker
sensorMarkerSize = 30;

% Display options
showColorbar = true;
showGrid = true;
showAxisLabels = false;

% Camera view: same as reference
viewAz = -37.5;
viewEl = 30;

% Text settings
fontSize = 12;
titleFontSize = 15;

%% =========================================================
%  2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

coreDir = fullfile( ...
    projectDir, '00_Core_Data');

gaResultDir = fullfile( ...
    projectDir, ...
    '05_Sensor_Placement_3D', ...
    'Results', ...
    'weighted_objective');

weightTag = sprintf( ...
    'wx%.12f_wy%.12f_wz%.12f', ...
    wx, wy, wz);

outputBaseDir = fullfile( ...
    scriptDir, ...
    'Results', ...
    'Sensor_Placements_3D');

outputDir = fullfile(outputBaseDir, weightTag);

%% =========================================================
%  3. Load GA results
% ==========================================================

csvName = sprintf( ...
    'GA_%d_%s.csv', ...
    N_select, weightTag);

if useFileDialog

    [fileName, filePath] = uigetfile( ...
        fullfile(gaResultDir, '*.csv'), ...
        'Select 3D GA result CSV');

    if isequal(fileName, 0)
        error('File selection canceled.');
    end

    gaCsvFile = fullfile(filePath, fileName);

else

    gaCsvFile = fullfile(gaResultDir, csvName);

end

assert(isfile(gaCsvFile), ...
    'GA result CSV not found: %s', gaCsvFile);

T = readtable( ...
    gaCsvFile, ...
    'VariableNamingRule', 'preserve');

sensorColumns = arrayfun( ...
    @(i) sprintf('sensor%d', i), ...
    1:N_select, ...
    'UniformOutput', false);

requiredColumns = [ ...
    {'lambda','Cx','Rx','Cy','Ry','Cz','Rz'}, ...
    sensorColumns];

missingColumns = setdiff( ...
    requiredColumns, ...
    T.Properties.VariableNames);

if ~isempty(missingColumns)

    error('Missing GA columns: %s', ...
        strjoin(missingColumns, ', '));

end

% Sort by lambda
[lambda, sortIdx] = sort(T.lambda(:));
T = T(sortIdx, :);

nCases = height(T);

% Check lambda conditions
expectedLambda = (0:0.05:1)';

if nCases ~= numel(expectedLambda) || ...
        any(abs(lambda - expectedLambda) > 1e-8)

    error(['GA CSV must contain exactly 21 ', ...
        'lambda conditions from 0 to 1.']);

end

% Extract sensor IDs
selectedSensorMatrix = T{:, sensorColumns};

if ~isnumeric(selectedSensorMatrix)

    error('Selected sensor IDs must be numeric.');

end

if any(~isfinite(selectedSensorMatrix(:))) || ...
        any(selectedSensorMatrix(:) ~= ...
            round(selectedSensorMatrix(:)))

    error('Selected sensor IDs must be finite integers.');

end

fprintf('\n========================================\n');
fprintf('GA results loaded\n');
fprintf('========================================\n');

fprintf('File: %s\n', gaCsvFile);
fprintf('Lambda conditions: %d\n', nCases);
fprintf('Selected sensors: %d\n', N_select);

%% =========================================================
%  4. Load ModelInfo
% ==========================================================

modelFile = fullfile(coreDir, 'ModelInfo.mat');

assert(isfile(modelFile), ...
    'ModelInfo.mat not found: %s', modelFile);

S = load(modelFile, 'ModelInfo');

assert(isfield(S, 'ModelInfo'), ...
    'ModelInfo variable was not found.');

ModelInfo = S.ModelInfo;

assert(isfield(ModelInfo, 'XYZ_TE'), ...
    'ModelInfo.XYZ_TE was not found.');

assert(isfield(ModelInfo, 'Sd_rel_row'), ...
    'ModelInfo.Sd_rel_row was not found.');

% Coordinates already aligned with sensitivity vectors
XYZ = double(ModelInfo.XYZ_TE);

Nnode = size(XYZ, 1);

assert(size(XYZ,2) == 3, ...
    'ModelInfo.XYZ_TE must be N x 3.');

assert(all(isfinite(XYZ(:))), ...
    'ModelInfo.XYZ_TE contains NaN or Inf.');

% Signed relative sensitivities
SdX = double(ModelInfo.Sd_rel_row.x(:));
SdY = double(ModelInfo.Sd_rel_row.y(:));
SdZ = double(ModelInfo.Sd_rel_row.z(:));

assert(numel(SdX) == Nnode, ...
    'SdX length does not match XYZ_TE.');

assert(numel(SdY) == Nnode, ...
    'SdY length does not match XYZ_TE.');

assert(numel(SdZ) == Nnode, ...
    'SdZ length does not match XYZ_TE.');

assert(all(isfinite([SdX; SdY; SdZ])), ...
    'Sensitivity vectors contain NaN or Inf.');

% IMPORTANT:
% Do NOT take absolute values of sensitivities.
% Preserve both positive and negative sensitivity values.

SdData = {SdX, SdY, SdZ};

axisChars = {'x', 'y', 'z'};
axisLabels = {'X', 'Y', 'Z'};

fprintf('\nModelInfo loaded.\n');
fprintf('TE nodes: %d\n', Nnode);

for a = 1:3

    fprintf('%s-axis Sd: min = %.3e, max = %.3e\n', ...
        axisLabels{a}, ...
        min(SdData{a}), ...
        max(SdData{a}));

end

%% =========================================================
%  5. Load candidate sensor coordinates
% ==========================================================

sensorFile = fullfile( ...
    coreDir, 'sensor_coordinates.csv');

assert(isfile(sensorFile), ...
    'sensor_coordinates.csv not found: %s', sensorFile);

Tloc = readtable( ...
    sensorFile, ...
    'VariableNamingRule', 'preserve');

varNames = Tloc.Properties.VariableNames;

% Coordinate columns
% Same interpretation as the reference script

if all(ismember({'X','Y','Z'}, varNames))

    XYZ_sensors_all = Tloc{:, {'X','Y','Z'}};

elseif all(ismember({'x','y','z'}, varNames))

    XYZ_sensors_all = Tloc{:, {'x','y','z'}};

else

    error(['sensor_coordinates.csv requires ', ...
        'X,Y,Z or x,y,z columns.']);

end

% Sensor ID column
if ismember('No in simulation', varNames)

    sensorIDs_all = round( ...
        Tloc{:, 'No in simulation'});

elseif ismember('sensor_id', varNames)

    sensorIDs_all = round( ...
        Tloc{:, 'sensor_id'});

elseif ismember('SensorID', varNames)

    sensorIDs_all = round( ...
        Tloc{:, 'SensorID'});

else

    sensorIDs_all = (1:height(Tloc))';

    fprintf(['Sensor ID column not found. ', ...
        'Using row indices.\n']);

end

XYZ_sensors_all = double(XYZ_sensors_all);
sensorIDs_all = double(sensorIDs_all(:));

assert(size(XYZ_sensors_all,2) == 3, ...
    'Sensor coordinates must have three columns.');

assert(all(isfinite(XYZ_sensors_all(:))), ...
    'Sensor coordinates contain NaN or Inf.');

assert(all(isfinite(sensorIDs_all)), ...
    'Sensor IDs contain NaN or Inf.');

assert(numel(unique(sensorIDs_all)) == ...
    numel(sensorIDs_all), ...
    'Duplicate sensor IDs found.');

fprintf('\nSensor coordinates loaded.\n');
fprintf('Sensor candidates: %d\n', ...
    numel(sensorIDs_all));

%% =========================================================
%  6. Validate all selected sensor IDs
% ==========================================================

for k = 1:nCases

    ids = selectedSensorMatrix(k, :)';

    if numel(unique(ids)) ~= N_select

        error('Duplicate selected IDs at lambda = %.2f', ...
            lambda(k));

    end

    [isFound, ~] = ismember(ids, sensorIDs_all);

    if any(~isFound)

        missingIDs = ids(~isFound);

        error(['Unknown sensor IDs at lambda = %.2f: %s'], ...
            lambda(k), mat2str(missingIDs'));

    end

end

fprintf('All selected sensor IDs verified.\n');

%% =========================================================
%  7. Prepare sensitivity visualization
% ==========================================================

% Use original signed Sd values for color.
% Use abs(Sd) ONLY for deciding marker size.
%
% This follows the reference script exactly.

SzData = cell(1,3);
colorLimits = zeros(3,2);

for a = 1:3

    Sd_rel = SdData{a};

    % Sensitivity node marker sizes
    Sz = baseSize * ones(Nnode, 1);

    Sz(abs(Sd_rel) <= weakThr) = smallSize;

    SzData{a} = Sz;

    % Signed color limits
    colorLimits(a,:) = [ ...
        min(Sd_rel), max(Sd_rel)];

    if colorLimits(a,1) == colorLimits(a,2)

        delta = max( ...
            abs(colorLimits(a,1)), 1) * 1e-6;

        colorLimits(a,:) = ...
            colorLimits(a,:) + [-delta delta];

    end

end

%% =========================================================
%  8. Common spatial limits
% ==========================================================

% Same spatial limit calculation as reference script.
% Based on ModelInfo.XYZ_TE.

xyzMin = min(XYZ, [], 1);
xyzMax = max(XYZ, [], 1);

xyzRange = xyzMax - xyzMin;

margin = 0.03 * max(xyzRange);

commonXLim = [ ...
    xyzMin(1)-margin, ...
    xyzMax(1)+margin];

commonYLim = [ ...
    xyzMin(2)-margin, ...
    xyzMax(2)+margin];

commonZLim = [ ...
    xyzMin(3)-margin, ...
    xyzMax(3)+margin];

%% =========================================================
%  9. Prepare output directory
% ==========================================================

if saveFigures

    % Create a separate folder for repeated runs
    % to avoid overwriting existing results.

    if avoidOverwrite && isfolder(outputDir)

        existingPNGs = dir( ...
            fullfile(outputDir, 'Placement_lambda_*.png'));

        if ~isempty(existingPNGs)

            runNumber = 2;

            while true

                candidateDir = fullfile( ...
                    outputBaseDir, ...
                    sprintf('%s_run%03d', ...
                        weightTag, runNumber));

                if ~isfolder(candidateDir)

                    outputDir = candidateDir;
                    break;

                end

                runNumber = runNumber + 1;

            end

        end

    end

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    fprintf('\nOutput directory:\n%s\n', outputDir);

end

%% =========================================================
% 10. Generate 21 figures
% ==========================================================

for k = 1:nCases

    currentLambda = lambda(k);

    % Selected sensor IDs
    selectedIDs = selectedSensorMatrix(k, :)';

    % Match selected IDs to coordinates
    [isFound, locations] = ismember( ...
        selectedIDs, sensorIDs_all);

    if ~all(isFound)

        error('Sensor coordinate matching failed.');

    end

    XYZ_selected = XYZ_sensors_all(locations, :);

    %% -----------------------------------------------------
    %  Create figure
    % ------------------------------------------------------

    fig = figure( ...
        'Color', 'w', ...
        'Name', sprintf( ...
            '3D placement | lambda %.2f', ...
            currentLambda), ...
        'NumberTitle', 'off', ...
        'Position', figurePosition);

    tl = tiledlayout( ...
        fig, 1, 3, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    %% -----------------------------------------------------
    %  Plot three sensitivity distributions
    % ------------------------------------------------------

    for a = 1:3

        ax = nexttile(tl, a);

        Sd_rel = SdData{a};
        Sz = SzData{a};

        % Background:
        % Same scatter3 style as reference.
        %
        % Signed Sd is used directly as color data.
        % No alpha/transparency setting.

        scatter3( ...
            ax, ...
            XYZ(:,1), ...
            XYZ(:,2), ...
            XYZ(:,3), ...
            Sz, ...
            Sd_rel, ...
            'filled');

        hold(ax, 'on');

        % Selected sensors:
        % Black filled circles, no white outline.

        scatter3( ...
            ax, ...
            XYZ_selected(:,1), ...
            XYZ_selected(:,2), ...
            XYZ_selected(:,3), ...
            sensorMarkerSize, ...
            'k', ...
            'filled', ...
            'MarkerEdgeColor', 'none');

        % Same 3D proportions as reference
        axis(ax, 'equal');
        axis(ax, 'vis3d');

        % Common spatial limits
        xlim(ax, commonXLim);
        ylim(ax, commonYLim);
        zlim(ax, commonZLim);

        % Same camera as reference
        view(ax, viewAz, viewEl);

        % Grid
        if showGrid
            grid(ax, 'on');
        else
            grid(ax, 'off');
        end

        % Axis labels
        if showAxisLabels

            xlabel(ax, 'X [m]');
            ylabel(ax, 'Y [m]');
            zlabel(ax, 'Z [m]');

        else

            xlabel(ax, '');
            ylabel(ax, '');
            zlabel(ax, '');

        end

        % Signed sensitivity colormap
        colormap(ax, 'jet');

        clim(ax, colorLimits(a,:));

        % Axis label inside panel
        text( ...
            ax, ...
            0.02, 0.96, ...
            sprintf('%s-axis', axisLabels{a}), ...
            'Units', 'normalized', ...
            'FontSize', titleFontSize, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'top', ...
            'Color', 'k');

        % Individual colorbar for each axis
        if showColorbar

            cb = colorbar(ax);

            cb.Label.String = sprintf( ...
                'S_{d,%s}', axisChars{a});

            cb.Label.Interpreter = 'tex';
            cb.FontSize = fontSize;

        end

        % Same compact axes setting
        ax.LooseInset = [0 0 0 0];

        set(ax, ...
            'FontSize', fontSize, ...
            'LineWidth', 0.8);

        hold(ax, 'off');

    end

    %% -----------------------------------------------------
    %  Display lambda and C/R values
    % ------------------------------------------------------

    mainTitle = sprintf( ...
        '\\lambda = %.2f    |    %d sensors', ...
        currentLambda, N_select);

    valueTitle = sprintf( ...
        ['C_x = %.4f    R_x = %.4f    |    ', ...
         'C_y = %.4f    R_y = %.4f    |    ', ...
         'C_z = %.4f    R_z = %.4f'], ...
        T.Cx(k), T.Rx(k), ...
        T.Cy(k), T.Ry(k), ...
        T.Cz(k), T.Rz(k));

    title( ...
        tl, ...
        {mainTitle, valueTitle}, ...
        'FontSize', titleFontSize, ...
        'FontWeight', 'bold', ...
        'Interpreter', 'tex');

    %% -----------------------------------------------------
    %  Save PNG
    % ------------------------------------------------------

    if saveFigures

        outputName = sprintf( ...
            'Placement_lambda_%.2f.png', ...
            currentLambda);

        outputFile = fullfile( ...
            outputDir, outputName);

        exportgraphics( ...
            fig, ...
            outputFile, ...
            'Resolution', imageResolution);

    end

    fprintf( ...
        'Completed %2d/%2d | lambda = %.2f\n', ...
        k, nCases, currentLambda);

    if saveFigures && closeAfterSaving
        close(fig);
    end

end

%% =========================================================
% 11. Summary
% ==========================================================

fprintf('\n========================================\n');
fprintf('3D sensor placement visualization done.\n');
fprintf('========================================\n');

fprintf('GA result:\n%s\n', gaCsvFile);

fprintf('\nFigures: %d\n', nCases);
fprintf('Sensors per figure: %d\n', N_select);

fprintf('\nSensitivity display:\n');
fprintf('  Signed Sd values\n');
fprintf('  jet colormap\n');
fprintf('  Weak threshold: %.4f\n', weakThr);

fprintf('\nCamera:\n');
fprintf('  Azimuth   = %.1f\n', viewAz);
fprintf('  Elevation = %.1f\n', viewEl);

if saveFigures

    fprintf('\nSaved figures:\n%s\n', outputDir);

else

    fprintf('\nFigures were not saved.\n');

end

fprintf('========================================\n');
