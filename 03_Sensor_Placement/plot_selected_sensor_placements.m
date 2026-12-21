
function plot_selected_sensor_placements()
% plot_selected_sensor_placements.m
%
% Purpose:
%   Visualize selected sensor placements on the 3D
%   temperature-sensitivity distribution.
%
% Features:
%   - 21 sensor placements
%   - 4 figures for 21 results (6 + 6 + 6 + 3)
%   - 2 rows x 3 columns per figure
%   - No figure or axes titles
%   - Lambda displayed inside each panel
%   - Same spatial scale and view for all panels
%   - No files are saveda
%
% Inputs:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/sensor_coordinates.csv
%   Results/weighted_objective/GA_センサ数40.csv
%
% GA CSV columns:
%   1: w1 (lambda)
%   2: C
%   3: w2
%   4: R
%   5: J
%   6 onward: selected sensor IDs

clc;
close all;

%% =========================================================
%  1. User settings
% ==========================================================

% Displacement direction
selected_axis = 'y';  % 'x', 'y', or 'z'

% Number of selected sensors
sensorCounts = [40];

% Rows to display
rowStart = 1;
rowEnd   = 21;

% Sensitivity scatter settings
baseSize  = 6;
smallSize = baseSize / 3;
weakThr   = 0.015;

% Selected sensor marker
sensorMarkerSize = 30;

% Figure layout
nTileRows = 2;
nTileCols = 2;
plotsPerFigure = nTileRows * nTileCols;

% Display options
showColorbar = true;
showGrid = true;
showAxisLabels = false;

% Camera view
viewAz = -37.5;
viewEl = 30;

%% =========================================================
%  2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

coreDataDir = fullfile(projectDir, '00_Core_Data');

modelFile = fullfile( ...
    coreDataDir, 'ModelInfo.mat');

sensorFile = fullfile( ...
    coreDataDir, 'sensor_coordinates.csv');

resultDir = fullfile( ...
    scriptDir, 'Results', 'weighted_objective');

csvTemplate = 'GA_%s_センサ数%d.csv';

%% =========================================================
%  3. Input validation
% ==========================================================

selected_axis = lower(char(selected_axis));

if ~ismember(selected_axis, {'x','y','z'})
    error('selected_axis must be x, y, or z.');
end

if isempty(sensorCounts) || ...
        any(sensorCounts <= 0) || ...
        any(sensorCounts ~= round(sensorCounts))
    error('sensorCounts must contain positive integers.');
end

if rowStart < 1 || rowEnd < rowStart
    error('Invalid rowStart or rowEnd.');
end

if ~isfile(modelFile)
    error('ModelInfo.mat not found: %s', modelFile);
end

if ~isfile(sensorFile)
    error('sensor_coordinates.csv not found: %s', sensorFile);
end

%% =========================================================
%  4. Load ModelInfo
% ==========================================================

S = load(modelFile);

if ~isfield(S, 'ModelInfo')
    error('ModelInfo was not found.');
end

ModelInfo = S.ModelInfo;

if ~isfield(ModelInfo, 'XYZ_TE')
    error('ModelInfo.XYZ_TE was not found.');
end

XYZ = ModelInfo.XYZ_TE;
Nnode = size(XYZ, 1);

fprintf('Nnode = %d\n', Nnode);

%% =========================================================
%  5. Load sensitivity
% ==========================================================

axisChar = selected_axis;
axisLabel = upper(selected_axis);

Sd_rel = getSdRel(ModelInfo, axisChar);
Sd_rel = Sd_rel(:);

if numel(Sd_rel) ~= Nnode
    error(['Sensitivity length (%d) does not match ', ...
           'XYZ_TE rows (%d).'], ...
           numel(Sd_rel), Nnode);
end

fprintf('%s-axis sensitivity: min = %.3e, max = %.3e\n', ...
    axisLabel, min(Sd_rel), max(Sd_rel));

% Marker sizes for sensitivity nodes
Sz = baseSize * ones(Nnode, 1);
Sz(abs(Sd_rel) <= weakThr) = smallSize;

%% =========================================================
%  6. Load precomputed sensor coordinates
% ==========================================================

Tloc = readtable( ...
    sensorFile, ...
    'VariableNamingRule', 'preserve');

varNames = Tloc.Properties.VariableNames;

% Coordinate columns
if all(ismember({'X','Y','Z'}, varNames))

    XYZ_sensors_all = Tloc{:, {'X','Y','Z'}};

elseif all(ismember({'x','y','z'}, varNames))

    XYZ_sensors_all = Tloc{:, {'x','y','z'}};

else

    error(['sensor_coordinates.csv requires ', ...
           'X,Y,Z or x,y,z columns.']);

end

% Sensor IDs
if ismember('No in simulation', varNames)

    sensorIDs_all = round( ...
        Tloc{:,'No in simulation'});

elseif ismember('sensor_id', varNames)

    sensorIDs_all = round( ...
        Tloc{:,'sensor_id'});

elseif ismember('SensorID', varNames)

    sensorIDs_all = round( ...
        Tloc{:,'SensorID'});

else

    % Row index = sensor ID
    sensorIDs_all = (1:height(Tloc)).';

    fprintf(['Sensor ID column not found. ', ...
             'Using row indices.\n']);

end

if any(~isfinite(XYZ_sensors_all(:)))
    error('Sensor coordinates contain NaN or Inf.');
end

if numel(unique(sensorIDs_all)) ~= ...
        numel(sensorIDs_all)
    error('Duplicate sensor IDs found.');
end

fprintf('Sensor coordinate file loaded.\n');
fprintf('Sensor candidates = %d\n', ...
    numel(sensorIDs_all));

%% =========================================================
%  7. Common visualization settings
% ==========================================================

% Common color limits
colorLimits = [min(Sd_rel), max(Sd_rel)];

if colorLimits(1) == colorLimits(2)

    delta = max(abs(colorLimits(1)), 1) * 1e-6;

    colorLimits = colorLimits + [-delta delta];

end

% Common spatial limits
xyzMin = min(XYZ, [], 1);
xyzMax = max(XYZ, [], 1);

xyzRange = xyzMax - xyzMin;

margin = 0.03 * max(xyzRange);

commonXLim = [xyzMin(1)-margin, ...
              xyzMax(1)+margin];

commonYLim = [xyzMin(2)-margin, ...
              xyzMax(2)+margin];

commonZLim = [xyzMin(3)-margin, ...
              xyzMax(3)+margin];

%% =========================================================
%  8. Process sensor counts
% ==========================================================

for countIdx = 1:numel(sensorCounts)

    Ns = sensorCounts(countIdx);

    resultFile = fullfile( ...
        resultDir, ...
        sprintf(csvTemplate, selected_axis, Ns));

    if ~isfile(resultFile)
        error('Result CSV not found: %s', resultFile);
    end

    GA = readmatrix(resultFile);

    % Remove fully NaN rows
    GA = GA(~all(isnan(GA), 2), :);

    nRows = size(GA, 1);
    nCols = size(GA, 2);

    fprintf('\nResult CSV: %s\n', resultFile);
    fprintf('Rows = %d, Columns = %d\n', ...
        nRows, nCols);

    if nCols < 6
        error('Sensor IDs must start from column 6.');
    end

    currentRowEnd = min(rowEnd, nRows);

    if rowStart > currentRowEnd
        error('Insufficient rows in result CSV.');
    end

    selectedRows = rowStart:currentRowEnd;

    nPlots = numel(selectedRows);
    nFigures = ceil(nPlots / plotsPerFigure);

    %% =====================================================
    %  9. Create figures
    % =======================================================

    for figIdx = 1:nFigures

        firstPlot = (figIdx-1)*plotsPerFigure + 1;
        lastPlot = min(figIdx*plotsPerFigure, nPlots);

        plotIndices = firstPlot:lastPlot;

        % Large figure
        fig = figure( ...
            'Color', 'w', ...
            'Name', sprintf( ...
                '%s-axis | %d sensors | %d/%d', ...
                axisLabel, Ns, figIdx, nFigures), ...
            'NumberTitle', 'off', ...
            'Units', 'normalized', ...
            'OuterPosition', [0 0 1 1]);

        % Compact tiled layout
        tl = tiledlayout( ...
            fig, ...
            nTileRows, ...
            nTileCols, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

        % Remember one axes for shared colorbar
        axForColorbar = [];

        %% =================================================
        %  10. Plot each selected placement
        % ===================================================

        for p = plotIndices

            rowIdx = selectedRows(p);

            w1 = GA(rowIdx, 1);
            w2 = GA(rowIdx, 3);

            % Selected sensor IDs
            idsRaw = GA(rowIdx, 6:end);
            idsRaw = idsRaw(isfinite(idsRaw));

            ids = unique(round(idsRaw(:)), 'stable');

            [isFound, locations] = ismember( ...
                ids, sensorIDs_all);

            if any(~isFound)

                missingIDs = ids(~isFound);

                warning( ...
                    'Row %d: Unknown sensor IDs: %s', ...
                    rowIdx, mat2str(missingIDs.'));

            end

            XYZ_selected = XYZ_sensors_all( ...
                locations(isFound), :);

            fprintf( ...
                'Row %2d: w1 = %.3f, w2 = %.3f, sensors = %d\n', ...
                rowIdx, w1, w2, ...
                size(XYZ_selected, 1));

            % Create tiled axes
            ax = nexttile(tl);

            if isempty(axForColorbar)
                axForColorbar = ax;
            end

            % Background sensitivity distribution
            scatter3( ...
                ax, ...
                XYZ(:,1), ...
                XYZ(:,2), ...
                XYZ(:,3), ...
                Sz, ...
                Sd_rel, ...
                'filled');

            hold(ax, 'on');

            % Selected sensors
            scatter3( ...
                ax, ...
                XYZ_selected(:,1), ...
                XYZ_selected(:,2), ...
                XYZ_selected(:,3), ...
                sensorMarkerSize, ...
                'k', ...
                'filled', ...
                'MarkerEdgeColor', 'w');

            % Maintain 3D proportions
            axis(ax, 'equal');
            axis(ax, 'vis3d');

            % Common limits
            xlim(ax, commonXLim);
            ylim(ax, commonYLim);
            zlim(ax, commonZLim);

            % Common camera
            view(ax, viewAz, viewEl);

            if showGrid
                grid(ax, 'on');
            else
                grid(ax, 'off');
            end

            if showAxisLabels

                xlabel(ax, 'X [m]');
                ylabel(ax, 'Y [m]');
                zlabel(ax, 'Z [m]');

            else

                xlabel(ax, '');
                ylabel(ax, '');
                zlabel(ax, '');

            end

            % No axes title.
            % Show lambda inside the panel instead.
            text( ...
                ax, ...
                0.02, 0.96, ...
                sprintf('\\lambda = %.2f', w1), ...
                'Units', 'normalized', ...
                'FontSize', 14, ...
                'FontWeight', 'bold', ...
                'Interpreter', 'tex', ...
                'HorizontalAlignment', 'left', ...
                'VerticalAlignment', 'top', ...
                'Color', 'k');

            % Colormap
            colormap(ax, 'jet');
            clim(ax, colorLimits);

            % Reduce extra axes padding
            % Do not set PositionConstraint:
            % tiledlayout manages axes positioning.
            ax.LooseInset = [0 0 0 0];

            hold(ax, 'off');

        end

        %% =================================================
        %  11. Shared colorbar
        % ===================================================

        % No figure title.
        % One colorbar per figure.

        if showColorbar && ~isempty(axForColorbar)

            cb = colorbar(axForColorbar);

            cb.Layout.Tile = 'east';

            cb.Label.String = sprintf( ...
                'S_%s', axisChar);

            cb.FontSize = 12;

        end

        drawnow;

    end

end

fprintf('\n========================================\n');
fprintf('Selected sensor placement plotting completed.\n');
fprintf('No files were saved.\n');
fprintf('========================================\n');

end

%% =========================================================
%  Helper: Get sensitivity distribution
% ==========================================================

function Sd_rel = getSdRel(ModelInfo, axis_label)

axis_label = lower(axis_label);

if isfield(ModelInfo, 'Sd_rel_row') && ...
        isstruct(ModelInfo.Sd_rel_row) && ...
        isfield(ModelInfo.Sd_rel_row, axis_label)

    Sd_rel = ModelInfo.Sd_rel_row.(axis_label);

else

    error( ...
        'ModelInfo.Sd_rel_row.%s was not found.', ...
        axis_label);

end

end
