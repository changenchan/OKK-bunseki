
%% plot_CR_tradeoff_by_lambda.m
%
% Purpose:
%   Visualize the trade-off between completeness C_a
%   and robustness R_a for GA-based sensor placements.
%
%   X-axis       : C_a
%   Y-axis       : R_a
%   Color        : lambda (w1)
%   Marker shape : Number of selected sensors
%
% Input:
%   Results/weighted_objective/GA_センサ数40.csv
%
% CSV columns:
%   1: w1 (lambda)
%   2: C
%   3: w2
%   4: R
%   5: J
%   6 onward: selected sensor IDs
%
% Output:
%   MATLAB Figure only (no file saved)
%
% Note:
%   selectedAxis controls plot labels.
%   It does NOT change the axis used to calculate
%   the values stored in the input CSV.

clear;
clc;

%% =========================================================
%  1. User settings (edit here)
% ==========================================================

% Number of selected sensors
% Multiple values are supported.
%
% Examples:
%   sensorCounts = [40];
%   sensorCounts = [10, 20, 40, 80];

sensorCounts = [20 40];

% Displacement direction
% Choose one of: 'x', 'y', 'z'

selectedAxis = 'z';

% Input CSV filename template
% Current GA output naming convention

csvTemplate = 'GA_%s_センサ数%d.csv';

%% =========================================================
%  2. Plot settings
% ==========================================================

% Font sizes
labelFontSize = 50;
tickFontSize  = 40;
titleFontSize = 50;
cbFontSize    = 40;

% Marker size in scatter plot
plotMarkerSize = 250;

% Marker size in legend
legendMarkerSize = 40;

% Axis limits
xLimC = [0 1];
yLimR = [0 1];

% Axis ticks
xTicks = 0:0.2:1.0;
yTicks = 0:0.2:1.0;

% Marker types for different sensor counts
markerList = {'o','s','^','d','v','>','<','p','h'};

%% =========================================================
%  3. Directory settings
% ==========================================================

% Directory containing this MATLAB script
scriptDir = fileparts(mfilename('fullpath'));

% GA result directory
inputDir = fullfile( ...
    scriptDir, ...
    'Results', ...
    'weighted_objective');

%% =========================================================
%  4. Input validation
% ==========================================================

selectedAxis = lower(char(selectedAxis));

if ~ismember(selectedAxis, {'x','y','z'})
    error('selectedAxis must be x, y, or z.');
end

if isempty(sensorCounts)
    error('sensorCounts is empty.');
end

if numel(sensorCounts) > numel(markerList)
    error(['Too many sensor counts. ', ...
           'Please extend markerList.']);
end

if any(sensorCounts <= 0) || ...
        any(sensorCounts ~= round(sensorCounts))
    error('sensorCounts must contain positive integers.');
end

if numel(unique(sensorCounts)) ~= numel(sensorCounts)
    error('sensorCounts contains duplicate values.');
end

if ~isfolder(inputDir)
    error('Input directory not found: %s', inputDir);
end

fprintf('\n========================================\n');
fprintf('C-R Trade-off Plot\n');
fprintf('========================================\n');

fprintf('Selected axis: %s\n', upper(selectedAxis));
fprintf('Sensor counts: %s\n', mat2str(sensorCounts));
fprintf('Input directory: %s\n', inputDir);

%% =========================================================
%  5. CSV column definitions
% ==========================================================

col_lambda = 1;   % w1 = lambda
col_C      = 2;   % Completeness C
col_R      = 4;   % Robustness R

%% =========================================================
%  6. Data storage
% ==========================================================

allC      = [];
allR      = [];
allLambda = [];
allGroup  = [];

%% =========================================================
%  7. Read GA result CSV files
% ==========================================================

for i = 1:numel(sensorCounts)

    Ns = sensorCounts(i);

    fileName = sprintf(csvTemplate, selectedAxis, Ns);

    csvPath = fullfile(inputDir, fileName);

    if ~isfile(csvPath)
        error('GA result CSV not found: %s', csvPath);
    end

    M = readmatrix(csvPath);

    % Remove rows containing only NaN
    M = M(~all(isnan(M), 2), :);

    % Check required columns
    if size(M, 2) < col_R
        error('CSV has insufficient columns: %s', csvPath);
    end

    % Read values
    lambda = M(:, col_lambda);
    C      = M(:, col_C);
    R      = M(:, col_R);

    % Remove invalid rows
    validRows = isfinite(lambda) & ...
                isfinite(C) & ...
                isfinite(R);

    lambda = lambda(validRows);
    C      = C(validRows);
    R      = R(validRows);

    if isempty(lambda)
        error('No valid data found in: %s', csvPath);
    end

    % Sort by lambda
    [lambda, idx] = sort(lambda);

    C = C(idx);
    R = R(idx);

    % Check number of lambda points
    if numel(lambda) ~= 21
        warning( ...
            ['Sensor count = %d: ', ...
             'Expected 21 points, found %d.'], ...
            Ns, numel(lambda));
    end

    % Append data
    allC = [allC; C];

    allR = [allR; R];

    allLambda = [allLambda; lambda];

    allGroup = [ ...
        allGroup; ...
        repmat(Ns, numel(lambda), 1)];

    fprintf('\nLoaded: %s\n', fileName);
    fprintf('  Sensor count: %d\n', Ns);
    fprintf('  Lambda points: %d\n', numel(lambda));
    fprintf('  C range: %.6f - %.6f\n', min(C), max(C));
    fprintf('  R range: %.6f - %.6f\n', min(R), max(R));

end

%% =========================================================
%  8. Axis labels
% ==========================================================

axisLabel = lower(selectedAxis);

xLabelText = sprintf('C_%s', axisLabel);
yLabelText = sprintf('R_%s', axisLabel);

titleText = sprintf( ...
    'C_%s vs R_%s', ...
    axisLabel, axisLabel);

%% =========================================================
%  9. Scatter plot
% ==========================================================

fig = figure('Color', 'w');

hold on;

h = gobjects(numel(sensorCounts), 1);

for i = 1:numel(sensorCounts)

    Ns = sensorCounts(i);

    mk = markerList{i};

    mask = (allGroup == Ns);

    h(i) = scatter( ...
        allC(mask), ...
        allR(mask), ...
        plotMarkerSize, ...
        allLambda(mask), ...
        mk, ...
        'filled' ...
    );

end

%% =========================================================
%  10. Colormap and colorbar
% ==========================================================

colormap(gca, 'jet');

cb = colorbar;

cb.Label.String = '\lambda';
cb.Label.FontSize = labelFontSize;

cb.FontSize = cbFontSize;

cb.Ticks = [0 0.5 1];

caxis([0 1]);

%% =========================================================
%  11. Axis labels and limits
% ==========================================================

xlabel( ...
    xLabelText, ...
    'FontSize', labelFontSize, ...
    'Interpreter', 'tex');

ylabel( ...
    yLabelText, ...
    'FontSize', labelFontSize, ...
    'Interpreter', 'tex');

xlim(xLimC);
ylim(yLimR);

xticks(xTicks);
yticks(yTicks);

set(gca, 'FontSize', tickFontSize);

grid on;

title( ...
    titleText, ...
    'FontSize', titleFontSize, ...
    'Interpreter', 'tex');

%% =========================================================
%  12. Legend
% ==========================================================

legendText = arrayfun( ...
    @(x) sprintf('Sensors=%d', x), ...
    sensorCounts, ...
    'UniformOutput', false);

% Create legend-only markers
legendH = gobjects(numel(sensorCounts), 1);

for i = 1:numel(sensorCounts)

    mk = markerList{i};

    legendH(i) = plot( ...
        NaN, ...
        NaN, ...
        mk, ...
        'MarkerSize', legendMarkerSize, ...
        'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'k', ...
        'LineStyle', 'none' ...
    );

end

legend( ...
    legendH, ...
    legendText, ...
    'Location', 'best');

hold off;

%% =========================================================
%  13. Completion message
% ==========================================================

fprintf('\n========================================\n');
fprintf('C-R trade-off plot completed.\n');
fprintf('Axis: %s\n', upper(selectedAxis));
fprintf('Total plotted points: %d\n', numel(allLambda));
fprintf('No output file was saved.\n');
fprintf('========================================\n');
