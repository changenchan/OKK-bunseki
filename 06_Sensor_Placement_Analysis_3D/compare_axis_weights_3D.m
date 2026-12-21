
%% 06_compare_axis_weights_3D.m
%
% Compare GA sensor placement results obtained with
% different axis-weight combinations (wx, wy, wz).
%
% Input:
%   05_Sensor_Placement_3D/Results/weighted_objective/
%       GA_40_wx..._wy..._wz....csv
%
% Expected CSV columns:
%   lambda, wx, wy, wz,
%   Cx, Rx, Jx,
%   Cy, Ry, Jy,
%   Cz, Rz, Jz,
%   C3D, R3D, J3D,
%   sensor1, ..., sensor40
%
% Outputs:
%   Figure 1: Cx, Cy, Cz vs lambda
%   Figure 2: Rx, Ry, Rz vs lambda
%   Figure 3: Jx, Jy, Jz vs lambda
%   Figure 4: Selected-sensor overlap between weights
%   Figure 5: C3D and R3D vs lambda
%
% No files are saved.

clear;
clc;
close all;

%% =========================================================
% 1. Settings
% ==========================================================

N_select = 40;

% Lambda for sensor overlap comparison
lambdaCompare = 0.50;

% Plot settings
fontSize = 11;
lineWidth = 1.8;
markerSize = 5;

% Whether to display numeric tables
showTables = true;

%% =========================================================
% 2. Directories
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

gaResultDir = fullfile( ...
    projectDir, ...
    '05_Sensor_Placement_3D', ...
    'Results', ...
    'weighted_objective');

assert(isfolder(gaResultDir), ...
    'GA result directory not found: %s', gaResultDir);

%% =========================================================
% 3. Discover GA result CSV files
% ==========================================================

filePattern = sprintf('GA_%d_wx*_wy*_wz*.csv', N_select);

files = dir(fullfile(gaResultDir, filePattern));

if isempty(files)
    error('No GA result CSV files were found.');
end

fprintf('\n========================================\n');
fprintf('Axis-weight comparison\n');
fprintf('========================================\n');
fprintf('Detected %d candidate CSV files.\n', numel(files));

%% =========================================================
% 4. Read and validate results
% ==========================================================

requiredColumns = { ...
    'lambda', 'wx', 'wy', 'wz', ...
    'Cx', 'Rx', 'Jx', ...
    'Cy', 'Ry', 'Jy', ...
    'Cz', 'Rz', 'Jz', ...
    'C3D', 'R3D', 'J3D'};

sensorColumns = arrayfun( ...
    @(i) sprintf('sensor%d', i), ...
    1:N_select, ...
    'UniformOutput', false);

allRequiredColumns = [requiredColumns, sensorColumns];

results = struct( ...
    'file', {}, ...
    'weights', {}, ...
    'label', {}, ...
    'T', {}, ...
    'sensors', {});

for f = 1:numel(files)

    filePath = fullfile(files(f).folder, files(f).name);

    T = readtable( ...
        filePath, ...
        'VariableNamingRule', 'preserve');

    missingColumns = setdiff( ...
        allRequiredColumns, ...
        T.Properties.VariableNames);

    if ~isempty(missingColumns)
        warning( ...
            'Skipping %s: missing columns %s', ...
            files(f).name, ...
            strjoin(missingColumns, ', '));
        continue;
    end

    if height(T) == 0
        warning('Skipping empty CSV: %s', files(f).name);
        continue;
    end

    % Sort by lambda
    [~, idx] = sort(T.lambda);
    T = T(idx, :);

    W = T{:, {'wx','wy','wz'}};

    if any(~isfinite(W(:))) || ...
       any(abs(W - W(1,:)) > 1e-8, 'all')
        warning( ...
            'Skipping %s: inconsistent weights.', ...
            files(f).name);
        continue;
    end

    weights = W(1,:);

    if any(weights < -1e-8) || ...
       abs(sum(weights)-1) > 1e-6
        warning( ...
            'Skipping %s: invalid weight sum.', ...
            files(f).name);
        continue;
    end

    if any(~isfinite(T.lambda)) || ...
       any(diff(T.lambda) <= 0)
        warning( ...
            'Skipping %s: invalid lambda values.', ...
            files(f).name);
        continue;
    end

    selectedSensors = T{:, sensorColumns};

    if ~isnumeric(selectedSensors) || ...
       any(~isfinite(selectedSensors(:))) || ...
       any(selectedSensors(:) ~= round(selectedSensors(:)))
        warning( ...
            'Skipping %s: invalid sensor IDs.', ...
            files(f).name);
        continue;
    end

    if any( ...
        arrayfun( ...
            @(r) numel(unique(selectedSensors(r,:))), ...
            (1:height(T))') ~= N_select)
        warning( ...
            'Skipping %s: duplicate selected sensors.', ...
            files(f).name);
        continue;
    end

    numericColumns = { ...
        'Cx','Rx','Jx', ...
        'Cy','Ry','Jy', ...
        'Cz','Rz','Jz', ...
        'C3D','R3D','J3D'};

    if any(~isfinite(T{:,numericColumns}), 'all')
        warning( ...
            'Skipping %s: non-finite metrics.', ...
            files(f).name);
        continue;
    end

    label = sprintf( ...
        'w=(%.2f, %.2f, %.2f)', ...
        weights(1), weights(2), weights(3));

    newResult.file = files(f).name;
    newResult.weights = weights;
    newResult.label = label;
    newResult.T = T;
    newResult.sensors = selectedSensors;

    results(end+1) = newResult; %#ok<SAGROW>

end

nWeights = numel(results);

if nWeights < 2
    fprintf('\nOnly %d valid weight condition(s) found.\n', ...
        nWeights);
    fprintf('Run GA with additional axis weights first.\n');
    fprintf('No comparison figures generated.\n');
    return;
end

%% =========================================================
% 5. Sort weight conditions
% ==========================================================

weightMatrix = vertcat(results.weights);

[~, sortIdx] = sortrows(weightMatrix, [1 2 3]);

results = results(sortIdx);

weightMatrix = vertcat(results.weights);

% Check duplicate weight conditions
for i = 1:nWeights
    for j = i+1:nWeights
        if all(abs( ...
            weightMatrix(i,:) - weightMatrix(j,:)) < 1e-8)
            error( ...
                'Duplicate weight conditions: %s and %s', ...
                results(i).file, results(j).file);
        end
    end
end

fprintf('\nValid weight conditions: %d\n', nWeights);

for i = 1:nWeights
    fprintf('%2d: %s\n', i, results(i).label);
end

%% =========================================================
% 6. Check lambda consistency
% ==========================================================

lambdaReference = results(1).T.lambda(:);
nLambda = numel(lambdaReference);

for i = 2:nWeights

    lambdaCurrent = results(i).T.lambda(:);

    if numel(lambdaCurrent) ~= nLambda || ...
       any(abs(lambdaCurrent - lambdaReference) > 1e-8)

        error( ...
            ['Lambda conditions differ between CSV files. ' ...
             'Check: %s'], ...
            results(i).file);
    end

end

lambda = lambdaReference;

fprintf('\nLambda conditions: %d\n', nLambda);
fprintf('Lambda range: %.2f to %.2f\n', ...
    min(lambda), max(lambda));

%% =========================================================
% 7. Plot colors
% ==========================================================

colors = lines(nWeights);

axisNames = {'X','Y','Z'};

Ccolumns = {'Cx','Cy','Cz'};
Rcolumns = {'Rx','Ry','Rz'};
Jcolumns = {'Jx','Jy','Jz'};

%% =========================================================
% 8. Figure 1: Completeness vs lambda
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Completeness comparison', ...
    'Position',[100 100 1350 430]);

tiledlayout(1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for a = 1:3

    ax = nexttile;
    hold(ax,'on');

    for i = 1:nWeights

        T = results(i).T;

        plot(ax, ...
            lambda, ...
            T.(Ccolumns{a}), ...
            '-o', ...
            'Color',colors(i,:), ...
            'LineWidth',lineWidth, ...
            'MarkerSize',markerSize, ...
            'DisplayName',results(i).label);

    end

    xlabel(ax,'\lambda');
    ylabel(ax,sprintf('C_%s',lower(axisNames{a})));
    title(ax,sprintf('%s-axis Completeness',axisNames{a}));

    xlim(ax,[min(lambda),max(lambda)]);

    grid(ax,'on');
    box(ax,'on');

    set(ax,'FontSize',fontSize);

    if a == 3
        legend(ax,'Location','bestoutside');
    end

    hold(ax,'off');

end

%% =========================================================
% 9. Figure 2: Robustness vs lambda
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Robustness comparison', ...
    'Position',[100 100 1350 430]);

tiledlayout(1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for a = 1:3

    ax = nexttile;
    hold(ax,'on');

    for i = 1:nWeights

        T = results(i).T;

        plot(ax, ...
            lambda, ...
            T.(Rcolumns{a}), ...
            '-o', ...
            'Color',colors(i,:), ...
            'LineWidth',lineWidth, ...
            'MarkerSize',markerSize, ...
            'DisplayName',results(i).label);

    end

    xlabel(ax,'\lambda');
    ylabel(ax,sprintf('R_%s',lower(axisNames{a})));
    title(ax,sprintf('%s-axis Robustness',axisNames{a}));

    xlim(ax,[min(lambda),max(lambda)]);

    grid(ax,'on');
    box(ax,'on');

    set(ax,'FontSize',fontSize);

    if a == 3
        legend(ax,'Location','bestoutside');
    end

    hold(ax,'off');

end

%% =========================================================
% 10. Figure 3: Objective values vs lambda
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Objective comparison', ...
    'Position',[100 100 1350 430]);

tiledlayout(1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for a = 1:3

    ax = nexttile;
    hold(ax,'on');

    for i = 1:nWeights

        T = results(i).T;

        plot(ax, ...
            lambda, ...
            T.(Jcolumns{a}), ...
            '-o', ...
            'Color',colors(i,:), ...
            'LineWidth',lineWidth, ...
            'MarkerSize',markerSize, ...
            'DisplayName',results(i).label);

    end

    xlabel(ax,'\lambda');
    ylabel(ax,sprintf('J_%s',lower(axisNames{a})));
    title(ax,sprintf('%s-axis Objective',axisNames{a}));

    xlim(ax,[min(lambda),max(lambda)]);

    grid(ax,'on');
    box(ax,'on');

    set(ax,'FontSize',fontSize);

    if a == 3
        legend(ax,'Location','bestoutside');
    end

    hold(ax,'off');

end

%% =========================================================
% 11. Figure 4: Sensor placement overlap
% ==========================================================

% Compare selected sensors at lambdaCompare.
% Overlap = number of shared sensors / N_select.

[lambdaError, lambdaIdx] = min( ...
    abs(lambda - lambdaCompare));

if lambdaError > 1e-8
    error( ...
        'lambdaCompare = %.2f not found.', ...
        lambdaCompare);
end

overlapMatrix = zeros(nWeights,nWeights);

for i = 1:nWeights

    sensorsI = results(i).sensors(lambdaIdx,:);

    for j = 1:nWeights

        sensorsJ = results(j).sensors(lambdaIdx,:);

        nShared = numel(intersect(sensorsI,sensorsJ));

        overlapMatrix(i,j) = ...
            nShared / N_select * 100;

    end

end

figure( ...
    'Color','w', ...
    'Name','Sensor placement overlap', ...
    'Position',[150 100 850 700]);

imagesc(overlapMatrix);

axis equal tight;

colormap(parula);
clim([0 100]);

cb = colorbar;
cb.Label.String = 'Shared sensors [%]';

xticks(1:nWeights);
yticks(1:nWeights);

xticklabels({results.label});
yticklabels({results.label});

xtickangle(45);

title(sprintf( ...
    'Sensor placement overlap at \\lambda = %.2f', ...
    lambdaCompare));

set(gca,'FontSize',fontSize);

for i = 1:nWeights
    for j = 1:nWeights

        value = overlapMatrix(i,j);

        if value >= 50
            textColor = 'w';
        else
            textColor = 'k';
        end

        text( ...
            j,i, ...
            sprintf('%.0f%%',value), ...
            'HorizontalAlignment','center', ...
            'FontWeight','bold', ...
            'Color',textColor);

    end
end

%% =========================================================
% 12. Figure 5: 3D aggregate metrics
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','3D aggregate metrics', ...
    'Position',[100 100 1200 480]);

tiledlayout(1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

aggregateColumns = {'C3D','R3D'};
aggregateTitles = { ...
    '3D Completeness', ...
    '3D Robustness'};

for p = 1:2

    ax = nexttile;
    hold(ax,'on');

    for i = 1:nWeights

        T = results(i).T;

        plot(ax, ...
            lambda, ...
            T.(aggregateColumns{p}), ...
            '-o', ...
            'Color',colors(i,:), ...
            'LineWidth',lineWidth, ...
            'MarkerSize',markerSize, ...
            'DisplayName',results(i).label);

    end

    xlabel(ax,'\lambda');
    ylabel(ax,aggregateColumns{p});
    title(ax,aggregateTitles{p});

    xlim(ax,[min(lambda),max(lambda)]);

    grid(ax,'on');
    box(ax,'on');

    set(ax,'FontSize',fontSize);

    if p == 2
        legend(ax,'Location','bestoutside');
    end

    hold(ax,'off');

end

%% =========================================================
% 13. Numerical comparison at lambdaCompare
% ==========================================================

fprintf('\n========================================\n');
fprintf('Comparison at lambda = %.2f\n',lambdaCompare);
fprintf('========================================\n');

comparisonMatrix = zeros(nWeights, 16);

for i = 1:nWeights

    T = results(i).T;

    comparisonMatrix(i,:) = [ ...
        results(i).weights, ...
        T.Cx(lambdaIdx), ...
        T.Cy(lambdaIdx), ...
        T.Cz(lambdaIdx), ...
        T.Rx(lambdaIdx), ...
        T.Ry(lambdaIdx), ...
        T.Rz(lambdaIdx), ...
        T.Jx(lambdaIdx), ...
        T.Jy(lambdaIdx), ...
        T.Jz(lambdaIdx), ...
        T.C3D(lambdaIdx), ...
        T.R3D(lambdaIdx), ...
        T.J3D(lambdaIdx), ...
        i];

end

comparisonTable = array2table( ...
    comparisonMatrix(:,1:15), ...
    'VariableNames', { ...
        'wx','wy','wz', ...
        'Cx','Cy','Cz', ...
        'Rx','Ry','Rz', ...
        'Jx','Jy','Jz', ...
        'C3D','R3D','J3D'});

comparisonTable.Condition = ...
    string({results.label})';

comparisonTable = movevars( ...
    comparisonTable, ...
    'Condition', ...
    'Before',1);

if showTables
    disp(comparisonTable);
end

%% =========================================================
% 14. Pairwise overlap summary
% ==========================================================

fprintf('\n========================================\n');
fprintf('Selected sensor overlap\n');
fprintf('========================================\n');

overlapTable = array2table( ...
    overlapMatrix, ...
    'VariableNames', ...
    matlab.lang.makeValidName( ...
        compose('Condition_%d',1:nWeights)));

overlapTable.Condition = ...
    string({results.label})';

overlapTable = movevars( ...
    overlapTable, ...
    'Condition', ...
    'Before',1);

if showTables
    disp(overlapTable);
end

%% =========================================================
% 15. Summary
% ==========================================================

fprintf('\n========================================\n');
fprintf('Analysis completed.\n');
fprintf('Compared weight conditions: %d\n',nWeights);
fprintf('Compared lambda conditions: %d\n',nLambda);
fprintf('Selected sensors per condition: %d\n',N_select);
fprintf('No files were saved.\n');
fprintf('========================================\n');
