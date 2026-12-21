
%% 05_analyze_sensor_distribution_3D.m
%
% Quantitative analysis of 3D GA sensor placements
%
% Analysis:
%   1. Fraction of sensors in high-sensitivity regions
%   2. Fraction of sensors in low-sensitivity regions
%   3. Nearest-neighbor distance among selected sensors
%   4. Sensitivity coverage vs. spatial dispersion
%
% Input:
%   00_Core_Data/ModelInfo.mat
%   00_Core_Data/sensor_coordinates.csv
%   05_Sensor_Placement_3D/Results/weighted_objective/
%
% Output:
%   MATLAB figures only.
%   NO files are saved.

clear;
clc;
close all;

%% =========================================================
%  1. User settings
% ==========================================================

N_select = 40;

% GA axis weights
wx = 1/3;
wy = 1/3;
wz = 1/3;

% Sensitivity thresholds
highFraction = 0.10;
lowFraction  = 0.10;

% Use file selection dialog if necessary
useFileDialog = false;

% Plot settings
fontSize = 12;
lineWidth = 1.8;
markerSize = 6;

axisColors = [
    0.8500 0.3250 0.0980
    0.0000 0.4470 0.7410
    0.4660 0.6740 0.1880
];

%% =========================================================
%  2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

coreDir = fullfile(projectDir, '00_Core_Data');

gaResultDir = fullfile( ...
    projectDir, ...
    '05_Sensor_Placement_3D', ...
    'Results', ...
    'weighted_objective');

weightTag = sprintf( ...
    'wx%.12f_wy%.12f_wz%.12f', ...
    wx, wy, wz);

gaFile = fullfile( ...
    gaResultDir, ...
    sprintf('GA_%d_%s.csv', N_select, weightTag));

if useFileDialog

    [fileName, filePath] = uigetfile( ...
        fullfile(gaResultDir, '*.csv'), ...
        'Select GA result CSV');

    if isequal(fileName, 0)
        error('File selection canceled.');
    end

    gaFile = fullfile(filePath, fileName);

end

assert(isfile(gaFile), ...
    'GA result file not found: %s', gaFile);

%% =========================================================
%  3. Load GA results
% ==========================================================

T = readtable( ...
    gaFile, ...
    'VariableNamingRule', 'preserve');

sensorColumns = arrayfun( ...
    @(i) sprintf('sensor%d', i), ...
    1:N_select, ...
    'UniformOutput', false);

requiredColumns = [ ...
    {'lambda'}, sensorColumns];

missingColumns = setdiff( ...
    requiredColumns, ...
    T.Properties.VariableNames);

assert(isempty(missingColumns), ...
    'Missing GA columns: %s', ...
    strjoin(missingColumns, ', '));

[lambda, sortIdx] = sort(T.lambda(:));
T = T(sortIdx, :);

selectedSensorMatrix = T{:, sensorColumns};

nCases = height(T);

assert(nCases == 21, ...
    'Expected 21 lambda conditions.');

assert(all(abs(lambda - (0:0.05:1)') < 1e-8), ...
    'Lambda values do not match 0:0.05:1.');

assert(isnumeric(selectedSensorMatrix), ...
    'Sensor IDs must be numeric.');

assert(all(isfinite(selectedSensorMatrix(:))) && ...
    all(selectedSensorMatrix(:) == ...
        round(selectedSensorMatrix(:))), ...
    'Sensor IDs must be finite integers.');

fprintf('\n========================================\n');
fprintf('3D sensor distribution analysis\n');
fprintf('========================================\n');
fprintf('GA file: %s\n', gaFile);

%% =========================================================
%  4. Load ModelInfo
% ==========================================================

modelFile = fullfile(coreDir, 'ModelInfo.mat');

assert(isfile(modelFile), ...
    'ModelInfo.mat not found.');

S = load(modelFile, 'ModelInfo');

assert(isfield(S, 'ModelInfo'), ...
    'ModelInfo structure not found.');

ModelInfo = S.ModelInfo;

XYZ_TE = double(ModelInfo.XYZ_TE);

SdX = double(ModelInfo.Sd_rel_row.x(:));
SdY = double(ModelInfo.Sd_rel_row.y(:));
SdZ = double(ModelInfo.Sd_rel_row.z(:));

Nnode = size(XYZ_TE, 1);

assert(size(XYZ_TE, 2) == 3, ...
    'XYZ_TE must be N x 3.');

assert(numel(SdX) == Nnode && ...
       numel(SdY) == Nnode && ...
       numel(SdZ) == Nnode, ...
       'Sensitivity lengths do not match XYZ_TE.');

assert(all(isfinite(XYZ_TE(:))) && ...
       all(isfinite([SdX; SdY; SdZ])), ...
       'ModelInfo contains NaN or Inf.');

% Signed sensitivities are retained.
Sd = [SdX, SdY, SdZ];

%% =========================================================
%  5. Load candidate sensor coordinates
% ==========================================================

sensorFile = fullfile( ...
    coreDir, 'sensor_coordinates.csv');

assert(isfile(sensorFile), ...
    'sensor_coordinates.csv not found.');

Tloc = readtable( ...
    sensorFile, ...
    'VariableNamingRule', 'preserve');

varNames = Tloc.Properties.VariableNames;

if all(ismember({'X','Y','Z'}, varNames))

    XYZ_candidates = Tloc{:, {'X','Y','Z'}};

elseif all(ismember({'x','y','z'}, varNames))

    XYZ_candidates = Tloc{:, {'x','y','z'}};

else

    error('X,Y,Z or x,y,z columns not found.');

end

if ismember('No in simulation', varNames)

    candidateIDs = Tloc{:, 'No in simulation'};

elseif ismember('sensor_id', varNames)

    candidateIDs = Tloc{:, 'sensor_id'};

elseif ismember('SensorID', varNames)

    candidateIDs = Tloc{:, 'SensorID'};

else

    candidateIDs = (1:height(Tloc))';

end

XYZ_candidates = double(XYZ_candidates);
candidateIDs = double(candidateIDs(:));

assert(all(isfinite(XYZ_candidates(:))), ...
    'Candidate coordinates contain NaN or Inf.');

assert(numel(unique(candidateIDs)) == ...
       numel(candidateIDs), ...
       'Duplicate candidate IDs.');

nCandidates = size(XYZ_candidates, 1);

fprintf('FEM temperature nodes: %d\n', Nnode);
fprintf('Sensor candidates: %d\n', nCandidates);

%% =========================================================
%  6. Match candidate coordinates to FEM nodes
% ==========================================================

% Each candidate is associated with its nearest
% FEM temperature node.
%
% No toolbox-specific nearest-neighbor function is used.
% Distances are calculated in blocks to limit memory usage.

nearestNode = zeros(nCandidates, 1);
nearestNodeDistance = zeros(nCandidates, 1);

blockSize = 50;

for firstIdx = 1:blockSize:nCandidates

    lastIdx = min( ...
        firstIdx + blockSize - 1, nCandidates);

    idx = firstIdx:lastIdx;

    Q = XYZ_candidates(idx, :);

    % Squared Euclidean distances:
    % ||q-p||^2 = ||q||^2 + ||p||^2 - 2q*p'

    q2 = sum(Q.^2, 2);
    p2 = sum(XYZ_TE.^2, 2)';

    D2 = q2 + p2 - 2*(Q*XYZ_TE');

    D2 = max(D2, 0);

    [minD2, minIdx] = min(D2, [], 2);

    nearestNode(idx) = minIdx;
    nearestNodeDistance(idx) = sqrt(minD2);

end

% Sensitivity at each candidate position
Sd_candidates = Sd(nearestNode, :);

fprintf('Candidate-to-FEM nearest-node mapping done.\n');
fprintf('Mean mapping distance: %.6g\n', ...
    mean(nearestNodeDistance));
fprintf('Max mapping distance: %.6g\n', ...
    max(nearestNodeDistance));

%% =========================================================
%  7. Define high/low sensitivity regions
% ==========================================================

% Magnitudes are used ONLY to rank sensitivity.
% The signed Sd values are not modified.

SdMagnitude = abs(Sd_candidates);

highMask = false(nCandidates, 3);
lowMask  = false(nCandidates, 3);

nHigh = max(1, ceil(highFraction*nCandidates));
nLow  = max(1, ceil(lowFraction*nCandidates));

axisNames = {'X','Y','Z'};

for a = 1:3

    [~, order] = sort( ...
        SdMagnitude(:,a), 'ascend');

    lowMask(order(1:nLow), a) = true;

    highMask(order(end-nHigh+1:end), a) = true;

end

fprintf('\nSensitivity region definitions:\n');
fprintf('High sensitivity: top %.1f%% (%d candidates)\n', ...
    highFraction*100, nHigh);
fprintf('Low sensitivity : bottom %.1f%% (%d candidates)\n', ...
    lowFraction*100, nLow);

%% =========================================================
%  8. Analyze all lambda conditions
% ==========================================================

highRatio = zeros(nCases, 3);
lowRatio = zeros(nCases, 3);

meanNN = zeros(nCases, 1);
minNN = zeros(nCases, 1);
medianNN = zeros(nCases, 1);

% Weighted high-sensitivity coverage
weightedHighRatio = zeros(nCases, 1);

weights = [wx, wy, wz];

for k = 1:nCases

    selectedIDs = selectedSensorMatrix(k, :)';

    assert(numel(unique(selectedIDs)) == N_select, ...
        'Duplicate sensor IDs at lambda %.2f.', ...
        lambda(k));

    [found, selectedIdx] = ismember( ...
        selectedIDs, candidateIDs);

    assert(all(found), ...
        'Unknown sensor ID at lambda %.2f.', ...
        lambda(k));

    % ---------------------------------------------
    % High/low sensitivity placement ratios
    % ---------------------------------------------

    for a = 1:3

        highRatio(k,a) = ...
            mean(highMask(selectedIdx,a));

        lowRatio(k,a) = ...
            mean(lowMask(selectedIdx,a));

    end

    weightedHighRatio(k) = ...
        highRatio(k,:) * weights(:);

    % ---------------------------------------------
    % Spatial nearest-neighbor distance
    % ---------------------------------------------

    P = XYZ_candidates(selectedIdx, :);

    % Pairwise Euclidean distances
    D2 = sum(P.^2,2) + sum(P.^2,2)' ...
        - 2*(P*P');

    D = sqrt(max(D2,0));

    % Exclude self-distance
    D(1:N_select+1:end) = Inf;

    nearestDistances = min(D, [], 2);

    meanNN(k) = mean(nearestDistances);
    minNN(k) = min(nearestDistances);
    medianNN(k) = median(nearestDistances);

end

fprintf('\nAll lambda conditions analyzed.\n');

%% =========================================================
%  9. Figure 1: High-sensitivity placement ratio
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','High-sensitivity sensor placement');

hold on;

for a = 1:3

    plot( ...
        lambda, ...
        highRatio(:,a)*100, ...
        '-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',lineWidth, ...
        'MarkerSize',markerSize, ...
        'DisplayName',axisNames{a});

end

xlabel('\lambda');
ylabel('Sensors in high-sensitivity region [%]');

title('High-sensitivity sensor placement');

legend('Location','best');

xlim([0 1]);
ylim([0 100]);

grid on;
box on;

set(gca,'FontSize',fontSize);

hold off;

%% =========================================================
% 10. Figure 2: Low-sensitivity placement ratio
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Low-sensitivity sensor placement');

hold on;

for a = 1:3

    plot( ...
        lambda, ...
        lowRatio(:,a)*100, ...
        '-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',lineWidth, ...
        'MarkerSize',markerSize, ...
        'DisplayName',axisNames{a});

end

xlabel('\lambda');
ylabel('Sensors in low-sensitivity region [%]');

title('Low-sensitivity sensor placement');

legend('Location','best');

xlim([0 1]);
ylim([0 100]);

grid on;
box on;

set(gca,'FontSize',fontSize);

hold off;

%% =========================================================
% 11. Figure 3: Nearest-neighbor distances
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Sensor spatial dispersion');

hold on;

plot( ...
    lambda, meanNN, ...
    '-o', ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'DisplayName','Mean nearest-neighbor distance');

plot( ...
    lambda, minNN, ...
    '-s', ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'DisplayName','Minimum nearest-neighbor distance');

plot( ...
    lambda, medianNN, ...
    '-^', ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'DisplayName','Median nearest-neighbor distance');

xlabel('\lambda');
ylabel('Nearest-neighbor distance [coordinate unit]');

title('Spatial dispersion of selected sensors');

legend('Location','best');

xlim([0 1]);

grid on;
box on;

set(gca,'FontSize',fontSize);

hold off;

%% =========================================================
% 12. Figure 4: Coverage vs spatial dispersion
% ==========================================================

figure( ...
    'Color','w', ...
    'Name','Sensitivity coverage vs spatial dispersion');

scatter( ...
    weightedHighRatio*100, ...
    meanNN, ...
    75, ...
    lambda, ...
    'filled');

hold on;

colormap(jet);
clim([0 1]);

cb = colorbar;
cb.Label.String = '\lambda';
cb.Label.Interpreter = 'tex';

for k = 1:nCases

    text( ...
        weightedHighRatio(k)*100, ...
        meanNN(k), ...
        sprintf(' %.2f',lambda(k)), ...
        'FontSize',9);

end

xlabel('Weighted high-sensitivity placement ratio [%]');
ylabel('Mean nearest-neighbor distance [coordinate unit]');

title('Sensitivity placement vs spatial dispersion');

grid on;
box on;

set(gca,'FontSize',fontSize);

hold off;

%% =========================================================
% 13. Display numerical results
% ==========================================================

resultTable = table( ...
    lambda, ...
    highRatio(:,1)*100, ...
    highRatio(:,2)*100, ...
    highRatio(:,3)*100, ...
    lowRatio(:,1)*100, ...
    lowRatio(:,2)*100, ...
    lowRatio(:,3)*100, ...
    meanNN, ...
    minNN, ...
    medianNN, ...
    'VariableNames', { ...
        'lambda', ...
        'High_X_pct', ...
        'High_Y_pct', ...
        'High_Z_pct', ...
        'Low_X_pct', ...
        'Low_Y_pct', ...
        'Low_Z_pct', ...
        'Mean_NN', ...
        'Min_NN', ...
        'Median_NN'});

fprintf('\n========================================\n');
fprintf('Numerical results\n');
fprintf('========================================\n');

disp(resultTable);

fprintf('\n========================================\n');
fprintf('Analysis completed.\n');
fprintf('No files were saved.\n');
fprintf('========================================\n');
