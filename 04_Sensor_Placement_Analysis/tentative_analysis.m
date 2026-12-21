
%% tentative_analysis.m
% ================================================================
% Temporary analysis of manually selected sensors
%
% Axis: Z
% Sensor count: 40
%
% Display figures only.
% No PNG / CSV / MAT files are saved.
%
% Required existing functions:
%   analysis_prepare_data.m
%   analysis_CR.m
%   analysis_error.m
%   analysis_contribution.m
%   analysis_dynamics.m
%   analysis_spatial.m
%
% Place in:
%   04_Sensor_Placement_Analysis/
% ================================================================

clear;
clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);
addpath(scriptDir);

%% ================================================================
% USER SETTINGS
% ================================================================

% Enter exactly 40 unique sensor IDs.
manualSensorIDs =[343, 221, 183, 322, 131, 220, 74, 194, 201, 12, 71, 304, 257, 360, 278, 306, 7, 382, 26, 259, 313, 297, 361, 11, 124, 241, 352, 344, 206, 92, 47, 261, 62, 210, 90, 41, 311, 119, 301, 366];

axisName = 'z';

% Selected rows for detailed analysis
manualRows = [94 182 272 357 450 626];

% Number of sensors displayed in contribution figures
topK = 10;

%% ================================================================
% Validate sensor IDs
% ================================================================

manualSensorIDs = manualSensorIDs(:);

assert(numel(manualSensorIDs)==40, ...
    'Exactly 40 sensor IDs are required.');

assert(all(isfinite(manualSensorIDs)), ...
    'Sensor IDs must be finite.');

assert(all(manualSensorIDs==round(manualSensorIDs)), ...
    'Sensor IDs must be integers.');

assert(all(manualSensorIDs>=1 & manualSensorIDs<=398), ...
    'Sensor IDs must be between 1 and 398.');

assert(numel(unique(manualSensorIDs))==40, ...
    'Duplicate sensor IDs are not allowed.');

%% ================================================================
% Configuration
% ================================================================

cfg = struct();

cfg.axes = {'z'};
cfg.sensorCount = 40;

cfg.lambda.all = [];
cfg.lambda.detail = [];
cfg.lambda.tolerance = 1e-7;

%% Input files

coreDir = fullfile(projectRoot,'00_Core_Data');

cfg.files.model = fullfile(coreDir,'ModelInfo.mat');

cfg.files.merged = fullfile( ...
    coreDir,'merged_displacement_temperature.csv');

cfg.files.rank = fullfile( ...
    coreDir,'distance_rank_3d_from_ModelInfo.csv');

cfg.files.sensorLocation = fullfile( ...
    coreDir,'id_location_from_ttt.csv');

%% Time

cfg.time.column = '';
cfg.time.sampleIntervalSec = [];
cfg.time.zeroAtFirst = true;
cfg.time.displayScale = 1e4;

%% Measured displacement columns

cfg.measuredColumn.x = 'X_Higher';
cfg.measuredColumn.y = 'Y_Higher';
cfg.measuredColumn.z = 'Z';

%% Selected times

cfg.select.mode = 'manual';
cfg.select.manualRows = manualRows;
cfg.select.manualTimesSec = [];
cfg.select.nAuto = 5;
cfg.select.minGapSamples = 100;

%% Error analysis

cfg.error.smoothSamples = 11;
cfg.error.slopeThresholdFrac = 0.05;
cfg.error.minOppositeRunSamples = 5;
cfg.error.rollingRMSamples = 101;
cfg.error.temperatureSlopeThresholdFrac = 0.05;

%% Contribution analysis

cfg.contrib.topK = topK;

%% Dynamics analysis

cfg.dynamics.maxLagSamples = 200;
cfg.dynamics.minOverlapFraction = 0.70;
cfg.dynamics.peakNeighborhood = 60;
cfg.dynamics.peakProminenceFrac = 0.04;
cfg.dynamics.peakMatchSamples = 200;

cfg.dynamics.windowMode = 'selected';
cfg.dynamics.manualWindowsRows = [];
cfg.dynamics.manualWindowsSec = [];
cfg.dynamics.halfWindowSamples = 100;
cfg.dynamics.maxWindows = 4;
cfg.dynamics.topK = 6;
cfg.dynamics.maxOppositePlots = 2;

%% Spatial analysis

cfg.spatial.topK = 6;
cfg.spatial.maxTimePlots = 3;
cfg.spatial.maxBackgroundNodes = 4000;
cfg.spatial.maxNodesPerRegion = 350;

%% Disable output

cfg.compare.enabled = false;

cfg.run.sensitivity = true;
cfg.run.temperature = true;

cfg.output.saveCSV = false;
cfg.output.saveFigures = false;
cfg.output.saveAllTimeSeries = false;
cfg.output.figureVisible = 'on';
cfg.output.dir = scriptDir;

%% ================================================================
% Check files
% ================================================================

requiredFiles = { ...
    cfg.files.model, ...
    cfg.files.merged, ...
    cfg.files.rank};

for k = 1:numel(requiredFiles)
    assert(isfile(requiredFiles{k}), ...
        'Required file not found: %s',requiredFiles{k});
end

%% ================================================================
% Run existing analyses
% ================================================================

fprintf('\n========================================\n');
fprintf(' Temporary Sensor Placement Analysis\n');
fprintf(' Axis: %s\n',upper(axisName));
fprintf(' Sensors: %d\n',numel(manualSensorIDs));
fprintf('========================================\n');

core = [];

[data,core] = analysis_prepare_data( ...
    cfg,axisName,manualSensorIDs,core);

cr = analysis_CR(data);
er = analysis_error(data,cfg);
co = analysis_contribution(data,cfg,er);
dy = analysis_dynamics(data,cfg,er);
sp = analysis_spatial(data);

%% ================================================================
% Print summary
% ================================================================

fprintf('\n----------- RESULTS -----------\n');
fprintf('C     = %.6f\n',cr.C);
fprintf('R     = %.6f\n',cr.R);
fprintf('RMSE  = %.6f\n',er.RMSE);
fprintf('MAE   = %.6f\n',er.MAE);
fprintf('Bias  = %.6f\n',er.Bias);
fprintf('Corr  = %.6f\n',er.r);
fprintf('MaxAE = %.6f\n',er.maxAbsError);
fprintf('-------------------------------\n');

%% ================================================================
% Prepare plotting data
% ================================================================

% The main analysis functions have already generated the
% numerical tables. Use their columns to construct figures.

T = er.timeTable;

names = T.Properties.VariableNames;

% Locate columns by candidate names.
timeCol = find_col(names, ...
    {'TimeSec','Time','SampleIndex','Sample'});

measuredCol = find_col(names, ...
    {'Measured','D_meas','MeasuredDisplacement', ...
     'DMeasured','Actual'});

predictedCol = find_col(names, ...
    {'Predicted','D_pred','PredictedDisplacement', ...
     'DPredicted','Estimated'});

errorCol = find_col(names, ...
    {'Error','Residual','EstimationError'});

% Fallback to data fields if column names differ.
if isempty(measuredCol)
    measured = data.D_meas(:);
else
    measured = T.(measuredCol);
    measured = measured(:);
end

if isempty(predictedCol)
    predicted = data.D_pred(:);
else
    predicted = T.(predictedCol);
    predicted = predicted(:);
end

if isempty(timeCol)
    x = (1:numel(measured)).';
    xLabelText = 'Sample index';
else
    x = T.(timeCol);
    x = x(:);

    if contains(lower(timeCol),'time') && ...
            ~isempty(cfg.time.sampleIntervalSec)
        x = x/1e4;
        xLabelText = 'Time (10^4 s)';
    elseif contains(lower(timeCol),'time') && ...
            isfield(data,'tSec') && ...
            ~isempty(data.tSec)
        x = x/1e4;
        xLabelText = 'Time (10^4 s)';
    else
        xLabelText = 'Sample index';
    end
end

if isempty(errorCol)
    residual = predicted-measured;
else
    residual = T.(errorCol);
    residual = residual(:);
end

N = min([numel(x),numel(measured), ...
    numel(predicted),numel(residual)]);

x = x(1:N);
measured = measured(1:N);
predicted = predicted(1:N);
residual = residual(1:N);

selectedRows = manualRows( ...
    manualRows>=1 & manualRows<=N);

%% ================================================================
% FIGURE 1: Measured vs estimated displacement
% ================================================================

figure('Name','01 Measured vs Estimated', ...
    'Color','w','Visible','on');

tiledlayout(2,1,'TileSpacing','compact');

nexttile;

plot(x,measured,'k-','LineWidth',1.5);
hold on;
plot(x,predicted,'r-','LineWidth',1.3);

for k = 1:numel(selectedRows)
    xline(x(selectedRows(k)),':', ...
        'Color',[0.65 0.65 0.65]);
end

grid on;
ylabel('Z displacement');
title(sprintf( ...
    'Manual 40 sensors | RMSE %.4f | r %.4f', ...
    er.RMSE,er.r));
legend('Measured','Estimated','Location','best');

nexttile;

plot(x,residual,'b-','LineWidth',1.1);
hold on;
yline(0,'k--');

grid on;
xlabel(xLabelText);
ylabel('Estimated - Measured');
title('Estimation error');

%% ================================================================
% FIGURE 2: Residual distribution and rolling RMSE
% ================================================================

figure('Name','02 Error Characteristics', ...
    'Color','w','Visible','on');

tiledlayout(2,1,'TileSpacing','compact');

nexttile;
histogram(residual,40);
grid on;
xlabel('Estimation error');
ylabel('Count');
title('Error distribution');

nexttile;

rollingRMSE = sqrt(movmean( ...
    residual.^2,cfg.error.rollingRMSamples));

plot(x,rollingRMSE,'LineWidth',1.3);
grid on;
xlabel(xLabelText);
ylabel('Rolling RMSE');
title('Time-dependent estimation error');

%% ================================================================
% FIGURE 3: Sensor contribution time series
% ================================================================

% Reconstruct each sensor contribution from the same
% sensitivity weights and temperature histories used
% in the estimator, when these fields are available.

if isfield(data,'w') && isfield(data,'T')

    w = data.w(:);
    temp = data.T;

    if size(temp,2)==numel(w)
        contributions = temp.*w.';
    elseif size(temp,1)==numel(w)
        contributions = temp.'.*w.';
    else
        contributions = [];
    end

else
    contributions = [];
end

if ~isempty(contributions)

    M = min(size(contributions,1),N);
    contributions = contributions(1:M,:);

    contributionScore = ...
        mean(abs(contributions),1,'omitnan');

    [~,order] = sort(contributionScore,'descend');

    nTop = min(topK,size(contributions,2));
    topIndices = order(1:nTop);

    figure('Name','03 Sensor Contributions', ...
        'Color','w','Visible','on');

    tiledlayout(2,1,'TileSpacing','compact');

    nexttile;

    plot(x(1:M),contributions(:,topIndices), ...
        'LineWidth',1.0);

    grid on;
    xlabel(xLabelText);
    ylabel('Displacement contribution');
    title(sprintf('Top %d sensor contributions',nTop));

    legend(compose('Sensor %d', ...
        manualSensorIDs(topIndices)), ...
        'Location','bestoutside');

    nexttile;

    positiveSum = sum(max(contributions,0),2);
    negativeSum = sum(min(contributions,0),2);
    totalSum = sum(contributions,2);

    plot(x(1:M),positiveSum,'r-', ...
        'LineWidth',1.2);
    hold on;

    plot(x(1:M),negativeSum,'b-', ...
        'LineWidth',1.2);

    plot(x(1:M),totalSum,'k-', ...
        'LineWidth',1.5);

    grid on;
    xlabel(xLabelText);
    ylabel('Displacement contribution');

    legend('Positive','Negative','Total', ...
        'Location','best');

    title('Positive / Negative contribution sums');

    %% ============================================================
    % FIGURE 4: Selected-time sensor contributions
    % ============================================================

    figure('Name','04 Selected Time Contributions', ...
        'Color','w','Visible','on');

    nRows = numel(selectedRows);
    nCols = 2;

    tiledlayout(ceil(nRows/nCols),nCols, ...
        'TileSpacing','compact');

    for k = 1:nRows

        row = selectedRows(k);

        nexttile;

        bar(contributions(row,:));

        grid on;
        xlabel('Sensor index (1-40)');
        ylabel('Contribution');
        title(sprintf('Sample row %d',row));

    end

end

%% ================================================================
% FIGURE 5: Lag correlation
% ================================================================

maxLag = min(cfg.dynamics.maxLagSamples,N-2);

lags = (-maxLag:maxLag).';
lagCorr = nan(size(lags));

for k = 1:numel(lags)

    lag = lags(k);

    if lag>=0

        a = measured(1:N-lag);
        b = predicted(1+lag:N);

    else

        q = -lag;
        a = measured(1+q:N);
        b = predicted(1:N-q);

    end

    valid = isfinite(a) & isfinite(b);

    if nnz(valid)>=3 && ...
            std(a(valid))>0 && std(b(valid))>0

        cc = corrcoef(a(valid),b(valid));
        lagCorr(k) = cc(1,2);

    end

end

figure('Name','05 Lag Correlation', ...
    'Color','w','Visible','on');

plot(lags,lagCorr,'LineWidth',1.4);
hold on;
xline(0,'k--');
grid on;
xlabel('Lag (samples)');
ylabel('Correlation coefficient');
title('Measured vs estimated: lag correlation');

%% ================================================================
% FIGURE 6: Sensor spatial distribution
% ================================================================

% Use sensor coordinate fields if provided by the
% prepared data.

sensorXYZ = [];

if isfield(data,'sensorXYZ')
    sensorXYZ = data.sensorXYZ;
elseif isfield(core,'sensorXYZ')
    allXYZ = core.sensorXYZ;
    if size(allXYZ,1)>=max(manualSensorIDs)
        sensorXYZ = allXYZ(manualSensorIDs,:);
    end
end

if ~isempty(sensorXYZ) && size(sensorXYZ,2)>=3

    figure('Name','06 Manual Sensor Placement 3D', ...
        'Color','w','Visible','on');

    scatter3( ...
        sensorXYZ(:,1), ...
        sensorXYZ(:,2), ...
        sensorXYZ(:,3), ...
        55,'k','filled');

    hold on;

    for k = 1:numel(manualSensorIDs)

        text( ...
            sensorXYZ(k,1), ...
            sensorXYZ(k,2), ...
            sensorXYZ(k,3), ...
            sprintf(' %d',manualSensorIDs(k)), ...
            'FontSize',8);

    end

    axis equal;
    grid on;
    view(3);

    xlabel('X');
    ylabel('Y');
    zlabel('Z');

    title('Manual 40-sensor placement');

end

%% ================================================================
% FIGURE 7: C and R summary
% ================================================================

figure('Name','07 C and R', ...
    'Color','w','Visible','on');

bar([cr.C cr.R]);

set(gca,'XTickLabel',{'C','R'});

ylabel('Evaluation value');
title('Sensor placement evaluation');
grid on;

%% ================================================================
% Finish
% ================================================================

drawnow;

fprintf('\n');
fprintf('========================================\n');
fprintf(' Temporary analysis completed.\n');
fprintf(' Figures are displayed in MATLAB.\n');
fprintf(' No files have been saved.\n');
fprintf('========================================\n');

%% ================================================================
% Local function
% ================================================================

function name = find_col(names,candidates)

name = '';

for k = 1:numel(candidates)

    idx = find(strcmpi( ...
        names,candidates{k}),1);

    if ~isempty(idx)
        name = names{idx};
        return;
    end

end

end
