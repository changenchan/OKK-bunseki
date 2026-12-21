
%% 07_evaluate_estimation_accuracy_3D.m
%
% 3D thermal displacement estimation accuracy
%
% Comparisons:
%   (1) GA 40 sensors vs measured displacement
%   (2) GA 40 sensors vs all 398 sensors
%   (3) All 398 sensors vs measured displacement
%   (4) Conventional 40 sensors vs measured displacement
%
% Estimator:
%   04_Sensor_Placement_Analysis/analysis_prepare_data.m
%
% Figures:
%   01-21  GA 40 vs measured, each lambda
%   22     Axis-wise RMSE vs measured
%   23     3D RMSE vs measured
%   24     Correlation vs measured
%   25     Three-axis RMSE trade-off
%   26     Improvement over conventional
%
%   27-47  Measured / GA 40 / all 398, each lambda
%   48     Axis-wise RMSE vs all 398
%   49     3D RMSE vs all 398
%   50     Two reference RMSE comparison
%   51     Correlation vs all 398
%   52     Measured-reference RMSE comparison
%
% Outputs:
%   Results/Estimation_Accuracy/Figures/
%   Results/Estimation_Accuracy/Data/
%   Results/Estimation_Accuracy/MATLAB/
%
% No estimator retraining or modification.
% =========================================================

clear;
clc;
close all;

%% =========================================================
% 1. Settings
% ==========================================================

N_select = 40;
N_all = 398;

wx = 1/3;
wy = 1/3;
wz = 1/3;

lambdaExpected = (0:0.05:1)';

measuredColumn.x = 'X_Higher';
measuredColumn.y = 'Y_Higher';
measuredColumn.z = 'Z';

timeColumn = '';
sampleIntervalSec = [];
zeroAtFirst = true;
displayScale = 1e4;

fontSize = 11;
lineWidth = 1.5;
markerSize = 5;

measuredColor = [0.10 0.10 0.10];
estimatedColor = [0.85 0.20 0.15];
all398Color = [0.00 0.45 0.74];

axisColors = [
    0.8500 0.3250 0.0980
    0.0000 0.4470 0.7410
    0.4660 0.6740 0.1880
];

showIndividualFigures = true;
showAll398Figures = true;

useBaseline = true;

baselineSensorIDs = [ ...
    306 304 55 101 109 138 54 107 225 384 ...
    58 344 338 110 257 249 102 193 113 320 ...
    295 69 124 255 316 267 166 270 156 254 ...
    205 47 142 94 129 187 208 34 266 44];

referenceTolerance = 1e-8;

saveFigures = true;
saveCSV = true;
saveMAT = true;

figureResolution = 300;

axisNames = {'x','y','z'};

%% =========================================================
% 2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

analysis04Dir = fullfile( ...
    projectRoot,'04_Sensor_Placement_Analysis');

coreDir = fullfile( ...
    projectRoot,'00_Core_Data');

gaDir = fullfile( ...
    projectRoot, ...
    '05_Sensor_Placement_3D', ...
    'Results','weighted_objective');

assert(isfolder(analysis04Dir), ...
    '04_Sensor_Placement_Analysis not found.');

assert(isfile(fullfile( ...
    analysis04Dir,'analysis_prepare_data.m')), ...
    'analysis_prepare_data.m not found.');

addpath(analysis04Dir);

%% =========================================================
% 3. Output directories
% ==========================================================

outputRoot = fullfile( ...
    scriptDir,'Results','Estimation_Accuracy');

figureDir = fullfile(outputRoot,'Figures');
dataDir = fullfile(outputRoot,'Data');
matDir = fullfile(outputRoot,'MATLAB');

if saveFigures && ~isfolder(figureDir)
    mkdir(figureDir);
end

if saveCSV && ~isfolder(dataDir)
    mkdir(dataDir);
end

if saveMAT && ~isfolder(matDir)
    mkdir(matDir);
end

%% =========================================================
% 4. Input configuration
% ==========================================================

cfg = struct();

cfg.files.model = fullfile( ...
    coreDir,'ModelInfo.mat');

cfg.files.merged = fullfile( ...
    coreDir,'merged_displacement_temperature.csv');

cfg.files.rank = fullfile( ...
    coreDir,'distance_rank_3d_from_ModelInfo.csv');

cfg.files.sensorLocation = fullfile( ...
    coreDir,'id_location_from_ttt.csv');

cfg.measuredColumn = measuredColumn;

cfg.time.column = timeColumn;
cfg.time.sampleIntervalSec = sampleIntervalSec;
cfg.time.zeroAtFirst = zeroAtFirst;
cfg.time.displayScale = displayScale;

requiredFiles = { ...
    cfg.files.model, ...
    cfg.files.merged, ...
    cfg.files.rank};

for i = 1:numel(requiredFiles)
    assert(isfile(requiredFiles{i}), ...
        'Required file not found:\n%s',requiredFiles{i});
end

%% =========================================================
% 5. Load GA results
% ==========================================================

weightTag = sprintf( ...
    'wx%.12f_wy%.12f_wz%.12f',wx,wy,wz);

gaFile = fullfile( ...
    gaDir,sprintf('GA_%d_%s.csv', ...
    N_select,weightTag));

assert(isfile(gaFile), ...
    'GA result not found:\n%s',gaFile);

GA = readtable( ...
    gaFile,'VariableNamingRule','preserve');

sensorColumns = arrayfun( ...
    @(i) sprintf('sensor%d',i), ...
    1:N_select,'UniformOutput',false);

requiredColumns = [{'lambda'},sensorColumns];

assert(all(ismember( ...
    requiredColumns,GA.Properties.VariableNames)), ...
    'GA CSV columns are incomplete.');

[lambda,sortIdx] = sort(GA.lambda(:));
GA = GA(sortIdx,:);

selectedSensors = GA{:,sensorColumns};

nLambda = numel(lambda);

assert(nLambda==21, ...
    'Expected 21 lambda conditions.');

assert(all(abs(lambda-lambdaExpected)<1e-8), ...
    'Unexpected lambda values.');

assert(all(isfinite(selectedSensors(:))) && ...
    all(selectedSensors(:)==round(selectedSensors(:))) && ...
    all(selectedSensors(:)>=1) && ...
    all(selectedSensors(:)<=N_all), ...
    'Invalid sensor IDs.');

for k = 1:nLambda
    assert(numel(unique(selectedSensors(k,:)))==N_select, ...
        'Duplicate sensor IDs at lambda %.2f.',lambda(k));
end

%% =========================================================
% 6. Initialize
% ==========================================================

RMSE = nan(nLambda,3);
MAE = nan(nLambda,3);
MaxAE = nan(nLambda,3);
Corr = nan(nLambda,3);

RMSE3D = nan(nLambda,1);
MAE3D = nan(nLambda,1);
MaxAE3D = nan(nLambda,1);

RMSE398 = nan(nLambda,3);
MAE398 = nan(nLambda,3);
MaxAE398 = nan(nLambda,3);
Corr398 = nan(nLambda,3);

RMSE3D398 = nan(nLambda,1);
MAE3D398 = nan(nLambda,1);
MaxAE3D398 = nan(nLambda,1);

timeSeries = cell(nLambda,1);
measuredSeries = cell(nLambda,1);
estimatedSeries = cell(nLambda,1);
errorSeries = cell(nLambda,1);
errorSeries398 = cell(nLambda,1);

core = [];

fprintf('\n========================================\n');
fprintf('3D estimation accuracy analysis\n');
fprintf('========================================\n');
fprintf('GA conditions: %d\n',nLambda);
fprintf('GA sensors: %d\n',N_select);
fprintf('All sensors: %d\n',N_all);
fprintf('Output: %s\n',outputRoot);

%% =========================================================
% 7. All 398 sensors estimation
%
% This is calculated ONLY ONCE.
% The result is independent of lambda.
% ==========================================================

fprintf('\n========================================\n');
fprintf('Calculating all 398 sensors reference\n');
fprintf('========================================\n');

allSensorIDs = (1:N_all)';

[data398X,core] = analysis_prepare_data( ...
    cfg,'x',allSensorIDs,core);

[data398Y,core] = analysis_prepare_data( ...
    cfg,'y',allSensorIDs,core);

[data398Z,core] = analysis_prepare_data( ...
    cfg,'z',allSensorIDs,core);

all398Measured = [ ...
    data398X.D_meas(:), ...
    data398Y.D_meas(:), ...
    data398Z.D_meas(:)];

all398Estimated = [ ...
    data398X.D_pred(:), ...
    data398Y.D_pred(:), ...
    data398Z.D_pred(:)];

referenceTime = data398X.tSec(:);
referenceMeasured = all398Measured;

referenceTPlot = data398X.tPlot(:);
referenceXLabel = data398X.xLabel;

assert(isequal( ...
    size(all398Measured),size(all398Estimated)), ...
    'All398 dimensions mismatch.');

assert(all(isfinite(all398Estimated(:))), ...
    'All398 estimation contains NaN or Inf.');

E_all398_measured = ...
    all398Estimated-all398Measured;

RMSE_all398_measured = ...
    sqrt(mean(E_all398_measured.^2,1));

MAE_all398_measured = ...
    mean(abs(E_all398_measured),1);

MaxAE_all398_measured = ...
    max(abs(E_all398_measured),[],1);

RMSE3D_all398_measured = ...
    sqrt(mean(sum(E_all398_measured.^2,2)));

MAE3D_all398_measured = ...
    mean(sqrt(sum(E_all398_measured.^2,2)));

MaxAE3D_all398_measured = ...
    max(sqrt(sum(E_all398_measured.^2,2)));

Corr_all398_measured = nan(1,3);

for a = 1:3

    x = all398Measured(:,a);
    y = all398Estimated(:,a);

    if std(x)>0 && std(y)>0
        R = corrcoef(x,y);
        Corr_all398_measured(a) = R(1,2);
    end

end

fprintf('\nAll398 vs measured:\n');

for a = 1:3
    fprintf('RMSE %s = %.4f um, r = %.4f\n', ...
        upper(axisNames{a}), ...
        RMSE_all398_measured(a), ...
        Corr_all398_measured(a));
end

fprintf('RMSE 3D = %.4f um\n', ...
    RMSE3D_all398_measured);

%% =========================================================
% 8. Main loop: GA 40 sensors
% ==========================================================

for k = 1:nLambda

    currentLambda = lambda(k);
    ids = double(selectedSensors(k,:)');

    fprintf('\n----------------------------------------\n');
    fprintf('Lambda = %.2f (%d/%d)\n', ...
        currentLambda,k,nLambda);

    [dataX,core] = analysis_prepare_data( ...
        cfg,'x',ids,core);

    [dataY,core] = analysis_prepare_data( ...
        cfg,'y',ids,core);

    [dataZ,core] = analysis_prepare_data( ...
        cfg,'z',ids,core);

    measured = [ ...
        dataX.D_meas(:), ...
        dataY.D_meas(:), ...
        dataZ.D_meas(:)];

    estimated = [ ...
        dataX.D_pred(:), ...
        dataY.D_pred(:), ...
        dataZ.D_pred(:)];

    tSec = dataX.tSec(:);
    tPlot = dataX.tPlot(:);
    xLabel = dataX.xLabel;

    assert(isequal(size(measured), ...
        size(referenceMeasured)), ...
        'Measured data dimensions mismatch.');

    assert(isequal(size(estimated), ...
        size(all398Estimated)), ...
        'Estimated data dimensions mismatch.');

    assert(numel(tSec)==numel(referenceTime), ...
        'Time length mismatch.');

    assert(max(abs(tSec-referenceTime)) ...
        <=referenceTolerance, ...
        'Time vectors are inconsistent.');

    assert(max(abs( ...
        measured(:)-referenceMeasured(:))) ...
        <=referenceTolerance, ...
        'Measured reference differs.');

    assert(all(isfinite(estimated(:))), ...
        'Estimated displacement contains NaN or Inf.');

    % -----------------------------------------------------
    % A. GA 40 vs measured
    % -----------------------------------------------------

    E = estimated-measured;

    errorNorm = sqrt(sum(E.^2,2));

    RMSE(k,:) = sqrt(mean(E.^2,1));
    MAE(k,:) = mean(abs(E),1);
    MaxAE(k,:) = max(abs(E),[],1);

    RMSE3D(k) = sqrt(mean(sum(E.^2,2)));
    MAE3D(k) = mean(errorNorm);
    MaxAE3D(k) = max(errorNorm);

    for a = 1:3

        x = measured(:,a);
        y = estimated(:,a);

        if std(x)>0 && std(y)>0
            R = corrcoef(x,y);
            Corr(k,a) = R(1,2);
        end

    end

    % -----------------------------------------------------
    % B. GA 40 vs all 398
    % -----------------------------------------------------

    E398 = estimated-all398Estimated;

    errorNorm398 = sqrt(sum(E398.^2,2));

    RMSE398(k,:) = sqrt(mean(E398.^2,1));
    MAE398(k,:) = mean(abs(E398),1);
    MaxAE398(k,:) = max(abs(E398),[],1);

    RMSE3D398(k) = ...
        sqrt(mean(sum(E398.^2,2)));

    MAE3D398(k) = mean(errorNorm398);
    MaxAE3D398(k) = max(errorNorm398);

    for a = 1:3

        x = all398Estimated(:,a);
        y = estimated(:,a);

        if std(x)>0 && std(y)>0
            R = corrcoef(x,y);
            Corr398(k,a) = R(1,2);
        end

    end

    % -----------------------------------------------------
    % Store
    % -----------------------------------------------------

    timeSeries{k} = tSec;
    measuredSeries{k} = measured;
    estimatedSeries{k} = estimated;
    errorSeries{k} = E;
    errorSeries398{k} = E398;

    fprintf('RMSE vs measured: %.4f um\n',RMSE3D(k));
    fprintf('RMSE vs all398:   %.4f um\n',RMSE3D398(k));

    % -----------------------------------------------------
    % Figure 1-21: Original comparison
    % -----------------------------------------------------

    if showIndividualFigures

        fig = figure( ...
            'Color','w', ...
            'Name',sprintf( ...
                'Lambda %.2f - Measured reference', ...
                currentLambda), ...
            'Position',[100 80 1150 850]);

        tl = tiledlayout(3,1, ...
            'TileSpacing','compact', ...
            'Padding','compact');

        for a = 1:3

            ax = nexttile(tl);
            hold(ax,'on');

            plot(ax,tPlot,measured(:,a), ...
                '-', ...
                'Color',measuredColor, ...
                'LineWidth',lineWidth, ...
                'DisplayName','Measured');

            plot(ax,tPlot,estimated(:,a), ...
                '-', ...
                'Color',estimatedColor, ...
                'LineWidth',lineWidth, ...
                'DisplayName','Estimated');

            ylabel(ax,sprintf( ...
                '%s displacement [\\mum]', ...
                upper(axisNames{a})));

            title(ax,sprintf( ...
                '%s-axis: RMSE = %.3f, r = %.4f', ...
                upper(axisNames{a}), ...
                RMSE(k,a),Corr(k,a)));

            grid(ax,'on');
            box(ax,'on');
            set(ax,'FontSize',fontSize);

            if a==1
                legend(ax,'Location','best');
            end

            if a==3
                xlabel(ax,xLabel);
            end

            hold(ax,'off');

        end

        title(tl,sprintf( ...
            '\\lambda = %.2f | RMSE_{3D} = %.3f \\mum', ...
            currentLambda,RMSE3D(k)));

        if saveFigures

            fileBase = sprintf( ...
                'Figure_%02d_Lambda_%0.2f', ...
                k,currentLambda);

            exportgraphics(fig, ...
                fullfile(figureDir,[fileBase '.png']), ...
                'Resolution',figureResolution);

            savefig(fig, ...
                fullfile(figureDir,[fileBase '.fig']));

        end

    end

    % -----------------------------------------------------
    % Figure 27-47: Three-way comparison
    % -----------------------------------------------------

    if showAll398Figures

        fig = figure( ...
            'Color','w', ...
            'Name',sprintf( ...
                'Lambda %.2f - Three-way comparison', ...
                currentLambda), ...
            'Position',[120 80 1200 850]);

        tl = tiledlayout(3,1, ...
            'TileSpacing','compact', ...
            'Padding','compact');

        for a = 1:3

            ax = nexttile(tl);
            hold(ax,'on');

            plot(ax,tPlot,measured(:,a), ...
                '-', ...
                'Color',measuredColor, ...
                'LineWidth',1.6, ...
                'DisplayName','Measured');

            plot(ax,tPlot,estimated(:,a), ...
                '-', ...
                'Color',estimatedColor, ...
                'LineWidth',1.4, ...
                'DisplayName','GA 40 sensors');

            plot(ax,tPlot,all398Estimated(:,a), ...
                '--', ...
                'Color',all398Color, ...
                'LineWidth',1.5, ...
                'DisplayName','All 398 sensors');

            ylabel(ax,sprintf( ...
                '%s displacement [\\mum]', ...
                upper(axisNames{a})));

            title(ax,sprintf( ...
                '%s-axis | RMSE(measured) = %.3f | RMSE(398) = %.3f', ...
                upper(axisNames{a}), ...
                RMSE(k,a),RMSE398(k,a)));

            grid(ax,'on');
            box(ax,'on');
            set(ax,'FontSize',fontSize);

            if a==1
                legend(ax,'Location','best');
            end

            if a==3
                xlabel(ax,xLabel);
            end

            hold(ax,'off');

        end

        title(tl,sprintf( ...
            ['\\lambda = %.2f | ' ...
             'RMSE_{3D,measured} = %.3f \\mum | ' ...
             'RMSE_{3D,398} = %.3f \\mum'], ...
            currentLambda,RMSE3D(k),RMSE3D398(k)));

        if saveFigures

            figNo = k+26;

            fileBase = sprintf( ...
                'Figure_%02d_ThreeWay_Lambda_%0.2f', ...
                figNo,currentLambda);

            exportgraphics(fig, ...
                fullfile(figureDir,[fileBase '.png']), ...
                'Resolution',figureResolution);

            savefig(fig, ...
                fullfile(figureDir,[fileBase '.fig']));

        end

    end

end

%% =========================================================
% 9. Conventional baseline
% ==========================================================

baselineRMSE = nan(1,3);
baselineRMSE3D = NaN;
improvement3D = nan(nLambda,1);

baseMeasured = [];
baseEstimated = [];
baseError = [];

if useBaseline

    baselineSensorIDs = double(baselineSensorIDs(:));

    assert(numel(baselineSensorIDs)==N_select && ...
        numel(unique(baselineSensorIDs))==N_select, ...
        'Invalid conventional sensor IDs.');

    [baseX,core] = analysis_prepare_data( ...
        cfg,'x',baselineSensorIDs,core);

    [baseY,core] = analysis_prepare_data( ...
        cfg,'y',baselineSensorIDs,core);

    [baseZ,core] = analysis_prepare_data( ...
        cfg,'z',baselineSensorIDs,core);

    baseMeasured = [ ...
        baseX.D_meas(:), ...
        baseY.D_meas(:), ...
        baseZ.D_meas(:)];

    baseEstimated = [ ...
        baseX.D_pred(:), ...
        baseY.D_pred(:), ...
        baseZ.D_pred(:)];

    assert(isequal(size(baseMeasured), ...
        size(referenceMeasured)), ...
        'Baseline dimensions mismatch.');

    assert(max(abs( ...
        baseMeasured(:)-referenceMeasured(:))) ...
        <=referenceTolerance, ...
        'Baseline measured reference differs.');

    assert(max(abs( ...
        baseX.tSec(:)-referenceTime(:))) ...
        <=referenceTolerance, ...
        'Baseline time differs.');

    baseError = baseEstimated-baseMeasured;

    baselineRMSE = sqrt(mean(baseError.^2,1));

    baselineRMSE3D = ...
        sqrt(mean(sum(baseError.^2,2)));

    if baselineRMSE3D>0
        improvement3D = ...
            (baselineRMSE3D-RMSE3D) ...
            /baselineRMSE3D*100;
    end

end

%% =========================================================
% 10. Figure 22: Axis-wise RMSE vs measured
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 22 - Axis RMSE', ...
    'Position',[150 100 950 600]);

hold on;

for a = 1:3
    plot(lambda,RMSE(:,a),'-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',1.8, ...
        'MarkerSize',markerSize, ...
        'DisplayName',sprintf('RMSE_%s',axisNames{a}));
end

xlabel('\lambda');
ylabel('RMSE [\mum]');
title('Axis-wise RMSE vs measured displacement');
legend('Location','best');
xlim([0 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_22_Axis_RMSE.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_22_Axis_RMSE.fig'));
end

%% =========================================================
% 11. Figure 23: 3D RMSE vs measured
% ==========================================================

[minRMSE3D,bestIdx] = min(RMSE3D);
bestLambda = lambda(bestIdx);

fig = figure('Color','w', ...
    'Name','Figure 23 - 3D RMSE', ...
    'Position',[150 100 950 600]);

hold on;

plot(lambda,RMSE3D,'-o', ...
    'Color',[0.10 0.35 0.75], ...
    'LineWidth',2,'MarkerSize',6);

plot(bestLambda,minRMSE3D,'rp', ...
    'MarkerSize',15,'MarkerFaceColor','r');

text(bestLambda,minRMSE3D, ...
    sprintf('  Best \\lambda = %.2f',bestLambda));

xlabel('\lambda');
ylabel('3D Euclidean RMSE [\mum]');
title('3D RMSE vs measured displacement');
xlim([0 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_23_RMSE_3D.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_23_RMSE_3D.fig'));
end

%% =========================================================
% 12. Figure 24: Correlation vs measured
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 24 - Correlation', ...
    'Position',[150 100 950 600]);

hold on;

for a = 1:3
    plot(lambda,Corr(:,a),'-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',1.8, ...
        'MarkerSize',markerSize, ...
        'DisplayName',sprintf('r_%s',axisNames{a}));
end

xlabel('\lambda');
ylabel('Correlation coefficient r');
title('Correlation vs measured displacement');
legend('Location','best');
xlim([0 1]);
ylim([-1 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_24_Correlation.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_24_Correlation.fig'));
end

%% =========================================================
% 13. Figure 25: Three-axis RMSE trade-off
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 25 - RMSE trade-off', ...
    'Position',[150 100 1000 700]);

hold on;

scatter3(RMSE(:,1),RMSE(:,2),RMSE(:,3), ...
    90,lambda,'filled');

plot3(RMSE(:,1),RMSE(:,2),RMSE(:,3), ...
    '-','Color',[0.5 0.5 0.5], ...
    'LineWidth',1);

plot3(RMSE(bestIdx,1), ...
    RMSE(bestIdx,2),RMSE(bestIdx,3), ...
    'kp','MarkerSize',16,'MarkerFaceColor','k');

for k = 1:nLambda
    text(RMSE(k,1),RMSE(k,2),RMSE(k,3), ...
        sprintf(' %.2f',lambda(k)), ...
        'FontSize',9);
end

xlabel('RMSE_x [\mum]');
ylabel('RMSE_y [\mum]');
zlabel('RMSE_z [\mum]');
title('Three-axis RMSE trade-off');
colormap(jet);
clim([0 1]);
cb = colorbar;
cb.Label.String = '\lambda';
grid on;
box on;
view(-37.5,30);
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_25_RMSE_Tradeoff.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_25_RMSE_Tradeoff.fig'));
end

%% =========================================================
% 14. Figure 26: Improvement over conventional
% ==========================================================

if useBaseline && baselineRMSE3D>0

    fig = figure('Color','w', ...
        'Name','Figure 26 - Improvement', ...
        'Position',[150 100 950 600]);

    hold on;

    plot(lambda,improvement3D,'-o', ...
        'Color',[0.10 0.45 0.75], ...
        'LineWidth',2,'MarkerSize',6);

    yline(0,'k--','No improvement');

    xlabel('\lambda');
    ylabel('RMSE_{3D} improvement [%]');
    title('Improvement over conventional 40 sensors');
    xlim([0 1]);
    xticks(0:0.1:1);
    grid on;
    box on;
    set(gca,'FontSize',fontSize);
    hold off;

    if saveFigures
        exportgraphics(fig, ...
            fullfile(figureDir,'Figure_26_Improvement.png'), ...
            'Resolution',figureResolution);
        savefig(fig, ...
            fullfile(figureDir,'Figure_26_Improvement.fig'));
    end

end

%% =========================================================
% 15. Figure 48: Axis-wise RMSE vs all 398
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 48 - RMSE vs all398', ...
    'Position',[150 100 950 600]);

hold on;

for a = 1:3
    plot(lambda,RMSE398(:,a),'-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',1.8, ...
        'MarkerSize',markerSize, ...
        'DisplayName',sprintf('RMSE_%s',axisNames{a}));
end

xlabel('\lambda');
ylabel('RMSE vs all 398 [\mum]');
title('Axis-wise deviation from all 398 sensors');
legend('Location','best');
xlim([0 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_48_Axis_RMSE_vs398.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_48_Axis_RMSE_vs398.fig'));
end

%% =========================================================
% 16. Figure 49: 3D RMSE vs all 398
% ==========================================================

[minRMSE398,best398Idx] = min(RMSE3D398);
bestLambda398 = lambda(best398Idx);

fig = figure('Color','w', ...
    'Name','Figure 49 - 3D RMSE vs all398', ...
    'Position',[150 100 950 600]);

hold on;

plot(lambda,RMSE3D398,'-o', ...
    'Color',all398Color, ...
    'LineWidth',2,'MarkerSize',6);

plot(bestLambda398,minRMSE398,'rp', ...
    'MarkerSize',15,'MarkerFaceColor','r');

text(bestLambda398,minRMSE398, ...
    sprintf('  Best \\lambda = %.2f',bestLambda398));

xlabel('\lambda');
ylabel('3D RMSE vs all 398 [\mum]');
title('3D deviation from all 398 sensors');
xlim([0 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_49_RMSE3D_vs398.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_49_RMSE3D_vs398.fig'));
end

%% =========================================================
% 17. Figure 50: Compare two RMSE references
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 50 - Two reference comparison', ...
    'Position',[150 100 950 600]);

hold on;

plot(lambda,RMSE3D,'-o', ...
    'Color',estimatedColor, ...
    'LineWidth',2,'MarkerSize',6, ...
    'DisplayName','GA 40 vs measured');

plot(lambda,RMSE3D398,'-s', ...
    'Color',all398Color, ...
    'LineWidth',2,'MarkerSize',6, ...
    'DisplayName','GA 40 vs all 398');

yline(RMSE3D_all398_measured, ...
    'k--','All 398 vs measured', ...
    'LineWidth',1.4);

xlabel('\lambda');
ylabel('3D Euclidean RMSE [\mum]');
title('Measured and all-398 reference comparison');
legend('Location','best');
xlim([0 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_50_Two_References.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_50_Two_References.fig'));
end

%% =========================================================
% 18. Figure 51: Correlation vs all 398
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 51 - Correlation vs all398', ...
    'Position',[150 100 950 600]);

hold on;

for a = 1:3
    plot(lambda,Corr398(:,a),'-o', ...
        'Color',axisColors(a,:), ...
        'LineWidth',1.8, ...
        'MarkerSize',markerSize, ...
        'DisplayName',sprintf('r_%s',axisNames{a}));
end

xlabel('\lambda');
ylabel('Correlation coefficient r');
title('Correlation with all 398 sensor estimation');
legend('Location','best');
xlim([0 1]);
ylim([-1 1]);
xticks(0:0.1:1);
grid on;
box on;
set(gca,'FontSize',fontSize);
hold off;

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_51_Correlation_vs398.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_51_Correlation_vs398.fig'));
end

%% =========================================================
% 19. Figure 52: Measured-reference comparison
% ==========================================================

fig = figure('Color','w', ...
    'Name','Figure 52 - Method comparison', ...
    'Position',[150 100 1000 650]);

comparisonNames = { ...
    sprintf('GA 40 (lambda %.2f)',bestLambda), ...
    'All 398 sensors'};

comparisonRMSE = [ ...
    RMSE(bestIdx,:); ...
    RMSE_all398_measured];

comparisonRMSE3D = [ ...
    RMSE3D(bestIdx); ...
    RMSE3D_all398_measured];

if useBaseline
    comparisonNames{end+1} = 'Conventional 40';
    comparisonRMSE(end+1,:) = baselineRMSE;
    comparisonRMSE3D(end+1,1) = baselineRMSE3D;
end

barData = [comparisonRMSE,comparisonRMSE3D];

bar(barData,'grouped');

set(gca, ...
    'XTick',1:numel(comparisonNames), ...
    'XTickLabel',comparisonNames);

ylabel('RMSE vs measured [\mum]');
title('Measured-reference estimation accuracy');
legend({'X','Y','Z','3D'},'Location','best');
grid on;
box on;
set(gca,'FontSize',fontSize);

if saveFigures
    exportgraphics(fig, ...
        fullfile(figureDir,'Figure_52_Method_Comparison.png'), ...
        'Resolution',figureResolution);
    savefig(fig, ...
        fullfile(figureDir,'Figure_52_Method_Comparison.fig'));
end

%% =========================================================
% 20. Original numerical summary
% ==========================================================

resultTable = table( ...
    lambda, ...
    RMSE(:,1),RMSE(:,2),RMSE(:,3),RMSE3D, ...
    MAE(:,1),MAE(:,2),MAE(:,3),MAE3D, ...
    MaxAE(:,1),MaxAE(:,2),MaxAE(:,3),MaxAE3D, ...
    Corr(:,1),Corr(:,2),Corr(:,3), ...
    improvement3D, ...
    'VariableNames',{ ...
        'lambda', ...
        'RMSE_x','RMSE_y','RMSE_z','RMSE_3D', ...
        'MAE_x','MAE_y','MAE_z','MAE_3D', ...
        'MaxAE_x','MaxAE_y','MaxAE_z','MaxAE_3D', ...
        'r_x','r_y','r_z', ...
        'Improvement_3D_pct'});

%% =========================================================
% 21. All 398 reference summary
% ==========================================================

result398Table = table( ...
    lambda, ...
    RMSE398(:,1),RMSE398(:,2), ...
    RMSE398(:,3),RMSE3D398, ...
    MAE398(:,1),MAE398(:,2), ...
    MAE398(:,3),MAE3D398, ...
    MaxAE398(:,1),MaxAE398(:,2), ...
    MaxAE398(:,3),MaxAE3D398, ...
    Corr398(:,1),Corr398(:,2),Corr398(:,3), ...
    'VariableNames',{ ...
        'lambda', ...
        'RMSE398_x','RMSE398_y', ...
        'RMSE398_z','RMSE398_3D', ...
        'MAE398_x','MAE398_y', ...
        'MAE398_z','MAE398_3D', ...
        'MaxAE398_x','MaxAE398_y', ...
        'MaxAE398_z','MaxAE398_3D', ...
        'r398_x','r398_y','r398_z'});

comparisonSummary = [resultTable,result398Table(:,2:end)];

%% =========================================================
% 22. Save CSV
% ==========================================================

if saveCSV

    fprintf('\nSaving CSV files...\n');

    % Original summary
    writetable(resultTable, ...
        fullfile(dataDir,'accuracy_summary.csv'));

    % Sensor placement
    sensorTable = array2table( ...
        selectedSensors, ...
        'VariableNames',sensorColumns);

    sensorTable = addvars( ...
        sensorTable,lambda, ...
        'Before',1, ...
        'NewVariableNames','lambda');

    writetable(sensorTable, ...
        fullfile(dataDir,'selected_sensors.csv'));

    % Original time-series CSV
    allTimeSeries = cell(nLambda,1);

    % Additional all398 comparison time-series CSV
    all398ComparisonSeries = cell(nLambda,1);

    for k = 1:nLambda

        t = timeSeries{k}(:);

        Dm = measuredSeries{k};
        Dp = estimatedSeries{k};
        E = errorSeries{k};
        E398 = errorSeries398{k};

        n = numel(t);

        errorNorm = sqrt(sum(E.^2,2));
        errorNorm398 = sqrt(sum(E398.^2,2));

        allTimeSeries{k} = table( ...
            repmat(lambda(k),n,1), ...
            t, ...
            Dm(:,1),Dm(:,2),Dm(:,3), ...
            Dp(:,1),Dp(:,2),Dp(:,3), ...
            E(:,1),E(:,2),E(:,3), ...
            errorNorm, ...
            'VariableNames',{ ...
                'lambda','Time_s', ...
                'Measured_X_um', ...
                'Measured_Y_um', ...
                'Measured_Z_um', ...
                'Estimated_X_um', ...
                'Estimated_Y_um', ...
                'Estimated_Z_um', ...
                'Error_X_um', ...
                'Error_Y_um', ...
                'Error_Z_um', ...
                'ErrorNorm_3D_um'});

        all398ComparisonSeries{k} = table( ...
            repmat(lambda(k),n,1), ...
            t, ...
            Dp(:,1),Dp(:,2),Dp(:,3), ...
            all398Estimated(:,1), ...
            all398Estimated(:,2), ...
            all398Estimated(:,3), ...
            E398(:,1),E398(:,2),E398(:,3), ...
            errorNorm398, ...
            'VariableNames',{ ...
                'lambda','Time_s', ...
                'GA40_X_um', ...
                'GA40_Y_um', ...
                'GA40_Z_um', ...
                'All398_X_um', ...
                'All398_Y_um', ...
                'All398_Z_um', ...
                'Difference_X_um', ...
                'Difference_Y_um', ...
                'Difference_Z_um', ...
                'DifferenceNorm_3D_um'});

    end

    displacementTable = vertcat(allTimeSeries{:});

    writetable(displacementTable, ...
        fullfile(dataDir, ...
        'displacement_timeseries.csv'));

    comparison398TimeTable = ...
        vertcat(all398ComparisonSeries{:});

    writetable(comparison398TimeTable, ...
        fullfile(dataDir, ...
        'comparison_vs_all398_timeseries.csv'));

    % All398 vs measured time series
    E398MeasuredNorm = ...
        sqrt(sum(E_all398_measured.^2,2));

    all398TimeTable = table( ...
        referenceTime, ...
        referenceMeasured(:,1), ...
        referenceMeasured(:,2), ...
        referenceMeasured(:,3), ...
        all398Estimated(:,1), ...
        all398Estimated(:,2), ...
        all398Estimated(:,3), ...
        E_all398_measured(:,1), ...
        E_all398_measured(:,2), ...
        E_all398_measured(:,3), ...
        E398MeasuredNorm, ...
        'VariableNames',{ ...
            'Time_s', ...
            'Measured_X_um', ...
            'Measured_Y_um', ...
            'Measured_Z_um', ...
            'All398_X_um', ...
            'All398_Y_um', ...
            'All398_Z_um', ...
            'Error_X_um', ...
            'Error_Y_um', ...
            'Error_Z_um', ...
            'ErrorNorm_3D_um'});

    writetable(all398TimeTable, ...
        fullfile(dataDir,'all398_timeseries.csv'));

    % New summary files
    writetable(result398Table, ...
        fullfile(dataDir,'accuracy_vs_all398.csv'));

    writetable(comparisonSummary, ...
        fullfile(dataDir,'comparison_summary.csv'));

    % Conventional baseline
    if useBaseline

        baselineErrorNorm = ...
            sqrt(sum(baseError.^2,2));

        baselineTable = table( ...
            referenceTime, ...
            baseMeasured(:,1), ...
            baseMeasured(:,2), ...
            baseMeasured(:,3), ...
            baseEstimated(:,1), ...
            baseEstimated(:,2), ...
            baseEstimated(:,3), ...
            baseError(:,1), ...
            baseError(:,2), ...
            baseError(:,3), ...
            baselineErrorNorm, ...
            'VariableNames',{ ...
                'Time_s', ...
                'Measured_X_um', ...
                'Measured_Y_um', ...
                'Measured_Z_um', ...
                'Estimated_X_um', ...
                'Estimated_Y_um', ...
                'Estimated_Z_um', ...
                'Error_X_um', ...
                'Error_Y_um', ...
                'Error_Z_um', ...
                'ErrorNorm_3D_um'});

        writetable(baselineTable, ...
            fullfile(dataDir,'baseline_timeseries.csv'));

    end

    % One-row method comparison
    methodTable = table( ...
        string(comparisonNames(:)), ...
        comparisonRMSE(:,1), ...
        comparisonRMSE(:,2), ...
        comparisonRMSE(:,3), ...
        comparisonRMSE3D(:), ...
        'VariableNames',{ ...
            'Method', ...
            'RMSE_x','RMSE_y', ...
            'RMSE_z','RMSE_3D'});

    writetable(methodTable, ...
        fullfile(dataDir,'method_comparison.csv'));

end

%% =========================================================
% 23. Save MATLAB data
% ==========================================================

if saveMAT

    save( ...
        fullfile(matDir,'analysis_results.mat'), ...
        'lambda', ...
        'selectedSensors', ...
        'allSensorIDs', ...
        'RMSE','MAE','MaxAE','Corr', ...
        'RMSE3D','MAE3D','MaxAE3D', ...
        'RMSE398','MAE398','MaxAE398','Corr398', ...
        'RMSE3D398','MAE3D398','MaxAE3D398', ...
        'RMSE_all398_measured', ...
        'MAE_all398_measured', ...
        'MaxAE_all398_measured', ...
        'RMSE3D_all398_measured', ...
        'MAE3D_all398_measured', ...
        'MaxAE3D_all398_measured', ...
        'Corr_all398_measured', ...
        'timeSeries', ...
        'measuredSeries', ...
        'estimatedSeries', ...
        'errorSeries', ...
        'errorSeries398', ...
        'all398Measured', ...
        'all398Estimated', ...
        'E_all398_measured', ...
        'resultTable', ...
        'result398Table', ...
        'comparisonSummary', ...
        'bestLambda','bestIdx', ...
        'bestLambda398','best398Idx', ...
        'baselineSensorIDs', ...
        'baselineRMSE','baselineRMSE3D', ...
        'improvement3D', ...
        'baseMeasured','baseEstimated','baseError', ...
        'referenceTime','referenceMeasured', ...
        'cfg', ...
        '-v7.3');

end

%% =========================================================
% 24. Final numerical results
% ==========================================================

fprintf('\n========================================\n');
fprintf('GA 40 vs measured\n');
fprintf('========================================\n');

disp(resultTable);

fprintf('\n========================================\n');
fprintf('GA 40 vs all 398\n');
fprintf('========================================\n');

disp(result398Table);

fprintf('\n========================================\n');
fprintf('Best lambda vs measured\n');
fprintf('========================================\n');

fprintf('Lambda = %.2f\n',bestLambda);
fprintf('RMSE3D = %.4f um\n',minRMSE3D);

fprintf('\n========================================\n');
fprintf('Best lambda vs all 398\n');
fprintf('========================================\n');

fprintf('Lambda = %.2f\n',bestLambda398);
fprintf('RMSE3D = %.4f um\n',minRMSE398);

fprintf('\n========================================\n');
fprintf('All 398 vs measured\n');
fprintf('========================================\n');

fprintf('RMSE X  = %.4f um\n', ...
    RMSE_all398_measured(1));

fprintf('RMSE Y  = %.4f um\n', ...
    RMSE_all398_measured(2));

fprintf('RMSE Z  = %.4f um\n', ...
    RMSE_all398_measured(3));

fprintf('RMSE 3D = %.4f um\n', ...
    RMSE3D_all398_measured);

if useBaseline

    fprintf('\nConventional 40 vs measured:\n');

    fprintf('RMSE 3D = %.4f um\n', ...
        baselineRMSE3D);

end

fprintf('\n========================================\n');
fprintf('Analysis completed.\n');
fprintf('========================================\n');

fprintf('Output directory:\n%s\n',outputRoot);

fprintf('\nFigures: PNG + FIG\n');
fprintf('Data: CSV\n');
fprintf('MATLAB: MAT\n');

fprintf('========================================\n');
