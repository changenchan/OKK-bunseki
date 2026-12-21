%% analyze_sensitivity_statistics.m
% Temperature sensitivity analysis
%
% Input:
%   00_Core_Data/ModelInfo_all.mat
%   （sensorSet で lower / higher を選ぶ。X・Y はその高さのセンサ、Z は共通）
%
% Command Window:
%   Absolute sensitivity statistics
%   Top contribution ratios
%   Signed cancellation metrics
%   Signed sensitivity statistics
%   Signed sensitivity percentiles
%   Signed sensitivity decade-frequency distribution
%   Cumulative node fractions below |Sd| thresholds
%
% Figures:
%    1     Cumulative contribution of |Sd|
%    2     Original signed Sd histograms (X/Y/Z)
%    3-5   Signed Sd spatial distributions (X/Y/Z, 4 views)
%    6-17  Top 1/5/10/20% signed Sd nodes (4 views)
%   18-29  Bottom 1/5/10/20% signed Sd nodes (4 views)
%
% Output:
%   Results_<sensorSet>/Statistics/ : 7 CSV files
%   Results_<sensorSet>/Figures/    : 29 PNG files
%
% Total: 29 figures, 112 panels

clear;
clc;

%% =========================================================
%  1. Settings
% ==========================================================

% 分析するセンサの組：'lower' または 'higher'
%   lower  : X_lower,  Y_lower,  Z
%   higher : X_higher, Y_higher, Z
sensorSet = 'lower';

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

modelFile = fullfile( ...
    projectDir, '00_Core_Data', 'ModelInfo_all.mat');

% Output directories（lower と higher で分ける）
resultsDir = fullfile(scriptDir,['Results_' sensorSet]);

statisticsDir = fullfile( ...
    resultsDir,'Statistics');

figuresDir = fullfile( ...
    resultsDir,'Figures');

% Save options
saveStatistics = true;
saveFigures = true;

switch lower(sensorSet)
    case 'lower'
        axisFields = {'x_lower','y_lower','z'};
        axisNames  = {'Xlower','Ylower','Z'};
    case 'higher'
        axisFields = {'x_higher','y_higher','z'};
        axisNames  = {'Xhigher','Yhigher','Z'};
    otherwise
        error('sensorSet は ''lower'' か ''higher'' にしてください。');
end

% Statistics
cumXLimPercent = 100;

% Histogram
histogramBins = 80;

% Selected node percentages
selectionPercentages = [1 5 10 20];

% Percentiles for signed Sd
percentileLevels = [ ...
    1 5 10 20 25 50 75 80 90 95 99];

% Appearance
fontName = 'Arial';
fontSize = 11;
lineWidth = 1.8;

% Marker sizes
baseMarkerSize = 3;
selectedMarkerSize = 6;
backgroundMarkerSize = 2;

% Figure positions
figurePosition = [60 60 1500 950];

% Image export resolution
figureResolution = 300;

% 3D plot options
showGrid = false;
showAxisLabels = true;

% Camera views
% view(azimuth, elevation)
viewNames = { ...
    'Standard 3D', ...
    'From -X', ...
    'From -Y', ...
    'From +Z'};

viewAngles = [ ...
    -37.5, 30; ...
      0,    0; ...
    -90,    0; ...
      0,   90];

%% =========================================================
%  2. Prepare output directories
% ==========================================================

if saveStatistics

    if ~exist(statisticsDir,'dir')
        mkdir(statisticsDir);
    end

end

if saveFigures

    if ~exist(figuresDir,'dir')
        mkdir(figuresDir);
    end

end

fprintf('\n========================================\n');
fprintf('Output Settings\n');
fprintf('========================================\n');

fprintf('Sensor set:      %s（%s, %s, %s）\n', ...
    sensorSet,axisFields{1},axisFields{2},axisFields{3});
fprintf('Save statistics: %d\n',saveStatistics);
fprintf('Save figures:    %d\n',saveFigures);

if saveStatistics
    fprintf('Statistics directory:\n%s\n',statisticsDir);
end

if saveFigures
    fprintf('Figures directory:\n%s\n',figuresDir);
end

%% =========================================================
%  3. Load ModelInfo
% ==========================================================

if ~isfile(modelFile)
    error('ModelInfo_all.mat not found: %s', modelFile);
end

S = load(modelFile, 'ModelInfo');

if ~isfield(S,'ModelInfo')
    error('Variable ModelInfo was not found.');
end

ModelInfo = S.ModelInfo;

if ~isfield(ModelInfo,'Sd_rel_row')
    error('ModelInfo.Sd_rel_row was not found.');
end

Sd = cell(1,3);

for k = 1:3

    fieldName = axisFields{k};

    if ~isfield(ModelInfo.Sd_rel_row,fieldName)
        error('Missing Sd_rel_row.%s',fieldName);
    end

    tmp = ModelInfo.Sd_rel_row.(fieldName);
    Sd{k} = double(tmp(:));

end

Nnode = numel(Sd{1});

for k = 1:3

    if numel(Sd{k}) ~= Nnode
        error('Sensitivity vector lengths do not match.');
    end

    if ~isreal(Sd{k}) || any(~isfinite(Sd{k}))
        error('Invalid sensitivity values: %s-axis',axisNames{k});
    end

end

if ~isfield(ModelInfo,'XYZ_TE')
    error('ModelInfo.XYZ_TE was not found.');
end

XYZ = double(ModelInfo.XYZ_TE);

if size(XYZ,1) ~= Nnode || size(XYZ,2) ~= 3
    error('XYZ_TE must be Nnode x 3.');
end

if any(~isfinite(XYZ(:)))
    error('XYZ_TE contains invalid coordinates.');
end

fprintf('\n========================================\n');
fprintf('Temperature Sensitivity Analysis\n');
fprintf('========================================\n');
fprintf('Number of thermal nodes: %d\n',Nnode);

%% =========================================================
%  4. Absolute sensitivity statistics
% ==========================================================

minAbs    = zeros(3,1);
maxAbs    = zeros(3,1);
meanAbs   = zeros(3,1);
medianAbs = zeros(3,1);
p95Abs    = zeros(3,1);
p99Abs    = zeros(3,1);

top1  = zeros(3,1);
top5  = zeros(3,1);
top10 = zeros(3,1);

sumSigned = zeros(3,1);
sumAbs    = zeros(3,1);
eta       = zeros(3,1);

positiveRatio = zeros(3,1);
negativeRatio = zeros(3,1);
zeroRatio     = zeros(3,1);

cumX = cell(1,3);
cumY = cell(1,3);

for k = 1:3

    s = Sd{k};
    a = abs(s);

    minAbs(k)    = min(a);
    maxAbs(k)    = max(a);
    meanAbs(k)   = mean(a);
    medianAbs(k) = median(a);
    p95Abs(k)    = prctile(a,95);
    p99Abs(k)    = prctile(a,99);

    aSorted = sort(a,'descend');
    totalAbs = sum(aSorted);

    n1  = max(1,ceil(0.01*Nnode));
    n5  = max(1,ceil(0.05*Nnode));
    n10 = max(1,ceil(0.10*Nnode));

    if totalAbs > 0

        top1(k) = ...
            100*sum(aSorted(1:n1))/totalAbs;

        top5(k) = ...
            100*sum(aSorted(1:n5))/totalAbs;

        top10(k) = ...
            100*sum(aSorted(1:n10))/totalAbs;

        cumulativeContribution = ...
            100*cumsum(aSorted)/totalAbs;

    else

        cumulativeContribution = zeros(Nnode,1);

    end

    cumX{k} = [0;(1:Nnode)'/Nnode*100];
    cumY{k} = [0;cumulativeContribution];

    sumSigned(k) = sum(s);
    sumAbs(k) = sum(a);

    if sumAbs(k) > 0
        eta(k) = abs(sumSigned(k))/sumAbs(k);
    end

    positiveRatio(k) = 100*nnz(s>0)/Nnode;
    negativeRatio(k) = 100*nnz(s<0)/Nnode;
    zeroRatio(k) = 100*nnz(s==0)/Nnode;

end

T_absolute = table( ...
    axisNames', ...
    minAbs,maxAbs,meanAbs,medianAbs,p95Abs,p99Abs, ...
    'VariableNames', ...
    {'Axis','MinAbs','MaxAbs','MeanAbs', ...
     'MedianAbs','P95Abs','P99Abs'});

T_contribution = table( ...
    axisNames',top1,top5,top10, ...
    'VariableNames', ...
    {'Axis','Top1Percent','Top5Percent','Top10Percent'});

T_cancellation = table( ...
    axisNames',sumSigned,sumAbs,eta, ...
    positiveRatio,negativeRatio,zeroRatio, ...
    'VariableNames', ...
    {'Axis','SumSigned','SumAbs','Eta', ...
     'PositivePercent','NegativePercent','ZeroPercent'});

fprintf('\n===== Absolute sensitivity statistics =====\n');
disp(T_absolute);

fprintf('\n===== Top contribution ratios =====\n');
disp(T_contribution);

fprintf('\n===== Signed cancellation metrics =====\n');
disp(T_cancellation);

% Save CSV files
if saveStatistics

    writetable(T_absolute,fullfile( ...
        statisticsDir, ...
        'absolute_sensitivity_statistics.csv'));

    writetable(T_contribution,fullfile( ...
        statisticsDir, ...
        'top_contribution_ratios.csv'));

    writetable(T_cancellation,fullfile( ...
        statisticsDir, ...
        'signed_cancellation_metrics.csv'));

end

%% =========================================================
%  5. Signed sensitivity statistics
% ==========================================================

signedMin    = zeros(3,1);
signedMax    = zeros(3,1);
signedMean   = zeros(3,1);
signedMedian = zeros(3,1);
signedSum    = zeros(3,1);

for k = 1:3

    s = Sd{k};

    signedMin(k)    = min(s);
    signedMax(k)    = max(s);
    signedMean(k)   = mean(s);
    signedMedian(k) = median(s);
    signedSum(k)    = sum(s);

end

T_signed = table( ...
    axisNames', ...
    signedMin,signedMax,signedMean,signedMedian,signedSum, ...
    'VariableNames', ...
    {'Axis','Min','Max','Mean','Median','Sum'});

fprintf('\n===== Signed sensitivity statistics =====\n');
disp(T_signed);

if saveStatistics

    writetable(T_signed,fullfile( ...
        statisticsDir, ...
        'signed_sensitivity_statistics.csv'));

end

%% =========================================================
%  6. Signed sensitivity percentiles
% ==========================================================

percentileValues = zeros(numel(percentileLevels),3);

for k = 1:3

    percentileValues(:,k) = ...
        prctile(Sd{k},percentileLevels(:));

end

T_percentiles = table( ...
    percentileLevels(:), ...
    percentileValues(:,1), ...
    percentileValues(:,2), ...
    percentileValues(:,3), ...
    'VariableNames', ...
    ['Percentile',axisNames]);

fprintf('\n========================================\n');
fprintf('SIGNED Sd PERCENTILES\n');
fprintf('========================================\n');
fprintf('Calculated from signed Sd (not |Sd|).\n\n');

disp(T_percentiles);

if saveStatistics

    writetable(T_percentiles,fullfile( ...
        statisticsDir, ...
        'signed_sensitivity_percentiles.csv'));

end

%% =========================================================
%  7. Signed Sd decade-frequency distribution
% ==========================================================
% For exponent k:
%
% Positive: 10^k <= Sd < 10^(k+1)
% Negative: -10^(k+1) < Sd <= -10^k
%
% Zero is counted separately.
% Each nonzero node belongs to exactly one decade.
%
% CSV output:
%   Axis
%   AbsSdRange
%   NegativeNodes
%   NegativePercent
%   PositiveNodes
%   PositivePercent

fprintf('\n========================================\n');
fprintf('SIGNED Sd DECADE-FREQUENCY DISTRIBUTION\n');
fprintf('========================================\n');

T_decade_all = table();

for k = 1:3

    s = Sd{k};

    fprintf('\n----------------------------------------\n');
    fprintf('%s-axis\n',axisNames{k});
    fprintf('----------------------------------------\n');

    a = abs(s);
    nonzeroAbs = a(a>0);

    if isempty(nonzeroAbs)

        fprintf('All sensitivity values are zero.\n');
        fprintf('Zero nodes: %d (100.0000%%)\n',Nnode);

        % Include zero-only axes in the CSV.
        T_decade = table( ...
            string(axisNames{k}), ...
            "Exactly zero", ...
            0,0,0,0, ...
            'VariableNames', ...
            {'Axis','AbsSdRange', ...
             'NegativeNodes','NegativePercent', ...
             'PositiveNodes','PositivePercent'});

        T_decade_all = [T_decade_all;T_decade];

        continue;

    end

    minExponent = floor(log10(min(nonzeroAbs)));
    maxExponent = floor(log10(max(nonzeroAbs)));

    exponents = (minExponent:maxExponent)';

    nBins = numel(exponents);

    negativeCount = zeros(nBins,1);
    positiveCount = zeros(nBins,1);

    for j = 1:nBins

        exponent = exponents(j);

        lowerBound = 10^exponent;

        if j < nBins

            upperBound = 10^(exponent+1);

            positiveMask = ...
                (s >= lowerBound) & ...
                (s < upperBound);

            negativeMask = ...
                (s <= -lowerBound) & ...
                (s > -upperBound);

        else

            positiveMask = (s >= lowerBound);
            negativeMask = (s <= -lowerBound);

        end

        positiveCount(j) = nnz(positiveMask);
        negativeCount(j) = nnz(negativeMask);

    end

    negativePercent = 100*negativeCount/Nnode;
    positivePercent = 100*positiveCount/Nnode;

    magnitudeRange = strings(nBins,1);

    for j = 1:nBins

        magnitudeRange(j) = sprintf( ...
            '[10^%d, 10^%d)', ...
            exponents(j),exponents(j)+1);

    end

    axisColumn = repmat( ...
        string(axisNames{k}),nBins,1);

    T_decade = table( ...
        axisColumn, ...
        magnitudeRange, ...
        negativeCount,negativePercent, ...
        positiveCount,positivePercent, ...
        'VariableNames', ...
        {'Axis','AbsSdRange', ...
         'NegativeNodes','NegativePercent', ...
         'PositiveNodes','PositivePercent'});

    disp(T_decade(:,2:end));

    zeroCount = nnz(s==0);

    fprintf('Exactly zero: %d nodes (%.4f%%)\n', ...
        zeroCount,100*zeroCount/Nnode);

    fprintf('Negative total: %d nodes (%.4f%%)\n', ...
        nnz(s<0),100*nnz(s<0)/Nnode);

    fprintf('Positive total: %d nodes (%.4f%%)\n', ...
        nnz(s>0),100*nnz(s>0)/Nnode);

    countedNodes = ...
        sum(negativeCount) + ...
        sum(positiveCount) + ...
        zeroCount;

    fprintf('Total counted: %d / %d\n', ...
        countedNodes,Nnode);

    if countedNodes ~= Nnode

        warning( ...
            '%s-axis: decade counts do not sum to Nnode.', ...
            axisNames{k});

    end

    % Append exactly-zero row to the CSV table.
    T_zero = table( ...
        string(axisNames{k}), ...
        "Exactly zero", ...
        0,0,0,0, ...
        'VariableNames', ...
        {'Axis','AbsSdRange', ...
         'NegativeNodes','NegativePercent', ...
         'PositiveNodes','PositivePercent'});

    T_decade_all = [T_decade_all;T_decade;T_zero];

end

if saveStatistics

    writetable(T_decade_all,fullfile( ...
        statisticsDir, ...
        'signed_sensitivity_decade_frequency.csv'));

end

%% =========================================================
%  8. Cumulative node fractions by |Sd| threshold
% ==========================================================
% For each threshold t = 10^k:
%
%   Count = number of nodes with |Sd| <= t
%
%   Fraction (%) = Count / Nnode * 100
%
% This measures node percentage, not contribution percentage.
%
% CSV output:
%   Axis
%   Condition
%   Threshold
%   NodeCount
%   NodePercent

fprintf('\n========================================\n');
fprintf('CUMULATIVE NODE FRACTIONS BY |Sd| THRESHOLD\n');
fprintf('========================================\n');

T_threshold_all = table();

for k = 1:3

    s = Sd{k};
    a = abs(s);

    fprintf('\n----------------------------------------\n');
    fprintf('%s-axis\n',axisNames{k});
    fprintf('----------------------------------------\n');

    nonzeroAbs = a(a>0);

    if isempty(nonzeroAbs)

        fprintf('All sensitivity values are zero.\n');
        fprintf('All %d nodes satisfy |Sd| <= any positive threshold.\n', ...
            Nnode);

        T_threshold = table( ...
            string(axisNames{k}), ...
            "|Sd| = 0", ...
            0, ...
            Nnode, ...
            100, ...
            'VariableNames', ...
            {'Axis','Condition','Threshold', ...
             'NodeCount','NodePercent'});

        T_threshold_all = [T_threshold_all;T_threshold];

        continue;

    end

    minExponent = floor(log10(min(nonzeroAbs)));
    maxExponent = ceil(log10(max(nonzeroAbs)));

    exponents = (minExponent:maxExponent)';

    thresholds = 10.^exponents;

    nThresholds = numel(thresholds);

    cumulativeCount = zeros(nThresholds,1);
    cumulativePercent = zeros(nThresholds,1);

    for j = 1:nThresholds

        cumulativeCount(j) = ...
            nnz(a <= thresholds(j));

        cumulativePercent(j) = ...
            100*cumulativeCount(j)/Nnode;

    end

    thresholdLabels = strings(nThresholds,1);

    for j = 1:nThresholds

        thresholdLabels(j) = sprintf( ...
            '|Sd| <= 10^%d',exponents(j));

    end

    axisColumn = repmat( ...
        string(axisNames{k}),nThresholds,1);

    T_threshold = table( ...
        axisColumn, ...
        thresholdLabels, ...
        thresholds, ...
        cumulativeCount, ...
        cumulativePercent, ...
        'VariableNames', ...
        {'Axis','Condition','Threshold', ...
         'NodeCount','NodePercent'});

    disp(T_threshold(:,2:end));

    fprintf('Exactly zero: %d nodes (%.4f%%)\n', ...
        nnz(a==0),100*nnz(a==0)/Nnode);

    T_threshold_all = ...
        [T_threshold_all;T_threshold];

end

if saveStatistics

    writetable(T_threshold_all,fullfile( ...
        statisticsDir, ...
        'absolute_sensitivity_cumulative_node_fraction.csv'));

end

%% =========================================================
%  9. Figure 1: Cumulative contribution
% ==========================================================

fig = figure( ...
    'Name','Cumulative Sensitivity Contribution', ...
    'Color','w', ...
    'Position',figurePosition);

hold on;

for k = 1:3

    plot(cumX{k},cumY{k}, ...
        'LineWidth',lineWidth, ...
        'DisplayName',[axisNames{k} '-axis']);

end

xlabel('Percentage of nodes (%)');
ylabel('Cumulative contribution (%)');

xlim([0 cumXLimPercent]);
ylim([0 100]);

xticks(0:20:100);
yticks(0:25:100);

set(gca, ...
    'FontName',fontName, ...
    'FontSize',fontSize);

legend('Location','southeast');

grid on;
box on;

hold off;

if saveFigures

    save_figure_png( ...
        fig,figuresDir, ...
        'Fig01_Cumulative_Contribution.png', ...
        figureResolution);

end

%% =========================================================
%  10. Figure 2: Original signed Sd histograms
% ==========================================================

fig = figure( ...
    'Name','Original Signed Sensitivity Histograms', ...
    'Color','w', ...
    'Position',figurePosition);

t = tiledlayout(1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for k = 1:3

    ax = nexttile(t);

    s = Sd{k};

    histogram(ax,s,histogramBins, ...
        'Normalization','probability');

    hold(ax,'on');

    xline(ax,min(s),'b--', ...
        'LineWidth',1.3);

    xline(ax,max(s),'r--', ...
        'LineWidth',1.3);

    hold(ax,'off');

    xlabel(ax,'Signed sensitivity S_d');
    ylabel(ax,'Fraction of nodes');

    title(ax,[axisNames{k} '-axis']);

    set(ax, ...
        'FontName',fontName, ...
        'FontSize',fontSize);

    grid(ax,'on');
    box(ax,'on');

end

title(t,'Original signed sensitivity distributions');

if saveFigures

    save_figure_png( ...
        fig,figuresDir, ...
        'Fig02_Signed_Histograms.png', ...
        figureResolution);

end

%% =========================================================
%  11. Figures 3-5: Signed spatial distributions
% ==========================================================

for k = 1:3

    s = Sd{k};

    figName = sprintf( ...
        '%s-axis Signed Sensitivity Distribution', ...
        axisNames{k});

    fig = figure( ...
        'Name',figName, ...
        'Color','w', ...
        'Position',figurePosition);

    t = tiledlayout(2,2, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    colorLimits = get_color_limits(s);

    for v = 1:4

        ax = nexttile(t);

        scatter3(ax, ...
            XYZ(:,1),XYZ(:,2),XYZ(:,3), ...
            baseMarkerSize,s,'filled');

        configure_spatial_axes( ...
            ax,XYZ, ...
            viewAngles(v,:), ...
            fontName,fontSize, ...
            showGrid,showAxisLabels);

        clim(ax,colorLimits);
        colormap(ax,'jet');

        title(ax,viewNames{v});

    end

    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Signed sensitivity S_d';

    title(t,figName);

    if saveFigures

        fileName = sprintf( ...
            'Fig%02d_%s_Signed_Distribution.png', ...
            k+2,axisNames{k});

        save_figure_png( ...
            fig,figuresDir,fileName,figureResolution);

    end

end

%% =========================================================
%  12. Figures 6-17: Top sensitivity nodes
% ==========================================================

figureNumber = 6;

for k = 1:3

    s = Sd{k};

    [~,sortedIndex] = sort(s,'descend');

    for p = 1:numel(selectionPercentages)

        percent = selectionPercentages(p);

        nSelected = max( ...
            1,ceil(Nnode*percent/100));

        selectedIndex = sortedIndex(1:nSelected);

        selectedMask = false(Nnode,1);
        selectedMask(selectedIndex) = true;

        figName = sprintf( ...
            '%s-axis Top %d%% Signed Sensitivity', ...
            axisNames{k},percent);

        fig = plot_selected_nodes_four_views( ...
            XYZ,s,selectedMask, ...
            figName,viewAngles,viewNames, ...
            figurePosition, ...
            backgroundMarkerSize, ...
            selectedMarkerSize, ...
            fontName,fontSize, ...
            showGrid,showAxisLabels);

        if saveFigures

            fileName = sprintf( ...
                'Fig%02d_%s_Top%02dpct.png', ...
                figureNumber,axisNames{k},percent);

            save_figure_png( ...
                fig,figuresDir,fileName,figureResolution);

        end

        figureNumber = figureNumber+1;

    end

end

%% =========================================================
%  13. Figures 18-29: Bottom sensitivity nodes
% ==========================================================

figureNumber = 18;

for k = 1:3

    s = Sd{k};

    [~,sortedIndex] = sort(s,'ascend');

    for p = 1:numel(selectionPercentages)

        percent = selectionPercentages(p);

        nSelected = max( ...
            1,ceil(Nnode*percent/100));

        selectedIndex = sortedIndex(1:nSelected);

        selectedMask = false(Nnode,1);
        selectedMask(selectedIndex) = true;

        figName = sprintf( ...
            '%s-axis Bottom %d%% Signed Sensitivity', ...
            axisNames{k},percent);

        fig = plot_selected_nodes_four_views( ...
            XYZ,s,selectedMask, ...
            figName,viewAngles,viewNames, ...
            figurePosition, ...
            backgroundMarkerSize, ...
            selectedMarkerSize, ...
            fontName,fontSize, ...
            showGrid,showAxisLabels);

        if saveFigures

            fileName = sprintf( ...
                'Fig%02d_%s_Bottom%02dpct.png', ...
                figureNumber,axisNames{k},percent);

            save_figure_png( ...
                fig,figuresDir,fileName,figureResolution);

        end

        figureNumber = figureNumber+1;

    end

end

%% =========================================================
%  14. Completion
% ==========================================================

fprintf('\n========================================\n');
fprintf('Sensitivity analysis completed（%s）.\n',sensorSet);
fprintf('========================================\n');

fprintf('Figures created: 29\n');
fprintf('Total panels: 112\n');

if saveStatistics
    fprintf('Statistics saved: 7 CSV files\n');
else
    fprintf('Statistics saving: OFF\n');
end

if saveFigures
    fprintf('Figures saved: 29 PNG files\n');
else
    fprintf('Figure saving: OFF\n');
end

fprintf('========================================\n');

%% =========================================================
%  Local function 1:
%  Four-view selected-node distribution
% ==========================================================

function fig = plot_selected_nodes_four_views( ...
    XYZ,s,selectedMask,figName, ...
    viewAngles,viewNames,figurePosition, ...
    backgroundMarkerSize,selectedMarkerSize, ...
    fontName,fontSize,showGrid,showAxisLabels)

    fig = figure( ...
        'Name',figName, ...
        'Color','w', ...
        'Position',figurePosition);

    t = tiledlayout(2,2, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    selectedXYZ = XYZ(selectedMask,:);
    selectedSd = s(selectedMask);

    backgroundXYZ = XYZ(~selectedMask,:);

    colorLimits = get_color_limits(s);

    for v = 1:4

        ax = nexttile(t);

        hold(ax,'on');

        % Background nodes: gray
        scatter3(ax, ...
            backgroundXYZ(:,1), ...
            backgroundXYZ(:,2), ...
            backgroundXYZ(:,3), ...
            backgroundMarkerSize, ...
            [0.75 0.75 0.75], ...
            'filled');

        % Selected nodes: colored by signed Sd
        scatter3(ax, ...
            selectedXYZ(:,1), ...
            selectedXYZ(:,2), ...
            selectedXYZ(:,3), ...
            selectedMarkerSize, ...
            selectedSd,'filled');

        configure_spatial_axes( ...
            ax,XYZ, ...
            viewAngles(v,:), ...
            fontName,fontSize, ...
            showGrid,showAxisLabels);

        clim(ax,colorLimits);
        colormap(ax,'jet');

        title(ax,viewNames{v});

        hold(ax,'off');

    end

    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Signed sensitivity S_d';

    title(t,figName);

end

%% =========================================================
%  Local function 2:
%  Spatial axes configuration
% ==========================================================

function configure_spatial_axes( ...
    ax,XYZ,viewAngle, ...
    fontName,fontSize,showGrid,showAxisLabels)

    % Camera orientation
    view(ax,viewAngle(1),viewAngle(2));

    % Preserve XYZ geometric proportions
    daspect(ax,[1 1 1]);
    axis(ax,'vis3d');

    % Automatic view fitting
    axis(ax,'tight');
    camproj(ax,'orthographic');
    camva(ax,'auto');

    % Set full-model coordinate limits
    xmin = min(XYZ(:,1));
    xmax = max(XYZ(:,1));

    ymin = min(XYZ(:,2));
    ymax = max(XYZ(:,2));

    zmin = min(XYZ(:,3));
    zmax = max(XYZ(:,3));

    xlim(ax,[xmin xmax]);
    ylim(ax,[ymin ymax]);
    zlim(ax,[zmin zmax]);

    camproj(ax,'orthographic');

    % Reduce extra margins
    ax.LooseInset = [0 0 0 0];

    if showAxisLabels

        xlabel(ax,'X');
        ylabel(ax,'Y');
        zlabel(ax,'Z');

    else

        xlabel(ax,'');
        ylabel(ax,'');
        zlabel(ax,'');

    end

    if showGrid
        grid(ax,'on');
    else
        grid(ax,'off');
    end

    box(ax,'on');

    set(ax, ...
        'FontName',fontName, ...
        'FontSize',fontSize);

end

%% =========================================================
%  Local function 3:
%  Robust color limits
% ==========================================================

function colorLimits = get_color_limits(s)

    colorLimits = [min(s),max(s)];

    if colorLimits(1) == colorLimits(2)

        value = colorLimits(1);

        delta = max(1,abs(value))*1e-9;

        colorLimits = value + [-delta delta];

    end

end

%% =========================================================
%  Local function 4:
%  Save figure as PNG
% ==========================================================

function save_figure_png( ...
    fig,figuresDir,fileName,figureResolution)

    filePath = fullfile(figuresDir,fileName);

    % Ensure the figure layout is updated before export.
    drawnow;

    exportgraphics( ...
        fig,filePath, ...
        'Resolution',figureResolution, ...
        'BackgroundColor','white');

    fprintf('Saved figure: %s\n',fileName);

end