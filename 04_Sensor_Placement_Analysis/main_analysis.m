%% main_analysis.m
% ================================================================
% Integrated Sensor Placement Analysis
%
% 実測データ（cfg.datasets）× センサ数（cfg.sensorCounts）× 方向（cfg.axes）の
% すべての組み合わせについて、GA† の 21 個の λ の配置を解析する。
%   - 熱変位の推定（D_pred = Σ s_k ΔT_k）と実測との比較
%   - 代表 λ（cfg.lambda.detail）の詳しい図
%
% 結果の保存先：
%   Results/<データ名>/sensor<センサ数>/<方向>/...
%   Results/<データ名>/sensor<センサ数>/Cross_Axis_Comparison/
%   Results/<データ名>/sensor<センサ数>/Experimental_Data/
%
% Required MATLAB files:
%   analysis_prepare_data.m
%   analysis_error.m
%   analysis_contribution.m
%   analysis_dynamics.m
%   analysis_spatial.m
%   analysis_comparison.m
%   analysis_CR.m
%   analysis_sensitivity.m
%   analysis_temperature.m
%   analysis_plot_results.m
% ================================================================

clear;
clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

%% ================================================================
% USER SETTINGS
% 実行前に変更する場合は、この部分だけ編集してください。
% ================================================================

%% 1. Analysis axes

cfg.axes = {'x','y','z'};

%% 2. Sensor counts
% 解析するセンサ数（GA の結果 GA_<方向>_センサ数<数>.csv があるもの）

cfg.sensorCounts = [20 40];

%% 3. Lambda settings

% All 21 lambda values
cfg.lambda.all = 0:0.05:1;

% Representative lambda values for detailed figures
cfg.lambda.detail = [0, 0.50, 1.00];

cfg.lambda.tolerance = 1e-7;

%% 4. Input files
% パスは自動で作る。

coreDir = fullfile(projectRoot,'00_Core_Data');

cfg.files.model = fullfile( ...
    coreDir,'ModelInfo.mat');

cfg.files.rank = fullfile( ...
    coreDir,'distance_rank_3d_from_ModelInfo.csv');

% センサ座標（SensorID, X, Y, Z [mm]）。ID と座標が 1 対 1 の最新ファイル
cfg.files.sensorLocation = fullfile( ...
    projectRoot,'00_FEM_Export','ttt_mm.csv');

% 実測データ（00_Core_Data/Experimental_Data/ に置く）
%   必要な列：time [s]、X_Lower、Y_Lower、Z（大文字小文字は区別しない）、T1〜T398
%   1 行目が基準（0）になる
expDir = fullfile(coreDir,'Experimental_Data');

% to do あとで直す
% cfg.datasets = { ...
%     '01_heating_merged_data.csv', ...
%     '04_heating_merged_data.csv', ...
%     'merged_displacement_temperature.csv'};
cfg.datasets = {'merged_displacement_temperature.csv'};

%% 5. GA result CSV files
%
% Directory:
% 03_Sensor_Placement/Results/weighted_objective/
%
% Filename:
% GA_<方向>_センサ数<センサ数>.csv

gaDir = fullfile( ...
    projectRoot, ...
    '03_Sensor_Placement', ...
    'Results', ...
    'weighted_objective');

%% 6. Time settings

cfg.time.column = '';

cfg.time.sampleIntervalSec = [];

cfg.time.zeroAtFirst = true;

cfg.time.displayScale = 1e4;

%% 7. Measured displacement columns
% 温度影響度は ModelInfo.mat（lower）なので、実測も lower の変位計と比べる

cfg.measuredColumn.x = 'X_Lower';
cfg.measuredColumn.y = 'Y_Lower';
cfg.measuredColumn.z = 'Z';

%% 8. Time selection
% 'auto'：データごとに時刻を自動で選ぶ（データによって行数が違うため）
%
% 'manual' : use specified rows
% 'auto'   : automatic selection
% 'both'   : combine manual and automatic selection

cfg.select.mode = 'auto';

% Original manual rows
cfg.select.manualRows = [94 182 272 357 450 626];

cfg.select.manualTimesSec = [];

% Automatic selection parameters
% mode = 'auto' のときに使う。

cfg.select.nAuto = 5;

cfg.select.minGapSamples = 100;

%% 9. Error analysis settings

cfg.error.smoothSamples = 11;

cfg.error.slopeThresholdFrac = 0.05;

cfg.error.minOppositeRunSamples = 5;

cfg.error.rollingRMSamples = 101;

cfg.error.temperatureSlopeThresholdFrac = 0.05;

%% 10. Contribution analysis settings

cfg.contrib.topK = 10;

%% 11. Dynamics analysis settings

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

%% 12. Spatial analysis settings

cfg.spatial.topK = 6;

cfg.spatial.maxTimePlots = 3;

cfg.spatial.maxBackgroundNodes = 4000;

cfg.spatial.maxNodesPerRegion = 350;

%% 13. Placement comparison
% Disabled by default.

cfg.compare.enabled = false;

cfg.compare.randomSeed = 20261105;

cfg.compare.conventionalIDs = [ ...
    306 304 55 101 109 138 54 107 225 384 ...
    58 344 338 110 257 249 102 193 113 320 ...
    295 69 124 255 316 267 166 270 156 254 ...
    205 47 142 94 129 187 208 34 266 44];

%% 14. Analysis switches

cfg.run.sensitivity = true;

cfg.run.temperature = true;

%% 15. Output settings

cfg.output.saveCSV = true;

cfg.output.saveFigures = true;

cfg.output.figureVisible = 'off';

cfg.output.rootDir = fullfile( ...
    scriptDir,'Results');

cfg.output.saveAllTimeSeries = true;

%% ================================================================
% END USER SETTINGS
% 以下は変更不要
% ================================================================

addpath(scriptDir);

ensure_dir(cfg.output.rootDir);

%% ================================================================
% Validate user settings
% ================================================================

assert( ...
    all(ismember(cfg.axes,{'x','y','z'})), ...
    'cfg.axes must contain x, y or z.');

assert( ...
    numel(unique(cfg.axes)) == numel(cfg.axes), ...
    'Duplicate axes are not allowed.');

assert( ...
    numel(unique(cfg.lambda.all)) == ...
    numel(cfg.lambda.all), ...
    'Repeated lambda values.');

assert( ...
    all(cfg.lambda.all >= 0 & cfg.lambda.all <= 1), ...
    'Lambda must be between 0 and 1.');

assert( ...
    all(arrayfun(@(v) ...
    any(abs(cfg.lambda.all-v) < cfg.lambda.tolerance), ...
    cfg.lambda.detail)), ...
    'Detailed lambda values must exist in lambda.all.');

%% ================================================================
% Validate input files
% 全部の組み合わせを先に確認し、足りなければ解析を始める前に止める
% ================================================================

requiredFiles = { ...
    cfg.files.model, ...
    cfg.files.rank, ...
    cfg.files.sensorLocation};

for i = 1:numel(requiredFiles)
    if ~isfile(requiredFiles{i})
        error('Required input file not found:\n%s',requiredFiles{i});
    end
end

for d = 1:numel(cfg.datasets)
    f = fullfile(expDir,cfg.datasets{d});
    if ~isfile(f)
        error('Experimental data not found:\n%s',f);
    end
end

for n = cfg.sensorCounts
    for a = 1:numel(cfg.axes)
        f = fullfile(gaDir,sprintf('GA_%s_センサ数%d.csv',cfg.axes{a},n));
        if ~isfile(f)
            error(['GA result CSV not found:\n%s\n' ...
                   'Check 03_Sensor_Placement/Results/weighted_objective.'],f);
        end
    end
end

%% ================================================================
% Run all combinations: dataset × sensor count
% ================================================================

for d = 1:numel(cfg.datasets)

    [~,dataName] = fileparts(cfg.datasets{d});

    for n = cfg.sensorCounts

        c = cfg;
        c.files.merged = fullfile(expDir,cfg.datasets{d});
        c.sensorCount = n;
        c.dataName = dataName;
        c.output.dir = fullfile(cfg.output.rootDir,dataName,sprintf('sensor%d',n));
        for a = 1:numel(cfg.axes)
            ax = cfg.axes{a};
            c.files.ga.(ax) = fullfile(gaDir, ...
                sprintf('GA_%s_センサ数%d.csv',ax,n));
        end

        fprintf('\n################################################\n');
        fprintf(' DATA: %s  |  SENSORS: %d\n',dataName,n);
        fprintf('################################################\n');

        run_analysis(c);

    end

end

fprintf('\n');
fprintf('========================================\n');
fprintf(' ALL ANALYSES FINISHED\n');
fprintf('========================================\n');
fprintf('Results directory:\n%s\n',cfg.output.rootDir);

%% ================================================================
% LOCAL FUNCTIONS
% ================================================================

%% 1 つのデータ・1 つのセンサ数について、全方向を解析する
function run_analysis(cfg)

ensure_dir(cfg.output.dir);

for a = 1:numel(cfg.axes)
    ax = cfg.axes{a};
    fprintf('GA file [%s]: %s\n',upper(ax),cfg.files.ga.(ax));
end

if cfg.output.saveCSV
    save(fullfile(cfg.output.dir,'analysis_config.mat'),'cfg');
end

core = [];

axisSummaries = cell(numel(cfg.axes),1);

for a = 1:numel(cfg.axes)

    axisName = lower(cfg.axes{a});

    fprintf('\n');
    fprintf('========================================\n');
    fprintf(' ANALYSIS AXIS: %s (%d/%d)\n', ...
        upper(axisName),a,numel(cfg.axes));
    fprintf('========================================\n');

    gaFile = cfg.files.ga.(axisName);

    GA = load_ga_table(gaFile,cfg);

    nCases = size(GA,1);

    %% Output directories

    axDir = fullfile( ...
        cfg.output.dir,axisName);

    allDir = fullfile( ...
        axDir,'All_21_Lambdas');

    repDir = fullfile( ...
        axDir,'Representative_3');

    compareDir = fullfile( ...
        axDir,'Placement_Comparison');

    ensure_dir(allDir);
    ensure_dir(repDir);

    if cfg.compare.enabled
        ensure_dir(compareDir);
    end

    %% Initialize result containers

    summaryCells = cell(nCases,1);

    sensorCells = cell(nCases,1);

    temporalCells = cell(nCases,1);

    spatialCells = cell(nCases,1);

    selectedContribCells = cell(nCases,1);

    phaseCells = cell(nCases,1);

    timeCells = cell(nCases,1);

    selectedCells = cell(nCases,1);

    rep = struct( ...
        'name',{}, ...
        'lambda',{}, ...
        'D_pred',{}, ...
        'RMSE',{}, ...
        'r',{}, ...
        'C',{}, ...
        'R',{});

    %% ============================================================
    % Analyze all lambda values
    % ============================================================

    for k = 1:nCases

        lambda = GA(k,1);

        sensorIDs = GA(k,6:end).';

        %% Prepare data

        [data,core] = analysis_prepare_data( ...
            cfg,axisName,sensorIDs,core);

        %% Run numerical analyses

        cr = analysis_CR(data);

        er = analysis_error(data,cfg);

        co = analysis_contribution(data,cfg,er);

        dy = analysis_dynamics(data,cfg,er);

        sp = analysis_spatial(data);

        %% Determine representative lambda

        isDetail = any( ...
            abs(lambda-cfg.lambda.detail) ...
            < cfg.lambda.tolerance);

        %% Verify C and R

        dC = cr.C-GA(k,2);

        dR = cr.R-GA(k,4);

        if max(abs([dC dR])) > cfg.lambda.tolerance

            error( ...
                ['GA C/R mismatch: %s, lambda %.2f ' ...
                 '(dC=%.4g, dR=%.4g).'], ...
                axisName,lambda,dC,dR);

        end

        %% Summary metrics

        summaryCells{k} = table( ...
            string(axisName), ...
            string(gaFile), ...
            lambda, ...
            cfg.sensorCount, ...
            cr.C,cr.R, ...
            lambda*cr.C+(1-lambda)*cr.R, ...
            GA(k,2),GA(k,4),GA(k,5), ...
            cr.Gamma,cr.Sigma, ...
            er.RMSE,er.MAE,er.Bias,er.r, ...
            er.maxAbsError, ...
            er.oppositeFraction, ...
            co.meanCancelRatio, ...
            co.top20pctShare, ...
            co.low1pctCount, ...
            dy.bestLagSamples, ...
            dy.bestLagSeconds, ...
            dy.bestCorrelation, ...
            dy.peakCount, ...
            sp.meanRMSRadius, ...
            sp.meanSensorDistance, ...
            'VariableNames',{ ...
            'Axis','GASourceFile', ...
            'Lambda','SensorCount', ...
            'C','R','J', ...
            'GA_C','GA_R','GA_J', ...
            'Gamma','Sigma', ...
            'RMSE','MAE','Bias','Corr', ...
            'MaxAbsError', ...
            'OppositeFraction', ...
            'MeanCrossSensorCancelRatio', ...
            'Top20pctRegionShare', ...
            'Low1pctRegionCount', ...
            'BestLagSamples', ...
            'BestLagSeconds', ...
            'BestLagCorrelation', ...
            'MatchedPeakCount', ...
            'MeanRegionRMSRadius', ...
            'MeanNodeToSensorDistance'});

        %% Store numerical results

        sensorCells{k} = add_keys( ...
            co.sensorTable,axisName,lambda);

        selectedContribCells{k} = add_keys( ...
            co.selectedSensorTable,axisName,lambda);

        spatialCells{k} = add_keys( ...
            sp.regionTable,axisName,lambda);

        temporalCells{k} = add_keys( ...
            dy.windowTable,axisName,lambda);

        phaseCells{k} = add_keys( ...
            er.phaseTable,axisName,lambda);

        selectedCells{k} = add_keys( ...
            er.selectedTable,axisName,lambda);

        if cfg.output.saveAllTimeSeries

            timeCells{k} = add_keys( ...
                er.timeTable,axisName,lambda);

        end

        %% ========================================================
        % Detailed analysis for representative lambdas
        % ========================================================

        if isDetail

            folder = fullfile( ...
                repDir, ...
                sprintf('lambda_%0.2f',lambda));

            csvDir = fullfile(folder,'CSV');

            figDir = fullfile(folder,'Figures');

            ensure_dir(csvDir);

            ensure_dir(figDir);

            %% Detailed CSV

            save_table(er.timeTable,csvDir, ...
                'estimation_timeseries.csv',cfg);

            save_table(er.selectedTable,csvDir, ...
                'selected_times.csv',cfg);

            save_table(er.phaseTable,csvDir, ...
                'error_thermal_phases.csv',cfg);

            save_table(co.sensorTable,csvDir, ...
                'sensor_contribution.csv',cfg);

            save_table(co.selectedSensorTable,csvDir, ...
                'selected_time_sensor_contributions.csv',cfg);

            save_table(co.timeTable,csvDir, ...
                'contribution_timeseries.csv',cfg);

            save_table(sp.regionTable,csvDir, ...
                'sensor_regions.csv',cfg);

            save_table(dy.lagTable,csvDir, ...
                'lag_correlation.csv',cfg);

            save_table(dy.peakTable,csvDir, ...
                'matched_peaks.csv',cfg);

            save_table(dy.oppositeTable,csvDir, ...
                'opposite_intervals.csv',cfg);

            save_table(dy.windowTable,csvDir, ...
                'error_windows.csv',cfg);

            save_table(dy.windowSensorTable,csvDir, ...
                'window_sensor_changes.csv',cfg);

            save_table( ...
                table(sensorIDs, ...
                'VariableNames',{'SensorID'}), ...
                csvDir, ...
                'selected_sensor_ids.csv',cfg);

            %% Detailed figures

            if cfg.output.saveFigures

                p = struct( ...
                    'data',data, ...
                    'error',er, ...
                    'contribution',co, ...
                    'dynamics',dy, ...
                    'spatial',sp, ...
                    'figureDir',figDir, ...
                    'lambda',lambda);

                analysis_plot_results( ...
                    'detail',cfg,p);

            end

            %% Store representative placement

            rep(end+1) = struct( ...
                'name',sprintf( ...
                    'GA_lambda_%0.2f',lambda), ...
                'lambda',lambda, ...
                'D_pred',data.D_pred, ...
                'RMSE',er.RMSE, ...
                'r',er.r, ...
                'C',cr.C, ...
                'R',cr.R);

        end

        fprintf( ...
            ['%s %02d/%02d  lambda=%.2f ' ...
             'C=%.4f R=%.4f ' ...
             'RMSE=%.4f r=%.4f\n'], ...
            upper(axisName), ...
            k,nCases,lambda, ...
            cr.C,cr.R, ...
            er.RMSE,er.r);

    end

    %% ============================================================
    % Save all-lambda results
    % ============================================================

    summary = vertcat(summaryCells{:});

    axisSummaries{a} = summary;

    save_table(summary,allDir, ...
        'summary.csv',cfg);

    save_table(vertcat(sensorCells{:}),allDir, ...
        'sensor_metrics.csv',cfg);

    save_table( ...
        vertcat(selectedContribCells{:}),allDir, ...
        'selected_time_sensor_contributions.csv',cfg);

    save_table(vertcat(spatialCells{:}),allDir, ...
        'spatial_metrics.csv',cfg);

    save_table(vertcat(temporalCells{:}),allDir, ...
        'temporal_metrics.csv',cfg);

    save_table(vertcat(phaseCells{:}),allDir, ...
        'thermal_phase_metrics.csv',cfg);

    save_table(vertcat(selectedCells{:}),allDir, ...
        'selected_times.csv',cfg);

    if cfg.output.saveAllTimeSeries

        save_table(vertcat(timeCells{:}),allDir, ...
            'estimation_timeseries.csv',cfg);

    end

    %% Global sensitivity statistics

    if cfg.run.sensitivity

        ss = analysis_sensitivity( ...
            core.Sd.(axisName));

        save_table(ss.summary,allDir, ...
            'global_sensitivity.csv',cfg);

        save_table(ss.cumulative,allDir, ...
            'sensitivity_cumulative.csv',cfg);

    else

        ss = struct();

    end

    %% ============================================================
    % Placement comparison (disabled by default)
    % ============================================================

    if cfg.compare.enabled

        cmp = analysis_comparison( ...
            cfg,axisName,core,rep);

        save_table(cmp.summary,compareDir, ...
            'comparison_metrics.csv',cfg);

        save_table(cmp.timeseries,compareDir, ...
            'comparison_timeseries.csv',cfg);

        save_table(cmp.sensorIDs,compareDir, ...
            'baseline_sensor_ids.csv',cfg);

        save_table(cmp.all398Weights,compareDir, ...
            'all398_sensor_sensitivity.csv',cfg);

        if cfg.output.saveFigures

            analysis_plot_results( ...
                'comparison',cfg, ...
                struct( ...
                'comparison',cmp, ...
                'figureDir',compareDir, ...
                'axis',axisName));

        end

    end

    %% Overview figures

    if cfg.output.saveFigures

        analysis_plot_results( ...
            'overview',cfg, ...
            struct( ...
            'summary',summary, ...
            'sensitivity',ss, ...
            'figureDir',allDir, ...
            'axis',axisName));

    end

end

%% ================================================================
% Experimental data analysis
% ================================================================

if cfg.run.temperature

    exDir = fullfile( ...
        cfg.output.dir, ...
        'Experimental_Data');

    ensure_dir(exDir);

    te = analysis_temperature(core);

    save_table(te.sensorTable,exDir, ...
        'temperature_sensor_metrics.csv',cfg);

    save_table(te.timeTable,exDir, ...
        'temperature_timeseries.csv',cfg);

    save_table(te.displacementTable,exDir, ...
        'measured_displacement_xyz.csv',cfg);

    if cfg.output.saveFigures

        analysis_plot_results( ...
            'experimental',cfg, ...
            struct( ...
            'temperature',te, ...
            'figureDir',exDir));

    end

end

%% ================================================================
% Cross-axis comparison
% ================================================================

crossDir = fullfile( ...
    cfg.output.dir, ...
    'Cross_Axis_Comparison');

ensure_dir(crossDir);

allSummary = vertcat(axisSummaries{:});

save_table(allSummary,crossDir, ...
    'all_axes_summary.csv',cfg);

if cfg.output.saveFigures

    analysis_plot_results( ...
        'cross_axis',cfg, ...
        struct( ...
        'summary',allSummary, ...
        'figureDir',crossDir));

end

%% Save final configuration

if cfg.output.saveCSV
    save(fullfile(cfg.output.dir,'analysis_config.mat'),'cfg');
end

fprintf('Results: %s\n',cfg.output.dir);

end


function ensure_dir(p)

if ~exist(p,'dir')
    mkdir(p);
end

end

%% Save table
function save_table(T,d,f,cfg)

if cfg.output.saveCSV && ~isempty(T)

    writetable(T,fullfile(d,f));

end

end

%% Add axis and lambda columns
function T = add_keys(T,ax,lam)

T.Axis = repmat( ...
    string(ax),height(T),1);

T.Lambda = repmat( ...
    lam,height(T),1);

T = movevars( ...
    T,{'Axis','Lambda'},'Before',1);

end

%% ================================================================
% Load and validate GA result table
% ================================================================

function GA = load_ga_table(filename,cfg)

GA = readmatrix(filename);

expectedCols = 5 + cfg.sensorCount;

%% Validate matrix size

if size(GA,2) ~= expectedCols || ...
        size(GA,1) ~= numel(cfg.lambda.all) || ...
        any(~isfinite(GA(:)))

    error( ...
        ['Invalid GA CSV format:\n%s\n' ...
         'Expected %d rows x %d numeric columns.'], ...
        filename, ...
        numel(cfg.lambda.all), ...
        expectedCols);

end

%% Sort by lambda

[~,ord] = sort(GA(:,1));

GA = GA(ord,:);

%% Validate lambda, weight and objective

if any( ...
        abs(GA(:,1)-cfg.lambda.all(:)) ...
        > cfg.lambda.tolerance)

    error( ...
        'GA lambda values do not match cfg.lambda.all.');

end

if any( ...
        abs(GA(:,3)-(1-GA(:,1))) ...
        > cfg.lambda.tolerance)

    error( ...
        'GA weight columns do not satisfy w2 = 1-lambda.');

end

calculatedJ = ...
    GA(:,1).*GA(:,2) + ...
    GA(:,3).*GA(:,4);

if any( ...
        abs(GA(:,5)-calculatedJ) ...
        > cfg.lambda.tolerance)

    error( ...
        'GA objective values do not match lambda*C+(1-lambda)*R.');

end

%% Validate sensor IDs

ids = GA(:,6:end);

if any(ids(:) ~= round(ids(:))) || ...
        any(ids(:)<1 | ids(:)>398)

    error( ...
        'Invalid sensor IDs in GA CSV: %s', ...
        filename);

end

for k = 1:size(ids,1)

    if numel(unique(ids(k,:))) ~= cfg.sensorCount

        error( ...
            ['Duplicate sensor IDs in GA CSV.\n' ...
             'Row: %d\nFile: %s'], ...
            k,filename);

    end

end

fprintf( ...
    'Loaded GA results: %d lambda values, %d sensors\n', ...
    size(GA,1),cfg.sensorCount);

end