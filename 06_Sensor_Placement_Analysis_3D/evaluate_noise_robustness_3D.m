
%% 09_evaluate_noise_robustness_3D.m
%
% Monte Carlo temperature-noise robustness test.
%
% Comparison:
%   21 GA40 configurations
%   Conventional40
%   All398
%
% Noise model:
%   Independent zero-mean Gaussian noise
%   Standard deviation = sigma [deg C]
%
% The same noise realization is used for all methods.
% This is a synthetic noise test, not an experiment.

clear; clc; close all;

%% 1. Paths and settings

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end

projectRoot = fileparts(scriptDir);

outDir = fullfile( ...
    scriptDir,'Results','Noise_Robustness');

if ~isfolder(outDir)
    mkdir(outDir);
end

sigmaLevels = [0 0.1 0.5 1 2];

nTrials = 100;
randomSeed = 20261109;

rng(randomSeed,'twister');

Nall = 398;

%% 2. GA data

GAfile = fullfile( ...
    projectRoot, ...
    '05_Sensor_Placement_3D', ...
    'Results','weighted_objective', ...
    'GA_40_wx0.333333333333_wy0.333333333333_wz0.333333333333.csv');

assert(isfile(GAfile), ...
    'GA CSV missing: %s',GAfile);

G = readtable(GAfile,'VariableNamingRule','preserve');

G = sortrows(G,'lambda');

cols = arrayfun( ...
    @(i)sprintf('sensor%d',i), ...
    1:40,'UniformOutput',false);

assert(all(ismember( ...
    cols,G.Properties.VariableNames)), ...
    'Sensor columns missing.');

GAids = G{:,cols};

%% 3. Conventional 40 sensors

conventional = [ ...
    306 304 55 101 109 138 54 107 225 384 ...
    58 344 338 110 257 249 102 193 113 320 ...
    295 69 124 255 316 267 166 270 156 254 ...
    205 47 142 94 129 187 208 34 266 44];

assert( ...
    all(GAids(:)>=1 & GAids(:)<=Nall) && ...
    all(GAids(:)==round(GAids(:))), ...
    'Invalid GA IDs.');

%% 4. Reuse estimator configuration from 07

addpath(fullfile( ...
    projectRoot,'04_Sensor_Placement_Analysis'));

cfg = struct();

coreDir = fullfile(projectRoot,'00_Core_Data');

cfg.files.model = fullfile( ...
    coreDir,'ModelInfo.mat');

cfg.files.merged = fullfile( ...
    coreDir,'merged_displacement_temperature.csv');

cfg.files.rank = fullfile( ...
    coreDir,'distance_rank_3d_from_ModelInfo.csv');

cfg.files.sensorLocation = fullfile( ...
    coreDir,'id_location_from_ttt.csv');

cfg.measuredColumn = struct( ...
    'x','X_Higher', ...
    'y','Y_Higher', ...
    'z','Z');

cfg.time = struct( ...
    'column','', ...
    'sampleIntervalSec',[], ...
    'zeroAtFirst',true, ...
    'displayScale',1e4);

core = [];

%% 5. Prepare methods

idsCell = [ ...
    mat2cell(GAids,ones(height(G),1),40); ...
    {conventional}; ...
    {(1:Nall)}];

labels = [ ...
    compose('GA_lambda_%.2f',G.lambda); ...
    "Conventional40"; ...
    "All398"];

nMethods = numel(idsCell);

weights = cell(nMethods,1);
cleanPred = cell(nMethods,1);

%% 6. Prepare estimation sensitivity weights

for k = 1:nMethods

    ids = idsCell{k}(:);

    assert( ...
        numel(unique(ids))==numel(ids), ...
        'Duplicate IDs in method %d',k);

    weights{k} = zeros(Nall,3);

    P = [];

    for a = 1:3

        ax = 'xyz';
        ax = ax(a);

        [d,core] = analysis_prepare_data( ...
            cfg,ax,ids,core);

        weights{k}(:,a) = d.w(:);

        if isempty(P)
            P = zeros(numel(d.D_pred),3);
        end

        P(:,a) = d.D_pred(:);

    end

    cleanPred{k} = P;

end

%% 7. Measured and temperature data

nTime = size(cleanPred{1},1);

assert( ...
    isequal(size(core.dT),[nTime,Nall]), ...
    'Unexpected temperature dimensions.');

measured = [ ...
    core.measured.x(:), ...
    core.measured.y(:), ...
    core.measured.z(:)];

assert(all(isfinite(measured(:))), ...
    'Measured data non-finite.');

%% 8. Allocate Monte Carlo results

rows = nMethods*numel(sigmaLevels)*nTrials;

methodCol = strings(rows,1);
lambdaCol = nan(rows,1);
sigmaCol = nan(rows,1);
trialCol = zeros(rows,1);

noiseRMSE3D = nan(rows,1);
measuredRMSE3D = nan(rows,1);

noiseRMSE_X = nan(rows,1);
noiseRMSE_Y = nan(rows,1);
noiseRMSE_Z = nan(rows,1);

row = 0;

%% 9. Monte Carlo noise test

for si = 1:numel(sigmaLevels)

    sig = sigmaLevels(si);

    fprintf( ...
        'sigma = %.3f deg C (%d/%d)\n', ...
        sig,si,numel(sigmaLevels));

    for trial = 1:nTrials

        % Common noise realization for all 398 channels
        epsT = sig*randn(nTime,Nall);

        % Initial reference remains zero
        epsT(1,:) = 0;

        for k = 1:nMethods

            row = row+1;

            % Noise-induced displacement
            noiseDisp = epsT*weights{k};

            noisyPred = cleanPred{k}+noiseDisp;

            errMeasured = noisyPred-measured;

            methodCol(row) = labels(k);

            if k<=height(G)
                lambdaCol(row) = G.lambda(k);
            end

            sigmaCol(row) = sig;
            trialCol(row) = trial;

            noiseRMSE_X(row) = ...
                sqrt(mean(noiseDisp(:,1).^2));

            noiseRMSE_Y(row) = ...
                sqrt(mean(noiseDisp(:,2).^2));

            noiseRMSE_Z(row) = ...
                sqrt(mean(noiseDisp(:,3).^2));

            noiseRMSE3D(row) = ...
                sqrt(mean(sum(noiseDisp.^2,2)));

            measuredRMSE3D(row) = ...
                sqrt(mean(sum(errMeasured.^2,2)));

        end

    end

end

%% 10. Save trial results

Trials = table( ...
    methodCol, ...
    lambdaCol, ...
    sigmaCol, ...
    trialCol, ...
    noiseRMSE_X, ...
    noiseRMSE_Y, ...
    noiseRMSE_Z, ...
    noiseRMSE3D, ...
    measuredRMSE3D, ...
    'VariableNames',{ ...
        'Method', ...
        'lambda', ...
        'NoiseSigma_degC', ...
        'Trial', ...
        'NoiseRMSE_X_um', ...
        'NoiseRMSE_Y_um', ...
        'NoiseRMSE_Z_um', ...
        'NoiseRMSE_3D_um', ...
        'RMSE_vs_measured_3D_um'});

writetable(Trials, ...
    fullfile(outDir,'noise_trials.csv'));

%% 11. Aggregate statistics

meanNoise = nan( ...
    nMethods,numel(sigmaLevels));

sdNoise = meanNoise;

meanMeasured = meanNoise;
sdMeasured = meanNoise;

for k = 1:nMethods

    for si = 1:numel(sigmaLevels)

        mask = ...
            Trials.Method==labels(k) & ...
            Trials.NoiseSigma_degC==sigmaLevels(si);

        v = Trials.NoiseRMSE_3D_um(mask);
        u = Trials.RMSE_vs_measured_3D_um(mask);

        meanNoise(k,si) = mean(v);
        sdNoise(k,si) = std(v);

        meanMeasured(k,si) = mean(u);
        sdMeasured(k,si) = std(u);

    end

end

%% 12. Summary table

nm = nMethods*numel(sigmaLevels);

M = strings(nm,1);
L = nan(nm,1);
S = zeros(nm,1);

noiseMean = zeros(nm,1);
noiseStd = noiseMean;

measMean = noiseMean;
measStd = noiseMean;

r = 0;

for k = 1:nMethods

    for si = 1:numel(sigmaLevels)

        r = r+1;

        M(r) = labels(k);

        if k<=height(G)
            L(r) = G.lambda(k);
        end

        S(r) = sigmaLevels(si);

        noiseMean(r) = meanNoise(k,si);
        noiseStd(r) = sdNoise(k,si);

        measMean(r) = meanMeasured(k,si);
        measStd(r) = sdMeasured(k,si);

    end

end

Summary = table( ...
    M,L,S, ...
    noiseMean,noiseStd, ...
    measMean,measStd, ...
    'VariableNames',{ ...
        'Method', ...
        'lambda', ...
        'NoiseSigma_degC', ...
        'Mean_NoiseRMSE_3D_um', ...
        'Std_NoiseRMSE_3D_um', ...
        'Mean_RMSE_vs_measured_3D_um', ...
        'Std_RMSE_vs_measured_3D_um'});

writetable(Summary, ...
    fullfile(outDir,'noise_summary.csv'));

%% 13. Figure 1: Noise response

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1000 650]);

hold on;

cleanErrors = cellfun( ...
    @(p)sqrt(mean(sum((p-measured).^2,2))), ...
    cleanPred(1:height(G)));

[~,iMeas] = min(cleanErrors);

plot( ...
    sigmaLevels,meanNoise(iMeas,:),'-o', ...
    'LineWidth',2, ...
    'DisplayName',sprintf( ...
        'GA40 lambda %.2f (best measured)', ...
        G.lambda(iMeas)));

plot( ...
    sigmaLevels,meanNoise(end-1,:),'-s', ...
    'LineWidth',2, ...
    'DisplayName','Conventional40');

plot( ...
    sigmaLevels,meanNoise(end,:),'-^', ...
    'LineWidth',2, ...
    'DisplayName','All398');

xlabel( ...
    'Temperature noise standard deviation [deg C]');

ylabel('Noise-induced 3D RMSE [um]');
title('Temperature-noise robustness');

legend('Location','best');

grid on;
box on;

exportgraphics(fig, ...
    fullfile(outDir,'Figure_01_noise_response.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir,'Figure_01_noise_response.fig'));

%% 14. Figure 2: Lambda vs noise sensitivity

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1000 650]);

plot( ...
    G.lambda, ...
    meanNoise(1:height(G),end), ...
    '-o','LineWidth',1.8);

xlabel('lambda');
ylabel('Noise-induced 3D RMSE [um]');

title(sprintf( ...
    'Noise response at sigma = %.3g deg C', ...
    sigmaLevels(end)));

grid on;
box on;

exportgraphics(fig, ...
    fullfile(outDir, ...
    'Figure_02_lambda_noise_robustness.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir, ...
    'Figure_02_lambda_noise_robustness.fig'));

%% 15. Correlate R indices with noise sensitivity

metrics = {'Rx','Ry','Rz','R3D'};

metricNames = strings(4,1);

pearson = nan(4,1);
spearman = nan(4,1);

for a = 1:4

    x = G.(metrics{a});
    y = meanNoise(1:height(G),end);

    metricNames(a) = metrics{a};

    if std(x)>0 && std(y)>0

        cc = corrcoef(x,y);
        pearson(a) = cc(1,2);

        [~,ordX] = sort(x);
        rx = zeros(size(x));
        rx(ordX) = 1:numel(x);

        [~,ordY] = sort(y);
        ry = zeros(size(y));
        ry(ordY) = 1:numel(y);

        cc = corrcoef(rx,ry);
        spearman(a) = cc(1,2);

    end

end

Rcorrelation = table( ...
    metricNames,pearson,spearman, ...
    'VariableNames',{ ...
        'R_index', ...
        'Pearson_vs_noise_RMSE', ...
        'Spearman_vs_noise_RMSE'});

writetable(Rcorrelation, ...
    fullfile(outDir,'R_noise_correlations.csv'));

%% 16. Figure 3: R3D vs noise response

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 950 650]);

scatter( ...
    G.R3D, ...
    meanNoise(1:height(G),end), ...
    75,G.lambda,'filled');

xlabel('R3D');
ylabel('Noise-induced 3D RMSE [um]');

title(sprintf( ...
    'R3D vs noise response (Pearson r = %.3f)', ...
    pearson(4)));

cb = colorbar;
cb.Label.String = 'lambda';

grid on;
box on;

exportgraphics(fig, ...
    fullfile(outDir,'Figure_03_R3D_vs_noise.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir,'Figure_03_R3D_vs_noise.fig'));

%% 17. Save MATLAB data

save( ...
    fullfile(outDir,'analysis_results.mat'), ...
    'Summary', ...
    'Trials', ...
    'Rcorrelation', ...
    'sigmaLevels', ...
    'nTrials', ...
    'randomSeed', ...
    'G', ...
    '-v7.3');

fprintf('09 complete. Output: %s\n',outDir);

fprintf( ...
    'NOTE: synthetic Gaussian noise, not experimental sensor noise.\n');
