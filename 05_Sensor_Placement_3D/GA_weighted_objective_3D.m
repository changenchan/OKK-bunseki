
%% GA_weighted_objective_3D.m
%
% GAによる3軸同時温度センサ配置探索
%
% Jx = lambda*Cx + (1-lambda)*Rx
% Jy = lambda*Cy + (1-lambda)*Ry
% Jz = lambda*Cz + (1-lambda)*Rz
%
% J3D = wx*Jx + wy*Jy + wz*Jz
%
% 40 sensors are shared by all three axes.
% C/R definitions follow GA_weighted_objective.m.
%
% Required:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_Core_Data/sensor_coordinates.csv

clear;
clc;
clear functions;

%% =========================================================
%  1. User settings
% ==========================================================

% Axis weights
wx = 1/3;
wy = 1/3;
wz = 1/3;

% Number of selected sensors
N_select = 40;

% Lambda patterns
lambda_patterns = linspace(0,1,21);

% GA settings (same as existing 03 code)
numIndividuals = 120;
maxGenerations = 100;
eliteCount = 6;
crossoverFraction = 0.7;
stallGenLimit = 25;
functionTolerance = 1e-5;

% Random seed
randomSeed = 42;

% Save results
saveStatistics = true;

%% =========================================================
%  2. Validate axis weights
% ==========================================================

axisWeights = [wx, wy, wz];

if any(~isfinite(axisWeights)) || any(axisWeights < 0)
    error('Axis weights must be finite and nonnegative.');
end

if abs(sum(axisWeights)-1) > 1e-10
    error('wx + wy + wz must equal 1.');
end

% Normalize tiny floating-point differences
axisWeights = axisWeights / sum(axisWeights);

wx = axisWeights(1);
wy = axisWeights(2);
wz = axisWeights(3);

rng(randomSeed,'twister');

%% =========================================================
%  3. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

coreDataDir = fullfile(projectDir,'00_Core_Data');

modelFile = fullfile(coreDataDir,'ModelInfo.mat');

distanceFile = fullfile( ...
    coreDataDir,'distance_rank_3d_from_ModelInfo.csv');

sensorFile = fullfile( ...
    coreDataDir,'sensor_coordinates.csv');

outputDir = fullfile( ...
    scriptDir,'Results','weighted_objective');

if saveStatistics && ~exist(outputDir,'dir')
    mkdir(outputDir);
end

%% =========================================================
%  4. Output filename
% ==========================================================

% Use 12 decimal places for readable weight identifiers.
% If a different exact weight combination produces the same
% filename, the collision check below prevents overwriting.

weightTag = sprintf( ...
    'wx%.12f_wy%.12f_wz%.12f',wx,wy,wz);

baseName = sprintf( ...
    'GA_%d_%s',N_select,weightTag);

outputFile = fullfile(outputDir,[baseName,'.csv']);

% Prevent overwriting previous runs.
if saveStatistics && isfile(outputFile)

    runIndex = 2;

    while true

        candidateName = sprintf( ...
            '%s_run%03d.csv',baseName,runIndex);

        candidateFile = fullfile( ...
            outputDir,candidateName);

        if ~isfile(candidateFile)
            outputFile = candidateFile;
            break;
        end

        runIndex = runIndex + 1;

    end

end

%% =========================================================
%  5. Input validation
% ==========================================================

if ~isfile(modelFile)
    error('ModelInfo.mat not found: %s',modelFile);
end

if ~isfile(distanceFile)
    error('Distance rank CSV not found: %s',distanceFile);
end

if ~isfile(sensorFile)
    error('Sensor coordinates CSV not found: %s',sensorFile);
end

%% =========================================================
%  6. Load sensor candidates
% ==========================================================

Tloc = readtable( ...
    sensorFile,'VariableNamingRule','preserve');

N_candidate = height(Tloc);

if N_candidate ~= 398
    error('Expected 398 candidates, found %d.',N_candidate);
end

if N_select > N_candidate || N_select < 1
    error('Invalid number of selected sensors.');
end

fprintf('\n========================================\n');
fprintf('3D GA Sensor Placement\n');
fprintf('========================================\n');
fprintf('Candidates: %d\n',N_candidate);
fprintf('Selected sensors: %d\n',N_select);
fprintf('wx = %.12f\n',wx);
fprintf('wy = %.12f\n',wy);
fprintf('wz = %.12f\n',wz);
fprintf('Random seed: %d\n',randomSeed);

%% =========================================================
%  7. Load distance rank
% ==========================================================

distance_rank = readmatrix(distanceFile);

if size(distance_rank,2) ~= N_candidate
    error('Distance rank column count mismatch.');
end

if any(~isfinite(distance_rank(:))) || ...
   any(distance_rank(:) ~= round(distance_rank(:))) || ...
   any(distance_rank(:) < 1) || ...
   any(distance_rank(:) > N_candidate)

    error('Invalid sensor IDs in distance_rank.');

end

% Check that every node has a permutation of candidates.
sortedRank = sort(distance_rank,2);

expectedRank = 1:N_candidate;

if any(any(sortedRank ~= expectedRank))
    error('Each distance_rank row must be a permutation.');
end

N_node = size(distance_rank,1);

fprintf('Thermal nodes: %d\n',N_node);

%% =========================================================
%  8. Load three-axis sensitivity
% ==========================================================

S = load(modelFile,'ModelInfo');

if ~isfield(S,'ModelInfo')
    error('ModelInfo structure not found.');
end

ModelInfo = S.ModelInfo;

EX = zeros(N_node,3);

axisNames = {'x','y','z'};

for a = 1:3

    Sd = pickSdRel(ModelInfo,axisNames{a});
    Sd = Sd(:);

    if numel(Sd) ~= N_node
        error('Sensitivity length mismatch: %s', ...
            axisNames{a});
    end

    if any(~isfinite(Sd))
        error('Nonfinite sensitivity: %s', ...
            axisNames{a});
    end

    EX(:,a) = Sd;

end

%% =========================================================
%  9. Precompute normalization constants
% ==========================================================

% Same C/R normalization as existing 03 code.
% N_candidate is used in the R denominator.

s = sum(EX,1);
sAbs = sum(abs(EX),1);

denomC = sAbs - abs(s) + eps;

denomR = ...
    sqrt((s.^2+sAbs.^2)/2) ...
    - abs(s)/sqrt(N_candidate) + eps;

if any(denomC <= 0) || any(denomR <= 0)
    error('Invalid normalization denominators.');
end

%% =========================================================
% 10. GA preparation
% ==========================================================

% Decision variables:
%   x(1) = lambda
%   x(2) = 1-lambda
%   x(3:end) = 40 sensor IDs

nvars = N_select + 2;

lb = [0,0,ones(1,N_select)];

ub = [1,1,N_candidate*ones(1,N_select)];

intcon = 3:nvars;

Aeq = zeros(2,nvars);
Aeq(1,1) = 1;
Aeq(2,2) = 1;

% Build shared data structure for objective function.
data.EX = EX;
data.distance_rank = distance_rank;
data.N_candidate = N_candidate;
data.N_select = N_select;
data.s = s;
data.sAbs = sAbs;
data.denomC = denomC;
data.denomR = denomR;
data.axisWeights = axisWeights;

% Output table columns
columnNames = { ...
    'lambda','wx','wy','wz', ...
    'Cx','Rx','Jx', ...
    'Cy','Ry','Jy', ...
    'Cz','Rz','Jz', ...
    'C3D','R3D','J3D'};

for k = 1:N_select
    columnNames{end+1} = sprintf('sensor%d',k);
end

results = zeros(numel(lambda_patterns), ...
    numel(columnNames));

%% =========================================================
% 11. GA optimization
% ==========================================================

for iw = 1:numel(lambda_patterns)

    tLoop = tic;

    lambda = lambda_patterns(iw);
    w2 = 1-lambda;

    beq = [lambda;w2];

    initialPopulation = zeros( ...
        numIndividuals,nvars);

    for k = 1:numIndividuals

        initialPopulation(k,1:2) = [lambda,w2];

        initialPopulation(k,3:end) = ...
            randperm(N_candidate,N_select);

    end

    % Objective: minimize -J3D
    objective = @(x) objective3D(x,data);

    options = optimoptions('ga', ...
        'Display','iter', ...
        'MaxGenerations',maxGenerations, ...
        'PopulationSize',numIndividuals, ...
        'InitialPopulationMatrix',initialPopulation, ...
        'EliteCount',eliteCount, ...
        'CrossoverFraction',crossoverFraction, ...
        'CrossoverFcn',@customCrossover, ...
        'MutationFcn',@customMutation, ...
        'StallGenLimit',stallGenLimit, ...
        'FunctionTolerance',functionTolerance);

    fprintf('\n========================================\n');
    fprintf('Lambda %d/%d = %.3f\n', ...
        iw,numel(lambda_patterns),lambda);
    fprintf('========================================\n');

    [bestX,~,exitflag] = ga( ...
        objective,nvars, ...
        [],[],Aeq,beq, ...
        lb,ub,[],intcon,options);

    % Recalculate all metrics for the best placement.
    [C,R,J,J3D] = evaluate3D(bestX,data);

    C3D = sum(axisWeights.*C);
    R3D = sum(axisWeights.*R);

    results(iw,:) = [ ...
        lambda,wx,wy,wz, ...
        C(1),R(1),J(1), ...
        C(2),R(2),J(2), ...
        C(3),R(3),J(3), ...
        C3D,R3D,J3D, ...
        bestX(3:end)];

    fprintf('J3D = %.6f\n',J3D);
    fprintf('Jx = %.6f, Jy = %.6f, Jz = %.6f\n',J);
    fprintf('GA exitflag = %d\n',exitflag);
    fprintf('Elapsed time: %.2f sec\n',toc(tLoop));

end

%% =========================================================
% 12. Save results
% ==========================================================

resultTable = array2table( ...
    results,'VariableNames',columnNames);

if saveStatistics

    % A race with another MATLAB process is not expected,
    % but do not silently overwrite an existing file.
    if isfile(outputFile)
        error('Output already exists: %s',outputFile);
    end

    writetable(resultTable,outputFile);

    fprintf('\n========================================\n');
    fprintf('GA optimization completed.\n');
    fprintf('Saved: %s\n',outputFile);
    fprintf('========================================\n');

end

%% =========================================================
% Local functions
% ==========================================================

function fitness = objective3D(x,data)

    sensors = round(x(3:end));

    if numel(unique(sensors)) ~= data.N_select
        fitness = 10000;
        return;
    end

    if any(sensors < 1) || ...
       any(sensors > data.N_candidate)

        fitness = 10000;
        return;

    end

    [~,~,~,J3D] = evaluate3D(x,data);

    fitness = -J3D;

end

function [C,R,J,J3D] = evaluate3D(x,data)

    lambda = x(1);
    w2 = x(2);

    sensors = round(x(3:end));

    % Each thermal node is assigned to its nearest
    % selected sensor according to distance_rank.
    %
    % This preserves the existing 03 allocation rule.

    sensorFlag = zeros(1,data.N_candidate);
    sensorFlag(sensors) = 1:data.N_select;

    sensitivity = zeros(data.N_select,3);

    for inode = 1:size(data.EX,1)

        for j = 1:data.N_candidate

            selectedIndex = ...
                sensorFlag(data.distance_rank(inode,j));

            if selectedIndex ~= 0

                sensitivity(selectedIndex,:) = ...
                    sensitivity(selectedIndex,:) ...
                    + data.EX(inode,:);

                break;

            end

        end

    end

    % Gamma and sigma for x/y/z
    gamma = sqrt(sum(sensitivity.^2,1));
    sigma = sum(abs(sensitivity),1);

    % Completeness
    C = (sigma-abs(data.s))./data.denomC;

    % Robustness
    numeratorR = ...
        sqrt((data.s.^2+data.sAbs.^2)/2) ...
        - gamma;

    R = numeratorR./data.denomR;

    % Axis-specific objectives
    J = lambda*C + w2*R;

    % Integrated three-axis objective
    J3D = sum(data.axisWeights.*J);

end

function mutant = customMutation( ...
    parents,options,nvars,fitnessFcn,state,l,thisPopulation)

    mutant = thisPopulation(parents,:);

    N_candidate = 398;

    for i = 1:size(mutant,1)

        currentSensors = round(mutant(i,3:end));

        available = setdiff( ...
            1:N_candidate,currentSensors);

        if ~isempty(available)

            randIdx = randi(numel(currentSensors));

            mutant(i,randIdx+2) = ...
                available(randi(numel(available)));

        end

    end

end

function children = customCrossover( ...
    parents,options,nvars,fitnessFcn,state,population)

    numParents = numel(parents);
    numChildren = floor(numParents/2);

    children = zeros(numChildren,nvars);

    fitnessValues = zeros(1,numParents);

    for i = 1:numParents

        fitnessValues(i) = fitnessFcn( ...
            population(parents(i),:));

    end

    fitnessShift = ...
        fitnessValues-min(fitnessValues)+eps;

    invFit = 1./fitnessShift;
    probability = invFit/sum(invFit);
    cumulativeProb = cumsum(probability);

    startPoint = rand(1)/numParents;

    selectedParents = zeros(1,numParents);

    for i = 1:numParents

        selectPoint = ...
            startPoint+(i-1)/numParents;

        selectedParents(i) = find( ...
            cumulativeProb>=selectPoint,1,'first');

    end

    N_candidate = 398;

    for i = 1:numChildren

        idx1 = selectedParents(2*i-1);
        idx2 = selectedParents(2*i);

        parent1 = population(parents(idx1),:);
        parent2 = population(parents(idx2),:);

        child = parent1;

        crossoverMask = randi([0,1],1,nvars-2);

        child(3:end) = ...
            parent1(3:end).*crossoverMask + ...
            parent2(3:end).*(1-crossoverMask);

        child(3:end) = ...
            fixDuplicates(child(3:end),N_candidate);

        children(i,:) = child;

    end

end

function fixedSensors = fixDuplicates(sensors,N_candidate)

    uniqueSensors = unique(sensors,'stable');

    counts = histcounts( ...
        sensors,0.5:1:(N_candidate+0.5));

    duplicateNumbers = find(counts>1);

    available = setdiff( ...
        1:N_candidate,uniqueSensors);

    fixedSensors = sensors;

    for i = 1:numel(duplicateNumbers)

        num = duplicateNumbers(i);
        dupIdx = find(fixedSensors==num);

        if numel(dupIdx)>1

            for j = 2:numel(dupIdx)

                if isempty(available)
                    break;
                end

                randIdx = randi(numel(available));

                fixedSensors(dupIdx(j)) = ...
                    available(randIdx);

                available(randIdx) = [];

            end

        end

    end

end

function Sd_rel = pickSdRel(ModelInfo,axis_label)

    if isfield(ModelInfo,'Sd_rel_row') && ...
       isstruct(ModelInfo.Sd_rel_row) && ...
       isfield(ModelInfo.Sd_rel_row,axis_label)

        Sd_rel = ModelInfo.Sd_rel_row.(axis_label);

    elseif isfield(ModelInfo,'Sd_TCP_row') && ...
           isstruct(ModelInfo.Sd_TCP_row) && ...
           isfield(ModelInfo.Sd_TCP_row,axis_label) && ...
           isfield(ModelInfo,'Sd_Table_row') && ...
           isstruct(ModelInfo.Sd_Table_row) && ...
           isfield(ModelInfo.Sd_Table_row,axis_label)

        Sd_rel = ...
            ModelInfo.Sd_TCP_row.(axis_label) ...
            - ModelInfo.Sd_Table_row.(axis_label);

        warning( ...
            'Using Sd_TCP - Sd_Table for axis %s.', ...
            axis_label);

    else

        error('Sensitivity not found for axis %s.', ...
            axis_label);

    end

end
