%% GA_weighted_objective.m
%
% GAによる温度センサ配置探索
%
% 目的関数:
%   J = w1*C + w2*R
%   w1 + w2 = 1
%
% 対象:
%   X/Y/Z方向 TCP-Table 相対変位
%
% 入力:
%   ../00_Core_Data/ModelInfo.mat
%   ../00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%   ../00_FEM_Export/ttt_mm.csv
%
% 出力:
%   Results/weighted_objective/GA_x_センサ数40.csv
%   Results/weighted_objective/GA_y_センサ数40.csv
%   Results/weighted_objective/GA_z_センサ数40.csv
%
% CSV列:
%   w1, C, w2, R, J, sensor1, ..., sensor40
%
% GAの計算仕様は元コードを維持

clear;
clc;
clear functions;

%% =========================================================
%  0. ユーザー設定
% ==========================================================

% 最適化対象の変位方向
% 'x', 'y', 'z' のいずれか
selected_axis = 'z';

selected_axis = lower(char(selected_axis));

if ~ismember(selected_axis, {'x','y','z'})
    error('selected_axis は x, y, z のいずれかです。');
end

% 固定乱数シード
rng(42,'twister');

fprintf('\n========================================\n');
fprintf('Selected axis: %s\n', upper(selected_axis));
fprintf('========================================\n');

%% =========================================================
%  1. ディレクトリ設定
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

coreDataDir = fullfile(projectDir, '00_Core_Data');

modelFile = fullfile( ...
    coreDataDir, 'ModelInfo.mat');

distanceFile = fullfile( ...
    coreDataDir, 'distance_rank_3d_from_ModelInfo.csv');

sensorFile = fullfile( ...
    projectDir, '00_FEM_Export', 'ttt_mm.csv');

outputDir = fullfile( ...
    scriptDir, 'Results', 'weighted_objective');

% 保存設定
saveStatistics = true;

if saveStatistics && ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

%% =========================================================
%  2. 入力ファイル確認
% ==========================================================

if ~isfile(modelFile)
    error('ModelInfo.mat が見つかりません: %s', modelFile);
end

if ~isfile(distanceFile)
    error('距離順位CSVファイルが見つかりません: %s', distanceFile);
end

if ~isfile(sensorFile)
    error('ttt_mm.csv が見つかりません: %s', sensorFile);
end

%% =========================================================
%  3. センサ候補点データの読み込み
% ==========================================================

% 重心計算は行わない。
% ttt_mm.csv を既存の候補点座標として使用する。

Tloc = readtable( ...
    sensorFile, 'VariableNamingRule', 'preserve');

% GAでは候補点番号1～398を使用する。
% 座標はこのGAの評価関数では直接使用しないため、
% CSVの列構成を変更せず読み込む。

fprintf('\n========================================\n');
fprintf('GA Sensor Placement\n');
fprintf('========================================\n');
fprintf('Selected axis: %s\n', upper(selected_axis));
fprintf('Random seed: 42 (twister)\n');
fprintf('Sensor coordinate file loaded.\n');
fprintf('Rows: %d\n', height(Tloc));

%% =========================================================
%  4. 距離順位データの読み込み
% ==========================================================

% CSV形式の距離順位行列を読み込む。
% 行: 温度節点（30797）
% 列: 距離順位（398）
% 値: センサ候補点番号（1～398）

distance_rank = readmatrix(distanceFile);

expectedRows = 30797;
expectedCols = 398;

if size(distance_rank,1) ~= expectedRows || ...
        size(distance_rank,2) ~= expectedCols

    error(['距離順位行列のサイズが一致しません。', ...
           ' 期待: %d x %d, 実際: %d x %d'], ...
           expectedRows,expectedCols, ...
           size(distance_rank,1), ...
           size(distance_rank,2));

end

fprintf('Distance rank loaded: %d x %d\n', ...
    size(distance_rank,1),size(distance_rank,2));

% 距離順位行列の基本チェック
if any(~isfinite(distance_rank(:))) || ...
        any(distance_rank(:) ~= round(distance_rank(:))) || ...
        any(distance_rank(:) < 1) || ...
        any(distance_rank(:) > 398)

    error('distance_rank に不正なセンサ番号があります。');

end

%% =========================================================
%  5. ModelInfoの確認
% ==========================================================

S = load(modelFile, 'ModelInfo');

if ~isfield(S, 'ModelInfo')
    error('ModelInfo.mat に ModelInfo がありません。');
end

ModelInfo = S.ModelInfo;

% 選択した方向の温度影響度を取得
Sd_rel = pickSdRel(ModelInfo, selected_axis);

if size(distance_rank,1) ~= numel(Sd_rel)

    error(['距離順位の行数とSdの節点数が一致しません。', ...
           ' distance_rank=%d, Sd=%d'], ...
           size(distance_rank,1),numel(Sd_rel));

end

fprintf('%s-axis sensitivity loaded.\n', ...
    upper(selected_axis));

%% =========================================================
%  6. GA設定（元コード維持）
% ==========================================================

sensor_numbers = [10 20 40 80 120 160 200 300];

% w1を21パターン
w1_patterns = linspace(0,1,21);

% センサ候補点総数
N_sensor = 398;

% 目的関数
% 選択した方向の温度影響度を渡す
func = @(x) calc_sensitivity_norm( ...
    x,ModelInfo,distance_rank,selected_axis);

for i = sensor_numbers

    n = i+2;

    nMin = ones(1,n)*1;
    nMin(1:2) = [0 0];

    nMax = ones(1,n)*N_sensor;
    nMax(1:2) = [1 1];

    intcon = 3:n;

    Aeq = zeros(2,n);
    Aeq(:,1:2) = [1 0;0 1];

    datas = [];

    numIndividuals = 120;

    fprintf('\n==== %s-axis / センサ数 %d : w1 %d パターン開始 ====\n', ...
        upper(selected_axis),i,numel(w1_patterns));

    for iw = 1:numel(w1_patterns)

        t_loop = tic;

        % 重みパラメータ
        w1 = w1_patterns(iw);
        w2 = 1-w1;

        beq = [w1 w2];

        % 重複しない初期個体を生成
        initialPopulation = zeros(numIndividuals,n);

        for k = 1:numIndividuals

            initialPopulation(k,1:2) = beq;

            initialPopulation(k,3:end) = ...
                randperm(N_sensor,n-2);

        end

        options = optimoptions('ga', ...
            'Display','iter', ...
            'MaxGenerations',100, ...
            'PopulationSize',numIndividuals, ...
            'InitialPopulationMatrix',initialPopulation, ...
            'EliteCount',6, ...
            'CrossoverFraction',0.7, ...
            'CrossoverFcn',@customCrossover, ...
            'MutationFcn',@customMutation, ...
            'StallGenLimit',25, ...
            'FunctionTolerance',1e-5);

        % GA実行（Jを最大化するため-Jを最小化）
        result = ga( ...
            func,n,[],[],Aeq,beq, ...
            nMin,nMax,[],intcon,options);

        % 結果保存用データ
        % 目的関数と同じ方向でC,R,Jを評価
        datas = vertcat( ...
            datas, ...
            calc_sent_3d_norm( ...
                result,ModelInfo,distance_rank, ...
                selected_axis)); %#ok<AGROW>

        t_elapsed = toc(t_loop);

        fprintf(['%s-axis | w1 loop %2d / %2d ', ...
                 '(w1 = %.3f) : %.2f sec (%.2f min)\n'], ...
            upper(selected_axis), ...
            iw,numel(w1_patterns), ...
            w1,t_elapsed,t_elapsed/60);

    end

    %% =====================================================
    %  7. 結果保存
    % ======================================================

    % 軸方向をファイル名に含める
    outname = sprintf( ...
        'GA_%s_センサ数%d.csv',selected_axis,i);

    if saveStatistics

        outputFile = fullfile(outputDir,outname);

        writematrix(datas,outputFile);

        fprintf('\n==== 出力完了：%s ====\n',outputFile);

    end

end

%% =========================================================
%  以下、関数群
% ==========================================================

function y = calc_sensitivity_norm( ...
    x,ModelInfo,distance_rank,selected_axis)

    w1_w2 = x(1:2);
    sensor_num = x(3:end);

    % 重複チェック
    if numel(unique(sensor_num)) < numel(sensor_num)
        y = 10000;
        return;
    end

    % 指定方向の温度影響度
    Sd_rel = pickSdRel(ModelInfo,selected_axis);
    EX = Sd_rel(:);

    N_sensor = size(distance_rank,2);

    s_a = sum(EX);
    s_a_abs = sum(abs(EX));

    % 生の指標
    [gamma,sigma] = compute_gamma_sigma( ...
        sensor_num,EX,distance_rank,N_sensor);

    denomC = (s_a_abs - abs(s_a)) + eps;

    % Γmin = |S_sum|/√N（N：選んだセンサの数．安藤 式(2.22)）
    N_select = numel(sensor_num);

    denomR = ...
        (sqrt((s_a^2 + s_a_abs^2)/2) ...
        - abs(s_a)/sqrt(N_select)) + eps;

    C_a = (sigma - abs(s_a))/denomC;

    R_a = ...
        (sqrt((s_a^2+s_a_abs^2)/2)-gamma)/denomR;

    J_a = w1_w2(1)*C_a + w1_w2(2)*R_a;

    y = -J_a;

end

function y = calc_sent_3d_norm( ...
    x,ModelInfo,distance_rank,selected_axis)

    w1_w2 = x(1:2);
    sensor_num = x(3:end);

    if numel(unique(sensor_num)) < numel(sensor_num)
        y = 10000;
        return;
    end

    % 目的関数と同じ方向を使用
    Sd_rel = pickSdRel(ModelInfo,selected_axis);
    EX = Sd_rel(:);

    N_sensor = size(distance_rank,2);

    s_a = sum(EX);
    s_a_abs = sum(abs(EX));

    % 生の指標
    [gamma,sigma] = compute_gamma_sigma( ...
        sensor_num,EX,distance_rank,N_sensor);

    denomC = (s_a_abs - abs(s_a)) + eps;

    % Γmin = |S_sum|/√N（N：選んだセンサの数．安藤 式(2.22)）
    N_select = numel(sensor_num);

    denomR = ...
        (sqrt((s_a^2 + s_a_abs^2)/2) ...
        - abs(s_a)/sqrt(N_select)) + eps;

    C_a = (sigma - abs(s_a))/denomC;

    R_a = ...
        (sqrt((s_a^2+s_a_abs^2)/2)-gamma)/denomR;

    J_a = w1_w2(1)*C_a + w1_w2(2)*R_a;

    y = [ ...
        w1_w2(1),C_a, ...
        w1_w2(2),R_a, ...
        J_a,sensor_num];

end

function [gamma,sigma] = compute_gamma_sigma( ...
    sensor_num,EX,distance_rank,N_sensor)

    sensitivity = zeros(1,numel(sensor_num));

    sensor_flag = zeros(1,N_sensor);

    for k = 1:numel(sensor_num)
        sensor_flag(sensor_num(k)) = k;
    end

    % 元の二重forループを維持
    for inode = 1:numel(EX)

        for j = 1:N_sensor

            a = sensor_flag(distance_rank(inode,j));

            if a ~= 0

                sensitivity(a) = ...
                    sensitivity(a) + EX(inode);

                break;

            end

        end

    end

    gamma = sqrt(sum(sensitivity.^2));
    sigma = sum(abs(sensitivity));

end

function q = my_quantile(v,p)

    v = sort(v(:));
    n = numel(v);

    if n == 0
        q = NaN;
        return;
    end

    idx = 1+(n-1)*p;

    lo = floor(idx);
    hi = ceil(idx);

    if lo == hi
        q = v(lo);
    else
        q = v(lo)+(idx-lo)*(v(hi)-v(lo));
    end

end

function mutant = customMutation( ...
    parents,options,nvars,fitnessFcn,state,l,thisPopulation)

    mutant = thisPopulation(parents,:);

    N_sensor = 398;

    for i = 1:size(mutant,1)

        current_sensors = mutant(i,3:end);

        available = setdiff(1:N_sensor,current_sensors);

        if ~isempty(available)

            randIdx = randi(length(current_sensors));

            mutant(i,randIdx+2) = ...
                available(randi(length(available)));

        end

    end

end

function children = customCrossover( ...
    parents,options,nvars,problem,scores,population)

    % 整数制約（intcon）付きの ga では、交叉関数の引数は
    % (parents, options, nvars, problem, scores, population) になる。
    % 4 番目は目的関数ではなく problem 構造体なので呼び出せない。
    % 親の評価値は、ga が計算済みの scores から取り出す。

    numParents = length(parents);

    numChildren = floor(numParents/2);

    children = zeros(numChildren,nvars);

    fitnessValues = scores(parents);
    fitnessValues = fitnessValues(:).';

    % 順位に比例した確率で親を選ぶ（scores は -J なので小さいほど良い）
    % 最良の個体の重み = numParents，最悪の個体の重み = 1
    % （旧：1/(f-min+eps) では最良の個体の重みが 1/eps となり，
    %   確率がほぼ 1 に集中して交叉が機能しなかった）
    [~,order] = sort(fitnessValues,'ascend');
    rankWeight = zeros(1,numParents);
    rankWeight(order) = numParents:-1:1;

    probability = rankWeight/sum(rankWeight);

    cumulativeProb = cumsum(probability);

    startPoint = rand(1)/numParents;

    selectedParents = zeros(1,numParents);

    for i = 1:numParents

        selectPoint = ...
            startPoint+(i-1)/numParents;

        selectedParents(i) = find( ...
            cumulativeProb>=selectPoint, ...
            1,'first');

    end

    N_sensor = 398;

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
            fixDuplicates(child(3:end),N_sensor);

        children(i,:) = child;

    end

end

function fixedSensors = fixDuplicates(sensors,N_sensor)

    uniqueSensors = unique(sensors,'stable');

    counts = histcounts( ...
        sensors,0.5:1:(N_sensor+0.5));

    duplicateNumbers = find(counts>1);

    available = setdiff(1:N_sensor,uniqueSensors);

    fixedSensors = sensors;

    for i = 1:length(duplicateNumbers)

        num = duplicateNumbers(i);

        dupIdx = find(fixedSensors==num);

        if length(dupIdx)>1

            for j = 2:length(dupIdx)

                if isempty(available)
                    break;
                end

                randIdx = randi(length(available));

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

        warning(['Sd_rel_row が無いので ', ...
                 'Sd_TCP - Sd_Table を使用（axis=%s）。'], ...
                 axis_label);

    else

        error('ModelInfo に axis=%s の感度がありません。', ...
            axis_label);

    end

end

function [state,options,optchanged] = ...
    ga_progressbar(options,state,flag)

    persistent h totalGens

    optchanged = false;

    switch flag

        case 'init'

            totalGens = options.MaxGenerations;

            h = waitbar( ...
                0,'GA running...', ...
                'Name','GA Progress', ...
                'CreateCancelBtn', ...
                'setappdata(gcbf,''canceling'',1)');

            setappdata(h,'canceling',0);

        case 'iter'

            if getappdata(h,'canceling')

                state.StopFlag = 'User canceled';

            else

                waitbar( ...
                    state.Generation/totalGens,h, ...
                    sprintf('Generation %d / %d', ...
                    state.Generation,totalGens));

            end

        case 'done'

            if ishandle(h)

                waitbar(1,h,'Finished!');

                pause(0.2);

                delete(h);

            end

    end

end