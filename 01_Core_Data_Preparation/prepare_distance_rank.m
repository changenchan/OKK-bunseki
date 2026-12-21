
%% prepare_distance_rank.m
% ModelInfo.XYZ_TE と ttt_mm.csv（センサ座標、単位 mm）から
% 各温度節点に対するセンサの距離順位を計算する。
%
% Input:
%   00_Core_Data/ModelInfo.mat
%   00_FEM_Export/ttt_mm.csv（ttt_m.csv を mm に換算したもの。SensorID, X, Y, Z [mm]）
%
% Output:
%   00_Core_Data/distance_rank_3d_from_ModelInfo.csv
%
% distance_rank_3d(i,j):
%   i番目の温度節点から見て、
%   j番目に近いセンサの実ID
%
% ModelInfo.XYZ_TE の行順を維持する。
% センサ代表座標は計算せず、作成済みCSVを使用する。
% XYZ_TE（gcoord.csv 由来）とセンサ座標はどちらも mm。単位が合わなければ止める。

clear; clc;

%% ===== settings =====

% スクリプトの保存場所
scriptDir = fileparts(mfilename('fullpath'));

% プロジェクトルート
projectDir = fileparts(scriptDir);

% 共通データフォルダ
coreDir = fullfile(projectDir, '00_Core_Data');
femDir  = fullfile(projectDir, '00_FEM_Export');

% 入力ファイル
modelFile = fullfile(coreDir, 'ModelInfo.mat');
sensorFile = fullfile(femDir, 'ttt_mm.csv');

% 出力ファイル
outputFile = fullfile(coreDir, ...
    'distance_rank_3d_from_ModelInfo.csv');

%% ===== check input files =====

if ~isfile(modelFile)
    error('ModelInfo.mat が見つかりません: %s', modelFile);
end

if ~isfile(sensorFile)
    error('ttt_mm.csv が見つかりません: %s', sensorFile);
end

%% ===== load ModelInfo =====

S = load(modelFile, 'ModelInfo');

if ~isfield(S, 'ModelInfo')
    error('ModelInfo.mat に ModelInfo がありません。');
end

ModelInfo = S.ModelInfo;

if ~isfield(ModelInfo, 'XYZ_TE')
    error('ModelInfo.XYZ_TE がありません。');
end

XYZ_node = ModelInfo.XYZ_TE;

if ~isnumeric(XYZ_node) || ...
        size(XYZ_node,2) ~= 3 || ...
        isempty(XYZ_node)
    error('ModelInfo.XYZ_TE は Nnode x 3 の数値行列である必要があります。');
end

if any(~isfinite(XYZ_node(:)))
    error('ModelInfo.XYZ_TE に NaN または Inf があります。');
end

Nnode = size(XYZ_node, 1);

fprintf('========================================\n');
fprintf('Distance rank preparation\n');
fprintf('========================================\n');

fprintf('Nnode from ModelInfo.XYZ_TE = %d\n', Nnode);

%% ===== check thermal node consistency =====

if isfield(ModelInfo, 'TE_nodes')

    TE_nodes = ModelInfo.TE_nodes(:);

    if numel(TE_nodes) ~= Nnode
        error(['TE_nodes と XYZ_TE の行数が一致しません。' ...
               ' TE_nodes=%d, XYZ_TE=%d'], ...
               numel(TE_nodes), Nnode);
    end

    if numel(unique(TE_nodes)) ~= Nnode
        error('ModelInfo.TE_nodes に重複があります。');
    end

    fprintf('TE_nodes count = %d\n', numel(TE_nodes));

end

%% ===== load sensor coordinates =====

Tloc = readtable(sensorFile, ...
    'VariableNamingRule', 'preserve');

requiredCols = {'SensorID', 'X', 'Y', 'Z'};

for k = 1:numel(requiredCols)

    if ~ismember(requiredCols{k}, ...
            Tloc.Properties.VariableNames)

        error('必要な列がありません: %s', ...
            requiredCols{k});

    end

end

SensorID = Tloc{:,'SensorID'};
XYZ_sensor = Tloc{:,{'X','Y','Z'}};

SensorID = SensorID(:);

%% ===== validate sensor coordinates =====

if ~isnumeric(SensorID) || ~isnumeric(XYZ_sensor)
    error('センサIDとXYZ座標は数値である必要があります。');
end

if size(XYZ_sensor,2) ~= 3
    error('センサ座標は Nsensor x 3 である必要があります。');
end

if any(~isfinite(SensorID))
    error('センサIDに NaN または Inf があります。');
end

if any(SensorID < 1) || ...
        any(SensorID ~= round(SensorID))
    error('センサIDは1以上の整数である必要があります。');
end

if any(~isfinite(XYZ_sensor(:)))
    error('センサ座標に NaN または Inf があります。');
end

if numel(unique(SensorID)) ~= numel(SensorID)
    error('ttt_mm.csv に重複したセンサIDがあります。');
end

% 単位チェック：センサ座標と温度節点座標の大きさがそろっているか
scaleSensor = max(max(XYZ_sensor) - min(XYZ_sensor));
scaleNode   = max(max(XYZ_node)   - min(XYZ_node));
ratio = scaleNode / scaleSensor;
fprintf('座標の広がり：温度節点 %.4g, センサ %.4g（比 %.3g）\n', scaleNode, scaleSensor, ratio);
if ratio > 20 || ratio < 0.05
    error(['センサ座標と温度節点座標の単位が合っていない可能性があります（比 %.3g）。' ...
           ' ttt_mm.csv（mm）を使っているか確認してください。'], ratio);
end

% センサIDを昇順に整理
% 元コードの unique(ID_all) と同じ順序にする
[SensorID, sortIdx] = sort(SensorID);
XYZ_sensor = XYZ_sensor(sortIdx,:);

Ns = numel(SensorID);

fprintf('Number of sensors = %d\n', Ns);

if ~isequal(SensorID, (1:Ns)')
    warning(['センサIDが1:Nsと一致していません。' ...
             ' 出力には実際のセンサIDを使用します。']);
end

%% ===== compute distance rank =====

fprintf('\nComputing distance rank...\n');

tic;

% 行: 温度節点
% 列: 近い順のセンサID
distance_rank_3d = zeros(Nnode, Ns);

for i = 1:Nnode

    % i番目の温度節点座標
    node_position = XYZ_node(i,:);

    % 各センサまでの3次元ユークリッド距離
    distances = sqrt(sum( ...
        (XYZ_sensor - node_position).^2, 2));

    % 距離が近い順に並べる
    % 同距離の場合はセンサIDの昇順
    [~, sorted_indices] = sortrows( ...
        [distances, SensorID], [1 2]);

    % 実際のセンサIDを保存
    distance_rank_3d(i,:) = SensorID(sorted_indices).';

end

elapsedTime = toc;

fprintf('Distance rank calculation completed.\n');
fprintf('Elapsed time: %.2f s\n', elapsedTime);

%% ===== validate output =====

if ~isequal(size(distance_rank_3d), [Nnode, Ns])
    error('distance_rank の行列サイズが不正です。');
end

if any(~isfinite(distance_rank_3d(:)))
    error('distance_rank に NaN または Inf があります。');
end

% 各行に全センサIDが1回ずつ存在することを確認
expectedIDs = SensorID(:).';

for i = 1:Nnode

    if ~isequal(sort(distance_rank_3d(i,:)), expectedIDs)
        error('温度節点 %d のセンサ順位に異常があります。', i);
    end

end

fprintf('Validation passed.\n');

%% ===== save =====

writematrix(distance_rank_3d, outputFile);

fprintf('\n========================================\n');
fprintf('Saved successfully.\n');
fprintf('========================================\n');

fprintf('Output file:\n%s\n', outputFile);

fprintf('Output size: %d x %d\n', ...
    size(distance_rank_3d,1), ...
    size(distance_rank_3d,2));

fprintf('First node nearest sensor ID: %d\n', ...
    distance_rank_3d(1,1));

fprintf('Last node nearest sensor ID: %d\n', ...
    distance_rank_3d(end,1));

fprintf('========================================\n');
