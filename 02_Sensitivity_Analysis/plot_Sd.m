%% plot_Sd_distribution.m
% ModelInfo_all を使用した温度感度 Sd の 3 次元分布表示
%
% カーソルを当てると以下を表示：
%   Node ID   : FEM 節点 ID
%   Row Index : XYZ_TE 内の行番号
%   X, Y, Z   : 節点座標
%   Sd        : 温度感度
%   Size      : マーカーサイズ
%
% センサ配置情報は使用しない
% ファイル出力なし

clear; clc; close all;

%% =========================================================
% 1. 設定
% ==========================================================

% 表示するセンサ：'x_lower', 'x_higher', 'y_lower', 'y_higher', 'z'
selected_sensor = 'x_lower';

baseSize = 6;
smallSize = baseSize / 3;
weakThr = 0.015;          % [µm/K] これ以下の節点は小さく表示

%% =========================================================
% 2. ディレクトリ設定
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));

coreDir = fullfile(scriptDir, '..', '00_Core_Data');

modelFile = fullfile(coreDir, 'ModelInfo_all.mat');

if ~isfile(modelFile)
    error('ModelInfo_all.mat が見つかりません: %s（先に prepare_ModelInfo.m を実行）', modelFile);
end

%% =========================================================
% 3. ModelInfo 読み込み
% ==========================================================

S = load(modelFile, 'ModelInfo');
ModelInfo = S.ModelInfo;

% 温度節点の座標
XYZ = ModelInfo.XYZ_TE;

% 指定センサの温度感度
selected_sensor = lower(selected_sensor);
validNames = fieldnames(ModelInfo.Sd_rel_row);

if ~ismember(selected_sensor, validNames)
    error('selected_sensor は次のどれかにしてください: %s', strjoin(validNames', ', '));
end

Sd = ModelInfo.Sd_rel_row.(selected_sensor);
Sd = Sd(:);

% 単位
if isfield(ModelInfo, 'Sd_unit') && isfield(ModelInfo.Sd_unit, selected_sensor)
    unitStr = strrep(char(ModelInfo.Sd_unit.(selected_sensor)), 'um', 'µm');
else
    unitStr = 'µm/K';
end

% データ数の確認
Nnode = size(XYZ, 1);

if size(XYZ, 2) ~= 3
    error('XYZ_TE は N×3 の座標データである必要があります。');
end

if numel(Sd) ~= Nnode
    error('Sd と XYZ_TE のデータ数が一致しません。');
end

%% =========================================================
% 4. FEM 節点 ID
% ==========================================================

% ModelInfo.TE_nodes には FEM の節点 ID が格納されている
NodeID = ModelInfo.TE_nodes(:);

if numel(NodeID) ~= Nnode
    error('TE_nodes と XYZ_TE のデータ数が一致しません。');
end

% XYZ_TE の行番号
RowIndex = (1:Nnode).';

%% =========================================================
% 5. プロットサイズ
% ==========================================================

Sz = baseSize * ones(Nnode, 1);

% 感度が小さい節点は小さく表示
Sz(abs(Sd) <= weakThr) = smallSize;

%% =========================================================
% 6. 温度感度分布の表示
% ==========================================================

nameDisp = strrep(selected_sensor, '_', '\_');

fig = figure( ...
    'Name', ['Thermal Sensitivity Distribution: ' selected_sensor], ...
    'Color', 'w', ...
    'Position', [100 100 1100 800]);

h = scatter3( ...
    XYZ(:,1), ...
    XYZ(:,2), ...
    XYZ(:,3), ...
    Sz, Sd, 'filled');

colormap(jet);

cb = colorbar;
cb.Label.String = ['Thermal sensitivity Sd [' unitStr ']'];

axis equal;
axis vis3d;
grid on;

xlabel('X [mm]');
ylabel('Y [mm]');
zlabel('Z [mm]');

title(sprintf('%s Thermal Sensitivity Distribution', nameDisp));

view(3);

%% =========================================================
% 7. Data Tip に Node ID を追加
% ==========================================================

% DataTipTemplate は MATLAB R2019b 以降で使用可能

h.DataTipTemplate.DataTipRows = [ ...
    dataTipTextRow('Node ID', NodeID), ...
    dataTipTextRow('Row Index', RowIndex), ...
    dataTipTextRow('X', XYZ(:,1)), ...
    dataTipTextRow('Y', XYZ(:,2)), ...
    dataTipTextRow('Z', XYZ(:,3)), ...
    dataTipTextRow('Sd', Sd), ...
    dataTipTextRow('Size', Sz) ...
];

% Data Tip モードを有効化
datacursormode(fig, 'on');

%% =========================================================
% 8. 確認情報
% ==========================================================

fprintf('\n===== Sd Distribution =====\n');
fprintf('Sensor     : %s\n', selected_sensor);
fprintf('Source     : ModelInfo_all.mat\n');
fprintf('Node count : %d\n', Nnode);
fprintf('Node ID min: %d\n', min(NodeID));
fprintf('Node ID max: %d\n', max(NodeID));
fprintf('Sd min     : %.6e %s\n', min(Sd), unitStr);
fprintf('Sd max     : %.6e %s\n', max(Sd), unitStr);
fprintf('Sd sum     : %.6e %s\n', sum(Sd), unitStr);
fprintf('===========================\n');