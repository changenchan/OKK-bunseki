%% prepare_ModelInfo.m
% X/Y/Z 方向の相対温度感度から ModelInfo を作成する（lower / higher / all の 3 種類）
%
%   ModelInfo_lower.mat  ： Sd_rel_row.x = Sd_X_lower,  .y = Sd_Y_lower,  .z = Sd_Z
%   ModelInfo_higher.mat ： Sd_rel_row.x = Sd_X_higher, .y = Sd_Y_higher, .z = Sd_Z
%   ModelInfo_all.mat    ： Sd_rel_row.x_lower, .x_higher, .y_lower, .y_higher, .z（5 センサ全部）
%   （Z のセンサは先端の 1 か所だけなので、どれも同じ Sd_Z を使う）
%
% 入力:
%   ../00_FEM_Export/gcoord.csv
%   ../00_Core_Data/DO.mat, Node.mat
%   ../00_Core_Data/ に，次のどちらか一方の形式の Sd ファイル（混在は不可）
%     従来形式：Sd_X_lower.mat, Sd_X_higher.mat, Sd_Y_lower.mat, Sd_Y_higher.mat, Sd_Z.mat（変数 Sd）
%     split 形式：Sd_split_X_lower.mat, ..., Sd_split_Z.mat（変数 Sd_rel を使う）
%   どちらの形式かはファイル名から自動で判定する．Sd_rel は従来形式の Sd と同じもの
%
% 出力:
%   ../00_Core_Data/ModelInfo_lower.mat
%   ../00_Core_Data/ModelInfo_higher.mat
%   ../00_Core_Data/ModelInfo_all.mat
%   ../00_Core_Data/ModelInfo.mat（defaultLevel で選んだ方のコピー。ModelInfo.mat を読む既存スクリプト用）
%
% lower / higher の構造は従来版と同じ（level, Sd_unit, Sd_source を追加）
% all は Sd_rel_row のフィールド名が x_lower, x_higher, y_lower, y_higher, z になる

clear; clc;

%% ============================================================
% 0) 設定
% ============================================================

levels = {'lower', 'higher'};

% ModelInfo.mat として保存する方（'lower' / 'higher'）
defaultLevel = 'lower';

%% ============================================================
% 1) 入出力フォルダ
% ============================================================

scriptDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(scriptDir);
femDir    = fullfile(rootDir, '00_FEM_Export');
coreDir   = fullfile(rootDir, '00_Core_Data');

gcoordFile = fullfile(femDir,  'gcoord.csv');
DOFile     = fullfile(coreDir, 'DO.mat');
NodeFile   = fullfile(coreDir, 'Node.mat');

assert(isfolder(coreDir), '00_Core_Data フォルダが見つかりません: %s', coreDir);

% Sd ファイルの形式を判定（'plain'：Sd_X_lower.mat など／'split'：Sd_split_X_lower.mat など）
sdMode = detectSdMode(coreDir);

fprintf('========================================\n');
fprintf('prepare_ModelInfo.m（lower / higher / all）\n');
fprintf('========================================\n');
fprintf('FEM input : %s\n', femDir);
fprintf('Core data : %s\n', coreDir);
fprintf('Sd 形式    : %s\n\n', sdMode);

%% ============================================================
% 2) gcoord: NodeID と座標
% ============================================================

assert(isfile(gcoordFile), 'gcoord.csv が見つかりません: %s', gcoordFile);

txt = fileread(gcoordFile);
if contains(txt, sprintf('\t')), delim = '\t'; else, delim = ','; end
G = readmatrix(gcoordFile, 'FileType', 'text', 'Delimiter', delim, 'NumHeaderLines', 1);
G = G(all(~isnan(G(:,1:min(4,end))), 2), :);
assert(size(G,2) >= 4, 'gcoord.csv は少なくとも4列必要です: NodeNumber, X, Y, Z');

NodeID_all = round(double(G(:,1)));
XYZ_all    = double(G(:,2:4));
fprintf('#gcoord nodes = %d\n', numel(NodeID_all));

%% ============================================================
% 3) DO/Node から TE_nodes を取得（Sd の並び＝Kc の列の並び）
% ============================================================

assert(isfile(DOFile),   'DO.mat が見つかりません: %s', DOFile);
assert(isfile(NodeFile), 'Node.mat が見つかりません: %s', NodeFile);

DO   = load(DOFile, 'DO');     DO   = DO.DO;
Node = load(NodeFile, 'Node'); Node = Node.Node;

DOs = upper(string(DO(:)));
assert(isnumeric(Node) && numel(Node) == numel(DOs), 'Node の形が DO と一致しません');

TE_nodes = round(double(Node(DOs == "TE")));
TE_nodes = TE_nodes(:);
N = numel(TE_nodes);
fprintf('#Temp_Node = %d\n', N);
assert(N > 0, 'TE_nodes が空です');

%% ============================================================
% 4) TE_nodes 順に座標を並び替え
% ============================================================

[tf, loc] = ismember(TE_nodes, NodeID_all);
missing = TE_nodes(~tf);
assert(isempty(missing), 'gcoord.csv に存在しない TE node があります。例: %s', ...
    mat2str(missing(1:min(10,end))'));
XYZ_TE = XYZ_all(loc, :);
fprintf('XYZ_TE size = %d x %d\n', size(XYZ_TE,1), size(XYZ_TE,2));

%% ============================================================
% 5) lower / higher ごとに ModelInfo を作成・保存（all 用にも集めておく）
% ============================================================

fz = sdFileName('Z', sdMode);
[Sd_z_row, unitZ] = loadSdRowFromMat(fullfile(coreDir, fz), N, sdMode);
allSd = struct(); allUnit = struct(); allSrc = struct();

for L = 1:numel(levels)
    lv = levels{L};
    fx = sdFileName(['X_' lv], sdMode);
    fy = sdFileName(['Y_' lv], sdMode);

    [Sd_x_row, unitX] = loadSdRowFromMat(fullfile(coreDir, fx), N, sdMode);
    [Sd_y_row, unitY] = loadSdRowFromMat(fullfile(coreDir, fy), N, sdMode);

    fprintf('\n---------- %s ----------\n', lv);
    fprintf('X: %-16s ||Rel_X|| = %.6g, min = %.6g, max = %.6g, sum = %.6g\n', fx, norm(Sd_x_row), min(Sd_x_row), max(Sd_x_row), sum(Sd_x_row));
    fprintf('Y: %-16s ||Rel_Y|| = %.6g, min = %.6g, max = %.6g, sum = %.6g\n', fy, norm(Sd_y_row), min(Sd_y_row), max(Sd_y_row), sum(Sd_y_row));
    fprintf('Z: %-16s ||Rel_Z|| = %.6g, min = %.6g, max = %.6g, sum = %.6g\n', fz, norm(Sd_z_row), min(Sd_z_row), max(Sd_z_row), sum(Sd_z_row));

    ModelInfo = struct();
    ModelInfo.N          = N;
    ModelInfo.TE_nodes   = TE_nodes;
    ModelInfo.NodeID_all = NodeID_all;
    ModelInfo.XYZ_TE     = XYZ_TE;

    % TCP 感度（今回は空）
    ModelInfo.Sd_TCP_row = struct('x', [], 'y', [], 'z', []);
    % Table 感度（今回は空）
    ModelInfo.Sd_Table_row = struct('x', [], 'y', [], 'z', []);

    % 相対感度 X/Y/Z
    ModelInfo.Sd_rel_row = struct();
    ModelInfo.Sd_rel_row.x = Sd_x_row;
    ModelInfo.Sd_rel_row.y = Sd_y_row;
    ModelInfo.Sd_rel_row.z = Sd_z_row;

    % 追加情報
    ModelInfo.level     = lv;
    ModelInfo.Sd_unit   = struct('x', unitX, 'y', unitY, 'z', unitZ);
    ModelInfo.Sd_source = struct('x', fx, 'y', fy, 'z', fz);

    outFile = fullfile(coreDir, ['ModelInfo_' lv '.mat']);
    save(outFile, 'ModelInfo', '-v7.3');
    fprintf('Saved -> %s\n', outFile);

    if strcmp(lv, defaultLevel)
        save(fullfile(coreDir, 'ModelInfo.mat'), 'ModelInfo', '-v7.3');
        fprintf('Saved -> %s（%s と同じ）\n', fullfile(coreDir, 'ModelInfo.mat'), lv);
    end

    allSd.(['x_' lv]) = Sd_x_row;  allUnit.(['x_' lv]) = unitX;  allSrc.(['x_' lv]) = fx;
    allSd.(['y_' lv]) = Sd_y_row;  allUnit.(['y_' lv]) = unitY;  allSrc.(['y_' lv]) = fy;
end

%% ============================================================
% 6) all（5 センサ全部）
% ============================================================

ModelInfo = struct();
ModelInfo.N          = N;
ModelInfo.TE_nodes   = TE_nodes;
ModelInfo.NodeID_all = NodeID_all;
ModelInfo.XYZ_TE     = XYZ_TE;
ModelInfo.Sd_TCP_row   = struct('x', [], 'y', [], 'z', []);
ModelInfo.Sd_Table_row = struct('x', [], 'y', [], 'z', []);

ModelInfo.Sd_rel_row = struct( ...
    'x_lower',  allSd.x_lower,  'x_higher', allSd.x_higher, ...
    'y_lower',  allSd.y_lower,  'y_higher', allSd.y_higher, ...
    'z',        Sd_z_row);
ModelInfo.level     = 'all';
ModelInfo.Sd_unit   = struct( ...
    'x_lower', allUnit.x_lower, 'x_higher', allUnit.x_higher, ...
    'y_lower', allUnit.y_lower, 'y_higher', allUnit.y_higher, 'z', unitZ);
ModelInfo.Sd_source = struct( ...
    'x_lower', allSrc.x_lower, 'x_higher', allSrc.x_higher, ...
    'y_lower', allSrc.y_lower, 'y_higher', allSrc.y_higher, 'z', fz);

outFile = fullfile(coreDir, 'ModelInfo_all.mat');
save(outFile, 'ModelInfo', '-v7.3');
fprintf('\n---------- all ----------\n');
fprintf('Saved -> %s\n', outFile);

fprintf('\n========================================\n');
fprintf('ModelInfo creation completed.\n');
fprintf('  ModelInfo_lower.mat  : x=X_lower,  y=Y_lower,  z=Z\n');
fprintf('  ModelInfo_higher.mat : x=X_higher, y=Y_higher, z=Z\n');
fprintf('  ModelInfo_all.mat    : x_lower, x_higher, y_lower, y_higher, z\n');
fprintf('  ModelInfo.mat        : %s と同じ\n', defaultLevel);
fprintf('========================================\n');

%% ============================================================
% 補助関数
% ============================================================

function [Sd_row, unitStr] = loadSdRowFromMat(filename, N, sdMode)
    % 従来形式は変数 Sd，split 形式は変数 Sd_rel（＝従来の Sd と同じもの）を読む
    assert(isfile(filename), '%s が見つかりません', filename);
    S = load(filename);
    if strcmp(sdMode, 'split'), varName = 'Sd_rel'; else, varName = 'Sd'; end
    assert(isfield(S, varName), '%s 内に変数 %s が見つかりません', filename, varName);
    Sd = double(S.(varName));
    assert(numel(Sd) == N, '%s の %s サイズ（%d 個）が N=%d と一致しません', filename, varName, numel(Sd), N);
    Sd_row = reshape(Sd, 1, []);
    if isfield(S, 'Sd_unit'), unitStr = char(S.Sd_unit); else, unitStr = 'um/K'; end
end

function fname = sdFileName(target, sdMode)
    % target：'X_lower', 'X_higher', 'Y_lower', 'Y_higher', 'Z'
    if strcmp(sdMode, 'split')
        fname = ['Sd_split_' target '.mat'];
    else
        fname = ['Sd_' target '.mat'];
    end
end

function sdMode = detectSdMode(coreDir)
    targets = {'X_lower', 'X_higher', 'Y_lower', 'Y_higher', 'Z'};
    hasPlain = false(1, numel(targets));
    hasSplit = false(1, numel(targets));
    for k = 1:numel(targets)
        hasPlain(k) = isfile(fullfile(coreDir, ['Sd_' targets{k} '.mat']));
        hasSplit(k) = isfile(fullfile(coreDir, ['Sd_split_' targets{k} '.mat']));
    end
    assert(~(any(hasPlain) && any(hasSplit)), ...
        '00_Core_Data に従来形式（Sd_X_lower.mat など）と split 形式（Sd_split_X_lower.mat など）が混在しています．どちらか一方にしてください');
    if all(hasSplit)
        sdMode = 'split';
    elseif all(hasPlain)
        sdMode = 'plain';
    else
        error(['Sd ファイルがそろっていません（5 個必要：X_lower, X_higher, Y_lower, Y_higher, Z）．' ...
               ' 従来形式 %d 個，split 形式 %d 個'], sum(hasPlain), sum(hasSplit));
    end
end