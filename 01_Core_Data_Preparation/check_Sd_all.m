%% check_Sd_all.m
% 影響度 Sd（X_lower, X_higher, Y_lower, Y_higher, Z）をまとめてチェックする
% Ku を読み込まないので数秒〜数十秒で終わる
%
%  ① 数値チェック   ：長さ、NaN/Inf、最小・最大、sum(Sd)、節点の自由度
%  ② 対称性チェック ：機械は YZ 面（X ≈ 395 mm）に対してほぼ対称
%                      → X 方向の Sd は左右で符号が逆、Y・Z 方向は左右で同符号になるはず
%  ③ 分布の図       ：5 センサの 3 次元散布図とヒストグラム
%  ④ Ansys との答え合わせ：全ボディ一様 1 ℃ の FEM 相対変位と sum(Sd) を比較
%
% 必要なファイル
%   ../00_Core_Data/Sd_<名前>.mat, DO.mat, Node.mat
%   ../00_FEM_Export/gcoord.csv（[節点番号 X Y Z]）

clear; clc; close all;

%% =========================================================
% 1. 設定
% ==========================================================
names = {'X_lower', 'X_higher', 'Y_lower', 'Y_higher', 'Z'};

% 古い Sd ファイル（節点番号が保存されていないもの）用の節点番号 [TCP Table]
fallbackNodes = containers.Map( ...
    {'X_lower', 'X_higher', 'Y_lower', 'Y_higher', 'Z'}, ...
    {[30610 30323], [30611 30321], [30617 30301], [30622 30297], [30642 30289]});

x0_mm = 395;     % 対称面の X 座標 [mm]（主軸・コラム・テストバーの重心 X）

% ④ 用：全ボディ 1 ℃（参照 0 ℃、底面 Fixed Support）で解いた Directional Deformation [mm]
%       [TCP の値, Table の値]。まだなら NaN のまま
femVals = containers.Map( ...
    {'X_lower', 'X_higher', 'Y_lower', 'Y_higher', 'Z'}, ...
    {[NaN NaN], [NaN NaN], [NaN NaN], [NaN NaN], [NaN NaN]});

pctClip = 99;    % 色の範囲を |Sd| の何パーセンタイルで切るか

%% =========================================================
% 2. 共通データの読み込み
% ==========================================================
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
coreDir = fullfile(scriptDir, '..', '00_Core_Data');
femDir  = fullfile(scriptDir, '..', '00_FEM_Export');

load(fullfile(coreDir, 'DO.mat'),   'DO');
load(fullfile(coreDir, 'Node.mat'), 'Node');
NodeID = Node(DO == 'TE');  NodeID = NodeID(:);   % Sd の並び

gFile = fullfile(femDir, 'gcoord.csv');
hasG  = isfile(gFile);
if hasG
    txt = fileread(gFile);
    if contains(txt, sprintf('\t')), delim = '\t'; else, delim = ','; end
    Tgc = readmatrix(gFile, 'FileType', 'text', 'Delimiter', delim, 'NumHeaderLines', 1);
    Tgc = Tgc(all(isfinite(Tgc(:,1:4)), 2), 1:4);
    [tfG, locG] = ismember(NodeID, Tgc(:,1));
    XYZ = nan(numel(NodeID), 3);
    XYZ(tfG, :) = Tgc(locG(tfG), 2:4);
    if max(max(XYZ(tfG,:)) - min(XYZ(tfG,:))) > 10, unit = 'mm'; x0 = x0_mm;
    else, unit = 'm'; x0 = x0_mm / 1000; end
    fprintf('gcoord.csv：%d 行を読み込み。座標が見つかった温度節点 %d / %d（単位 %s）\n', ...
        size(Tgc,1), nnz(tfG), numel(tfG), unit);
else
    fprintf('gcoord.csv が見つからないので、対称性チェックと図は省略します（%s）\n', gFile);
end

%% =========================================================
% 3. センサごとのチェック
% ==========================================================
nS = numel(names);
R = struct('name', names, 'ok', false, 'Sd', [], 'TCP', NaN, 'Table', NaN, ...
           'sum', NaN, 'min', NaN, 'max', NaN, 'L', NaN, 'Rt', NaN);

for k = 1:nS
    name = names{k};
    axisLab = upper(name(1));
    f = fullfile(coreDir, ['Sd_' name '.mat']);
    fprintf('\n================ %s（%s 方向） ================\n', name, axisLab);
    if ~isfile(f)
        fprintf('Sd_%s.mat がないので飛ばします\n', name);
        continue;
    end
    S  = load(f);
    Sd = S.Sd(:);
    if isfield(S, 'TCP_node'), nd = [S.TCP_node S.Table_node]; else, nd = fallbackNodes(name); end
    if isfield(S, 'Sd_unit'), fprintf('単位（ファイル記録）：%s\n', S.Sd_unit); end

    % ① 数値チェック
    okLen = numel(Sd) == numel(NodeID);
    nBad  = nnz(~isfinite(Sd));
    okT   = any(Node == nd(1) & DO == ['U' axisLab]);
    okB   = any(Node == nd(2) & DO == ['U' axisLab]);
    fprintf('長さ %d / 温度節点 %d → %s,  NaN/Inf %d → %s\n', ...
        numel(Sd), numel(NodeID), tf2str(okLen), nBad, tf2str(nBad == 0));
    fprintf('TCP 節点 %d → %s,  Table 節点 %d → %s\n', nd(1), tf2str(okT), nd(2), tf2str(okB));
    fprintf('Sd 最小 %+.4g, 最大 %+.4g, |Sd| 平均 %.4g, sum(Sd) %+.4g  [µm/K]\n', ...
        min(Sd), max(Sd), mean(abs(Sd)), sum(Sd));

    R(k).ok = okLen && nBad == 0;  R(k).Sd = Sd;
    R(k).TCP = nd(1);  R(k).Table = nd(2);
    R(k).sum = sum(Sd); R(k).min = min(Sd); R(k).max = max(Sd);

    % ② 対称性チェック（X < x0 と X > x0 の和を比べる）
    if hasG && okLen
        L  = sum(Sd(tfG & XYZ(:,1) < x0));
        Rt = sum(Sd(tfG & XYZ(:,1) > x0));
        R(k).L = L;  R(k).Rt = Rt;
        if axisLab == 'X'
            fprintf('対称性：X<%g の和 %+.4g, X>%g の和 %+.4g → 符号が逆で大きさが近いはず（反対称）\n', x0, L, x0, Rt);
        else
            fprintf('対称性：X<%g の和 %+.4g, X>%g の和 %+.4g → 同符号で大きさが近いはず（対称）\n', x0, L, x0, Rt);
        end
    end

    % ④ Ansys との答え合わせ
    fv = femVals(name);
    if all(isfinite(fv))
        femRel = (fv(1) - fv(2)) * 1e3;   % mm → µm
        err = (sum(Sd) - femRel) / femRel * 100;
        fprintf('Ansys 一様 1 ℃：FEM %+.4g µm, sum(Sd) %+.4g µm, 差 %+.2f %% → %s\n', ...
            femRel, sum(Sd), err, tf2str(abs(err) < 1, '一致', '不一致'));
    else
        fprintf('Ansys 一様 1 ℃ の期待値：TCP − Table の U%s ＝ %+.4g µm（%+.4g mm）\n', axisLab, sum(Sd), sum(Sd)/1e3);
    end
end

%% =========================================================
% 4. まとめ表
% ==========================================================
have = arrayfun(@(r) ~isempty(r.Sd), R);
fprintf('\n======================== まとめ [µm/K] ========================\n');
fprintf('%-9s %7s %7s %10s %10s %10s %10s %10s\n', '名前', 'TCP', 'Table', 'sum', '最小', '最大', 'X<x0 和', 'X>x0 和');
for k = find(have)
    fprintf('%-9s %7d %7d %+10.4g %+10.4g %+10.4g %+10.4g %+10.4g\n', R(k).name, R(k).TCP, R(k).Table, ...
        R(k).sum, R(k).min, R(k).max, R(k).L, R(k).Rt);
end
fprintf('見るところ：\n');
fprintf('  ・Y・Z の sum は数〜10 µm/K 程度。X の sum は対称性から 0 に近い（Y・Z よりずっと小さい）はず\n');
fprintf('  ・X は X<x0 と X>x0 の和の符号が逆、Y・Z は同符号\n');
fprintf('  ・lower と higher は似た分布だが同一ではない（下の相関係数が 1 未満で高め）\n');

pairs = {'X_lower', 'X_higher'; 'Y_lower', 'Y_higher'};
for p = 1:2
    a = strcmp(names, pairs{p,1});  b = strcmp(names, pairs{p,2});
    if ~isempty(R(a).Sd) && ~isempty(R(b).Sd)
        c = corrcoef(R(a).Sd, R(b).Sd);
        fprintf('  相関係数 %s と %s：%.3f\n', pairs{p,1}, pairs{p,2}, c(1,2));
    end
end
fprintf('==============================================================\n');

%% =========================================================
% 5. 図
% ==========================================================
if hasG && any(have)
    idxH = find(have);
    nP = numel(idxH);
    nc = min(3, nP);  nr = ceil(nP / nc);

    fig = figure('Name', 'Sd distribution (all)', 'Color', 'w', 'Position', [40 40 1500 900]);
    tl = tiledlayout(nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:nP
        k = idxH(j);  Sd = R(k).Sd;
        ax = nexttile(tl);
        h = scatter3(ax, XYZ(:,1), XYZ(:,2), XYZ(:,3), 4, Sd, 'filled');
        hold(ax, 'on');
        pT = Tgc(Tgc(:,1) == R(k).TCP,   2:4);
        pB = Tgc(Tgc(:,1) == R(k).Table, 2:4);
        if ~isempty(pT), plot3(ax, pT(1), pT(2), pT(3), 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'm'); end
        if ~isempty(pB), plot3(ax, pB(1), pB(2), pB(3), 'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'c'); end
        hold(ax, 'off');
        cmax = prctile(abs(Sd), pctClip);  if cmax == 0, cmax = max(abs(Sd)); end
        colormap(ax, blueWhiteRed(256));  clim(ax, [-cmax cmax]);
        cb = colorbar(ax);  cb.Label.String = 'µm/K';
        axis(ax, 'equal');  view(ax, 3);  grid(ax, 'on');
        xlabel(ax, ['X [' unit ']']); ylabel(ax, ['Y [' unit ']']); zlabel(ax, ['Z [' unit ']']);
        title(ax, sprintf('%s  (sum %+.3g µm/K)', strrep(R(k).name, '_', '\_'), R(k).sum));
        h.DataTipTemplate.DataTipRows = [ ...
            dataTipTextRow('Node ID', NodeID), dataTipTextRow('X', XYZ(:,1)), ...
            dataTipTextRow('Y', XYZ(:,2)), dataTipTextRow('Z', XYZ(:,3)), dataTipTextRow('Sd', Sd)];
    end
    title(tl, sprintf('温度影響度 S_d（★TCP, ■Table。色は各図の |S_d| の %d%%ile で頭打ち）', pctClip));
    datacursormode(fig, 'on');

    figure('Name', 'Sd histogram (all)', 'Color', 'w', 'Position', [80 80 1300 700]);
    tl2 = tiledlayout(nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:nP
        k = idxH(j);
        ax = nexttile(tl2);
        histogram(ax, R(k).Sd, 200);  grid(ax, 'on');
        xlabel(ax, 'S_d [µm/K]');  ylabel(ax, '節点数');
        title(ax, strrep(R(k).name, '_', '\_'));
    end
end

%% =========================================================
% 補助関数
% ==========================================================
function s = tf2str(tf, okStr, ngStr)
    if nargin < 2, okStr = 'OK'; ngStr = 'NG'; end
    if tf, s = okStr; else, s = ngStr; end
end

function cmap = blueWhiteRed(n)
    half = floor(n/2);
    b = [linspace(0,1,half)', linspace(0,1,half)', ones(half,1)];
    r = [ones(n-half,1), linspace(1,0,n-half)', linspace(1,0,n-half)'];
    cmap = [b; r];
end