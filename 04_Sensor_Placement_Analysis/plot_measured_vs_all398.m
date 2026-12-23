%% plot_measured_vs_all398.m
% ================================================================
% 実測の熱変位と、398 点全部を使った推定熱変位を比べる図
%   ・X, Y, Z を 1 枚の図に縦 3 段で表示
%   ・変位も温度も、最初の行を基準（0）にする
%   ・背景色でヒータの加熱スケジュールを表示（01, 04 のみ。merged は背景なし）
%   ・ファイルの保存はしない（図を表示するだけ）
%
% 推定方法（main_analysis と同じ）：
%   各 FEM 節点を一番近いセンサに割り当て、
%   センサごとに温度影響度 Sd を合計した重み w_k を作り、
%   D_pred(t) = Σ_k w_k ΔT_k(t)   （k = 1〜398）
%   実測の変位は推定に一切使っていない。
%
% 置き場所：04_Sensor_Placement_Analysis/
% ================================================================

clear; clc; close all;

scriptDir   = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

%% ================================================================
% USER SETTINGS
% ================================================================

% 読み込む merged データ（00_Core_Data/Experimental_Data/ の中）
dataFile = '01_heating_merged_data.csv';
% dataFile = '04_heating_merged_data.csv';
% dataFile = 'merged_displacement_temperature.csv';

%% ================================================================
% 入力ファイル
% ================================================================

coreDir    = fullfile(projectRoot,'00_Core_Data');
mergedPath = fullfile(coreDir,'Experimental_Data',dataFile);
modelPath  = fullfile(coreDir,'ModelInfo.mat');
sensorPath = fullfile(projectRoot,'00_FEM_Export','ttt_mm.csv');

assert(isfile(mergedPath),'データが見つかりません: %s',mergedPath);
assert(isfile(modelPath), 'ModelInfo.mat が見つかりません: %s',modelPath);
assert(isfile(sensorPath),'ttt_mm.csv が見つかりません: %s',sensorPath);

%% ================================================================
% データ読み込み
% ================================================================

M = readtable(mergedPath,'PreserveVariableNames',true);
names = M.Properties.VariableNames;

% 時刻 [s]（列名の大文字・小文字は区別しない）
tCol = find(strcmpi(names,'time'),1);
assert(~isempty(tCol),'time 列がありません。');
tSec = M{:,tCol};
tSec = tSec - tSec(1);
tH   = tSec/3600;

% 実測の変位（最初の行を 0 にする）
measCols = {'X_Lower','Y_Lower','Z'};
meas = zeros(height(M),3);
for a = 1:3
    c = find(strcmpi(names,measCols{a}),1);
    assert(~isempty(c),'%s 列がありません。',measCols{a});
    v = M{:,c};
    meas(:,a) = v - v(1);
end

% 温度 T1〜T398（最初の行を 0 にする）
Ns = 398;
tempCols = compose('T%d',1:Ns);
assert(all(ismember(tempCols,names)),'T1〜T398 の列がそろっていません。');
T  = M{:,tempCols};
dT = T - T(1,:);

%% ================================================================
% 398 点の重み w_k（各節点を一番近いセンサに割り当てて Sd を合計）
% ================================================================

s  = load(modelPath,'ModelInfo');
mi = s.ModelInfo;
xyz = double(mi.XYZ_TE);                 % Nnode x 3 [mm]
if size(xyz,2)~=3, xyz = xyz.'; end

S = readtable(sensorPath);
S = sortrows(S,'SensorID');
assert(height(S)==Ns && all(S.SensorID==(1:Ns).'), ...
    'ttt_mm.csv の SensorID が 1〜398 になっていません。');
sxyz = [S.X S.Y S.Z];                     % 398 x 3 [mm]

% 一番近いセンサ（分割して計算）
nNode = size(xyz,1);
nearest = zeros(nNode,1);
chunk = 2000;
for i0 = 1:chunk:nNode
    i1 = min(i0+chunk-1,nNode);
    P  = xyz(i0:i1,:);
    d2 = sum(P.^2,2) + sum(sxyz.^2,2).' - 2*P*sxyz.';
    [~,nearest(i0:i1)] = min(d2,[],2);
end

axesName = {'x','y','z'};
pred = zeros(height(M),3);
for a = 1:3
    Sd = double(mi.Sd_rel_row.(axesName{a}));
    w  = accumarray(nearest,Sd(:),[Ns 1],@sum,0);
    pred(:,a) = dT*w;
end

%% ================================================================
% 加熱スケジュール（[ヒータ番号, 開始 min, 終了 min]）
% ================================================================

[sched,schedNote] = heating_schedule(dataFile);

%% ================================================================
% 描画
% ================================================================

% ヒータの色（隣り合う番号が似ないように並べた 10 色）
baseColor = [ ...
    0.00 0.45 0.74;   % H1  青
    0.47 0.67 0.19;   % H2  緑
    0.49 0.18 0.56;   % H3  紫
    0.93 0.55 0.10;   % H4  橙
    0.30 0.75 0.93;   % H5  水色
    0.85 0.20 0.20;   % H6  赤
    0.55 0.35 0.17;   % H7  茶
    0.95 0.85 0.10;   % H8  黄
    0.10 0.60 0.55;   % H9  青緑
    0.95 0.45 0.70];  % H10 桃
mixWhite  = 0.90;                                   % 背景用に薄くする
bgColor   = baseColor*(1-mixWhite) + mixWhite;
coolColor = [0.95 0.95 0.95];                       % 冷却中

fig = figure('Name',['Measured vs All398: ' dataFile], ...
    'Color','w','Position',[100 60 1100 900]);
tl = tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
title(tl,strrep(dataFile,'_','\_'),'FontWeight','bold');

axLabel = {'X','Y','Z'};
tEnd = tH(end);

for a = 1:3
    ax = nexttile; hold(ax,'on'); box(ax,'on');

    hM = plot(ax,tH,meas(:,a),'k-','LineWidth',2.0);
    hP = plot(ax,tH,pred(:,a),'-','Color',[0.85 0.10 0.10],'LineWidth',1.4);

    xlim(ax,[0 tEnd]);
    yl = ylim(ax);
    pad = 0.05*diff(yl);
    yl = [yl(1)-pad yl(2)+pad];
    ylim(ax,yl);

    draw_schedule(ax,sched,tEnd,yl,bgColor,coolColor);

    e = pred(:,a)-meas(:,a);
    rmse = sqrt(mean(e.^2));
    cc = corrcoef(meas(:,a),pred(:,a));
    title(ax,sprintf('%s   RMSE %.1f \\mum,  r %.2f', ...
        axLabel{a},rmse,cc(1,2)));
    ylabel(ax,sprintf('%s displacement [\\mum]',axLabel{a}));
    grid(ax,'on'); set(ax,'Layer','top');

    if a==3, xlabel(ax,'Time [h]'); end

    if a==1
        % 凡例：線 2 本＋使ったヒータ＋冷却
        hs = [hM hP];
        lab = {'Measured','Estimated (all 398 sensors)'};
        combos = heater_combos(sched,tEnd);
        for j = 1:numel(combos)
            h = combos{j};
            hs(end+1) = patch(ax,NaN,NaN,bgColor(h(1),:),'EdgeColor','none'); %#ok<SAGROW>
            lab{end+1} = char("Heater " + strjoin(string(h)," + ")); %#ok<SAGROW>
        end
        if ~isempty(sched)
            hs(end+1) = patch(ax,NaN,NaN,coolColor,'EdgeColor','none');
            lab{end+1} = 'Cooling';
        end
        lg = legend(ax,hs,lab,'NumColumns',min(numel(lab),7));
        lg.Layout.Tile = 'north';
    end
end

if ~isempty(schedNote)
    fprintf('%s\n',schedNote);
end

%% ================================================================
% Local functions
% ================================================================

function draw_schedule(ax,sched,tEnd,yl,bgColor,coolColor)
% 時間区間ごとに背景を塗る。
%   ヒータ ON の区間 → そのヒータの色（複数枚同時なら番号が一番小さいヒータの色）
%   全ヒータ OFF（加熱開始後）→ 冷却色
if isempty(sched), return; end

edges = unique([0; sched(:,2)/60; sched(:,3)/60; tEnd]);
edges = edges(edges>=0 & edges<=tEnd);
firstOn = min(sched(:,2))/60;

for k = 1:numel(edges)-1
    a = edges(k); b = edges(k+1);
    mid = (a+b)/2;
    on = sched(sched(:,2)/60<=mid & sched(:,3)/60>=mid,1);
    on = unique(on).';

    if isempty(on)
        if mid > firstOn
            p = patch(ax,[a b b a],[yl(1) yl(1) yl(2) yl(2)], ...
                coolColor,'EdgeColor','none','HandleVisibility','off');
            uistack(p,'bottom');
        end
        continue;
    end

    p = patch(ax,[a b b a],[yl(1) yl(1) yl(2) yl(2)], ...
        bgColor(on(1),:),'EdgeColor','none','HandleVisibility','off');
    uistack(p,'bottom');
end
end

function combos = heater_combos(sched,tEnd)
% 加熱中に現れるヒータの組合せ（出てきた順、重複なし）
combos = {};
if isempty(sched), return; end
edges = unique([0; sched(:,2)/60; sched(:,3)/60; tEnd]);
edges = edges(edges>=0 & edges<=tEnd);
for k = 1:numel(edges)-1
    mid = (edges(k)+edges(k+1))/2;
    on = unique(sched(sched(:,2)/60<=mid & sched(:,3)/60>=mid,1)).';
    if isempty(on), continue; end
    if ~any(cellfun(@(c) isequal(c,on),combos))
        combos{end+1} = on; %#ok<AGROW>
    end
end
end

function [sched,note] = heating_schedule(fileName)
% [ヒータ番号, 開始 min, 終了 min]（計測開始からの経過時間）
% 温度データの立ち上がり・立ち下がりから読み取った値。
note = '';
f = lower(fileName);

if contains(f,'01_heating')
    % ヒータ 1〜10 を 1 時間ずつ順番に加熱、その後 約 20 分 自然冷却
    st = 13 + 60*(0:9).';
    sched = [(1:10).' st st+60];

elseif contains(f,'04_heating')
    % 3 時間ずつ：H1 → H9+H10 → H6、その後 約 6 時間 自然冷却
    sched = [ ...
         1  10 190;
         9 190 369;
        10 190 369;
         6 369 550];

else
    sched = zeros(0,3);
    note = '※ このファイルは加熱スケジュールを登録していないため、背景色なしで表示しています。';
end
end