%% plot_spindle_02.m
% ================================================================
% 主軸回転実験（02）の変位の図
%   図 1：全体の時間変化（3 段：x_lower, y_lower, z）… 実測と 398 点の推定を重ねる
%   図 2：48 回の計測窓（6〜15 s）を横につなげた図（3 段）… 実測のみ
%   ・ファイルの保存はしない（図を表示するだけ）
%
% 使うデータ（00_Core_Data/Experimental_Data/）
%   02_spindle_merged_data_run.csv   回転中の計測窓 48 回（meas_no, t_since_arrival 付き）
%   02_spindle_merged_data_cool.csv  冷却（約 60 s ごと）
%   ※ 回転前の pre は使わない
%
% 基準（0）：1 回目の計測窓の 6〜15 s の平均（実測・推定とも）
%
% 推定方法（main_analysis と同じ）：
%   各 FEM 節点を一番近いセンサに割り当て、センサごとに温度影響度 Sd を合計した
%   重み w_k を作り、D_pred(t) = Σ_k w_k T_k(t)（k = 1〜398）。
%   Sd は ModelInfo.mat（x = X_lower, y = Y_lower, z = Z）を使う。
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

tWin     = [6 15];     % 計測窓のうち使う区間（到着からの秒）
mixWhite = 0.90;       % 背景色の薄さ（1 に近いほど白）
tMaxH    = 12;         % 表示する最後の時刻 [h]（記録開始からの経過時間）。これより後は使わない

%% ================================================================
% 入力ファイル
% ================================================================

coreDir    = fullfile(projectRoot,'00_Core_Data');
expDir     = fullfile(coreDir,'Experimental_Data');
runPath    = fullfile(expDir,'02_spindle_merged_data_run.csv');
coolPath   = fullfile(expDir,'02_spindle_merged_data_cool.csv');
modelLow   = fullfile(coreDir,'ModelInfo.mat');
sensorPath = fullfile(projectRoot,'00_FEM_Export','ttt_mm.csv');

files = {runPath,coolPath,modelLow,sensorPath};
for k = 1:numel(files)
    assert(isfile(files{k}),'ファイルが見つかりません: %s',files{k});
end

%% ================================================================
% データ読み込み
% ================================================================

R = readtable(runPath ,'PreserveVariableNames',true);
C = readtable(coolPath,'PreserveVariableNames',true);
C = C(get_col(C,'time')/3600 <= tMaxH,:);     % tMaxH で打ち切る

chName = {'x_lower','y_lower','z'};
nCh = numel(chName);
Ns = 398;
tempCols = compose('T%d',1:Ns);

meas = get_col(R,'meas_no');
tArr = get_col(R,'t_since_arrival');
ok   = tArr>=tWin(1) & tArr<=tWin(2);       % 有効な行（6〜15 s）
meas = meas(ok);
tArr = tArr(ok);
tR   = get_col(R,'time'); tR = tR(ok)/3600;
tC   = get_col(C,'time')/3600;

DR = zeros(nnz(ok),nCh);  DC = zeros(height(C),nCh);
for j = 1:nCh
    v = get_col(R,chName{j});  DR(:,j) = v(ok);
    DC(:,j) = get_col(C,chName{j});
end

assert(all(ismember(tempCols,R.Properties.VariableNames)) && ...
       all(ismember(tempCols,C.Properties.VariableNames)), ...
       'T1〜T398 の列がそろっていません。');
TR = R{ok,tempCols};
TC = C{:,tempCols};

%% ================================================================
% 398 点の重み（各節点を一番近いセンサに割り当てて Sd を合計）
% ================================================================

sL = load(modelLow ,'ModelInfo');  mL = sL.ModelInfo;

xyz = double(mL.XYZ_TE);
if size(xyz,2)~=3, xyz = xyz.'; end

S = readtable(sensorPath);
S = sortrows(S,'SensorID');
assert(height(S)==Ns && all(S.SensorID==(1:Ns).'), ...
    'ttt_mm.csv の SensorID が 1〜398 になっていません。');
sxyz = [S.X S.Y S.Z];

nNode = size(xyz,1);
nearest = zeros(nNode,1);
for i0 = 1:2000:nNode
    i1 = min(i0+1999,nNode);
    P  = xyz(i0:i1,:);
    d2 = sum(P.^2,2) + sum(sxyz.^2,2).' - 2*P*sxyz.';
    [~,nearest(i0:i1)] = min(d2,[],2);
end

% 各段に使う Sd：{ModelInfo, 軸}
sdSrc = {mL,'x'; mL,'y'; mL,'z'};
W = zeros(Ns,nCh);
for j = 1:nCh
    Sd = double(sdSrc{j,1}.Sd_rel_row.(sdSrc{j,2}));
    W(:,j) = accumarray(nearest,Sd(:),[Ns 1],@sum,0);
end
ER = TR*W;      % 推定（回転中の各行）
EC = TC*W;      % 推定（冷却）

%% ================================================================
% 基準（1 回目の計測窓の平均）を引く
% ================================================================

base1 = meas==1;
D0 = mean(DR(base1,:),1);   E0 = mean(ER(base1,:),1);
DR = DR - D0;  DC = DC - D0;
ER = ER - E0;  EC = EC - E0;

% 計測窓ごとの平均・最小・最大
nMeas = max(meas);
tM = zeros(nMeas,1);
mu = zeros(nMeas,nCh); lo = mu; hi = mu; eMu = mu;
for m = 1:nMeas
    r = meas==m;
    tM(m)     = mean(tR(r));
    mu(m,:)   = mean(DR(r,:),1);
    lo(m,:)   = min(DR(r,:),[],1);
    hi(m,:)   = max(DR(r,:),[],1);
    eMu(m,:)  = mean(ER(r,:),1);
end

%% ================================================================
% 背景（主軸回転数ごと、12 回ずつ）
% ================================================================

rpm = {'2000 min^{-1}','4000 min^{-1}','6000 min^{-1}','8000 min^{-1}'};
edgeH = zeros(1,5);
edgeH(1) = tM(1) - (tM(2)-tM(1))/2;
for i = 1:3
    edgeH(i+1) = (tM(12*i)+tM(12*i+1))/2;
end
edgeH(5) = tC(1);
cols = phase_colors(4,mixWhite);
names = {'x\_lower','y\_lower','z'};

%% ================================================================
% 図 1：全体の時間変化（実測と 398 点の推定）
% ================================================================

measColor = [0 0 0];
estColor  = [0.85 0.10 0.10];

figure('Name','02 spindle: measured vs all398','Color','w', ...
    'Position',[100 40 1000 700]);
tl = tiledlayout(nCh,1,'TileSpacing','compact','Padding','compact');
title(tl,'02\_spindle  （実測 と 398 点の推定）');

for j = 1:nCh
    ax = nexttile; hold(ax,'on');

    yl = pad_range([lo(:,j); hi(:,j); DC(:,j); eMu(:,j); EC(:,j)]);
    shade(ax,edgeH,yl,cols);

    for m = 1:nMeas
        plot(ax,[tM(m) tM(m)],[lo(m,j) hi(m,j)],'-','Color',measColor, ...
            'HandleVisibility','off');
    end
    hM = plot(ax,tM,mu(:,j),'-o','Color',measColor,'MarkerSize',3, ...
        'MarkerFaceColor',measColor);
    plot(ax,tC,DC(:,j),'-','Color',measColor,'LineWidth',1.4, ...
        'HandleVisibility','off');

    hE = plot(ax,tM,eMu(:,j),'-s','Color',estColor,'MarkerSize',3, ...
        'MarkerFaceColor',estColor);
    plot(ax,tC,EC(:,j),'-','Color',estColor,'LineWidth',1.2, ...
        'HandleVisibility','off');

    % RMSE と r（窓の平均 48 点＋冷却の全点）
    a = [mu(:,j); DC(:,j)];  b = [eMu(:,j); EC(:,j)];
    rmse = sqrt(mean((b-a).^2));
    cc = corrcoef(a,b);

    style_axes(ax,[edgeH(1) max(tC)],yl,'[\mum]');
    title(ax,sprintf('%s   RMSE %.1f \\mum,  r %.2f',names{j},rmse,cc(1,2)));
    if j==1
        put_labels(ax,[edgeH max(tC)],[rpm {'冷却'}],yl);
        lg = legend(ax,[hM hE],{'Measured (window mean, bar = min–max)', ...
            'Estimated (all 398 sensors)'},'NumColumns',2);
        lg.Layout.Tile = 'north';
    end
end
xlabel(ax,'経過時間 [h]');

%% ================================================================
% 図 2：48 回の計測窓（6〜15 s）を横につなげる（実測のみ）
% ================================================================

x = (meas-1) + 0.1 + 0.8*(tArr-tWin(1))/(tWin(2)-tWin(1));
figure('Name','02 spindle: measurement windows','Color','w', ...
    'Position',[150 40 1200 650]);
tl2 = tiledlayout(nCh,1,'TileSpacing','compact','Padding','compact');
title(tl2,'02\_spindle  （各計測窓の 6〜15 s）');

for j = 1:nCh
    ax = nexttile; hold(ax,'on');
    yl = pad_range(DR(:,j));
    shade(ax,[0 12 24 36 48],yl,cols);
    for m = 1:nMeas-1
        plot(ax,[m m],yl,'-','Color',[0.75 0.75 0.75],'HandleVisibility','off');
    end
    c = ch_color(j);
    for m = 1:nMeas
        r = meas==m;
        plot(ax,x(r),DR(r,j),'.-','Color',c,'MarkerSize',7);
    end
    style_axes(ax,[0 nMeas],yl,'[\mum]');
    set(ax,'XTick',(1:nMeas)-0.5, ...
        'XTickLabel',arrayfun(@num2str,1:nMeas,'UniformOutput',false), ...
        'XGrid','off','FontSize',8);
    title(ax,names{j});
    if j==1
        put_labels(ax,[0 12 24 36 48],rpm,yl);
    end
end
xlabel(ax,sprintf('計測番号（各計測の %d〜%d s を左から右へ）',tWin(1),tWin(2)));

%% ================================================================
% Local functions
% ================================================================

function v = get_col(Tb,name)
% 列名の大文字・小文字は区別しない
c = find(strcmpi(Tb.Properties.VariableNames,name),1);
assert(~isempty(c),'列 %s がありません。',name);
v = Tb{:,c};
end

function shade(ax,edges,yl,cols)
for i = 1:numel(edges)-1
    patch(ax,[edges(i) edges(i+1) edges(i+1) edges(i)], ...
        [yl(1) yl(1) yl(2) yl(2)],cols(i,:), ...
        'EdgeColor','none','HandleVisibility','off');
end
end

function put_labels(ax,edges,labels,yl)
for i = 1:numel(labels)
    text(ax,(edges(i)+edges(i+1))/2,yl(2),labels{i}, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8);
end
end

function cols = phase_colors(n,mixWhite)
base = [0.00 0.45 0.74;    % 青
        0.47 0.67 0.19;    % 緑
        0.49 0.18 0.56;    % 紫
        0.85 0.33 0.10];   % 橙l
cols = base(1:n,:)*(1-mixWhite) + mixWhite;
end

function style_axes(ax,xl,yl,ylab)
xlim(ax,xl); ylim(ax,yl);
grid(ax,'on'); box(ax,'on');
set(ax,'Layer','top');
ylabel(ax,ylab);
end

function yl = pad_range(v)
v = v(:);
lo = min(v); hi = max(v);
pad = 0.08*max(hi-lo,1);
yl = [lo-pad hi+pad];
end

function c = ch_color(j)
lower  = [0.00 0.45 0.74];
cs = {lower,lower,[0.20 0.20 0.20]};   % x_lower, y_lower, z
c = cs{j};
end