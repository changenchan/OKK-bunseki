%% split_Sd_TCP_Table.m
% 影響度 Sd を「TCP 側の動き」と「Table 側の動き」に分けて計算する（X・Y・Z すべて）
%   Sd_rel = Sd_TCP − Sd_Table（second_and_G_to_Sd.m の Sd と同じ式）
%   ベッドなどの熱によるずれが、TCP 側（コラム・主軸頭）と Table 側（サドル・テーブル）の
%   どちらの動きから来ているかを見るため
%
% 入力（../00_Core_Data/、first.m と second_and_G_to_Sd.m の出力）
%   DO.mat, Node.mat, Kc.mat, Ku.mat
%   Sd_<名前>.mat（あれば、Sd_rel と一致するかの確認に使う）
% 出力（../00_Core_Data/）
%   Sd_split_<名前>.mat（Sd_TCP, Sd_Table, Sd_rel, Sd_unit, name, axisLab, TCP_node, Table_node）
%   <名前> は X_lower, X_higher, Y_lower, Y_higher, Z の 5 つ
% 時間：Ku の読み込みと分解（1 回だけ）で約 25〜35 分。分解後の計算は 5 方向で数分

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
coreDir   = fullfile(scriptDir, '..', '00_Core_Data');

% 名前, 軸(1=X, 2=Y, 3=Z), TCP 節点番号, Table 節点番号（second_and_G_to_Sd.m と同じ）
targets = {
    'X_lower',   1,   30610,   30323;
    'X_higher',  1,   30611,   30321;
    'Y_lower',   2,   30617,   30301;
    'Y_higher',  2,   30622,   30297;
    'Z',         3,   30642,   30289;
};
unitScale = 1e3;      % ソルバーが mm 系 → µm
unitStr   = 'um/K';
idx2label = ["UX","UY","UZ"];

%% データの読み込み
t0 = tic;
load(fullfile(coreDir, 'DO.mat'),   'DO');
load(fullfile(coreDir, 'Node.mat'), 'Node');
load(fullfile(coreDir, 'Kc.mat'),   'Kc');
load(fullfile(coreDir, 'Ku.mat'),   'Ku');
Kcc = -Kc;
N_disp = size(Kcc, 1);

Temp_index = find(DO == 'TE');
Disp_index = setdiff((1:length(DO))', Temp_index);
DO_new   = DO([Disp_index; Temp_index]);
Node_new = Node([Disp_index; Temp_index]);

%% 節点の確認（重い分解の前に）
nT = size(targets, 1);
iT = zeros(nT,1); iB = zeros(nT,1);
for k = 1:nT
    lab = categorical(idx2label(targets{k,2}));
    a = find(Node_new == targets{k,3} & DO_new == lab);
    b = find(Node_new == targets{k,4} & DO_new == lab);
    if isempty(a) || isempty(b) || a > N_disp || b > N_disp
        error('%s：TCP 節点 %d または Table 節点 %d の %s が見つかりません', ...
            targets{k,1}, targets{k,3}, targets{k,4}, char(lab));
    end
    iT(k) = a; iB(k) = b;
end

%% 分解（1 回だけ）
disp('Decomposing Ku ...');
dA = decomposition(Ku');

%% 方向ごとに TCP 側と Table 側を別々に計算
fprintf('\n%-9s %12s %12s %12s %14s\n', '名前', 'sum TCP', 'sum Table', 'sum rel', '既存 Sd との差');
for k = 1:nT
    name    = targets{k,1};
    axisLab = char(idx2label(targets{k,2}));
    TCP_node = targets{k,3};  Table_node = targets{k,4};

    e = zeros(N_disp, 1); e(iT(k)) = 1;
    Sd_TCP = ((dA \ e)' * Kcc) * unitScale;     % TCP の変位 [µm/K]
    e = zeros(N_disp, 1); e(iB(k)) = 1;
    Sd_Table = ((dA \ e)' * Kcc) * unitScale;   % Table の変位 [µm/K]
    Sd_rel = Sd_TCP - Sd_Table;                 % 相対変位 [µm/K]

    % 既存の Sd_<名前>.mat と一致するかの確認（同じ Ku・Kc から作ったものなら差は 0 に近い）
    f = fullfile(coreDir, ['Sd_' name '.mat']);
    if isfile(f)
        S = load(f, 'Sd');
        dmax = max(abs(Sd_rel(:) - S.Sd(:)));
        dstr = sprintf('%.2e', dmax);
    else
        dstr = '（ファイルなし）';
    end

    Sd_unit = unitStr;
    save(fullfile(coreDir, ['Sd_split_' name '.mat']), ...
        'Sd_TCP', 'Sd_Table', 'Sd_rel', 'Sd_unit', 'name', 'axisLab', 'TCP_node', 'Table_node');
    fprintf('%-9s %+12.4g %+12.4g %+12.4g %14s\n', name, sum(Sd_TCP), sum(Sd_Table), sum(Sd_rel), dstr);
end
fprintf('\n合計時間 %.1f 分\n', toc(t0)/60);