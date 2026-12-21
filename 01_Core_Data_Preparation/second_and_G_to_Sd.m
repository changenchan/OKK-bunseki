%% second_and_G_to_Sd.m
% 随伴変数法で、TCP−Table 相対変位の温度影響度 Sd を計算する
%
% ・センサ（X_lower, X_higher, Y_lower, Y_higher, Z）ごとに Sd_<名前>.mat を保存する
% ・Ku の読み込みと分解は 1 回だけ行い、全センサ分をまとめて計算する
%   （読み込みと分解で約 25 分かかるので、センサごとに実行し直さなくてよい）
% ・単位：ソルバーが mm 系なので、変位 [mm] × 1e3 → Sd [µm/K]
%
% 入力：../00_Core_Data/DO.mat, Node.mat, Kc.mat, Ku.mat（first.m の出力）
% 出力：../00_Core_Data/Sd_<名前>.mat（Sd と計算条件）、TE_nodes.mat（Sd の並びに対応する温度節点番号）

clear; clc;

scriptDir = fileparts(mfilename('fullpath'));
coreDir   = fullfile(scriptDir, '..', '00_Core_Data');

%% =========================================================
% 0. 設定（ここだけ書き換える）
% ==========================================================
% 名前,  軸(1=X, 2=Y, 3=Z),  TCP 節点番号,  Table 節点番号
% 節点番号が未確定のものは NaN にしておけば計算しない
targets = {
    'X_lower',   1,   30610,   30323;
    'X_higher',  1,   30611,   30321;
    'Y_lower',   2,   30617,   30301;
    'Y_higher',  2,   30622,   30297;
    'Z',         3,   30642,   30289;
};

unitScale = 1e3;     % ソルバーが mm 系 → mm を µm に（m 系なら 1e6）
unitStr   = 'um/K';
overwrite = false;   % false：Sd_<名前>.mat が既にあれば計算を飛ばす

%% =========================================================
% 1. 計算するセンサの選別
% ==========================================================
idx2label = ["UX","UY","UZ"];
nT = size(targets, 1);
doCalc = false(nT, 1);
for k = 1:nT
    name = targets{k,1};
    f = fullfile(coreDir, ['Sd_' name '.mat']);
    if any(isnan([targets{k,3}, targets{k,4}]))
        fprintf('%-9s：節点番号が未設定なので飛ばします\n', name);
    elseif isfile(f) && ~overwrite
        fprintf('%-9s：%s が既にあるので飛ばします（計算し直すなら overwrite = true）\n', name, ['Sd_' name '.mat']);
    else
        doCalc(k) = true;
    end
end
if ~any(doCalc)
    disp('計算するセンサがありません。'); return;
end

%% =========================================================
% 2. データの読み込み
% ==========================================================
t_total = tic;
t_load  = tic;
load(fullfile(coreDir, 'DO.mat'),   'DO');
load(fullfile(coreDir, 'Node.mat'), 'Node');
load(fullfile(coreDir, 'Kc.mat'),   'Kc');
load(fullfile(coreDir, 'Ku.mat'),   'Ku');
t_load = toc(t_load);

Kcc = -Kc;
N_disp = size(Kcc, 1);

% first.m と同じ並べ替え（変位を先、温度を後）
Temp_index = find(DO == 'TE');
Disp_index = setdiff((1:length(DO))', Temp_index);
DO_new   = DO([Disp_index; Temp_index]);
Node_new = Node([Disp_index; Temp_index]);

% Sd の並び（Kc の列）に対応する温度節点番号
TE_nodes = Node(Temp_index);
save(fullfile(coreDir, 'TE_nodes.mat'), 'TE_nodes');

%% =========================================================
% 3. 節点の確認（重い分解の前に、全センサ分を確認する）
% ==========================================================
idxTCP = zeros(nT,1); idxTab = zeros(nT,1);
for k = find(doCalc)'
    lab = categorical(idx2label(targets{k,2}));
    iT = find(Node_new == targets{k,3} & DO_new == lab);
    iB = find(Node_new == targets{k,4} & DO_new == lab);
    if isempty(iT) || isempty(iB) || iT > N_disp || iB > N_disp
        error('%s：TCP 節点 %d または Table 節点 %d の %s が見つかりません。', ...
            targets{k,1}, targets{k,3}, targets{k,4}, char(lab));
    end
    idxTCP(k) = iT; idxTab(k) = iB;
end

%% =========================================================
% 4. 分解（1 回だけ）
% ==========================================================
disp('Decomposing Ku ...');
t_decomp = tic;
dA = decomposition(Ku');
t_decomp = toc(t_decomp);

%% =========================================================
% 5. センサごとに随伴方程式を解いて Sd を保存
% ==========================================================
t_solve = tic;
for k = find(doCalc)'
    name = targets{k,1};
    axisLab    = char(idx2label(targets{k,2}));
    TCP_node   = targets{k,3};
    Table_node = targets{k,4};

    e = zeros(N_disp, 1);
    e(idxTCP(k)) =  1;
    e(idxTab(k)) = -1;               % TCP − Table を 1 回の求解で計算
    z  = dA \ e;
    Sd = (z' * Kcc) * unitScale;     % [µm/K]

    Sd_unit = unitStr;
    save(fullfile(coreDir, ['Sd_' name '.mat']), ...
        'Sd', 'Sd_unit', 'name', 'axisLab', 'TCP_node', 'Table_node');
    fprintf('Saved: Sd_%s.mat   sum(Sd) = %+.4g %s\n', name, sum(Sd), unitStr);
end
t_solve = toc(t_solve);

%% =========================================================
% 6. 時間
% ==========================================================
t_total = toc(t_total);
fprintf('\n========== Time Summary ==========\n');
fprintf('Load          : %.1f sec\n', t_load);
fprintf('Decomposition : %.1f sec\n', t_decomp);
fprintf('Solve (all)   : %.1f sec\n', t_solve);
fprintf('Total         : %.1f sec\n', t_total);
fprintf('==================================\n');