%% split_Sd_TCP_Table_lowmem.m
% split_Sd_TCP_Table.m のメモリ対策版（MATLAB Online 向け）
%
% 違い：Ku の解き方だけ
%   1) まず元と同じ直接法（decomposition）で解く → 結果は元のコードと同じ
%   2) メモリ不足で失敗したときだけ、反復法（前処理付き共役勾配法 pcg）に切り替える
%      → 使うメモリはずっと少ない。許容誤差 1e-12 まで解くので、結果の差は
%        Sd の大きさに比べて無視できるほど小さい（ただしビット単位では一致しない）
%   どちらで解いたかは、コマンドウィンドウと出力ファイル（solver）に記録する
%
% 入力（../00_Core_Data/）：DO.mat, Node.mat, Kc.mat, Ku.mat（first.m / first_sparse.m の出力）
%                          Sd_<名前>.mat（あれば一致の確認に使う）
% 出力（../00_Core_Data/）：Sd_split_<名前>.mat
%   中身：Sd_TCP, Sd_Table, Sd_rel, Sd_unit, name, axisLab, TCP_node, Table_node, solver
%   <名前> は X_lower, X_higher, Y_lower, Y_higher, Z

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
coreDir   = fullfile(scriptDir, '..', '00_Core_Data');

targets = {
    'X_lower',   1,   30610,   30323;
    'X_higher',  1,   30611,   30321;
    'Y_lower',   2,   30617,   30301;
    'Y_higher',  2,   30622,   30297;
    'Z',         3,   30642,   30289;
};
unitScale = 1e3;   unitStr = 'um/K';
idx2label = ["UX","UY","UZ"];
pcgTol = 1e-12;    pcgMaxit = 20000;

%% 読み込み
t0 = tic;
load(fullfile(coreDir, 'DO.mat'),   'DO');
load(fullfile(coreDir, 'Node.mat'), 'Node');
load(fullfile(coreDir, 'Kc.mat'),   'Kc');
load(fullfile(coreDir, 'Ku.mat'),   'Ku');
if ~issparse(Ku), Ku = sparse(Ku); end
if ~issparse(Kc), Kc = sparse(Kc); end
Kcc = -Kc;  N_disp = size(Kcc, 1);

Temp_index = find(DO == 'TE');
Disp_index = setdiff((1:length(DO))', Temp_index);
DO_new   = DO([Disp_index; Temp_index]);
Node_new = Node([Disp_index; Temp_index]);

%% 節点の確認と、右辺（TCP 用と Table 用、5 方向で 10 本）の準備
nT = size(targets, 1);
E = sparse(N_disp, 2*nT);
for k = 1:nT
    lab = categorical(idx2label(targets{k,2}));
    a = find(Node_new == targets{k,3} & DO_new == lab);
    b = find(Node_new == targets{k,4} & DO_new == lab);
    if isempty(a) || isempty(b) || a > N_disp || b > N_disp
        error('%s：TCP 節点 %d または Table 節点 %d の %s が見つかりません', ...
            targets{k,1}, targets{k,3}, targets{k,4}, char(lab));
    end
    E(a, 2*k-1) = 1;   % TCP
    E(b, 2*k)   = 1;   % Table
end
A = Ku.';

%% 解く：まず直接法、だめなら反復法
Z = [];
solver = '';
useIterative = false;
try
    disp('直接法（decomposition）で解きます ...');
    dA = decomposition(A);
    Z = dA \ full(E);
    solver = 'direct (decomposition)';
catch ME
    fprintf('直接法が失敗しました：%s\n', ME.message);
    useIterative = true;
end
clear dA

if useIterative
    disp('反復法（pcg）に切り替えます ...');
    symErr = norm(A - A.', 'fro') / norm(A, 'fro');
    fprintf('Ku の非対称性（相対）：%.2e\n', symErr);
    if symErr > 1e-8
        error('Ku が対称でないため pcg が使えません。Ku.mat などを送ってください。');
    end
    [M1, M2] = makePreconditioner(A, N_disp);
    Z = zeros(N_disp, 2*nT);
    for j = 1:2*nT
        b = full(E(:, j));
        [zj, flag, relres, iter] = pcg(A, b, pcgTol, pcgMaxit, M1, M2);
        Z(:, j) = zj;
        fprintf('  右辺 %2d / %d：flag %d、相対残差 %.1e、反復 %d 回\n', j, 2*nT, flag, relres, iter);
        if flag ~= 0
            warning('右辺 %d が許容誤差まで収束しませんでした（flag %d）', j, flag);
        end
    end
    solver = sprintf('iterative (pcg, tol %.0e)', pcgTol);
end

%% 方向ごとに保存
fprintf('\n解き方：%s\n', solver);
fprintf('%-9s %12s %12s %12s %14s\n', '名前', 'sum TCP', 'sum Table', 'sum rel', '既存 Sd との差');
for k = 1:nT
    name = targets{k,1};  axisLab = char(idx2label(targets{k,2}));
    TCP_node = targets{k,3};  Table_node = targets{k,4};
    Sd_TCP   = full(Z(:,2*k-1)' * Kcc) * unitScale;
    Sd_Table = full(Z(:,2*k)'   * Kcc) * unitScale;
    Sd_rel   = Sd_TCP - Sd_Table;

    f = fullfile(coreDir, ['Sd_' name '.mat']);
    if isfile(f)
        S = load(f, 'Sd'); dstr = sprintf('%.2e', max(abs(Sd_rel(:) - S.Sd(:))));
    else
        dstr = '（ファイルなし）';
    end
    Sd_unit = unitStr;
    save(fullfile(coreDir, ['Sd_split_' name '.mat']), ...
        'Sd_TCP', 'Sd_Table', 'Sd_rel', 'Sd_unit', 'name', 'axisLab', 'TCP_node', 'Table_node', 'solver');
    fprintf('%-9s %+12.4g %+12.4g %+12.4g %14s\n', name, sum(Sd_TCP), sum(Sd_Table), sum(Sd_rel), dstr);
end
fprintf('\n合計時間 %.1f 分\n', toc(t0)/60);

%% 補助関数：前処理行列（不完全コレスキー分解、だめなら対角）
function [M1, M2] = makePreconditioner(A, n)
    try
        L = ichol(A, struct('type', 'ict', 'droptol', 1e-4, 'diagcomp', 1e-3));
        M1 = L;
        M2 = L.';
        disp('前処理：不完全コレスキー分解');
    catch
        d = full(diag(A));
        M1 = spdiags(d, 0, n, n);
        M2 = [];
        disp('前処理：対角（不完全コレスキー分解は失敗）');
    end
end