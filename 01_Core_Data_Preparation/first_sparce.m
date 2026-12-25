%% first_sparse.m
% first.m の疎行列版（MATLAB Online など、メモリが少ない環境でも動くようにしたもの）
%
% first.m との違いは 1 点だけ：
%   ・full() で密な行列に変換しない（疎行列のまま並べ替え・分割・保存する）
%     12 万 × 12 万の行列を密にすると約 115 GB になるため
% 計算の中身（並べ替え、Ku・Kc・Kt の取り出し）と、出力ファイルの名前は first.m と同じ。
% 疎行列のままでも、second_and_G_to_Sd.m と split_Sd_TCP_Table.m はそのまま動き、
% 結果も同じになる（decomposition は疎行列にも使え、むしろ速い）。
%
% 入力：../00_FEM_Export/stiff_coupled_mmf.txt, stiff_coupled.mapping
% 出力：../00_Core_Data/DO.mat, F.mat, Node.mat, MatrixEqn.mat, Ku.mat, Kc.mat, Kt.mat
% 必要な関数：mmread.m（パスが通っていること）

clear; clc;

scriptDir = fileparts(mfilename('fullpath'));
inputDir  = fullfile(scriptDir, '..', '00_FEM_Export');
outputDir = fullfile(scriptDir, '..', '00_Core_Data');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

t0 = tic;

%% 剛性行列の読み込み（疎行列のまま）
stiff = mmread(fullfile(inputDir, 'stiff_coupled_mmf.txt'));
if ~issparse(stiff)
    stiff = sparse(stiff);
end
fprintf('stiff：%d × %d、非ゼロ要素 %d 個（%.1f 秒）\n', size(stiff,1), size(stiff,2), nnz(stiff), toc(t0));

%% 自由度の対応（first.m と同じ）
mapping = readtable(fullfile(inputDir, 'stiff_coupled.mapping'), 'FileType', 'text');
DOFstr = string(mapping.Var3);                 % "UX", "UY", "UZ", "TEMP" など
DO = categorical(extractBefore(DOFstr, 3));    % "UX","UY","UZ","TE"
F  = categorical(extractAfter(DOFstr, 2));     % "","","","MP"
Node      = table2array(mapping(:,2));
MatrixEqn = table2array(mapping(:,1));

if numel(DO) ~= size(stiff,1)
    error('mapping の行数 %d と行列の大きさ %d が一致しません', numel(DO), size(stiff,1));
end

save(fullfile(outputDir, 'DO.mat'), 'DO');
save(fullfile(outputDir, 'F.mat'), 'F');
save(fullfile(outputDir, 'Node.mat'), 'Node');
save(fullfile(outputDir, 'MatrixEqn.mat'), 'MatrixEqn');

%% 並べ替え（変位を先、温度を後）と分割（first.m と同じ）
index      = (1:size(stiff,1))';
Temp_index = find(DO == 'TE');
Disp_index = setdiff(index, Temp_index);
New_index  = [Disp_index; Temp_index];
nD = numel(Disp_index);

New_stiff = stiff(New_index, New_index);
clear stiff

Ku = New_stiff(1:nD, 1:nD);          % 左上 [Ku]
Kc = New_stiff(1:nD, nD+1:end);      % 右上 [Kc]
Kt = New_stiff(nD+1:end, nD+1:end);  % 右下 [Kt]
clear New_stiff

fprintf('Ku：%d × %d（非ゼロ %d）、Kc：%d × %d（非ゼロ %d）、Kt：%d × %d（非ゼロ %d）\n', ...
    size(Ku,1), size(Ku,2), nnz(Ku), size(Kc,1), size(Kc,2), nnz(Kc), size(Kt,1), size(Kt,2), nnz(Kt));

save(fullfile(outputDir, 'Ku.mat'), 'Ku', '-v7.3');
save(fullfile(outputDir, 'Kc.mat'), 'Kc', '-v7.3');
save(fullfile(outputDir, 'Kt.mat'), 'Kt', '-v7.3');

fprintf('保存しました（合計 %.1f 秒）：DO, F, Node, MatrixEqn, Ku, Kc, Kt\n', toc(t0));