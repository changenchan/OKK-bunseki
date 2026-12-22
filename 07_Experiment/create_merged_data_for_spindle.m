function create_merged_data_for_spindle()
% create_merged_data_for_spindle  02 主軸回転実験の merged データを作る
%
%   raw_data フォルダの temperature / displacement の CSV を読み、
%   同じ階層に次の 3 ファイルを書き出す。
%
%     02_spindle_merged_data_pre.csv   運転前（測定位置で待機）  60 s ごと
%     02_spindle_merged_data_run.csv   運転中の測定（48 回）    変位の 1 s ごとの行をすべて
%     02_spindle_merged_data_cool.csv  運転後の冷却            60 s ごと
%
%   共通の手順
%     1. temperature をつなぎ、time 順に並べ、最後の行を捨てる
%     2. センサ ID を T1〜T398・M1〜M6 に付け替える
%     3. 温度の欠損を、センサごとに時間で線形補間して埋める
%     4. 変位が 5 本とも測定範囲内（飽和していない）の区間を見つける
%          最初の長い区間 = 運転前、途中の短い区間 = 測定（48 回）、
%          最後の長い区間 = 冷却
%
%   運転前・冷却（60 s ごと）
%     60 s ごとの時刻に最も近い温度の行を選び（time はその行の値）、
%     変位をその time に線形補間する（加熱実験と同じ作り方）
%
%   運転中の測定（1 s ごと）
%     変位の行はすべてそのまま使う。温度は時刻に補間せず、
%     time が最も近い温度の行の値をそのまま入れる

    rawDir    = fullfile(pwd, 'raw_data');
    outDir    = pwd;
    prefix    = '02_spindle';
    stepSec   = 60;         % 運転前・冷却の行の間隔 [s]
    satLimit  = 500;        % |変位| がこれ未満なら測定範囲内 [µm]（飽和値は約 ±900〜1040）
    nMeasure  = 48;         % 測定の回数（4 フェーズ × 12 サイクル）
    nPerPort  = [79 89 60 28 90 58];
    idStart   = [1 80 169 229 257 347];

    fprintf('\n===== %s =====\n', prefix);

    % ---- 温度 ----------------------------------------------------------
    [tHdr, tDat] = read_parts(rawDir, [prefix '_*_temperature_*.csv']);
    [~, ord] = sort(tDat(:,1));
    tDat = tDat(ord, :);
    tDat(end, :) = [];                                  % 最後の行を捨てる
    nTail = 0;                                          % まだ末尾に欠損があれば、なくなるまで捨てる
    while any(isnan(tDat(end, 2:end)))                  % （記録停止時の途中の巡回）
        tDat(end, :) = [];
        nTail = nTail + 1;
    end
    if nTail > 0
        fprintf('末尾の行に欠損があったため、さらに %d 行を捨てました。\n', nTail);
    end
    tTime = tDat(:,1);
    if any(diff(tTime) <= 0)
        error('temperature の time が単調増加になっていません。');
    end
    [idT, idM] = build_id_map(idStart, nPerPort);
    Traw = tDat(:, find_cols(tHdr, idT));
    Mraw = tDat(:, find_cols(tHdr, idM));
    Tval = fill_linear(tTime, Traw);
    Mval = fill_linear(tTime, Mraw);
    fprintf('温度: %d 行（最後の行を除いた後）、補間した欠損 %d 個\n', ...
        numel(tTime), sum(isnan(Traw(:))) + sum(isnan(Mraw(:))));

    % ---- 変位 ----------------------------------------------------------
    [dHdr, dDat] = read_parts(rawDir, [prefix '_*_displacement_*.csv']);
    [dTime, ord] = unique(dDat(:,1));
    dDat = dDat(ord, :);
    dNames = {'X_Lower', 'X_Higher', 'Y_Lower', 'Y_Higher', 'Z'};
    dCols  = zeros(1, numel(dNames));
    for j = 1:numel(dNames)
        c = find(strcmp(dHdr, dNames{j}));
        if numel(c) ~= 1
            error('displacement に列 %s がありません。', dNames{j});
        end
        dCols(j) = c;
    end
    D = dDat(:, dCols);

    % ---- 測定範囲内の区間を見つける ------------------------------------
    inRange = all(abs(D) < satLimit, 2);
    edges   = diff([0; inRange; 0]);
    segS    = find(edges == 1);          % 区間の最初の行
    segE    = find(edges == -1) - 1;     % 区間の最後の行
    nSeg    = numel(segS);
    if nSeg ~= nMeasure + 2
        error('測定範囲内の区間が %d 個あります（運転前 1 + 測定 %d + 冷却 1 = %d 個のはず）。', ...
            nSeg, nMeasure, nMeasure + 2);
    end
    if segS(1) ~= 1 || segE(end) ~= numel(dTime)
        error('運転前の区間が記録の最初から、冷却の区間が記録の最後まで続いていません。');
    end
    fprintf('区間: 運転前 1、測定 %d、冷却 1\n', nSeg - 2);

    names = [{'x_lower', 'x_higher', 'y_lower', 'y_higher', 'z'}, ...
             strcat('T', arrayfun(@num2str, 1:numel(idT), 'UniformOutput', false)), ...
             strcat('M', arrayfun(@num2str, 1:numel(idM), 'UniformOutput', false))];

    % ---- 運転前・冷却（60 s ごと） -------------------------------------
    parts = {'pre', 1; 'cool', nSeg};
    for p = 1:size(parts, 1)
        k  = parts{p, 2};
        t0 = dTime(segS(k));
        t1 = dTime(segE(k));
        [out, grid, idx] = make_60s(t0, t1, stepSec, tTime, Tval, Mval, dTime, D);
        validate_60s(parts{p,1}, out, grid, idx, tTime, Traw, Mraw, t0, t1, ...
                     dTime, D, satLimit, numel(idT), numel(idM));
        write_csv(fullfile(outDir, sprintf('%s_merged_data_%s.csv', prefix, parts{p,1})), ...
                  [{'time'}, names], out, 1);
    end

    % ---- 運転中の測定（1 s ごと） --------------------------------------
    rows = [];
    for k = 2:nSeg-1
        r = (segS(k):segE(k))';
        rows = [rows; r, repmat(k-1, numel(r), 1), dTime(r) - dTime(segS(k))]; %#ok<AGROW>
    end
    tRun = dTime(rows(:,1));
    iT   = nearest_rows(tTime, tRun);                     % 補間せず最も近い温度の行
    out  = [tRun, rows(:,2), rows(:,3), D(rows(:,1), :), Tval(iT, :), Mval(iT, :)];
    validate_run(out, rows, segS, segE, nMeasure, iT, tTime, Tval, Mval, ...
                 dTime, D, satLimit, numel(idT), numel(idM));
    write_csv(fullfile(outDir, sprintf('%s_merged_data_run.csv', prefix)), ...
              [{'time', 'meas_no', 't_since_arrival'}, names], out, 3);
end

% ========================================================================
function [out, grid, idx] = make_60s(t0, t1, stepSec, tTime, Tval, Mval, dTime, D)
% 区間 [t0, t1] の中で、60 s の倍数の時刻に最も近い温度の行を選び、変位を補間する
    lo   = max(t0, tTime(1));                            % 温度の記録がある範囲に限る
    hi   = min(t1, tTime(end));
    grid = (ceil(lo / stepSec) * stepSec : stepSec : hi)';
    idx  = nearest_rows(tTime, grid);
    keep = tTime(idx) >= t0 & tTime(idx) <= t1;          % 区間の外に出た行は使わない
    grid = grid(keep);
    idx  = idx(keep);
    tSel = tTime(idx);
    Dsel = interp1(dTime, D, tSel, 'linear');
    out  = [tSel, Dsel, Tval(idx, :), Mval(idx, :)];
end

% ------------------------------------------------------------------------
function idx = nearest_rows(t, q)
% q の各時刻に最も近い t の行番号。同じ距離なら前の行を選ぶ
    n  = numel(t);
    ip = interp1(t, (1:n)', q, 'previous');
    in = interp1(t, (1:n)', q, 'next');
    ip(q >= t(end)) = n;                     % 範囲外は端の行
    in(q <= t(1))   = 1;
    ip(isnan(ip)) = in(isnan(ip));
    in(isnan(in)) = ip(isnan(in));
    useNext = abs(t(in) - q) < abs(t(ip) - q);
    idx = ip;
    idx(useNext) = in(useNext);
end

% ========================================================================
function validate_60s(name, out, grid, idx, tTime, Traw, Mraw, t0, t1, ...
                      dTime, D, satLimit, nT, nM)
    fail = @(msg, varargin) error(['%s: 確認エラー: ' msg], name, varargin{:});
    if size(out, 2) ~= 6 + nT + nM, fail('列数が %d です。', size(out, 2)); end
    if isempty(out), fail('行がありません。'); end
    if any(~isfinite(out(:))), fail('NaN または Inf があります。'); end
    tSel = out(:, 1);
    if any(diff(tSel) <= 0), fail('time が単調増加になっていません。'); end
    if numel(unique(idx)) ~= numel(idx), fail('同じ温度の行が 2 回選ばれています。'); end
    if any(tSel < t0 | tSel > t1), fail('区間の外の時刻があります。'); end
    if any(abs(tSel - grid) > max(diff(tTime)) / 2 + 1e-9)
        fail('60 s ごとの時刻から離れすぎた行があります。');
    end
    check_temps(fail, out(:, 7:end), Traw(idx,:), Mraw(idx,:), nT);
    Dref = interp1(dTime, D, tSel, 'linear');
    if max(max(abs(out(:, 2:6) - Dref))) > 1e-9
        fail('変位が生データからの線形補間と一致しません。');
    end
    if any(any(abs(out(:, 2:6)) >= satLimit)), fail('測定範囲外の変位があります。'); end
    dts = diff(tSel);
    fprintf('%-5s: %d 行 × %d 列、%.0f〜%.0f s、行の間隔 %.1f〜%.1f s　確認 OK\n', ...
        name, size(out,1), size(out,2), tSel(1), tSel(end), min(dts), max(dts));
end

% ------------------------------------------------------------------------
function validate_run(out, rows, segS, segE, nMeasure, iT, tTime, Tval, Mval, ...
                      dTime, D, satLimit, nT, nM)
    fail = @(msg, varargin) error(['run: 確認エラー: ' msg], varargin{:});
    if size(out, 2) ~= 8 + nT + nM, fail('列数が %d です。', size(out, 2)); end
    if any(~isfinite(out(:))), fail('NaN または Inf があります。'); end
    if any(diff(out(:,1)) <= 0), fail('time が単調増加になっていません。'); end
    if ~isequal(unique(out(:,2))', 1:nMeasure), fail('meas_no が 1〜%d になっていません。', nMeasure); end
    nRow = segE(2:end-1) - segS(2:end-1) + 1;
    if any(nRow < 15 | nRow > 25)
        fail('1 回の測定の行数が 15〜25 行の範囲外です（%d〜%d 行）。', min(nRow), max(nRow));
    end
    % 変位は生データそのもの
    if ~isequal(out(:, 4:8), D(rows(:,1), :)), fail('変位が生データと一致しません。'); end
    if any(any(abs(out(:, 4:8)) >= satLimit)), fail('測定範囲外の変位があります。'); end
    % 温度は最も近い行の値そのもの（補間していない）
    if ~isequal(out(:, 9:8+nT), Tval(iT, :)) || ~isequal(out(:, 9+nT:end), Mval(iT, :))
        fail('温度が最も近い温度の行の値と一致しません。');
    end
    if any(abs(tTime(iT) - out(:,1)) > max(diff(tTime)) / 2 + 1e-9)
        fail('温度の行の時刻が変位の時刻から離れすぎています。');
    end
    if any(any(out(:, 9:end) < -40 | out(:, 9:end) > 125))
        fail('温度に -40〜125 °C の範囲外の値があります。');
    end
    fprintf('run  : %d 行 × %d 列、測定 %d 回（1 回 %d〜%d 行）　確認 OK\n', ...
        size(out,1), size(out,2), nMeasure, min(nRow), max(nRow));
end

% ------------------------------------------------------------------------
function check_temps(fail, TM, rawT, rawM, nT)
% 補間していない温度が生データのまま入っているか、温度の範囲は妥当か
    raw = [rawT, rawM];
    ok  = ~isnan(raw);
    if any(TM(ok) ~= raw(ok)), fail('補間していない温度が生データと一致しません。'); end
    if any(TM(:) < -40 | TM(:) > 125), fail('温度に -40〜125 °C の範囲外の値があります。'); end
    if size(TM, 2) ~= nT + size(rawM, 2), fail('温度の列数が合いません。'); end
end

% ========================================================================
function [hdr, dat] = read_parts(rawDir, pattern)
    files = dir(fullfile(rawDir, pattern));
    if isempty(files)
        error('raw_data に %s が見つかりません。', pattern);
    end
    [~, ord] = sort({files.name});
    files = files(ord);
    hdr = {};
    dat = [];
    for i = 1:numel(files)
        f = fullfile(rawDir, files(i).name);
        fid = fopen(f, 'r');
        line = fgetl(fid);
        fclose(fid);
        h = strtrim(strsplit(line, ','));
        if isempty(hdr)
            hdr = h;
        elseif ~isequal(hdr, h)
            error('%s のヘッダが 1 つ目のファイルと違います。', files(i).name);
        end
        d = readmatrix(f, 'NumHeaderLines', 1, 'Delimiter', ',');
        if size(d, 2) < numel(hdr)
            d(:, end+1:numel(hdr)) = NaN;
        end
        dat = [dat; d]; %#ok<AGROW>
        fprintf('  読込: %s（%d 行）\n', files(i).name, size(d, 1));
    end
end

% ------------------------------------------------------------------------
function [idT, idM] = build_id_map(idStart, nPerPort)
    idM = idStart(:)';
    idT = [];
    for p = 1:numel(idStart)
        idT = [idT, idStart(p)+1 : idStart(p)+nPerPort(p)-1]; %#ok<AGROW>
    end
end

% ------------------------------------------------------------------------
function cols = find_cols(hdr, ids)
    cols = zeros(1, numel(ids));
    for j = 1:numel(ids)
        c = find(strcmp(hdr, sprintf('sensor%d', ids(j))));
        if numel(c) ~= 1
            error('temperature に列 sensor%d がありません。', ids(j));
        end
        cols(j) = c;
    end
end

% ------------------------------------------------------------------------
function X = fill_linear(t, X)
% 列ごとに、時間について線形補間して NaN を埋める
    for c = 1:size(X, 2)
        bad = isnan(X(:, c));
        if ~any(bad), continue; end
        ok = ~bad;
        if sum(ok) < 2
            error('値が 2 点未満の列があります（%d 列目）。', c);
        end
        X(bad, c) = interp1(t(ok), X(ok, c), t(bad), 'linear');
        if any(isnan(X(:, c)))
            error('%d 列目の先頭または末尾に欠損があり、線形補間で埋まりません。', c);
        end
    end
end

% ------------------------------------------------------------------------
function write_csv(file, names, M, nIntCols)
% 先頭 nIntCols 列のうち time は小数 3 桁、meas_no は整数、t_since_arrival は 3 桁
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', strjoin(names, ','));
    if nIntCols == 3
        head = '%.3f,%d,%.3f';
    else
        head = '%.3f';
    end
    fmt = [head, repmat(',%.6f', 1, size(M, 2) - nIntCols), '\n'];
    fprintf(fid, fmt, M');
    fclose(fid);
    fprintf('保存: %s\n', file);
end