function create_merged_data_for_heating()
% create_merged_data  01・04 の加熱実験について merged データを作る
%
%   raw_data フォルダの temperature / displacement の CSV を読み、
%   同じ階層に 0X_heating_merged_data.csv を書き出す。
%
%   手順
%     1. temperature_00N.csv をつなぎ、time の順に並べる
%     2. 最後の行を捨てる（記録停止時の途中の巡回）
%     3. センサ ID を T1〜T398・M1〜M6 に付け替える
%     4. 各列を時間で線形補間して NaN をなくす
%     5. 60 s ごとの時刻に最も近い行を選ぶ（time はその行の値のまま）
%     6. displacement を選んだ行の time に線形補間して入れる
%
%   出力の列
%     time, x_lower, x_higher, y_lower, y_higher, z, T1..T398, M1..M6

    rawDir  = fullfile(pwd, 'raw_data');
    outDir  = pwd;
    stepSec = 60;     % 行を選ぶ間隔 [s]

    % 系統ごとのセンサ数（先頭が master）
    nPerPort = [79 89 60 28 90 58];

    % 実験ごとの各系統の ID 開始番号（01 だけ Port5・Port6 が 1 つずれている）
    exps = struct( ...
        'prefix',  {'01_heating', '04_heating'}, ...
        'idStart', {[1 80 169 229 258 348], [1 80 169 229 257 347]});

    for k = 1:numel(exps)
        make_one(exps(k).prefix, exps(k).idStart, nPerPort, rawDir, outDir, stepSec);
    end
end

% ------------------------------------------------------------------------
function make_one(prefix, idStart, nPerPort, rawDir, outDir, stepSec)
    fprintf('\n===== %s =====\n', prefix);

    % ---- 1. 温度を読む・つなぐ -----------------------------------------
    [tHdr, tDat] = read_parts(rawDir, [prefix '_*_temperature_*.csv']);
    [~, ord] = sort(tDat(:,1));
    tDat = tDat(ord, :);

    % ---- 2. 最後の行を捨てる ------------------------------------------
    tDat(end, :) = [];
    tTime = tDat(:,1);
    if any(diff(tTime) <= 0)
        error('%s: temperature の time が単調増加になっていません。', prefix);
    end

    % ---- 3. ID → T / M -----------------------------------------------
    [idT, idM] = build_id_map(idStart, nPerPort);       % 398 個, 6 個
    colT = find_cols(tHdr, idT, prefix);
    colM = find_cols(tHdr, idM, prefix);
    Tval = tDat(:, colT);
    Mval = tDat(:, colM);

    % ---- 4. 線形補間で NaN をなくす -----------------------------------
    nNaN = sum(isnan(Tval(:))) + sum(isnan(Mval(:)));
    Traw = Tval;                                      % 確認用に補間前を残す
    Mraw = Mval;
    Tval = fill_linear(tTime, Tval, prefix);
    Mval = fill_linear(tTime, Mval, prefix);
    fprintf('温度: %d 行（最後の行を除いた後）、補間した欠損 %d 個\n', numel(tTime), nNaN);

    % ---- 5. 60 s ごとに最も近い行を選ぶ -------------------------------
    grid = (stepSec:stepSec:tTime(end))';
    idx  = nearest_rows(tTime, grid);   % 同じ距離なら前の行
    tSel = tTime(idx);
    Tsel = Tval(idx, :);
    Msel = Mval(idx, :);

    % ---- 6. 変位を読み、選んだ時刻に線形補間 --------------------------
    [dHdr, dDat] = read_parts(rawDir, [prefix '_*_displacement_*.csv']);
    [dTime, ord] = unique(dDat(:,1));        % 並べ替えと重複除去
    dDat = dDat(ord, :);
    dNames = {'X_Lower', 'X_Higher', 'Y_Lower', 'Y_Higher', 'Z'};
    dCols  = zeros(1, numel(dNames));
    for j = 1:numel(dNames)
        c = find(strcmp(dHdr, dNames{j}));
        if numel(c) ~= 1
            error('%s: displacement に列 %s がありません。', prefix, dNames{j});
        end
        dCols(j) = c;
    end
    Dsel = interp1(dTime, dDat(:, dCols), tSel, 'linear');
    if any(isnan(Dsel(:)))
        error('%s: 変位の記録範囲外の時刻があります。', prefix);
    end

    % ---- 保存前の確認 --------------------------------------------------
    out = [tSel, Dsel, Tsel, Msel];
    validate_output(prefix, out, grid, tTime, Traw(idx,:), Mraw(idx,:), ...
                    Tsel, Msel, Traw, Tval, dTime, dDat(:, dCols), Dsel, ...
                    numel(idT), numel(idM));
    dts = diff(tSel);
    fprintf('出力: %d 行 × %d 列、行の間隔 %.1f〜%.1f s\n', ...
        size(out,1), size(out,2), min(dts), max(dts));

    % ---- 書き出し ------------------------------------------------------
    names = [{'time', 'x_lower', 'x_higher', 'y_lower', 'y_higher', 'z'}, ...
             strcat('T', arrayfun(@num2str, 1:numel(idT), 'UniformOutput', false)), ...
             strcat('M', arrayfun(@num2str, 1:numel(idM), 'UniformOutput', false))];
    outFile = fullfile(outDir, [prefix '_merged_data.csv']);
    write_csv(outFile, names, out);
    fprintf('保存: %s\n', outFile);
end

% ------------------------------------------------------------------------
function [hdr, dat] = read_parts(rawDir, pattern)
% pattern に合うファイルを名前順（_001, _002, …）に読み、縦につなぐ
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
        if size(d, 2) < numel(hdr)                 % 末尾の列がすべて空のとき
            d(:, end+1:numel(hdr)) = NaN;
        end
        dat = [dat; d]; %#ok<AGROW>
        fprintf('  読込: %s（%d 行）\n', files(i).name, size(d, 1));
    end
end

% ------------------------------------------------------------------------
function [idT, idM] = build_id_map(idStart, nPerPort)
% 各系統の先頭が master、残りが通し番号の T
    idM = idStart(:)';
    idT = [];
    for p = 1:numel(idStart)
        idT = [idT, idStart(p)+1 : idStart(p)+nPerPort(p)-1]; %#ok<AGROW>
    end
end

% ------------------------------------------------------------------------
function cols = find_cols(hdr, ids, prefix)
    cols = zeros(1, numel(ids));
    for j = 1:numel(ids)
        c = find(strcmp(hdr, sprintf('sensor%d', ids(j))));
        if numel(c) ~= 1
            error('%s: temperature に列 sensor%d がありません。', prefix, ids(j));
        end
        cols(j) = c;
    end
end

% ------------------------------------------------------------------------
function X = fill_linear(t, X, prefix)
% 列ごとに、時間について線形補間して NaN を埋める
    for c = 1:size(X, 2)
        bad = isnan(X(:, c));
        if ~any(bad), continue; end
        ok = ~bad;
        if sum(ok) < 2
            error('%s: 値が 2 点未満の列があります（%d 列目）。', prefix, c);
        end
        X(bad, c) = interp1(t(ok), X(ok, c), t(bad), 'linear');
        if any(isnan(X(:, c)))
            % 先頭・末尾の欠損は線形補間では埋まらない → 止めて知らせる
            error('%s: %d 列目の先頭または末尾に欠損があり、線形補間で埋まりません。', prefix, c);
        end
    end
end

% ------------------------------------------------------------------------
function write_csv(file, names, M)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', strjoin(names, ','));
    fmt = ['%.3f', repmat(',%.6f', 1, size(M, 2) - 1), '\n'];
    fprintf(fid, fmt, M');
    fclose(fid);
end

% ------------------------------------------------------------------------
function idx = nearest_rows(t, grid)
% grid の各時刻に最も近い t の行番号。同じ距離なら前の行を選ぶ
    n  = numel(t);
    ip = interp1(t, (1:n)', grid, 'previous');   % grid 以下で最も近い行
    in = interp1(t, (1:n)', grid, 'next');       % grid 以上で最も近い行
    ip(isnan(ip)) = in(isnan(ip));
    in(isnan(in)) = ip(isnan(in));
    useNext = abs(t(in) - grid) < abs(t(ip) - grid);
    idx = ip;
    idx(useNext) = in(useNext);
    idx = unique(idx(~isnan(idx)));
end

% ------------------------------------------------------------------------
function validate_output(prefix, out, grid, tTime, rawTsel, rawMsel, ...
                         Tsel, Msel, Traw, Tfill, dTime, dRaw, Dsel, nT, nM)
% 保存前に出力の妥当性を確認する。1 つでも外れたら error で止める
    fail = @(msg, varargin) error(['%s: 確認エラー: ' msg], prefix, varargin{:});

    % 1. 大きさ
    if size(out, 2) ~= 6 + nT + nM
        fail('列数が %d です（%d のはず）。', size(out, 2), 6 + nT + nM);
    end
    if size(out, 1) ~= numel(grid)
        fail('行数が %d です（60 s ごとの時刻は %d 個）。', size(out, 1), numel(grid));
    end

    % 2. NaN・Inf がない
    if any(~isfinite(out(:)))
        fail('出力に NaN または Inf があります。');
    end

    % 3. time：単調増加で、各行が 60 s ごとの時刻に最も近い行になっている
    tSel = out(:, 1);
    if any(diff(tSel) <= 0)
        fail('time が単調増加になっていません。');
    end
    halfGap = max(diff(tTime)) / 2;
    if any(abs(tSel - grid) > halfGap + 1e-9)
        fail('60 s ごとの時刻から %.2f s 以上離れた行があります。', halfGap);
    end

    % 4. 補間していない温度は、生データの値がそのまま入っている
    okT = ~isnan(rawTsel);
    okM = ~isnan(rawMsel);
    if any(Tsel(okT) ~= rawTsel(okT)) || any(Msel(okM) ~= rawMsel(okM))
        fail('補間していない温度の値が生データと一致しません。');
    end

    % 5. 補間した温度は、前後の測定値の間に入っている
    for c = 1:size(Traw, 2)
        bad = find(isnan(Traw(:, c)));
        if isempty(bad), continue; end
        good = find(~isnan(Traw(:, c)));
        lo = Traw(good(interp1(good, 1:numel(good), bad, 'previous')), c);
        hi = Traw(good(interp1(good, 1:numel(good), bad, 'next')), c);
        v  = Tfill(bad, c);
        if any(v < min(lo, hi) - 1e-9 | v > max(lo, hi) + 1e-9)
            fail('T%d の補間値が前後の測定値の範囲から外れています。', c);
        end
    end

    % 6. 温度の値の範囲（記録プログラムの有効範囲 -40〜125 °C）
    tempAll = [Tsel(:); Msel(:)];
    if any(tempAll < -40 | tempAll > 125)
        fail('温度に -40〜125 °C の範囲外の値があります。');
    end

    % 7. 変位：生データから線形補間した値になっている
    Dref = interp1(dTime, dRaw, tSel, 'linear');
    if max(abs(Dsel(:) - Dref(:))) > 1e-9
        fail('変位の値が生データからの線形補間と一致しません。');
    end
    if any(any(Dsel < min(dRaw, [], 1) | Dsel > max(dRaw, [], 1)))
        fail('変位に生データの範囲外の値があります。');
    end

    fprintf('確認 OK（大きさ・NaN・time・温度の元値と補間値・温度範囲・変位）\n');
end