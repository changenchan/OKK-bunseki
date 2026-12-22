function plot_displacement(expNo)
% plot_displacement  merged データの変位を図にする
%
%   plot_displacement        実行すると実験番号を聞く（01 / 02 / 04）
%   plot_displacement('04')  番号を指定して実行
%
%   縦軸はいずれも基準からの変位の変化量 [µm]。
%
%   01・04（加熱実験）  0X_heating_merged_data.csv を読む
%       - X（lower・higher）、Y（lower・higher）、Z の 3 段
%       - 基準（0）は最初の行。横軸は記録開始からの経過時間 [h]
%       - 加熱区間ごとに背景の色を変える（区間は下の heating_phases で定義）
%
%   02（主軸回転実験）  run・cool の 2 ファイルを読む（運転前 pre は使わない）
%       - 各測定のうち、測定位置に着いてから 6〜15 s の行だけを使う（それ以外は無効）
%       - 基準（0）は 1 回目の測定の 6〜15 s の平均
%       - 図 1：x_lower / x_higher / y_lower / y_higher / z の 5 段。横軸は経過時間 [h]
%               各測定は 6〜15 s の平均を 1 点とし、縦棒で最小〜最大を示す。冷却は線
%       - 図 2：48 回の 6〜15 s を時間の順に同じ幅で横につなげて並べる（5 段）
%       - どちらもフェーズ（主軸回転数）ごとに背景の色を変える

    dataDir = pwd;      % merged データのあるフォルダ

    if nargin < 1 || isempty(expNo)
        expNo = input('実験番号を入力してください（01 / 02 / 04）: ', 's');
    end
    if isnumeric(expNo)
        expNo = sprintf('%02d', expNo);
    end
    expNo = strtrim(expNo);
    if numel(expNo) == 1
        expNo = ['0' expNo];
    end

    switch expNo
        case {'01', '04'}
            plot_heating(dataDir, expNo);
        case '02'
            plot_spindle(dataDir, expNo);
        otherwise
            error('実験番号 %s には対応していません（01 / 02 / 04）。', expNo);
    end
end

% ========================================================================
function [tEdge, labels] = heating_phases(expNo)
% 加熱区間の境界（記録開始からの秒）と名前
%   時刻は記録PCの時計（同じ日の中なので「時・分・秒」の差で計算する）。
%   加熱の開始・切り替え・終了は、変位の変化から読み取った時刻。
    sec = @(h, m, s) h * 3600 + m * 60 + s;
    switch expNo
        case '01'
            % 記録開始 11:16:22.288。11:30 から 1 時間ずつ 10 区間、21:30 に終了
            tEdge = sec(11, 30, 0) + 3600 * (0:10) - sec(11, 16, 22.288);
            labels = arrayfun(@(k) sprintf('区間%d', k), 1:10, 'UniformOutput', false);
        case '04'
            % 記録開始 09:15:13.864。ヒーター1 → 9・10 → 6 を 3 時間ずつ（9:25〜18:25）
            tEdge = sec(9, 25, 0) + 3 * 3600 * (0:3) - sec(9, 15, 13.864);
            labels = {'ヒーター1', 'ヒーター9・10', 'ヒーター6'};
    end
end

% ========================================================================
function plot_heating(dataDir, expNo)
    f = find_one(dataDir, sprintf('%s_*_merged_data.csv', expNo));
    [hdr, M] = read_csv(f);
    t = col(hdr, M, 'time') / 3600;
    D = get_disp(hdr, M);
    D = D - D(1, :);                       % 最初の行からの変化量

    [tEdge, labels] = heating_phases(expNo);
    tEdge = tEdge / 3600;
    groups = {[1 2], [3 4], 5};
    gname  = {'X', 'Y', 'Z'};

    fig = new_figure(f, [100 100 1000 750]);
    for k = 1:3
        ax = subplot(3, 1, k);
        hold(ax, 'on');
        yl = pad_range(D(:, groups{k}));
        shade(ax, tEdge, yl, phase_colors(numel(labels)));
        h = zeros(1, numel(groups{k}));
        for i = 1:numel(groups{k})
            j = groups{k}(i);
            h(i) = plot(ax, t, D(:, j), '-', 'LineWidth', 1.2, 'Color', ch_color(j));
        end
        style_axes(ax, [min(t) max(t)], yl, sprintf('%s 変位の変化 [\\mum]', gname{k}));
        legend(ax, h, ch_names(groups{k}), 'Location', 'best');
        if k == 1
            put_labels(ax, tEdge, labels, yl);
        end
    end
    xlabel(ax, '経過時間 [h]');
end

% ========================================================================
function plot_spindle(dataDir, expNo)
    tWin = [6 15];                         % 使う区間：測定位置に着いてからの秒
    fRun  = find_one(dataDir, sprintf('%s_*_merged_data_run.csv',  expNo));
    fCool = find_one(dataDir, sprintf('%s_*_merged_data_cool.csv', expNo));
    [hR, R] = read_csv(fRun);
    [hC, C] = read_csv(fCool);

    meas = col(hR, R, 'meas_no');
    tArr = col(hR, R, 't_since_arrival');
    ok   = tArr >= tWin(1) & tArr <= tWin(2);       % 有効な行
    meas = meas(ok);
    tArr = tArr(ok);
    tR   = col(hR, R(ok, :), 'time') / 3600;
    DR   = get_disp(hR, R(ok, :));
    tC   = col(hC, C, 'time') / 3600;
    DC   = get_disp(hC, C);

    nMeas = max(meas);
    D0 = mean(DR(meas == 1, :), 1);        % 基準：1 回目の測定の 6〜15 s の平均
    DR = DR - D0;
    DC = DC - D0;

    % 測定ごとの平均・最小・最大と時刻
    tM = zeros(nMeas, 1);  mu = zeros(nMeas, 5);  lo = mu;  hi = mu;
    for m = 1:nMeas
        r = meas == m;
        tM(m) = mean(tR(r));
        mu(m, :) = mean(DR(r, :), 1);
        lo(m, :) = min(DR(r, :), [], 1);
        hi(m, :) = max(DR(r, :), [], 1);
    end

    % フェーズの境界（12 回ごと）
    rpm = {'2000 min^{-1}', '4000 min^{-1}', '6000 min^{-1}', '8000 min^{-1}'};
    edgeH = zeros(1, 5);
    edgeH(1) = tM(1) - (tM(2) - tM(1)) / 2;
    for i = 1:3
        edgeH(i+1) = (tM(12*i) + tM(12*i+1)) / 2;
    end
    edgeH(5) = tC(1);
    cols = phase_colors(4);
    names = {'x\_lower', 'x\_higher', 'y\_lower', 'y\_higher', 'z'};

    % ---- 図 1：全体の時間変化（5 段） ----------------------------------
    new_figure(fRun, [100 50 1000 900]);
    for j = 1:5
        ax = subplot(5, 1, j);
        hold(ax, 'on');
        yl = pad_range([lo(:, j); hi(:, j); DC(:, j)]);
        shade(ax, edgeH, yl, cols);
        c = ch_color(j);
        for m = 1:nMeas
            plot(ax, [tM(m) tM(m)], [lo(m, j) hi(m, j)], '-', 'Color', c);
        end
        plot(ax, tM, mu(:, j), '-o', 'Color', c, 'MarkerSize', 3, 'MarkerFaceColor', c);
        plot(ax, tC, DC(:, j), '-', 'Color', c, 'LineWidth', 1.2);
        style_axes(ax, [edgeH(1), max(tC)], yl, '[\mum]');
        title(ax, names{j});
        if j == 1
            put_labels(ax, [edgeH, max(tC)], [rpm, {'冷却'}], yl);
        end
    end
    xlabel(ax, '経過時間 [h]');

    % ---- 図 2：測定中 6〜15 s を横につなげる（5 段） --------------------
    % 測定 m の点は、横軸 [m-1, m] の中の 0.1〜0.9 の位置に、着いてからの時間に比例して置く
    x = (meas - 1) + 0.1 + 0.8 * (tArr - tWin(1)) / (tWin(2) - tWin(1));
    fig2 = figure('Name', [expNo ' 測定中の動き'], 'Color', 'w', 'Position', [150 50 1200 900]);
    for j = 1:5
        ax = subplot(5, 1, j);
        hold(ax, 'on');
        yl = pad_range(DR(:, j));
        shade(ax, [0 12 24 36 48], yl, cols);
        for m = 1:nMeas - 1
            plot(ax, [m m], yl, '-', 'Color', [0.75 0.75 0.75]);
        end
        c = ch_color(j);
        for m = 1:nMeas
            r = meas == m;
            plot(ax, x(r), DR(r, j), '.-', 'Color', c, 'MarkerSize', 7);
        end
        style_axes(ax, [0 nMeas], yl, '[\mum]');
        set(ax, 'XTick', (1:nMeas) - 0.5, 'XTickLabel', arrayfun(@num2str, 1:nMeas, 'UniformOutput', false), ...
                'XGrid', 'off', 'FontSize', 8);
        title(ax, names{j});
        if j == 1
            put_labels(ax, [0 12 24 36 48], rpm, yl);
        end
    end
    xlabel(ax, sprintf('測定番号（各測定の %d〜%d s を左から右へ）', tWin(1), tWin(2)));
    figure(fig2);
end

% ========================================================================
% 共通の部品
function shade(ax, edges, yl, cols)
% edges(i)〜edges(i+1) の背景を cols(i,:) で塗る
    for i = 1:numel(edges) - 1
        patch(ax, [edges(i) edges(i+1) edges(i+1) edges(i)], [yl(1) yl(1) yl(2) yl(2)], ...
              cols(i, :), 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end

function put_labels(ax, edges, labels, yl)
% 区間の名前を図の上端に書く
    for i = 1:numel(labels)
        text(ax, (edges(i) + edges(i+1)) / 2, yl(2), labels{i}, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
end

function cols = phase_colors(n)
% 区間の背景色（白と混ぜた薄い色）。隣り合う区間が似た色にならない並び
    base = [0.00 0.45 0.74;    % 1 青
            0.47 0.67 0.19;    % 2 緑
            0.49 0.18 0.56;    % 3 紫
            0.85 0.33 0.10;    % 4 橙
            0.30 0.75 0.93;    % 5 水色
            0.64 0.08 0.18;    % 6 赤
            0.50 0.50 0.50;    % 7 灰
            0.93 0.69 0.13;    % 8 黄
            0.00 0.60 0.50;    % 9 青緑
            0.90 0.40 0.70];   % 10 桃
    cols = 0.92 + 0.08 * base(1:n, :);      % 白に近づける（白 92 %）
end

function style_axes(ax, xl, yl, ylab)
    xlim(ax, xl);
    ylim(ax, yl);
    grid(ax, 'on');
    box(ax, 'on');
    set(ax, 'Layer', 'top');
    ylabel(ax, ylab);
end

function yl = pad_range(v)
    v = v(:);
    lo = min(v);
    hi = max(v);
    pad = 0.08 * max(hi - lo, 1);
    yl = [lo - pad, hi + pad];
end

function n = ch_names(j)
    nm = {'x\_lower', 'x\_higher', 'y\_lower', 'y\_higher', 'z'};
    n = nm(j);
end

function c = ch_color(j)
    lower  = [0.00 0.45 0.74];
    higher = [0.85 0.33 0.10];
    cs = {lower, higher, lower, higher, [0.20 0.20 0.20]};
    c = cs{j};
end

function fig = new_figure(f, pos)
    [~, name] = fileparts(f);
    name = regexprep(name, '_merged_data.*$', '');
    fig = figure('Name', name, 'Color', 'w', 'Position', pos);
    sgtitle(strrep(name, '_', '\_'));
end

function D = get_disp(hdr, M)
    names = {'x_lower', 'x_higher', 'y_lower', 'y_higher', 'z'};
    D = zeros(size(M, 1), numel(names));
    for j = 1:numel(names)
        D(:, j) = col(hdr, M, names{j});
    end
end

function v = col(hdr, M, name)
    c = find(strcmp(hdr, name));
    if numel(c) ~= 1
        error('列 %s がありません。', name);
    end
    v = M(:, c);
end

function f = find_one(dataDir, pattern)
    files = dir(fullfile(dataDir, pattern));
    if numel(files) ~= 1
        error('%s に合うファイルが %d 個あります（1 個のはず）。', pattern, numel(files));
    end
    f = fullfile(dataDir, files(1).name);
end

function [hdr, M] = read_csv(f)
    fid = fopen(f, 'r');
    line = fgetl(fid);
    fclose(fid);
    hdr = strtrim(strsplit(line, ','));
    M = readmatrix(f, 'NumHeaderLines', 1, 'Delimiter', ',');
end