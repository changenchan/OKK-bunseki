% cut_04_heating_6h  04_heating の merged データを、加熱終了から 6 時間で打ち切る（一時的な処理）
%
%   入力: 04_heating_merged_data.csv
%   出力: 04_heating_merged_data_cut6h.csv（元のファイルは変更しない）
%
%   加熱終了は記録PCの時計で 2026/12/19 18:25:00（変位の変化から読み取った時刻）。
%   記録開始は 2026/12/19 09:15:13.864（events.log の START 行）。
%   time（記録開始からの秒）が「加熱終了 + 6 h」以下の行だけを残す。
%   残す行は元のファイルの文字列をそのまま書き出す（数値の書き直しはしない）。

inFile  = '04_heating_merged_data.csv';
outFile = '04_heating_merged_data_cut6h.csv';

tStart  = datetime(2026, 12, 19,  9, 15, 13.864);
tHeatEnd = datetime(2026, 12, 19, 18, 25, 0);
keepHours = 6;

tCut = seconds(tHeatEnd - tStart) + keepHours * 3600;   % [s]

lines = splitlines(strtrim(fileread(inFile)));
header = lines{1};
body   = lines(2:end);
t = cellfun(@(s) str2double(extractBefore(s, ',')), body);
if any(isnan(t)) || any(diff(t) <= 0)
    error('time 列が読めないか、単調増加になっていません。');
end

keep = t <= tCut;
fid = fopen(outFile, 'w');
fprintf(fid, '%s\n', header);
fprintf(fid, '%s\n', body{keep});
fclose(fid);

fprintf('加熱終了 %.0f s（%.2f h）、打ち切り %.0f s（%.2f h）\n', ...
    tCut - keepHours*3600, (tCut - keepHours*3600)/3600, tCut, tCut/3600);
fprintf('%d 行 → %d 行（最後の行の time = %.3f s）\n', numel(body), sum(keep), t(find(keep, 1, 'last')));
fprintf('保存: %s\n', fullfile(pwd, outFile));