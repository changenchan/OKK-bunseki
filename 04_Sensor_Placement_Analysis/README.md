# Sensor Placement Analysis — Results README

## 1. 概要

本フォルダには、`main_analysis.m`によって実行された、工作機械の熱変位推定に関するセンサ配置解析結果を保存しています。

解析対象はX・Y・Zの3方向で、各方向について40点のセンサ配置を21種類の重み係数λで評価しています。

- **全配置の数値解析：** X・Y・Z × 21種類 = 63配置
- **代表配置の詳細解析：** 各方向のλ = 0、0.50、1.00（合計9配置）
- **実測データ解析：** 温度変化・X/Y/Z方向の実測変位
- **配置手法比較：** `compare.enabled = false`のため今回は実行しない

各結果はCSVとPNGで保存されています。

---

## 2. フォルダ構成

```text
Results/
│
├── README.md
├── analysis_config.mat
│
├── x/
│   ├── All_21_Lambdas/
│   └── Representative_3/
│       ├── lambda_0.00/
│       │   ├── CSV/
│       │   └── Figures/
│       ├── lambda_0.50/
│       │   ├── CSV/
│       │   └── Figures/
│       └── lambda_1.00/
│           ├── CSV/
│           └── Figures/
│
├── y/                    （xと同じ構成）
├── z/                    （xと同じ構成）
│
├── Experimental_Data/
└── Cross_Axis_Comparison/
```

## 3. 最初に参照するファイル

| 確認したい内容 | 参照先 |
|---|---|
| 全63配置の解析結果を一覧で比較 | `Cross_Axis_Comparison/all_axes_summary.csv` |
| X方向のλによる性能変化 | `x/All_21_Lambdas/lambda_overview.png` |
| Y方向のλによる性能変化 | `y/All_21_Lambdas/lambda_overview.png` |
| Z方向のλによる性能変化 | `z/All_21_Lambdas/lambda_overview.png` |
| X/Y/ZのRMSE比較 | `Cross_Axis_Comparison/all_axes_rmse.png` |
| X/Y/ZのC–R関係 | `Cross_Axis_Comparison/all_axes_CR.png` |
| 特定配置の実測値と推定値 | `各方向/Representative_3/lambda_*/Figures/01_estimation.png` |
| 特定配置のセンサ位置 | `各方向/Representative_3/lambda_*/Figures/05_sensor_placement_3d.png` |
| 実測温度・変位 | `Experimental_Data/` |

---

## 4. All_21_Lambdas — 全21配置の解析

各方向のλ = 0～1（0.05刻み）について、すべての配置の数値結果を保存しています。

### 4.1 主要ファイル

| ファイル | 内容 |
|---|---|
| `summary.csv` | C、R、RMSE、相関係数、時間・空間評価指標などの一覧 |
| `sensor_metrics.csv` | 各配置における40個のセンサの感度重み・寄与量 |
| `spatial_metrics.csv` | 各センサの担当FEM節点領域、Sdの正負、相殺度、空間的広がり |
| `temporal_metrics.csv` | 指定時間窓ごとのRMSE・Bias・相関係数 |
| `thermal_phase_metrics.csv` | 平均温度の上昇・下降・安定時における推定精度 |
| `selected_times.csv` | 詳細解析に用いる手動指定時刻 |
| `selected_time_sensor_contributions.csv` | 指定時刻における各センサの変位寄与量 |
| `estimation_timeseries.csv` | 全配置の実測変位・推定変位・残差の時系列 |
| `global_sensitivity.csv` | FEM全節点の温度感度Sdの統計 |
| `sensitivity_cumulative.csv` | 感度の大きい節点から並べた累積寄与率 |

### 4.2 主な評価指標

| 指標 | 意味 | 参照方法 |
|---|---|---|
| `Lambda` | 配置探索時の重み係数 | 0～1で比較 |
| `C` | 温度感度情報の保持に関する評価指標 | 大きいほど良い |
| `R` | センサ感度の偏りに関する評価指標 | 大きいほど良い |
| `J` | `λC + (1−λ)R` | GAの目的関数 |
| `RMSE` | 推定変位と実測変位の二乗平均平方根誤差 | 小さいほど良い |
| `MAE` | 平均絶対誤差 | 小さいほど良い |
| `Bias` | 推定値−実測値の平均 | 0に近いほど良い |
| `Corr` | 推定値と実測値の相関係数 | 1に近いほど良い |
| `OppositeFraction` | 実測変位と推定変位の変化方向が逆になるサンプルの割合 | 小さいほど良い |
| `MeanCrossSensorCancelRatio` | センサ寄与量の正負の相殺度を表す比率 | 1に近いほど相殺が少ない |
| `Top20pctRegionShare` | 感度絶対値の上位20%のセンサ領域が占める割合 | 感度集中の程度を評価 |
| `BestLagSamples` | 相互相関が最大となる時間ずれ | 0に近いほど遅れが少ない |
| `MeanRegionRMSRadius` | 各センサが担当するFEM節点領域の空間的広がり | 空間分割の特徴を評価 |

**注意：** CとRは配置探索時の評価指標であり、RMSEは実測変位に対する推定精度です。CやRが高いことが、必ずしもRMSEの低下を保証するわけではありません。

---

## 5. Representative_3 — 代表3配置の詳細解析

各方向についてλ = 0、0.50、1.00の3配置を詳しく解析しています。

各`lambda_*/`フォルダには`CSV/`と`Figures/`があります。

### 5.1 Figures

| Figure | 内容 |
|---|---|
| `01_estimation.png` | 実測変位と推定変位、残差、移動RMSE |
| `02_contribution_sums.png` | センサ寄与量の正成分・負成分・合計 |
| `03_selected_contributions.png` | 手動指定時刻における主要センサの寄与量 |
| `03b_selected_stacked_contributions.png` | 指定時刻におけるセンサ寄与量の積み上げ表示 |
| `04_lag_correlation.png` | 実測値と推定値の時間遅れ・相互相関 |
| `05_sensor_placement_3d.png` | FEM温度感度Sd分布と選択センサの3次元配置 |
| `06_region_cancellation.png` | センサ担当領域ごとのSdの正負相殺 |
| `07_top_sensor_regions_3d.png` | 感度の大きいセンサ担当領域の3次元表示 |
| `08_dynamics_windows.png` | 指定時間窓における主要センサの寄与量変化 |
| `09_snapshot_row_*.png` | 指定時刻における空間感度・センサ寄与量の表示 |
| `10_opposite_interval_*.png` | 実測値と推定値の変化方向が逆になる区間の分析 |

`09_`と`10_`の図は、該当する時刻や区間がある場合に作成されます。

### 5.2 CSV

| CSV | 内容 |
|---|---|
| `estimation_timeseries.csv` | 実測値、推定値、残差の全時系列 |
| `selected_times.csv` | 手動指定時刻とその時刻の推定誤差 |
| `sensor_contribution.csv` | センサごとのSd重み、温度変化、変位寄与量 |
| `selected_time_sensor_contributions.csv` | 指定時刻×センサの寄与量 |
| `contribution_timeseries.csv` | 正負寄与量・合計寄与量の時系列 |
| `sensor_regions.csv` | センサ担当FEM領域の感度統計・空間情報 |
| `lag_correlation.csv` | 時間ずれごとの相関係数 |
| `matched_peaks.csv` | 実測・推定変位の極大・極小の対応 |
| `opposite_intervals.csv` | 変化方向が逆となった時間区間 |
| `error_windows.csv` | 指定時間窓ごとの推定誤差 |
| `window_sensor_changes.csv` | 各時間窓でのセンサ寄与量変化 |
| `selected_sensor_ids.csv` | 当該配置で選択された40個のセンサID |

---

## 6. Experimental_Data — 実測データ

| ファイル | 内容 |
|---|---|
| `temperature_sensor_metrics.csv` | 各温度チャンネルの最大・最小温度変化、発生時刻 |
| `temperature_timeseries.csv` | 平均・最大・最小温度変化と標準偏差の時系列 |
| `measured_displacement_xyz.csv` | X/Y/Z方向の実測変位 |
| `temperature_overview.png` | 実測温度変化の概要 |
| `measured_displacement_xyz.png` | X/Y/Z方向の実測変位の比較 |

温度・変位は、読み込みコード内で最初のサンプルを基準とした差分として扱われます。

---

## 7. Cross_Axis_Comparison — X/Y/Z方向の比較

| ファイル | 内容 |
|---|---|
| `all_axes_summary.csv` | X/Y/Zの全63配置の評価指標を統合 |
| `all_axes_rmse.png` | λに対するX/Y/Z方向のRMSE |
| `all_axes_CR.png` | X/Y/Z方向のC–Rトレードオフ |

特に、λの変化によってC・Rと実測推定精度がどのように変化するかを比較する際に使用します。

---

## 8. 解析結果の参照手順

**目的A：最適なλの候補を調べる**

1. `Cross_Axis_Comparison/all_axes_summary.csv`を開く。
2. 各方向の`Lambda`、`C`、`R`、`RMSE`、`Corr`を比較する。
3. `x/y/z/All_21_Lambdas/lambda_overview.png`で傾向を確認する。
4. λ = 0、0.50、1.00については`Representative_3`の詳細図で原因を検討する。

**目的B：特定のセンサが推定変位に与える影響を調べる**

1. 対象方向・λの`Representative_3`を開く。
2. `sensor_contribution.csv`で寄与の大きいセンサを確認する。
3. `03_selected_contributions.png`で時刻ごとの寄与量を確認する。
4. `05_sensor_placement_3d.png`で実際の配置を確認する。
5. `06_region_cancellation.png`で感度の正負相殺を確認する。

**目的C：推定誤差の原因を調べる**

1. `01_estimation.png`で誤差の大きい時間帯を確認する。
2. `04_lag_correlation.png`で時間遅れを確認する。
3. `08_dynamics_windows.png`で各時間窓の寄与量変化を確認する。
4. `10_opposite_interval_*.png`で変化方向が逆になる区間を調べる。
5. `09_snapshot_row_*.png`で指定時刻の空間分布を確認する。

---

## 9. 解析条件と再現性

`analysis_config.mat`には、実行時の設定構造体`cfg`が保存されています。

MATLABで以下を実行すると設定を確認できます。

```matlab
load('analysis_config.mat','cfg')
disp(cfg)
```

主な初期条件：

| 項目 | 設定 |
|---|---|
| 方向 | X、Y、Z |
| センサ数 | 40 |
| λ | 0:0.05:1 |
| 詳細解析λ | 0、0.50、1.00 |
| 時刻選択 | Manual |
| 指定サンプル行 | 94、182、272、357、450、626 |
| 配置比較 | 無効（`compare.enabled=false`） |
| CSV出力 | 有効 |
| Figure出力 | 有効 |

## 10. 注意事項

- `TimeSec`は秒単位の時間情報を表します。ただし、元CSVに時間列がなく、サンプリング間隔も未指定の場合、コードはサンプル番号を代用します。この場合は実際の秒数ではありません。
- `SampleIndex`はMATLABでの行番号（1始まり）です。
- `DeltaTemperature`は最初の測定値との差分です。
- 変位推定は、選択センサの温度変化と、各センサに割り当てられたFEM節点の温度感度Sdの総和から算出します。
- `GA_C`・`GA_R`はGA結果CSVに保存された値、`C`・`R`は解析時に再計算した値です。
- 配置比較を無効にしているため、`Placement_Comparison`の結果は今回の実行では新規作成されません。以前の実行結果が残っている場合は、今回の結果と混同しないよう注意してください。
- `Results`内のCSV・PNGは解析結果です。設定を変更して再実行すると、同じファイル名の結果が上書きされる可能性があります。

---

**生成プログラム：** `04_Sensor_Placement_Analysis/main_analysis.m`

**解析モジュール：** `analysis_prepare_data.m`、`analysis_error.m`、`analysis_contribution.m`、`analysis_dynamics.m`、`analysis_spatial.m`、`analysis_CR.m`、`analysis_sensitivity.m`、`analysis_temperature.m`、`analysis_comparison.m`、`analysis_plot_results.m`