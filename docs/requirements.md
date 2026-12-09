# 要件定義

出典: 「都市風シミュレーション・風速ハザードマップ作成システム 開発指示書」（2026-11-18 受領）を整理したもの。

## 1. 目的
指定地域の建物・地形データから OpenFOAM による 3 次元 CFD（定常 RANS）を行い、地表面から 1.5 m の平均風速分布を地理座標付き 2D カラーマップとして出力する。ユーザーは地域・風条件・データを設定ファイルで指定するだけで、同じパイプラインを任意地域に適用できること。

最初の検証対象: USJ 周辺（PLATEAU LOD1）。ただし単純形状（平坦地＋直方体）で処理を確立してから適用する。

## 2. 機能要件
| ID | 内容 | モジュール |
|---|---|---|
| F1 | 地域名・中心緯度経度・GeoJSON・手動範囲から評価範囲を確定。地域名だけで境界を推測しない | region |
| F2 | 入力形式（優先順）: STL/単純形状 → GeoJSON+高さ → PLATEAU CityGML → GeoTIFF DEM → OBJ → その他（IFC, DXF, CSV, Shapefile）| geometry |
| F3 | 複数ソース統合、重複建物の検出と優先モデル指定 | geometry |
| F4 | CRS 変換・局所直交座標・単位/鉛直基準の統一、2D→3D 押し出し、DEM 地形、建物と地形の接合 | geometry |
| F5 | 形状検証（面の向き、自己交差、欠損、重複、異常高さ）と品質レポート。補完時は方法と仮定を記録 | geometry |
| F6 | OpenFOAM ケース自動生成（blockMesh, snappyHexMesh, checkMesh, ABL 流入, k-ε, 境界条件） | cfd |
| F7 | 実行・ログ保存・エラー検出・収束判定・結果保存。並列計算に対応可能な設計 | cfd |
| F8 | 地表面+1.5 m の風速 V=√(Ux²+Uy²+Uz²) 抽出、建物内部マスク、共通評価格子へ変換 | postprocessing |
| F9 | 風向別結果の最大値合成 V_max(x,y)=max_i V_i(x,y)（複数定常シナリオの最大**平均**風速。瞬間最大ではない） | postprocessing |
| F10 | 出力: 風向別マップ、統合マップ、GeoTIFF/PNG/CSV（VTK は ParaView 用にケースを回収）、凡例・単位・メタデータ | visualization |
| F11 | 設定・データ・コード・OpenFOAM 版を記録し再実行可能にする | pipeline/provenance |

## 3. 非機能要件
- 汎用性: 地域変更でコード修正不要（YAML の差分上書き）。PLATEAU 固有処理が CFD モジュールに依存しない。
- 信頼性: 外部コマンドの結果を必ず確認。計算終了だけで成功としない。科学的に不適切な設定（例: Zref ≤ d+z0）では計算を開始しない。
- 透明性: 未実装・未検証の機能と既知の制約を明示。仮定・補完は記録。
- 再現性: config 全文・ハッシュ・git commit・パッケージ版・OpenFOAM 版を各ケースの report に保存。
- 資源: 開発機は M1 / 8 GB / 空きディスク約 20 GB、VM は 2 CPU / 約 2 GB。セル数上限 `mesh.max_cells` を超える設定は停止。
  - 実装状況の注記（要件の変更ではない）: VM は 2026-11-25 のユーザー決定で 4 CPU / 5 GB（実効 4.8 GiB）+ swap 2 GB。ホストの空きディスクは 2026-12-04 時点で約 16 GiB。セル数の判定は安全余裕付きの上限見積りで行い、メッシュ生成前にメモリ・ディスクも確認する（development_plan.md）。

## 4. 入力パラメータ（分類 USER / DATA / SYSTEM）
完全な定義と初期値は [config/default.yaml](../config/default.yaml)（各行に分類コメント）。主要項目:

| 区分 | 変数 | 初期値 | 分類 |
|---|---|---|---|
| 地域 | region_name, center_lat/lon, target_area | — | USER |
| 地域 | crs | auto（中心経度から UTM）| SYSTEM |
| 地域 | model_origin | center_lat/lon | SYSTEM |
| 形状 | buildings（形状・輪郭・高さ）| — | DATA |
| 形状 | terrain | flat（明示選択）| USER |
| 形状 | length_unit, vertical_datum | m, — | USER |
| 風 | reference_wind_speed / reference_height | 20 m/s / 10 m（暫定）| USER |
| 風 | wind_directions | 8 風向 [0..315] | USER |
| 風 | roughness_length z0 / displacement_height d | auto（推定未実装→明示必須）| SYSTEM |
| 大気 | stability / ν | neutral / 1.5e-5 m²/s | USER |
| 乱流 | model / κ / Cμ | kEpsilon / 0.41 / 0.09 | SYSTEM |
| CFD | upstream/downstream/lateral/top clearance | 5H/15H/5H/5H（目安）| SYSTEM |
| CFD | base_cell_size, building level, max_cells | 地域ごとに調整 | SYSTEM |
| CFD | max_iterations, convergence | 設定可能 | SYSTEM |
| 出力 | evaluation_height / metric / aggregation | 1.5 m / mean_wind_speed / maximum | USER |
| 出力 | map_resolution, output_formats, building_mask | 1 m, [GeoTIFF, PNG, CSV], true | USER |

風向: 気象風向（吹いてくる方向、北 0°・東 90°・南 180°・西 270°）。流れベクトル = (−sinθ, −cosθ, 0)（x=東, y=北）。

## 5. CFD 計算要件
- 3D・定常 RANS・非圧縮・等温・中立大気、標準 k-ε（採用理由と限界は architecture.md §6）。
- 流入: 対数則 ABL（flowDir, zDir, Uref, Zref, z0, d）と整合する k, ε（Richards & Hoxey 1993）。
- 境界: 流入=ABL、流出=p 固定/U inletOutlet、上空・側面=slip（初期案）、地面=粗度壁関数 (nutkAtmRoughWallFunction)、建物=no-slip+壁関数。
- メッシュ: blockMesh → snappyHexMesh → checkMesh。粗い格子から段階的に細分化。メッシュ依存性・境界影響を確認。
- 対象外（初期）: 温度・浮力・日射・台風の時間変化、LES、瞬間最大風速。

## 6. 出力要件
- 各風向の平均風速マップ、最大平均風速統合マップ（Phase 5）、GeoTIFF/PNG/CSV、凡例・単位、計算条件・データ出典メタデータ。
- マップに「基準風速 20 m/s シナリオ」「平均風速（瞬間最大ではない）」「観測・風洞未検証の参考値」を明記。

## 7. 品質・検証要件
- データ: CRS, 単位, 鉛直基準, 位置合わせ, 欠損, 異常高さ, 重複, 不正形状。
- メッシュ: checkMesh（"Mesh OK"）、非直交性・歪度、地面/建物近傍解像度（第1セル中心 > z0）。
- CFD: 残差、代表点風速の安定、連続の式誤差、流入プロファイル、ABL の水平一様性（流入 vs 下流側方）、境界影響、メッシュ依存性。
- 出力: 座標整合、単位、評価高度、マスク、風向統合、凡例。

## 8. 対応範囲と制約（現時点）
実装状況は [development_plan.md](development_plan.md) を参照。2026-12-04 時点で入力は合成直方体と PLATEAU CityGML LOD1、地形は平坦のみ（DEM 地形は Phase 4）。
