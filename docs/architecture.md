# アーキテクチャ

## 1. 全体構成とデータフロー

```
config/*.yaml ──load_config (extends 継承, pydantic 検証, auto 解決)──▶ Config
                                                                         │
Module 1 region/      LocalFrame (CRS, model_origin, 局所座標) ◀──────────┤
Module 2-3 geometry/  入力 → SiteModel (建物メッシュ・輪郭・高さ, 地形) → 品質レポート
                                                                         │ (風向ごと)
Module 4 cfd/         abl (風向→回転, ABL) → domain (領域・格子) → case_builder (辞書生成)
                      → runner (Multipass/local) → blockMesh, snappyHexMesh, checkMesh, solver
                      → checks (メッシュ品質, 残差, プローブ, 連続式, ABL 維持)
Module 5 postprocessing/  切断面サンプル → 局所座標へ逆回転 → 共通評価格子 → マスク → (風向合成)
Module 6 visualization/   PNG / CSV / GeoTIFF + report JSON
```

## 2. モジュールとインターフェース
| モジュール | パス | 入力 → 出力 |
|---|---|---|
| 設定 | `src/windhazard/config.py` | YAML → `Config`（未知キーはエラー）。`resolve_auto(cfg)` で未解決値を列挙して停止 |
| 地域 | `region/crs.py` | `Config` → `LocalFrame`（局所 x,y = 投影座標の grid east/north − 原点）|
| 形状 | `geometry/model.py` | 共通内部モデル `SiteModel{buildings: [Building(mesh, footprint, height, source, assumptions)], terrain}` |
|  | `geometry/primitives.py` | 合成直方体 → `SiteModel` |
|  | `geometry/citygml.py` | CityGML LOD1（PLATEAU）→ `SiteModel`（lod1Solid 底面 = 外形、高さ = 立体の高さ、平坦地形に配置）|
|  | `geometry/loader.py` | `geometry.source_type` に応じてリーダを選択（`PLATEAU` は `data_sources.buildings.local_dir` から読む）|
| データ取得 | `data/plateau.py`, `data/fetch.py` | PLATEAU 市区町村 ZIP から HTTP Range で必要な 3 次メッシュの建物 GML のみ取得、CRC 照合・provenance.json 記録 |
|  | `geometry/validate.py` | `SiteModel` → `QualityReport`（error があれば停止）|
| CFD | `cfd/abl.py` | 風向規約、局所→CFD 回転角、`ABLProfile`（u*, U(z), k, ε, 整合性検査）|
|  | `cfd/domain.py` | `SiteModel` + 回転角 → `Domain`（領域, blockMesh 格子, 細分化, セル数見積り, 閉塞率）|
|  | `cfd/cell_estimate.py` | `Domain` → `CellEstimate`（最終セル数・snappy のピーク・レベル別。安全余裕は `mesh.cell_estimate_margin`）|
|  | `cfd/case_builder.py` | `Domain`+`ABLProfile`+`FoamInstall` → OpenFOAM ケース（テンプレート描画, STL 出力）|
|  | `cfd/runner.py` | `FoamRunner`（`MultipassRunner`/`LocalRunner`）: 版検出, 転送, 実行, ログ |
|  | `cfd/checks.py` | ログ → `MeshCheck` / `SolverLog` / `ConvergenceReport` / ABL プロファイル比較 |
| 後処理 | `postprocessing/sample.py` | raw 切断面 → `SpeedField`（局所座標の評価格子, NaN マスク）|
|  | `postprocessing/aggregate.py` | 風向別 `speed` → V_max と最大を与える風向 |
| 可視化 | `visualization/maps.py` | PNG（凡例・注記）, CSV（局所/投影/経緯度）, GeoTIFF（float32, NaN nodata, タグ）|
| 統合 | `pipeline.py`, `cli.py`, `provenance.py` | ステージ実行 `case → mesh → solve → post`、report JSON |

PLATEAU などデータソース固有処理は `geometry/` の入力側に閉じる。`cfd/` は `SiteModel` のみに依存する。

## 3. 座標系
- **局所座標**: 投影 CRS（auto = 中心経度の WGS84/UTM、`EPSG:xxxx` で指定可）を `model_origin` で平行移動したもの。x = grid east, y = grid north, z = 地表面からの高さ（平坦地では z=0 が地面）。grid north と真北の差（子午線収差）は report に記録（UTM 53N で USJ 付近 約 0.25°）。
- **CFD 座標**: 局所座標を z 軸回りに φ 回転し、流れが常に +x（流入口 = x_min）になる座標。φ = −atan2(f_y, f_x)、f = (−sinθ, −cosθ)。
- 結果は −φ 回転で局所座標へ戻し、全風向で同じ評価格子を使う（風向合成の前提）。
- 細分化ボックス `mesh.refinement_boxes` は CFD 座標（流れ=+x）で指定する。

## 4. OpenFOAM 連携
- 実行環境: Multipass VM `openfoam`（Ubuntu 24.04, 2 CPU, ~2 GB）。ケースはホストで生成 → tar で VM ローカルに転送 → 実行 → `postProcessing`・最終時刻・メッシュを tar で回収。各コマンドの出力はホスト `cases/<case>/logs/log.<name>` に直接書き込む。
- 系統差分は `FoamInstall` に集約:

| 項目 | Foundation (v11+) | ESI (v2006+) |
|---|---|---|
| ソルバー | `foamRun`（controlDict: `solver incompressibleFluid`）| `simpleFoam` |
| 物性/乱流辞書 | `physicalProperties` / `momentumTransport` | `transportProperties` / `turbulenceProperties` |
| STL 置き場 | `constant/geometry` | `constant/triSurface` |
| snappy 内部点 | `insidePoint`（v12+）| `locationInMesh` |
| ABL ゼロ面変位 | `zGround = 地面 + d` | `d` |

| snappy 形状指定 | `type triSurface; file "x.stl";` / `type box;` / `level N;` | `type triSurfaceMesh;` / `searchableBox` / `levels ((1e15 N))` |
| 切断面サンプル | `type cutPlane; point ..; normal ..;` | `type cuttingPlane; pointAndNormalDict {..}` |
| ABL 境界条件ライブラリ | controlDict に `libs ("libatmosphericModels.so");` が必須 | 標準でリンク |
| snappy 上書き | 既定（`-overwrite` は非推奨）| `-overwrite` |

  Foundation 13 の記述は 2026-11-21 に VM 内のチュートリアル（`incompressibleFluid/turbineSiting`, `windAroundBuildings`）と `etc/caseDicts/postProcessing` で照合済み。ESI 側は実機未確認。
- 成功判定: 終了コード 0 かつログに `FOAM FATAL` が無いこと。メッシュは checkMesh の `Mesh OK.`、計算は `checks.assess_convergence`（残差・プローブ安定・連続式）。
- ε の残差停滞: 壁関数（epsilonWallFunction）は壁隣接セルの ε を固定するため、解が定常に達しても ε の初期残差が一定値（粗格子で 3.01e-2）で止まることを確認した。`plateau_fields: [epsilon]` に限り「残差が `probe_window` 内で平坦（相対変動 ≤ `plateau_rel_tolerance`）かつ代表点の ε が定常（≤ `probe_rel_tolerance`）」の場合だけ合格とし、report に `plateau_stationary` と理由を記録する。閾値以下に下がったとは扱わない。
- 反復平均（`solver.averaging.enabled`, 2026-11-22 ユーザー決定）: 後流の渦放出で定常 RANS が振動して収束しない場合の評価法。v13 の functionObject には開始時刻指定（`timeStart`）が無いため 2 段階で実行する: ① `system/controlDict`（助走, 平均なし）で `spinup_iterations` まで計算 → ② `system/controlDict.averaging`（`fieldAverage`: `mean yes; prime2Mean yes; fields (U)`）に差し替えて再開し `average_iterations` 回平均。地図は `UMean` の大きさ、別に揺れ幅 σ_V = √(û·⟨u'u'⟩·û) の地図を出す。合否は `checks.assess_averaging`（平均区間の前半と後半で代表点の平均風速の差 ≤ `mean_rel_tolerance`、圧力残差が発散していない、連続式誤差）。**擬似時間（反復）の平均であり物理的な時間平均ではない**ことを report・GeoTIFF タグ・地図タイトルに明記する。平均区間は振動周期の十分な倍数（目安 5 周期以上）が必要。
- 発散の自動停止（`runner._watch`, ソルバーのログを 10 秒ごとに解析）: ① NaN/Inf の残差、② 連続式誤差 sum local ≥ 1（`DIVERGED_CONTINUITY`）、③ 計算領域全体の最大 |U| ≥ `solver.divergence_max_speed_factor`（既定 3）× 流入プロファイルの領域上端の風速（USJ: 3 × 36.9 = 111 m/s, 2026-12-01 追加）。③ は Foundation テンプレートの `maxSpeed` functionObject（volFieldValue maxMag, `log true`, `writeLocation yes`）が毎反復ログに出す値と位置を使う。停止時は理由・最大風速・位置・反復数を report の `divergence` に、しきい値と根拠を `divergence_watch` に記録する。数値的発散の検知専用で、風速を制限せず、収束判定・風の危険度とは無関係。①② は領域平均なので局所的な発散（USJ の凹部, 2026-12-01）を見逃した → ③ を追加。ESI 版は ③ 未対応（警告）。
- 狭い空間の細分化（形状は変えない, `cfd/domain.narrow_space_regions`）: `mesh.gap_refinement` = 別の建物どうしの隙間 < `max_gap_m`（両外形を max_gap_m 膨張した重なり＋margin、高さ = 低い方の屋根＋height_margin）、`mesh.notch_refinement` = 1 棟の外形の凹部（外形を直径 `max_width_m` の円でクロージングした形 − 全建物の外形、面積 < `min_area_m2` と厚さ 0.5 m 未満の細片は除外、`margin_m` だけ膨張して開口部の外側の格子と接続、高さ = その建物の屋根＋height_margin）。2 種類は別の閉曲面 `gaps.stl` / `notches.stl`（snappy refinementRegions, mode inside）。1 つに合体すると低い隙間領域が隣の高層建物の屋根まで引き上げられ不要な細分化が増えるため分離し、凹部領域のうち同等以上のレベル・高さの隙間領域に覆われる部分は差し引く（重なっても snappy は各セルを高い方のレベルで 1 回だけ細分化）。レベルは base_cell_size 相対なので既定は無効、地域 config で指定する。
- 並列: `openfoam.n_procs > 1` で decomposePar (scotch) → `mpirun -np N <solver> -parallel` → reconstructPar -latestTime。snappyHexMesh は逐次。

- 自動モニター点（`cfd/monitoring.py`, `monitoring.*`, 2026-12-02）: 地域固有の座標を使わず、`SiteModel`・評価範囲・風向・（任意で）予備計算の地図 CSV から配置する。種類: 隙間（2 棟を隙間幅の半分＋余裕だけ膨らませた重なり帯の中心）・凹部（最大内接円の中心）を評価高さと建物高さの `narrow_space_height_fractions` 倍の高さで、高さ上位の建物の流れ直交方向の両端（剥離する角）、風下 `wake_distances_H`×H の後流、建物から最も遠い安定域、予備計算の |U| 上位（強風域）と σ_V 上位。評価範囲内を基本とし、範囲外は高さ `outside_min_building_height_m` 以上の建物のみ（範囲内と範囲外の候補を交互に並べ、範囲外は `max_points_outside` まで）。カテゴリーは 1 か所ずつ順番に選び（どれかが点数を使い切らない）、最小間隔で間引き、建物内（屋上より下）の点は除く。`max_points × (1 + reserve_fraction)` 点を優先順に計画し、solve 開始時に `foamPostProcess -dict system/monitorCheck -time 0`（probes, メッシュ外は −VGREAT）で実メッシュの流体セル内にある点だけを優先順に `max_points` まで残す（`windhazard_case.json` の `monitors.fluid_check`）。記録は controlDict の `monitors` functionObject（`#include "monitorLocations"`）で毎反復。post で各点の |U| の平均・標準偏差・区間前半と後半の差を report の `monitoring` に記録（擬似時間・収束判定には使わない。`use_for_convergence: true` は設定エラー）。配置図 `<case>/monitors.png`。
- セル数・資源の事前見積り（`cfd/cell_estimate.py`, `pipeline.mesh_preflight`, 2026-12-04）: 背景セルごとに最終細分化レベルの体積割合を求めて 8^L 個と数える（細分化箱・隙間/凹部の閉領域は snappy と同じセル中心の規則を祖先セルまで適用、建物表面は壁の両側と屋根の上下に親セルの半分の帯、各ゾーンの周囲に `n_cells_between_levels` 個の遷移層、入れ子は最大レベルを 1 回だけ数える）。建物内部を除いた最終セル数と、snappy が内部を削除する前のピークを出す。判定には見積り × (1 + `mesh.cell_estimate_margin`) を使い（`Domain.estimated_cells`, `cells_before_removal_upper`）、`mesh.max_cells` を超えれば停止。メッシュ生成前に snappy（ピーク × 1,400 B）・ソルバー（× 2,000 B）のメモリとメッシュ容量（× 140 B）を VM の利用可能メモリ + 空き swap・空きディスクと比べ、足りなければ開始しない（report `mesh_preflight`、係数は USJ・Foundation 13 の実測）。精度の検証は development_plan.md。
- 保存・退避（`storage.py`, `storage.*`, 2026-12-02）: 場の書き出し間隔は `solver.write_interval`。`keep_latest` = purgeWrite。`keep_iterations` を指定すると purgeWrite を 0 にし、監視スレッド（`RunStorageGuard`）が「この計算で書いた時刻のうち最新 `keep_latest` 個と指定反復以外」だけを削除する（purgeWrite による消失が起きない。計算終了時にもログ全体から開始反復を求めて最終削除・保持確認）。並列計算後は最新と保持反復を `reconstructPar` し、`keep_decomposed: false` なら processor* を削除。`plane_snapshot_interval` で評価面を `postProcessing/sample_snapshots` に N 反復ごとに保存（既定 20、`null` で無効。2026-12-04 に 50 → 20: 周期が N の約数に近い反復振動で σ_V を過小評価するエイリアシングの軽減。完全には防げない。`sample_eval` は従来どおり）。solve 前に `estimate_run_disk`（USJ 実測の 1 セルあたり容量）で VM とホストの必要量を見積り、空きから引いて `min_free_disk_gb_vm` / `_host` を下回るなら開始しない（report `storage_preflight`）。計算中は `disk_check_interval_s` ごとに両方の空きを確認し、下回れば停止して `storage_stop` に記録。`windhazard archive`: VM 上で全ファイルの SHA-256・シンボリックリンク先・ディレクトリ一覧 → tar + zstd/gzip でホストへ → ホストでアーカイブを読み全項目を照合（`<name>.verify.json`）。削除は `--delete` かつ `storage.archive.delete_after_verify: true` かつ照合合格かつマニフェスト作成以降に変更なしかつ対話で `yes` の入力がある場合のみ（既定では削除しない）。
- 反復スナップショットの地図（`windhazard snapmap`, `pipeline.snapshot_maps`）: 保存済みの評価面スナップショットから |U| の平均・標準偏差（σ_V）・前半と後半の平均を求め、平均（注意領域の斜線付き）・σ_V・注意領域のみの PNG、CSV、GeoTIFF を出す（追加計算なし、擬似時間の統計と明記）。
- 地図の描画（`visualization/maps.py`）: 描画範囲は評価範囲。風向矢印と凡例は地図の下の別の行に置き、地図に重ねない。注意領域は黒白交差の斜線と白黒二重の輪郭、各領域を赤円で囲む（小さい領域も見えるように。円は位置を示す印で範囲は斜線部）。凡例に意味と判定基準（σ_V > `output.unsteady_sigma_threshold`、反復の揺れで乱流・突風ではない）を記載。注意領域のみの地図 `*_caution.png`。風速のカラーマップと範囲（0〜vmax）は従来どおり。

- 継続計算（再開, `windhazard run --stages case,solve,post --restart-from <runner側ケース名> --restart-time T --end-time E`, `pipeline.Restart` / `prepare_restart`, 2026-12-04）: 保存済みの並列計算を「新しいケース」で続ける。引き継ぎ元は読むだけ。① 生成したメッシュ・境界条件・数値設定のファイル（blockMeshDict, snappyHexMeshDict, fvSchemes, fvSolution, decomposeParDict, momentumTransport, physicalProperties, 0/*, constant/geometry/*）が引き継ぎ元と SHA-256 で一致しなければ拒否（`RestartRefused`、この実行で作ったローカルのケースだけ片付け、runner 側には何も作らない）。controlDict（記録・保存の設定と endTime）は違ってよい。② 新しいケースに、メッシュはハードリンク（読むだけ。checkMesh の sets は別）、processor*/T は実コピー（SHA-256 で照合）。③ 引き継いだメッシュで checkMesh、モニター点の流体セル確認。④ solve は decomposePar しない。最大風速の発散判定は開始直後から有効（初期の立ち上がり猶予 `divergence_speed_check_after` は一様初期値からの過渡のためのもの。しきい値は不変）。出力名に `_it<T+1>-<E>` を付け、元の計算結果を上書きしない。
- 既存メッシュの複製（`windhazard run --mesh-from <runner側ケース名>`, `pipeline.MeshSource` / `prepare_mesh_copy`, 2026-12-07）: 同じメッシュで別の物理条件（例: z0）を 0 反復から計算するための機能で、再開とは別（場は引き継がず、新しいケースの 0/ から開始）。① 設定から生成した `blockMeshDict`・`snappyHexMeshDict`・`constant/geometry/*.stl` の集合と SHA-256 が複製元と一致し、複製元 report の風向・座標系・領域の回転・範囲・背景格子・第 1 層・inside point が一致しなければ拒否（`MeshCopyRefused`、この実行で作ったものだけ片付ける）。② `constant/polyMesh` を読むだけのハードリンクで複製（sets は除外）し、polyMesh の全ファイルの SHA-256 一覧のハッシュを照合。③ checkMesh、セル数（owner のヘッダ）が複製元と一致、複製元の SHA-256 が複製後も不変。結果は report `mesh_source`。`--stages` に mesh が必要（mesh 段を置き換える）。作成済みのケースの続きは `--stages solve,post`。
- 評価面の保存開始（`storage.plane_snapshot_start`, 2026-12-07）: 指定反復から評価面スナップショットを保存（functionObject の `startTime N; executeAtStart no;`）。既定 null は従来どおり。残差・モニター点・発散と資源の監視は常に開始から。容量見積り（`count_snapshots`, `estimate_run_disk`）に反映。report `plane_snapshots`（予定と実際の時点数、欠けた時点、`complete`）。発散・早期終了で区間のデータが足りない地図は INCOMPLETE と表示し、2 時点未満は作らない。
- 出力名の接尾辞と上書き防止（`output.label_suffix`, `pipeline._refuse_foreign_outputs`, 2026-12-07）: 出力名 `<地域>_<風向>_<接尾辞>_1p5m.*`。同じ名前の report が別の `config_hash` のものなら書かずに停止（感度計算で基準の結果を上書きしないため）。
- 建物なしの領域: 細分化範囲（`area_refinements` 等）があれば snappyHexMesh を実行（表面の細分化なし・`snap false`）。空領域ではプローブ列 `centre`（評価範囲の中心）を追加し、ABL の確認（入口・中心・下流）に使う。
- 計算資源の監視（`RunStorageGuard`）: 監視の各回（約 10 秒）に VM のメモリ（利用可能・スワップ）を記録（`<case>/logs/resources.<step>.csv`、report `storage_<step>.resources` に最小・最大）し、利用可能 + 空きスワップ < `storage.min_free_memory_mb` で停止。ディスクは `disk_check_interval_s` ごと。発散監視の記録 `divergence_watch_<step>`: 判定開始反復・判定回数・最初の判定（再開時は再開時刻の場そのもの = `initial_field`）・最大値と位置。
- モニター点の配分（2026-12-04 改訂）: 次の 1 か所は常に「その時点の点数が最も少ないカテゴリー」から選ぶ（同数ならカテゴリーの優先順）。1 カテゴリーの点数は計画点数の `max_category_share`（既定 0.4）まで。予備計算からの強風域・揺れの点は半径 `result_peak_radius_m`（既定 20 m）内の極大から選ぶ（同じ場所への集中を防ぐ）。予備計算ファイルのパスと SHA-256 を記録。除外の理由別の件数（範囲外の上限・間隔・建物内）を `candidates_skipped` に記録。

## 5. 設定管理
- `config/default.yaml`（全地域共通）→ `config/<region>.yaml` が `extends:` で差分上書き。辞書は再帰マージ、リストは置換。
- pydantic で型・範囲を検証、未知キーはエラー（タイプミスで既定値に戻る事故を防止）。
- `auto` は `resolve_auto` で検査。z0/d の自動推定は未実装のため現在は `auto` = エラー。
- report JSON に config 全文と SHA-256 ハッシュ（先頭16桁）を保存。ケースディレクトリ名にハッシュ先頭8桁を含める。

## 6. 物理モデルの採用理由と限界
- **標準 k-ε**: 都市風環境評価で実績が多く（AIJ ガイドライン等）、頑健。限界: 建物風上の衝突域で k を過大評価し、屋根上の剥離・逆流を過小評価する。風下の後流長さも過大/過小になりうる（minimal_box で再循環長 約 2.5H）。将来 RNG k-ε、realizable k-ε、Durbin 制限付き k-ε 等との比較を検討。
- **νt 上限（重要）**: OpenFOAM Foundation の RAS モデルは ε に下限 Cμk²/(nutMaxCoeff·ν) を課し、既定 nutMaxCoeff=1e5 では νt ≤ 1.5 m²/s となる。ABL の νt = κu*z（数十 m²/s）を切り詰め、上空の k 消失・地上付近の風速低下・後流の擬似的な振動を引き起こすことを 2026-11-25 に確認。`turbulence.nut_max_coeff`（既定 1e8, turbineSiting チュートリアルと同値）を momentumTransport に必ず書き、領域上端で必要な νt の 2 倍未満なら停止する。
- **ABL 流入** (Richards & Hoxey 1993): u* = κU_ref/ln((Z_ref−d+z0)/z0), k = u*²/√Cμ, ε = u*³/(κ(z−d+z0))。地面の粗度壁関数と流入の不整合で上流側でプロファイルが変化する問題（Hargreaves & Wright 2007, Blocken 2007）があるため、流入列と下流側方列のプローブで水平一様性を確認する。
- **粗度壁関数**: nutkAtmRoughWallFunction(z0)。第1セル中心高さ > z0 が必要（`Domain.min_ground_cell_center` で検査）。
- **z0 対応 ε 壁関数**（`turbulence.epsilon_wall_function: atm_rough`, 2026-11-25 ユーザー決定）: OpenFOAM 13 標準の epsilonWallFunction は壁隣接セルの ε・G を κ·y で計算し z0 を含まず、nutkAtmRoughWallFunction（ln((y+z0)/z0)）と不整合で、空領域で地上付近の風速が下流へ単調に低下した（Hargreaves & Wright 2007 の指摘）。プロジェクト独自ライブラリ `openfoam/src/windhazardWallFunctions`（`epsilonAtmRoughWallFunction`、OpenFOAM-13 の epsilonWallFunction を元に乱流側の y を y+z0 に置換、GPL v3）を使う。
  - 基底クラスの wall-cell マスター処理は 1 種類の壁関数型しか評価しないため、**全壁パッチ**に同じ型を使う（地面 z0=地域の値、建物 z0=0 → 標準式と同一）。別型が混在すると FatalError で停止。
  - ライブラリは `runner.ensure_library` がソースの SHA-256 を VM 内の `BUILD_HASH` と比較し、異なれば `wmake libso` で再ビルド（`$FOAM_USER_LIBBIN`）。ハッシュは report の `user_library` に記録。OpenFOAM の更新時は再ビルドが必要。
  - Foundation 版のみ対応（ESI 指定時はエラー）。
- **上空・側面 slip**: 簡便だが上空のせん断を保持しないため高所でプロファイルが変化しうる。必要なら上空に流入プロファイル値の固定や固定せん断を検討。
- **離散化**: U は linearUpwind（2次）、k/ε は upwind（1次, 頑健性優先）。

## 7. エラー処理方針
- 設定: `ConfigError`（未解決項目を全列挙）。
- 形状: 品質レポートに error があれば `PipelineError` で停止。
- 物理: `ABLError`（Zref ≤ d+10·z0 など）。領域: `DomainError`（セル数超過など）。
- 実行: `FoamRunError`（版検出・転送失敗）、各ステージ失敗時は report の `status` に `failed:<stage>` を残す。
- 未収束: マップは出力するがタイトルと report に `NOT CONVERGED` を明記し、CLI は終了コード 2。
