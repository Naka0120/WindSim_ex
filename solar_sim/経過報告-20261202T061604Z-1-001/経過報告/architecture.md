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
