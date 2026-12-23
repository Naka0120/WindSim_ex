# データの管理（Git で管理しないデータの保存場所・取得・復元）

2026-12-09 作成（Phase 3 完了時点）。Git（GitHub）で管理するもの・しないものの区別は `.gitignore`。容量の調査・分類の記録は `outputs/reports/storage_inventory_2026-12-09.md`。

## 1. 方針
- 2026-12-23 からこのシステムはリポジトリ直下の `wind_sim/` にある。本書・記録（report JSON・ログ等）の相対パスは `wind_sim/` からの相対パス。2026-12-23 より前に作られた Git 管理外の記録（`cases/*/windhazard_report.json` 等）には移動前の絶対パス（`.../WindSim_ex/...`）が残っている（記録として残すだけで、コードは読み戻さない）。
- GitHub には、ソースコード・設定・テンプレート・スクリプト・テスト・文書・検証記録（report JSON、比較結果、図、小さいログ）と、マップ表示開発用のサンプル（PNG・GeoTIFF の全部、CSV は代表 2 個）を置く。
- OpenFOAM のケース（メッシュ・場・スナップショット）、アーカイブ（`*.tar.zst`）、入力の公開データ、中間データ（`*.npy`）、仮想環境・キャッシュは置かない。これらは作成者の Mac（ホスト）と VM `openfoam` にだけある。**別の場所に複製はない**（ホストの故障に備えるなら外部ストレージ等への複製が必要。未実施）。
- **2026-12-09 ユーザー決定: 当面データは削除しない。** VM を停止して Mac を再起動した結果、ホストの空きが約 3.4 GB → 約 42 GB に増えた（主に macOS のスワップ領域 13.3 → 3.1 GB の解放）ため。削除候補・ハードリンクへの置き換え案は実施せず、調査記録を将来の容量整理のために残す。長時間の計算の後は、VM の停止または Mac の再起動でスワップを解放する（8 GB の Mac で 4.8 GiB の VM を動かすとスワップが 10 GB 以上になった）。

## 2. Git で管理しないデータ
| データ | 保存場所 | 内容・容量（2026-12-09） | 取得・復元・再生成 |
|---|---|---|---|
| ケース一式 | ホスト `cases/` | 回収したケース（メッシュ・最終の場・スナップショット・ログ・report）5.9 GB。主なもの: `USJ_270deg_80994664`（基準, 2,000 反復）、`USJ_270deg_a0d23acd`（3,001〜4,000, ParaView 確認の対象）、`USJ_270deg_b9aff25a` / `f06bd406`（z0 0.01 / 0.1） | アーカイブから展開（下記）または設定から再計算（`windhazard run`、数時間） |
| ケース（計算側） | VM `~/windhazard_cases/` | 計算に使った全ファイル 7.0 GB。**4,000 反復の再開用データ `USJ_270deg_a0d23acd/processor0〜3/4000`**、継続計算 `USJ_270deg_80994664_cont`、基準 `USJ_270deg_80994664`（ホストに未退避） | — |
| VM ケースの退避 | ホスト `outputs/archive/vm_cases/*.tar.zst` | 8 個、9.5 GB。全ファイルの SHA-256（`.sha256`）・ディレクトリ（`.dirs`）・リンク（`.symlinks`）・照合結果（`.verify.json`）付き。**マニフェストは Git で管理** | 下記「アーカイブの展開と照合」 |
| 基準の 2,001〜3,000 のスナップショット | ホスト `outputs/reports/notch_L4_usj_270/raw_cont/cont3000_pp.tgz`（94 MB, VM `~/cont3000_pp.tgz` と同一） | 1.5 m 面 50 反復ごと | 感度比較の基準（`compare.py` の spec に展開先を指定） |
| 診断計算の後処理 | ホスト `outputs/reports/diag_usj_270/raw/*.tgz`（83 MB）、`*.npy`（10 MB） | 隙間のみメッシュの発散の診断 | 再生成は元の計算が必要（場は `USJ_270deg_8714d17e_diag.tar.zst`） |
| PLATEAU 建物 | ホスト `data/raw/plateau/27100_osaka-shi_2022_v3/*.gml`（30 MB） | 大阪市 2022 CityGML（オープンデータ）4 メッシュ | `windhazard fetch -c config/usj.yaml`（取得元 URL・ETag・各ファイルの SHA-256 は Git 管理の `provenance.json`） |
| 地図タイル | ホスト `data/raw/tiles/`（0.6 MB） | 背景地図のキャッシュ | 描画時に再取得 |
| マップの CSV（代表 2 個以外） | ホスト `outputs/fields/*.csv` | 1 個 1.4〜6.8 MB。同じ値は GeoTIFF にもある | `windhazard snapmap`（スナップショットから）または `windhazard run --stages post` |
| 仮想環境 | `.venv/` | Python 3.13 と依存パッケージ | `python3.13 -m venv .venv && .venv/bin/pip install -e ".[dev]"` |
| 結合テストの出力 | `outputs/**/itest_*`, `cases/itest_*`, VM `itest_*` | テスト用 | `.venv/bin/pytest -m openfoam` |
| ParaView の静止画 | `outputs/paraview/` | 確認用 | `scripts/paraview/windhazard_check.py --screenshots` |

## 3. アーカイブの展開と照合
```bash
# 展開（例: z0 = 0.1）
mkdir -p restore && tar --zstd -xf outputs/archive/vm_cases/usj_z0_0p1.tar.zst -C restore
# 照合: マニフェストの SHA-256 と一致すること
(cd restore && shasum -a 256 -c ../outputs/archive/vm_cases/usj_z0_0p1.sha256)
# ディレクトリ（.dirs）とシンボリックリンク（.symlinks）の一覧も確認する
```
- アーカイブはケースのディレクトリ名から始まる相対パス。ハードリンク（メッシュ複製・再開のメッシュ）は実体として入っている。
- アーカイブの作成・照合は `windhazard archive`（`outputs/archive/vm_cases/archive_vm.sh`, `verify_tar.py` は当時の手作業用）。

| アーカイブ | 中身 | 用途 |
|---|---|---|
| `USJ_270deg_80994664_cont` | 基準の 2,000 → 3,000 継続（分割場、保持反復） | 基準の再現 |
| `USJ_270deg_a0d23acd_it3001-4000` | 3,001〜4,000、**4,000 反復の分割場（processor0〜3/4000）と再構成した場**、メッシュ | 4,000 からの再開、主マップ（3,001〜4,000） |
| `abl_empty_usj_refined` | 空領域 ABL 3 本（z0 0.01・0.05・0.1） | ABL の水平一様性 |
| `usj_mesh_c1_diverged`, `usj_mesh_c2_diverged` | 粗格子 2 本（発散） | 発散の調査 |
| `usj_z0_0p01`, `usj_z0_0p1` | z0 感度 2 本 | 感度比較 |
| `USJ_270deg_8714d17e_diag` | 隙間のみメッシュの診断計算 3 本 | 凹部の発散の診断（**他に複製なし**） |

## 4. 別の計算機（スパコン等）での計算の再開・再現
- 必要なもの: OpenFOAM Foundation 13、Python 3.11 以上と本リポジトリの `wind_sim/`（`cd wind_sim && pip install -e .`）、`openfoam/src/windhazardWallFunctions`（粗度壁関数。初回の計算時に `wmake libso` で自動ビルド）、`data/raw/plateau`（`windhazard fetch`）。
- 設定（地域の YAML で上書き）: `openfoam.runner: local`、`openfoam.bashrc: <OpenFOAM の etc/bashrc>`、`openfoam.remote_workdir: <計算ディレクトリ>`、`openfoam.n_procs`。**現在のコードはジョブスケジューラ（PBS・Slurm 等）に対応していない**（`mpirun -np N foamRun -parallel` を直接実行する）。ジョブスクリプトの中で `windhazard run` を実行する形が必要（未検証）。`LocalRunner` は単体テストのみで、実際の OpenFOAM での動作は未確認。
- **4,000 反復からの再開**: `USJ_270deg_a0d23acd_it3001-4000.tar.zst` を `remote_workdir` に展開・照合し、`windhazard run -c config/usj.yaml --stages case,solve,post --restart-from USJ_270deg_a0d23acd --restart-time 4000 --end-time <E>`。分割数は元と同じ 4（`openfoam.n_procs: 4`）でなければ拒否される（分割数を変える場合は reconstructPar → decomposePar が必要で、コードは未対応）。再開は厳密な継続ではない（SIMPLE の内部状態は引き継がれない）。ユーザーは同一条件の追加反復を行わない決定をしている（2026-12-04）。
- **同じメッシュで別条件を 0 反復から**: 基準ケースを展開して `windhazard run -c <config> --mesh-from USJ_270deg_80994664`（メッシュ辞書・STL・領域が一致しないと拒否）。基準ケースの全体は VM にのみある（ホストの `cases/USJ_270deg_80994664` はメッシュ・2,000 反復の場・ログを含む）。
- **設定からの再現**: `windhazard run -c config/usj.yaml` はメッシュから作り直す（snappyHexMesh の結果が同じになるかは OpenFOAM の版・並列数に依存、未確認）。
- 資源の目安（基準格子 2.59M セル、4 並列）: メモリ 5.0〜5.5 GB、約 6 秒/反復、3,000 反復で約 5 時間、VM ディスク 1 ケース約 1.2 GB（1.5 m 面を平均区間のみ保存）。細格子（4.5〜5.2M セル）は 9〜11 GB（`outputs/reports/cell_estimate/grid_candidates.json`）。
