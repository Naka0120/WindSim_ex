# CLAUDE.md — 都市風シミュレーション・風速ハザードマップ作成システム

## 概要
任意地域の建物・地形データから OpenFOAM（3次元・定常RANS・k-ε）で都市風を計算し、地上 1.5 m の平均風速を 2D マップ（PNG / GeoTIFF / CSV）として出力する。最初の検証対象は USJ 周辺（PLATEAU LOD1）。PLATEAU は入力ソースの1つにすぎない。

詳細: [docs/requirements.md](docs/requirements.md) / [docs/architecture.md](docs/architecture.md) / [docs/development_plan.md](docs/development_plan.md)（実装状況・未解決課題・次の作業）

場所: リポジトリ直下の `wind_sim/`（2026-12-23 に直下から移動。全体の運用は [../CLAUDE.md](../CLAUDE.md)）。コマンドはこのフォルダで実行し、相対パスはこのフォルダ基準。コード内の `REPO_ROOT`（`provenance.py`）はこのフォルダを指す。

## 技術スタック
Python 3.13（`.venv`）, numpy/scipy, pydantic, trimesh, shapely, pyproj, rasterio, matplotlib。OpenFOAM は Multipass VM `openfoam` 内で実行（`openfoam.runner: multipass`）。ParaView 6.1 はホスト側。

## コマンド
```bash
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest                         # OpenFOAM 不要のテスト
.venv/bin/pytest -m openfoam             # OpenFOAM 実行テスト (VM 必須)
.venv/bin/windhazard check  -c config/minimal_box.yaml
.venv/bin/windhazard detect -c config/minimal_box.yaml   # OpenFOAM 系統・版の検出
.venv/bin/windhazard run    -c config/minimal_box.yaml [--stages case,mesh,solve,post]
.venv/bin/windhazard region -c config/usj.yaml          # 評価範囲・データ取得範囲の GeoJSON と確認図
.venv/bin/windhazard fetch  -c config/usj.yaml [--dry-run]  # PLATEAU 建物ファイルを必要メッシュ分だけ取得
.venv/bin/windhazard run    -c config/usj_z0_0p1.yaml --mesh-from <case>  # 既存ケースと同一のメッシュを照合して複製し、0 反復から計算 (再開ではない)
.venv/bin/windhazard snapmap -c config/usj.yaml --snapshots <dir> --start N --end M --direction 270  # 反復スナップショットの平均・σ_V・注意領域の地図
.venv/bin/windhazard archive -c config/usj.yaml --cases <case...> --name <name> [--delete]  # VM のケースをホストへ退避・全件照合 (削除は確認入力が必要)
```

## 開発方針（必ず守る）
- 地域・風条件・データの変更は **config/*.yaml のみ** で行う（`extends: default.yaml` で差分上書き）。コードに地域固有値を書かない。
- データソース固有処理は `geometry/`（入力・標準化）で閉じ、`cfd/` は共通内部モデル `SiteModel` だけに依存する。
- `auto` は解決してから計算する。解決できなければエラー。不確実な補完値を確定値として使わない。
- 外部コマンドは「終了コード + ログ内 FOAM FATAL」で判定。ソルバー終了 ≠ 成功（収束判定は `cfd/checks.py`）。
- 風向は気象風向（吹いてくる方向, 北0°/東90°）。CFD 座標では常に流れ = +x になるよう幾何を回転し、結果は局所座標へ戻す（`cfd/abl.py`）。
- 評価高度は地表面からの高さ。出力は「基準風速 20 m/s シナリオの平均風速・未検証の参考値」と明記。
- 未実装・未検証の機能を完了扱いしない。実装したら docs/development_plan.md を更新する。

## コーディングルール
- 型ヒント必須、主要機能にはテストを追加（`tests/`）。OpenFOAM が必要なテストは `@pytest.mark.openfoam`。
- ログは `logging`。エラー時は原因とログファイルパスを出す。
- 大容量データ（`cases/`, `data/raw`, アーカイブ `*.tar.zst`, 大きい CSV, `*.npy`）は Git 管理しない（.gitignore 済）。検証記録 `outputs/reports`・地図 PNG/GeoTIFF は管理する。保存場所と復元は [docs/data_management.md](docs/data_management.md)。Git のコミット・プッシュはユーザーが行う。
- OpenFOAM 辞書は `openfoam/templates/{common,foundation,esi}` に置き、`{{name}}` プレースホルダで生成する。系統差分は `FoamInstall` に集約。
- ホストのディスク空きは 2026-12-09 の再起動後 約 42 GB（長時間の計算で macOS のスワップが 10 GB 以上に増えるため、計算後は VM 停止・再起動で解放する）。VM の空きは約 4 GB。データは当面削除しない（2026-12-09 ユーザー決定）。ケースは binary・purgeWrite で書き出し、不要な processor* は削除する（保護対象・アーカイブの削除はユーザー承認が必要）。
- 資源の見積りは安全側を保つ（セル数は `cfd/cell_estimate.py` の見積り × (1 + `mesh.cell_estimate_margin`)）。特定地域の実測値に合わせる補正係数をコードに入れない。
