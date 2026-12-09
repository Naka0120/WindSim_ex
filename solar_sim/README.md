# STL 日射シミュレーション Prototype

建物・地形を統合した STL から、共通 XY グリッド上の最上面（地面・屋上・斜面）を抽出し、晴天時の直達・散乱日射と遮蔽を計算します。座標系は **X=東、Y=北、Z=上** の平面直角座標系（m）です。

## 風・日照マップの閲覧

PowerShell で以下を実行し、表示されたアドレスをブラウザで開きます。

```powershell
cd C:\Users\chiob\Work\WindSim_ex\solar_sim
.\solar-simulation-env\Scripts\python.exe -m http.server 8765 --bind 127.0.0.1
```

ブラウザで `http://127.0.0.1:8765/viewer/` を開いてください。終了するときは PowerShell で `Ctrl+C` を押します。画面右側で風・日照の表示を切り替えられます。風の画像は北・南・西、基準風速10・20・25・30 m/sが利用できます。日照画像は冬の代表日のみです。その他の方向・季節はデータ未提供のため選択できません。

画像は建物の輪郭による暫定位置合わせで、風は地上1.5 m、日照は地表・屋上の水平面を評価しています。日照の晴天モデルには標高0 mの仮想地面が含まれます。データを再計算した場合、閲覧用の日照画像は `python tools/create_viewer_assets.py`（仮想環境のPythonを指定）で更新します。

## このPCでの実行（Windows PowerShell）

このPCには、このプロジェクト専用の仮想環境 `solar-simulation-env` が作成済みです。PowerShell または VS Code の PowerShell ターミナルを開き、次を実行してください。

```powershell
cd C:\Users\chiob\Work\WindSim_ex\solar_sim
.\solar-simulation-env\Scripts\python.exe --version
```

Python 3.12 のバージョンが表示されれば、仮想環境を使用できます。以下のコマンドは仮想環境の Python を直接指定するため、仮想環境の有効化や PowerShell の実行ポリシーの変更は不要です。

1. 建物・地形を統合した STL ファイルを `C:\Users\chiob\Work\WindSim_ex\solar_sim\data\input_model.stl` として配置します。別の場所のファイルを使用する場合は、`config\params.yaml` の `input.stl_path` を変更してください。相対パスは `solar_sim` ディレクトリを基準に解決されます。
2. 必要に応じて `config\params.yaml` の日付、位置、グリッド間隔などを変更します。
3. `C:\Users\chiob\Work\WindSim_ex\solar_sim` で次を実行します。

```powershell
.\solar-simulation-env\Scripts\python.exe main.py
```

既定の設定では、結果は `output\solar_result.json`、`output\solar_result.csv`、日積算日射量の `output\solar_result_insolation.png`、日照時間の `output\solar_result_sunshine_hours.png` に保存されます。同名の結果がある場合は上書きされます。画像は STL のローカル XY 座標で描画しており、地理座標付きの GeoTIFF ではありません。

現在の STL は地面を全域に含まないため、`fallback_ground_z_m: 0.0` で、STL と交差しないセルに平坦な地面を仮定しています。実際の地形標高ではありません。STL に地形が含まれる場合は、この値を `null` にすると補完を無効にできます。計算日時・位置は `config\params.yaml` で確認し、STL の対象地域に合わせて指定してください。

STL を用意する前でも、次のテストで計算環境を確認できます。

```powershell
.\solar-simulation-env\Scripts\python.exe -m pytest tests/test_solar.py -q
```

## 別のWindows PCでの初回セットアップ

各自のPCに Python 3.12 をインストールし、このディレクトリで以下を実行します（Windows PowerShell）。仮想環境 `solar-simulation-env` はPCごとに作成し、他の人にコピーしたりGitに含めたりしません。依存ライブラリは検証済みバージョンに固定しています。

```powershell
py -3.12 -m venv solar-simulation-env
.\solar-simulation-env\Scripts\python.exe -m pip install -r requirements.txt
.\solar-simulation-env\Scripts\python.exe -m pytest tests/test_solar.py -q
```

`py` がない場合は、Python 3.12 の実行ファイルを指定して `-m venv solar-simulation-env` を実行してください。macOS/Linux では `python3.12 -m venv solar-simulation-env` の後、`solar-simulation-env/bin/python` を使用します。

`data/input_model.stl` にモデルを置き（または `config/params.yaml` の `input.stl_path` を変更）、次を実行します。

```powershell
.\solar-simulation-env\Scripts\python.exe main.py
```

設定はすべて `config/params.yaml` にあります。`project.scenarios` に代表日を追加すると、複数季節を一括実行できます。その場合は `solar_result_<scenario_id>.json/csv`、1件だけなら仕様どおり `solar_result.json/csv` を `output/` に出力します。

`target_surface: all` は各セルの最上面（地面・屋上）を対象にします。`ground` は watertight な建物・地表メッシュで、最も低い上向き面を地表として対象にします。

`grid_id` は `ix_iy` 形式で、グリッド境界から `mesh_resolution_m / 2` 入ったセル中心に固定されます。風シミュレーションでも同じ境界・解像度・ID生成規則を使うことで、IDをキーに結果を結合できます。

## テストの内容

テストは地面と直方体ビルの STL メッシュをメモリ上で生成し、屋上高さの抽出と、冬至にビル北側の日射量が低下することを検証します。
