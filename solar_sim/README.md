# STL 日射シミュレーション Prototype

建物・地形を統合した STL から、共通 XY グリッド上の最上面（地面・屋上・斜面）を抽出し、晴天時の直達・散乱日射と遮蔽を計算します。座標系は **X=東、Y=北、Z=上** の平面直角座標系（m）です。

日照マップのデータ源・計算式・時間と空間の区切りについては [日照マップの計算方法](日照マップの計算方法.md) を参照してください。

## 風・日照マップの閲覧

PowerShell で以下を実行し、表示されたアドレスをブラウザで開きます。

```powershell
cd C:\Users\chiob\Work\WindSim_ex\solar_sim
.\solar-simulation-env\Scripts\python.exe -m http.server 8765 --bind 127.0.0.1
```

ブラウザで `http://127.0.0.1:8765/viewer/` を開いてください。終了するときは PowerShell で `Ctrl+C` を押します。画面右側で風・日照の表示を切り替えられます。風の画像は北・南・西、基準風速10・20・25・30 m/sが利用できます。日照画像は春・夏・秋・冬の代表日を切り替えられます。

画像は建物の輪郭による暫定位置合わせで、風は地上1.5 m、日照は地表・屋上の水平面を評価しています。日照の晴天モデルには標高0 mの仮想地面が含まれます。四季の代表日は `config/solar_seasons.yaml` で指定し、`python tools/create_seasonal_solar.py`（仮想環境のPythonを指定）で4枚の画像と日時表示を再生成できます。位置・時間間隔・STLなどは `config/params.yaml` を使用します。色の範囲は四季共通で0〜8 kWh/m²/day、8を超える値は上限色です。`create_viewer_assets.py` は既存CSVから冬画像と建物輪郭を作る補助スクリプトで、四季すべての更新には季節用スクリプトを使用してください。

日照と快適さのマップには建物の概形を表示します。この形は日照結果の最上面高さが仮定した平地から1.5 mを超えるセルを使った近似であり、正確な建物外形ではありません。快適さマップでは建物を灰色で表示します。日照画像の更新時に輪郭も再生成されます。

### 快適さの目安（試作）

「快適さ（試作）」タブで冬（2026年12月22日）と夏（同年6月21日）を切り替えられます。両季節とも `wind_image/output_images_range/Case_West_20ms_z1.5_U.png` の色を画像の凡例（0〜30 m/s）に照合して風速を概算します。画像の風領域は横2000 m×縦2400 mとし、建物形状による暫定合わせで日照範囲を切り出しています。色の照明・圧縮・境界の影響を受ける概算で、凡例上限を超える値は復元できません。色の差が大きい点や建物は評価から除外します。日射はUSJ中心付近（北緯34.6654度、東経135.4323度）での晴天時水平面日射量を、同じSTLと30分間隔で計算しています。元の日照タブの冬マップとは地点の設定が異なります。

表示値は0〜1の無次元の仮の目安で、高いほど選択季節で着目するストレス条件が弱いことを表します。風速 `V` を `w = clamp(V / 10 m/s, 0, 1)`、日積算日射量 `I` を `s = clamp(I / 評価範囲内の日射量最大値, 0, 1)` とし、冬を `1 - sqrt(w × (1-s))`、夏を `1 - sqrt((1-w) × s)` としています。赤は低い値、青は高い値です。10 m/sは表示用の仮の基準であり、安全・危険の閾値ではありません。季節ごとに日射量の最大値が異なるため、夏と冬の数値を実際の快適度として直接比較することはできません。

気温、湿度、放射温度、路面温度、服装、活動量、日射の天空遮蔽などは評価していません。**熱中症・凍結・寒冷障害の予測や快適性の判定には使えません。** 西風のみで他の風向・季節の気象を代表しません。位置合わせは建物形状に基づく未検証の近似であり、風速は地上1.5 m、日射は地表を評価しています。建物内・屋上、風データの範囲外は透明で表示します。

再生成する場合は、上記の風画像と `data/input_model.stl` の存在を確認し、`solar_sim` で以下を実行してください。

```powershell
.\solar-simulation-env\Scripts\python.exe tools\create_stress_maps.py
```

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

`grid_id` ? `ix_iy` ?????????????????????????????????????2.0 m????????????ID?????????????????? `grid_id` ????????????????

## テストの内容

テストは地面と直方体ビルの STL メッシュをメモリ上で生成し、屋上高さの抽出と、冬至にビル北側の日射量が低下することを検証します。
