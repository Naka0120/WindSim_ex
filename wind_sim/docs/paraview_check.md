# ParaView による目視確認の手順

対象（Phase 3 の確認用）: ホスト側のケース `cases/USJ_270deg_a0d23acd`（USJ 西風、基準メッシュ 2,588,895 セル、4,000 反復の場、NOT CONVERGED）。
手順は汎用で、他のケース・地域でもケースのパスと座標を変えれば使える。ケースには何も追加しない（`.foam` ファイルを作らず `system/controlDict` を開く）。

**確認結果はユーザーが記録する。ユーザーによる目視確認が完了するまで、development_plan.md では「未実施」のままにする。**

座標: ParaView ではケースの CFD 座標（流れ = +x）。西風（270°）では CFD 座標 = 地図の局所座標（x = 東, y = 北、原点 = 評価範囲の中心）。他の風向では回転しているので注意（`windhazard_report.json` の `domain.rotation_deg`）。

## 0. 準備（スクリプトで一括作成する場合）
ParaView 6.1 の GUI で、メニュー View → Python Shell → Run Script で `scripts/paraview/windhazard_check.py` を選ぶ前に、Python Shell で引数を渡すには次を実行する:

```python
ROOT = "/path/to/WindSim_ex/wind_sim"   # このリポジトリの wind_sim フォルダのパスに置き換える
import sys; sys.argv = ["x", "--case", ROOT + "/cases/USJ_270deg_a0d23acd",
                        "--poi", "530,352", "--poi", "485,271"]
exec(open(ROOT + "/scripts/paraview/windhazard_check.py").read())
```
（`cases/` は Git で管理しない。ケースはアーカイブから復元する: `docs/data_management.md`）

- `--poi x,y`: 鉛直断面でメッシュを見る位置（USJ: (530, 352) は 2,310 反復で発散した高さ 100.9 m 建物の凹部、(485, 271) は 259 反復で発散した幅 4 m の高層ビル間の隙間。どちらも評価範囲外の東側）。
- `--z 1.5`（評価高さ）、`--vmax 14`（風速の色範囲。地図と同じ 0〜14 m/s）、`--center x,y`・`--half-width`（平面図の範囲）、`--seed x,y0,y1,z`（流線の起点の線）。
- 画面の Pipeline Browser に下の 1〜6 のフィルターが作られる。目の記号で表示を切り替えて確認する。
- 確認用の静止画を GUI なしで作るには（準備用。目視確認の代わりにはしない。`pvbatch` のパスは macOS 版 ParaView 6.1.0 の既定の場所。環境に合わせて変える）:
  `/Applications/ParaView-6.1.0.app/Contents/bin/pvbatch scripts/paraview/windhazard_check.py --case cases/USJ_270deg_a0d23acd --poi 530,352 --screenshots outputs/paraview/USJ_270deg_a0d23acd`

## 手作業で行う場合の基本操作
1. File → Open で `cases/USJ_270deg_a0d23acd/system/controlDict` を開き、Reader に「OpenFOAMReader」を選ぶ。
2. Properties の Mesh Regions で `internalMesh` と `patch/buildings`, `patch/ground`, `patch/inlet`, `patch/outlet`, `patch/sides`, `patch/top` を選択、Cell Arrays は `U`, `p`, `k`, `epsilon`, `nut`。Apply。
3. ツールバーの時刻を最後（4000）にする。

## 確認項目と見るべき点
| # | 項目 | 操作 | 確認すること |
|---|---|---|---|
| 1 | 建物形状 | `patch/buildings` だけ表示、Surface | 建物の配置・高さが地図（`outputs/maps/USJ_areas.png`）と整合するか。建物の欠け・突起・異常な高さ（最大 149.1 m）がないか。スナップで角が階段状・面がゆがんでいる箇所（snappy が品質のためスナップを戻した面）の程度 |
| 2 | 計算領域 | Outline（internalMesh）+ 建物 | 建物群に対する領域の大きさ（風上 5H・側方 5H・上空 5H・風下 15H、H = 149.1 m）。建物が境界に近すぎないか |
| 3 | メッシュ全体 | Slice（z = 1.5、法線 (0,0,1)）を Surface With Edges、Slice（y 一定の鉛直面）| 評価範囲（±350 m）で 4 m、データ取得範囲で 8 m、外側 32 m の格子の切り替わり。地面付近の鉛直方向の層。セルのゆがみ・極端に細長いセル |
| 4 | 隙間・凹部の細分化 | `--poi` の鉛直断面、z = 1.5 の Slice を拡大 | 幅 8 m 未満の隙間・凹部が 2 m 格子になっているか（凹部の幅 6.6 m に約 3 セル）。凹部の奥までセルがあるか |
| 5 | 地上 1.5 m の風速分布 | Slice（z = 1.5）を U の Magnitude で着色、範囲 0〜14 | `outputs/maps/USJ_270W_it3001-4000_1p5m.png` と同じ分布か（評価範囲中央の強風域、建物間の加速）。地図は 2 m 格子への補間なので細部は異なる |
| 6 | 強風域・後流域 | 5 の図で強風域（黄）・低風速域（紺）の位置 | 強風が建物角部・建物間・広場に、低風速域が建物の風下にあるか。物理的に不自然な点（建物内部や壁際の孤立した強風など）がないか |
| 7 | 流線 | Stream Tracer（Seed Type = Line、評価範囲の風上側、高さ 1.5〜5 m） | 建物を回り込む流れ、風下の再循環（渦）、隙間を抜ける流れ。中庭 (−241, 169) の循環（反復の揺れが大きい注意領域） |
| 8 | 境界付近の風速 | `patch/inlet`・`outlet`・`sides`・`top` を U で着色 | 流入面で高さ方向の対数分布（下が遅く上が速い）。流出面で逆流がないか（U_x < 0 の領域）。側面・上面で不自然な加速・減速がないか |

## 記録
確認日、確認者、各項目の結果（問題なし / 気になる点とその位置）を development_plan.md の「ParaView による目視確認」に記録する（Claude は代わりに記録しない）。
