# 都市風シミュレーション・風速ハザードマップ作成システム（wind_sim）

建物・地形データから OpenFOAM（定常 RANS, k-ε）で都市風を計算し、地上 1.5 m の平均風速を地図（PNG / GeoTIFF / CSV）として出力するシステム（開発中）。

リポジトリ全体の構成は [../README.md](../README.md)。コマンドはこのフォルダ（`wind_sim/`）で実行する。文書・設定・記録に書かれた相対パス（`config/...`, `outputs/...` など）も、このフォルダからの相対パス。

```bash
cd wind_sim
python3.13 -m venv .venv          # Python 3.11 以上
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
.venv/bin/windhazard run -c config/minimal_box.yaml   # OpenFOAM (Multipass VM 'openfoam') が必要
```

- 出力は「基準風速 20 m/s シナリオの平均風速」で、観測・風洞実験で検証された予測ではありません。
- 現状（2026-12-09）: Phase 3（USJ, PLATEAU LOD1, 平坦地形, 西風）を開発工程上は完了。USJ 西風の結果は未収束（NOT CONVERGED）の暫定値（反復平均は物理的な時間平均ではない）。z0 = 0.05 m は暫定代表値。メッシュ依存性・ParaView による目視確認・物理的妥当性は未検証（[docs/development_plan.md](docs/development_plan.md)「Phase 3 完了時の整理」）。
- 設計: [docs/architecture.md](docs/architecture.md) / 要件: [docs/requirements.md](docs/requirements.md) / 進捗: [docs/development_plan.md](docs/development_plan.md) / データ（Git 管理外のケース・アーカイブの場所と復元）: [docs/data_management.md](docs/data_management.md)
- OpenFOAM のケース・計算結果のアーカイブ・入力データ（PLATEAU）はリポジトリに含めていない。PLATEAU は `windhazard fetch -c config/usj.yaml` で再取得できる。
