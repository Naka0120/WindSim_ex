# 2026年度 $C^{3}$ 後期

## 都市風シミュレーション・風速ハザードマップ作成システム

建物・地形データから OpenFOAM（定常 RANS, k-ε）で都市風を計算し、地上 1.5 m の平均風速を地図（PNG / GeoTIFF / CSV）として出力するシステム（開発中）。

```bash
/opt/homebrew/bin/python3.13 -m venv .venv
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
.venv/bin/windhazard run -c config/minimal_box.yaml   # OpenFOAM (Multipass VM 'openfoam') が必要
```

- 出力は「基準風速 20 m/s シナリオの平均風速」で、観測・風洞実験で検証された予測ではありません。
- 設計: [docs/architecture.md](docs/architecture.md) / 要件: [docs/requirements.md](docs/requirements.md) / 進捗: [docs/development_plan.md](docs/development_plan.md)
