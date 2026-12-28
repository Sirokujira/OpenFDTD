# OpenFDTD Python ソルバー ユニットテスト

`python/sol` 以下に実装された FDTD ロジックの単体テスト。
期待値は C 版リファレンス (`sol/*.c`) および物理的な不変量から独立に導出している。

## 実行方法

```sh
cd python
pip install -r requirements.txt pytest
python -m pytest
```

## カバーしているロジック

| テストファイル | 対象 | 検証内容 |
| --- | --- | --- |
| `test_material_factor.py` | `sol.material.factor` | 空気/PEC/通常媒質/分散性媒質の係数、安定性の範囲 |
| `test_getspan.py` | `sol.material._getSpan` | 区間探索 (格子点・境界外・クランプ) |
| `test_dft.py` | `sol.dft.calc` | DFT の参照実装一致・線形性・周波数応答 |
| `test_planewave.py` | `sol.planewave.f` | 入射平面波と時間微分、伝搬遅延、打ち切り |
| `test_feed_volt.py` | `sol.feed.volt` | 給電波形の正規化・対称性 |
| `test_update_equivalence.py` | `sol.update{Ex..Hz}` | vector 版 / no-vector 版の数学的等価性 |
| `test_update_reference.py` | `sol.updateEx/Hx` | Yee 格子ステンシルの参照実装一致 |
| `test_average.py` | `sol.average.calcA` | 平均電磁界の和、加法性・非負性 |
| `test_input_data.py` | `sol.input_data` | 全入力キー、省略・空行、入力の誤りと非対応のキー |
| `test_datalib.py` | `datalib`, `post.post_data` | 書いた .ofd を読み戻した値 |
| `test_geometry.py` | `sol.geometry` | 全 14 形状の内外判定と線分を、C 版のソースをコンパイルして比べる |
| `test_post_plot.py` | `post.plot_*` | 図の線・面・題名を解析値と比べる |
| `compare_c.py` (スクリプト) | `ofd.py` 全体 | 同じ .ofd の C 版との一致 (後処理のログを含む)、`-vector`、4 スレッド、2 プロセス、1 プロセスが落ちたときに全体が終わること |
| `gpu_emu_check.py` (スクリプト) | `sol_cuda/` | `numba.cuda` の代用層 (`cuda_emu.py`) で全カーネルを走らせ CPU 版と比べる |
