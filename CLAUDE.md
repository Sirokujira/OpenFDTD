# OpenFDTD

3 次元 FDTD 電磁界ソルバー (C)。OpenFDTD-X (GUI) から QProcess で起動される
処理カーネル。**CPU (OpenMP) / MPI / CUDA / CUDA+MPI の 4 実装**を持ち、
後処理は別バイナリ `ofd_post` が同じ .ofd を読んで行う。

**`AGENTS.md`** に同じ規約を単独で読める形でまとめてある (Codex 等、
`CLAUDE.md` / `.claude/rules/` を読まないエージェント向け)。
**規約を変えたら両方直すこと。**

## ビルド / テスト

依存は HDF5 (と OpenMP)。素の環境では `find_package(HDF5)` で落ちるので
先に入れる — Linux: `apt-get install -y libhdf5-dev`、macOS: `brew install hdf5 libomp`、
Windows: vcpkg (CI と同じ `hdf5[core,zlib]:x64-windows-static-md`)。

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DWITH_CUDA=OFF -DWITH_MPI=OFF
cmake --build build -j"$(nproc)"

# 回帰 (dipole): ログの収束履歴・インピーダンス表が変更前と一致すること
mkdir -p /tmp/smoke && cp data/sample/dipole.ofd /tmp/smoke/ && cd /tmp/smoke
$OLDPWD/bin/ofd -n 2 dipole.ofd && grep "normal end" ofd.log

# 検証 (いずれも解析解・厳密解との比較)
sh data/sample/tpa_slab_check.sh         bin/ofd /tmp/tpa-check      # TPA ±7%、電界の向き X / Y / Z で一致
sh data/sample/thermal_material_check.sh bin/ofd /tmp/thermal-check  # 熱解析の材料参照
sh data/sample/sphere_rcs_check.sh       bin/ofd /tmp/rcs-check      # 平面波 RCS vs Mie
sh data/sample/pml_reflection_check.sh   bin/ofd /tmp/pml-check      # PML 反射 vs 大領域の参照
sh data/sample/dipole_gain_check.sh      bin/ofd /tmp/gain-check     # 遠方界の利得 (∮G=4π, 2.15 dBi)
sh data/sample/pec_plate_check.sh        bin/ofd /tmp/pec-check      # 平面波の全電界 (定在波 2|sin kz|)
sh data/sample/slab_rt_check.sh          bin/ofd /tmp/slab-check     # 誘電体・磁性体の板の反射 0.6 / 透過 0.8
sh data/sample/slab_loss_check.sh        bin/ofd /tmp/slab-loss      # 発熱密度の絶対値 (損失板の吸収率 vs 解析解)
sh data/sample/hdf5_post_check.sh        bin/ofd /tmp/h5post-check   # ofd_post -h5 が ofd.out と同じ出力
sh data/sample/thread_check.sh          "$PWD/bin/ofd" /tmp/thread-check  # -n 1 と -n 4 でログが一致 (OpenMP の競合)
sh data/sample/datalib_check.sh         "$PWD/bin/ofd" /tmp/datalib-check  # datalib (.ofd を作る C API) のサンプルが手書きの .ofd と同じ結果
sh data/sample/cli_check.sh             "$PWD/bin/ofd" /tmp/cli-check     # 引数の誤り・無い入力で落ちないこと、終了コード (ofd / ofd_post)
sh data/sample/decomp_check.sh          "$PWD/bin/ofd_mpi" /tmp/decomp-check  # MPI の分割 (x/y/z/2x2x2) で 1 プロセスと一致
# Python 版 (pip install -r python/requirements.txt pytest)
(cd python && python -m pytest) && python python/tests/compare_c.py bin/ofd /tmp/compare-c  # C 版と結果が一致
(cd python && python tests/gpu_emu_check.py /tmp/pygpu-emu)  # Python の GPU カーネル (GPU 不要。代用層で走らせて CPU 版と比べる)
# GPU カーネル (CUDA も GPU も不要。.cu を代用層で C++ としてビルドし、HDM 相当で走らせて -cpu と比べる)
sh tests/gpu_emu/build.sh /tmp/gpu-emu && sh data/sample/gpu_emu_check.sh /tmp/gpu-emu /tmp/gpu-emu-check
# メモリ安全 (全サンプル × ofd + ofd_post を ASan で。ビルド方法はスクリプト冒頭)
sh data/sample/asan_check.sh <asan の ofd> <asan の ofd_post> /tmp/asan-check
```

`/check` (ビルド+回帰+TPA)、`/preflight` (push 前の一括点検)、
`/add-feature` (3 実装の整合と検証込みの機能追加) のスラッシュコマンドがある。

## ディレクトリ構成

| パス | 役割 |
|---|---|
| `python/` | Python 版 (numba)。C 版と別に書かれた実装。CI が同じ .ofd の結果を C 版と比べる。`tpa` / `waveamp` は非対応 (エラー) |
| `sol/` | CPU (OpenMP) 実装。入力パース・setup・FDTD 更新・出力 |
| `mpi/` | MPI 版の差分 (`comm*.c`, `setup_mpi.c`, `solve.c`)。他は `sol/` を共用 |
| `cuda/`, `cuda_mpi/` | GPU カーネル (`.cu`)。`sol/` の一部と同名で対になる |
| `post/` | 後処理 `ofd_post` (遠方界・近傍界・作図) |
| `src/` | 各実装の `main` |
| `datalib/` | `.ofd` を作る C API とサンプル (ソルバーとは独立。.ofd の書式を変えたら合わせる) |
| `include/` | 共通ヘッダ (`ofd.h`, `complex.h`, `ofd_prototype.h` 等) |
| `data/sample/` | サンプル .ofd と検証スクリプト |

## 詳細な規則

作業対象のファイルに応じて `.claude/rules/` が自動で読み込まれる。
先に目を通しておくべきもの:

- `.claude/rules/build-targets.md` — **このリポジトリで最も踏みやすい罠**。
  CPU ビルドは `file(GLOB sol/*.c)` だが CUDA/MPI は手書きリストで、
  `sol/` に .c を足すと手元の CPU ビルドは通り、CUDA/MPI だけが壊れる
  (CI の `build-mpi` / `build-cuda` では落ちる)。編集のたびに `.claude/hooks/check-portability.sh` が検査する。
- `.claude/rules/portability.md` — MSVC で実際に踏んだ落とし穴
  (VLA 禁止 / OpenMP インデックス事前宣言 / float\*・double\* の取り違え /
  MATH_LIB / スタックサイズ)。
- `.claude/rules/features.md` — 入力キーの後方互換規則、`ofd_post` が
  新キーを無視できることの確認、検証ケースと CI (3 OS) の作り方。

## CI

`.github/workflows/ci.yml` は 6 ジョブ:

- `build-cpu` / `build-macos` (libomp) / `build-windows`
  (MSVC + Ninja + vcpkg `hdf5[core,zlib]:x64-windows-static-md` —
  szip は libaec の 429 で落ちるため使わない) — `ofd` / `ofd_post`
- `build-mpi` — `ofd_mpi` (1/2 プロセス一致・分割不変性・解析解)
- `build-cuda` — `ofd_cuda` / `ofd_cuda_mpi` (`-cpu` 実行 + 代用層での GPU カーネル実行で判定)
- `test-python` — Python 版の pytest と、C 版との結果の比較 (GPU 版 `python/sol_cuda/` は代用層で実行。実機は未確認)

ランナーに GPU は無いので、CUDA 版は `-cpu` 実行で物理まで判定する。
実機 GPU 実行は 2026-08-21 に Windows (MSVC 14.36 + CUDA 13.1 + MS-MPI 10.1,
RTX 3060) で `ofd_cuda` / `ofd_cuda_mpi` (2 ランク) が dipole で CPU 版と
一致することを確認した。このとき **HDM (既定) で HDF5 スナップショットが
device メモリを host から読んで落ちる**バグを見つけて直している
(`cuda/solve.cu` / `cuda_mpi/solve.cu` の `snapshot_host_fields`) — `-cpu` と
UM では出ないので CI では検出できない種類の不具合。GPU 側を触ったら
実機で一度は HDM (既定) のまま走らせること。
TPA の透過率測定 (`cuda*/solve.cu` の `tpaMon`) も同じ種類で、2026-11 に
`field_at()` で 1 要素を device から写すよう直した (実機未確認)。
手順と合格基準は README の「実機 GPU での確認手順」
(`sh data/sample/gpu_check.sh <bin> <作業>` で一括実行できる)。
GPU カーネルそのものは `data/sample/gpu_emu_check.sh` が CI で走らせる。
`tests/gpu_emu/` の代用層は device メモリを host から触れない番地にするので、上の
2 つのバグの種類も検出する。実機の丸め・同時実行の競合・ドライバは見られないので、
実機での確認の代わりにはならない。
タグ `v*` push で Release にバイナリ添付。
