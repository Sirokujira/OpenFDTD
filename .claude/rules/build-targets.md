---
paths:
  - "CMakeLists.txt"
  - "sol/**/*.c"
  - "cuda/**"
  - "cuda_mpi/**"
  - "mpi/**/*.c"
  - "post/**/*.c"
---

# 3 実装 (CPU / MPI / CUDA) とビルドリストの整合

**このリポジトリで最も踏みやすい落とし穴。手元の CPU ビルドでは検出できない。**

## ソースの選ばれ方が実装ごとに違う

| ターゲット | ソースの指定 | 影響 |
|---|---|---|
| `ofd` (CPU+OpenMP) | `file(GLOB sol/*.c)` | 新規ファイルが**自動で入る** |
| `ofd_cuda` | `set(SOURCES2 ...)` 手書き | 新規ファイルは**入らない** |
| `ofd_mpi` | `set(SOURCES3 ...)` 手書き + `mpi/*.c` の glob | 新規ファイルは**入らない** |
| `ofd_post` | `set(SOURCES3 ...)` 別定義 (5 ファイルのみ) + `post/*.c` | 同上 |

CI (`.github/workflows/ci.yml`) のジョブと守備範囲:

| ジョブ | ビルドするもの | 検証 |
|---|---|---|
| `build-cpu` / `build-macos` / `build-windows` | `ofd`, `ofd_post` | dipole スモーク + TPA 解析解 |
| `build-mpi` | `ofd_mpi`, `ofd_post` | dipole の 1/2 プロセス一致 + 分割不変性 + TPA 解析解 (2 プロセス) |
| `build-cuda` | `ofd_cuda`, `ofd_cuda_mpi` | `-cpu` 実行で TPA 解析解 + 分割不変性、代用層で GPU カーネルを実行 (`gpu_emu_check.sh`) |

`sol/` に新しい .c を足して `SOURCES2` / `SOURCES3` への追加を忘れると、
CPU ビルドだけ通って CUDA/MPI がリンクエラーになる。
**これは長期間 CI で検出できていなかった** (以前は 3 OS とも
`WITH_CUDA=OFF -DWITH_MPI=OFF` しかビルドしていなかった)。
現在は `build-mpi` / `build-cuda` が落ちる。編集時点で気付けるよう
`.claude/hooks/check-portability.sh` も編集のたびに検査する。

ランナーに GPU は無いので、CUDA 版の検証は `-cpu` (GPU を使わない実行モード)
で行う。セル毎の演算は `__host__ __device__` の共通関数なので物理の正しさは
判定できる。実機 GPU 実行は 2026-08-21 に Windows (RTX 3060, CUDA 13.1) で
確認済みだが、**CI は今も実機を通らない**。HDM (既定) で device メモリを
host から読む種類のバグ (HDF5 スナップショットで実際に踏んだ) は `-cpu` /
UM では出ないので、GPU 側を触ったら実機で HDM のまま一度走らせること。
TPA の透過率測定 (`cuda*/solve.cu` の `tpaMon`) も同じ種類で、2026-11 に
`field_at()` で 1 要素を device から写すよう直した (実機未確認)。
手順と合格基準は README の「実機 GPU での確認手順」。

`-cpu` はカーネルを通らないので、GPU カーネルは `data/sample/gpu_emu_check.sh` が
`tests/gpu_emu/` の代用層で走らせる (CUDA も GPU も不要、CI の `build-cuda` で実行)。
上の「HDM で host から読む」種類も検出する。カーネルを足したら、それを通る入力を
このスクリプトに足すこと (一度も起動されないカーネルがあると不合格になる)。

## 新しい sol/*.c を足すときの選択肢

1. **3 実装すべてで使う** → `SOURCES2` (CUDA) と `SOURCES3` (MPI) の両方に追加。
2. **GPU では別実装にする** → `cuda/<同名>.cu` を実装する
   (`updateEx.c` ↔ `cuda/updateEx.cu` のように対になっている)。
3. **一部の実装だけ対応する** → README の「実装ごとの対応状況」表に明記する。

## 現状の意図的な除外

- `sol/solve.c` — MPI は `mpi/solve.c`、CUDA は `cuda/solve.cu` と対になっている。
- `sol/updateTpa.c` — CPU と MPI は対応済み (SOURCES3 に登録)。
  CUDA は `cuda/updateTpa.cu` と対になっている (`CUDA_SOURCES` と
  `CUDA_SOURCES2` に登録、SOURCES2 には `sol/updateTpa.c` を入れないこと)。
- `mpi/comm_E.c` — E ハロー交換の CPU 実装。CUDA+MPI では E が device 側に
  あり得るので `cuda_mpi/comm_cuda_E.cu` (同じ交換内容の GPU 版) を使う。
  `MPI_SOURCES2` には入れない (`cuda_mpi/*.cu` は glob で自動的に入る)。

## MPI で踏んだ落とし穴 (すべて修正済み。同じ轍を踏まないこと)

- **入力データを配り忘れるとデッドロックする**。`mpi/comm.c` の
  `comm_broadcast()` は rank 0 が読んだ入力を他ランクへ配る。**新しい入力キーを
  足したらここにも足すこと**。配り忘れると rank != 0 でその機能が丸ごと無効に
  なり、機能内の集団操作 (通信・Allreduce) の呼び出しがランク間で食い違って
  デッドロックする。TPA (`NTpa` / `Tpa` / `WaveAmp` / `WaveOmega`) で実際に踏んだ。
  症状は「1 プロセスなら正常、2 プロセス以上でハング」。
- **rank 条件の中で HDF5 の集団操作を呼ばない**。並列 HDF5
  (`H5Pset_fapl_mpio`) では `H5Gcreate` / `H5Dcreate` / `H5Dclose` /
  `H5Gclose` / `H5Fclose` は全ランクが同じ順序で呼ぶ必要がある。
  以前は `if (io)` / `if (commRank == 0)` の中で呼んでいてデッドロックしていた。
  このファイルに書かれるのはすべて rank 0 の値なので、**直列ドライバで
  rank 0 だけが開く**形にして解決済み (`ofd_post` が読む構造は不変)。
  → **MPI ビルドに並列 HDF5 は不要**になった。
- **TPA は成分の間で E を交換する** (`mpi/solve.c` / `cuda_mpi/solve.cu`)。`updateTpa` は Ex → Ey → Ez の
  順に減衰し、後の成分は減衰後の前の成分を読む。3 成分を先にまとめて交換して
  いたため境界の隣接値だけ減衰前になり、x に一様でない場で結果が分割に依存して
  いた (`decomp_check.sh` の tpa_half で検出、`updateTpaComp` で修正)。
- `comm_X/Y/Z` は **H 面しか交換していない**。E の近傍を読む処理を追加する
  場合は `mpi/comm_E.c` の `comm_E_X/Y/Z()` を先に呼ぶこと。
- ログ出力の改行に全角の `¥n` を使わない (`\n`)。`ofd.log` が 1 行に潰れて
  検証スクリプトが値を取れなくなる。

## MPI の検証手順

```bash
apt-get install -y libhdf5-dev libopenmpi-dev openmpi-bin
cmake -B build-mpi -DCMAKE_BUILD_TYPE=Release -DWITH_CUDA=OFF -DWITH_MPI=ON
cmake --build build-mpi --target ofd_mpi -j4

# プロセス数・分割方向によらず結果が一致することを必ず確認する
for p in "1 1 1" "1 1 2" "2 1 1" "1 2 1" "2 2 2"; do
  mpirun --allow-run-as-root --oversubscribe -n $(echo $p | tr ' ' '*' | bc) \
    ./bin/ofd_mpi -p $p -n 1 tpa_slab.ofd >/dev/null
  grep -o "TPA: transmission = [0-9.]*" ofd.log | tail -1
done

# 3 次元に広がる場でも確認する。TPA の平板は x / y に一様なので、x / y 分割の
# ハロー交換を壊しても透過率が変わらず見逃す (2026-11 の変異試験で判明)
sh data/sample/decomp_check.sh "$PWD/bin/ofd_mpi" /tmp/decomp
```

## 既存機能に手を入れるとき

`sol/solve.c` を変更したら `mpi/solve.c` と `cuda/solve.cu` にも同じ修正が
要るか必ず確認する (同名の別実装が並んでいる)。
