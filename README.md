# OpenFDTD

3次元 FDTD (時間領域有限差分) 法による電磁界ソルバー。
[本家 OpenFDTD](http://www.e-em.co.jp/OpenFDTD/) をベースに、
HDF5 出力・熱解析レイヤ・Touchstone 出力などを拡張したフォークです。
GUI フロントエンド [OpenFDTD-X](https://github.com/Sirokujira/OpenFDTD-X)
から subprocess として起動されます (テキストの `.ofd` が両者の契約)。

## 処理部の構成

| ディレクトリ | 役割 |
|---|---|
| `src/sol_Main.c` | ソルバー `ofd` のエントリ。入力読込 → セットアップ → `solve()` → 出力 |
| `src/post_Main.c` | ポストプロセッサ `ofd_post` のエントリ。`post_data()` → `readout()` → `post()` |
| `sol/` | 処理本体: Yee 格子更新 (`updateEx..updateHz`)、境界条件 (Mur/PML/PBC)、給電/平面波、近傍界 DFT (`dftNear3d`)、遠方界 (`farfield`)、S パラメータ/入力インピーダンス/結合度/散乱断面積の出力 |
| `sol/solve.c` | メイン時間ループ。平均収束判定に加え、**HDF5 時系列出力と発熱密度の出力 (実験的)** を含む |
| `post/` | 描画・出力: ev2/ev3 図形 (`ev2d`/`ev3d`)、周波数特性・遠方界・近傍界プロット、HDF5 読込 (`readhdf5`) |
| `mpi/`, `cuda/` | MPI 並列版 (`ofd_mpi`) と CUDA 版 (`ofd_cuda`) の差し替えカーネル |
| `include/` | 共有ヘッダ (`ofd.h` のグローバル格子/配列、`ofd_prototype.h`) |

### 入出力

- 入力: `.ofd` テキスト (`sol/input_data.c` が解釈。mesh/material/geometry/
  feed/planewave/point/abc/pbc/frequency1/2/solver/tpa/waveamp/hdf5 +
  `plot*` ポストキー)

  `geometry` の形状コードは次の 14 種類です (`sol/ingeometry.c`)。

  | コード | 形状 | パラメータ数 |
  |---|---|---|
  | 1 | 直方体 | 6 |
  | 2 | 楕円体 | 6 |
  | 11 / 12 / 13 | X / Y / Z 円柱 | 6 |
  | 31 / 32 / 33 | X / Y / Z 三角柱 | 8 |
  | 41 / 42 / 43 | X / Y / Z 角錐台 | 8 |
  | 51 / 52 / 53 | X / Y / Z 円錐台 | 8 |

  `sol/ingeometry.c` には 54〜56 と 61〜66 のコードも書かれていますが、
  まとめてコメントアウトされていて**有効ではありません**。これらを指定すると
  入力の時点でエラーになります (以前は素通りして `No. of Geometries` には
  数えられるのに物体がどこにも作られず、`normal end` で終わっていました)。
- 出力:
  - `ofd.log` — 実行ログ (収束履歴、`=== normal end ===` で正常終了)
  - `ofd.out` — ポスト処理用バイナリ (ポストの正本)
  - `time_series_data.h5` — HDF5。表示用の時系列・分布データ
    (→ [HDF5 出力](#hdf5-出力-画面表示用))
  - `ofd_post` 実行後: `ev.ev2` / `ev.ev3` (図形)、`far1d.log` /
    `far2d.log` / `near2d.log` など

### HDF5 出力 (画面表示用)

`time_series_data.h5` は GUI ([OpenFDTD-X](https://github.com/Sirokujira/OpenFDTD-X))
での可視化を想定した出力です。書き込みは `sol/outputHdf5.c` に集約しています
(API とファイル構成の詳細は `include/ofd_hdf5.h` のコメント)。

| グループ | 内容 | 用途 |
|---|---|---|
| `/geometry` | `Xn/Yn/Zn` (節点座標), `Xc/Yc/Zc`, `Gline` (形状の線分), `MGline` (線分ごとの材料 id) | 格子・構造の描画 (材料別の色分け) |
| `/timeseries` | `E`/`H` {nsnap, Nx+1, Ny+1, Nz+1, 3} の**瞬時値**, `time`/`time_H`/`itime` | 時間領域アニメーション |
| `/freqdomain` | `E`/`H` {NFreq2, Nx+1, Ny+1, Nz+1, 3, 2} の複素振幅, `freq` | 振幅・位相の分布図 |
| `/loss` | `P_loss` {NFreq2, Nx+1, Ny+1, Nz+1}（入射振幅 1 あたりの相対量）| 発熱・損失分布 |
| `/convergence` | `iter`/`E`/`H` | 収束履歴のグラフ |
| `/metadata` | `Nx..Nz`, `Dt`, `Freq1/2`, `VFeed`/`IFeed`, `Surface`, `input_impedance` 他 | 解析条件・Zin 等 |

- 電磁界配列は **(i,j,k,成分) の自然な 3 次元形状**で、PML/Mur の冗長領域を
  除いた物理領域のみ。ソルバー内部の 1 次元添字 (`NA(i,j,k)`) を表示側が
  知る必要はありません。
- 値は **float32 + gzip 圧縮 + チャンク化**。`/timeseries` は
  `H5S_UNLIMITED` の追記形式で、`Solver.nout` ステップごとに 1 枚増えます。
- 成分は Yee 格子上の生の値です。節点 (i,j,k) の `Ex` は
  (i,j,k)-(i+1,j,k) 稜線上の値なので、必要なら表示側で補間してください
  (周波数領域の節点補間は `sol/nearfield_c.c` の `NodeE_c`/`NodeH_c` が実装)。
- `E` と `H` は leapfrog により半ステップずれます。`time` が `E` の時刻、
  `time_H = time - Dt/2` が `H` の時刻です。

#### 出力の制御 (`hdf5` キー)

```
hdf5 = <output> [interval]
  output   : 0 = HDF5 を出力しない / 1 = 出力する (既定 1)
  interval : 瞬時値スナップショットの間隔 [ステップ]
             (既定 0 = solver の nout に従う)
```

省略時は従来と完全に同じ挙動です。表示用の時系列は容量が大きいので、
不要なら `hdf5 = 0`、粗くてよければ `interval` を大きく取ります
(dipole で `hdf5 = 1 200` にすると 12 枚 → 3 枚、5.2MB → 1.6MB)。
`interval` は瞬時値を出せるのが `solver` の `nout` ごとなので、
その倍数に切り上げられます。

#### 構成の検査 (`hdf5_layout_check.sh`)

書き手 (`sol/outputHdf5.c`) と読み手 (契約 `include/ofd_hdf5.h` /
`post/readhdf5.c`) でパスがずれると、実行は `normal end` で終わるのに
**表示だけ出ない**形で静かに壊れます。CI の 5 ジョブすべてで検査します。

```sh
sh data/sample/hdf5_layout_check.sh /path/to/bin/ofd /tmp/h5layout
```

検査の実体は 2 通りで、環境に応じて自動で選ばれます。

| 方法 | 使う条件 |
|---|---|
| `h5ls` | `hdf5-tools` が入っている (Linux / macOS) |
| `ofd_h5check` | 入っていない場合の代替 (`tools/h5check.c`) |

`ofd_h5check` はソルバーと同じ HDF5 ライブラリをリンクするだけの小さな
道具です。Windows の CI は vcpkg の静的ビルド
(`hdf5[core,zlib]:x64-windows-static-md`) を使うのでツール類が PATH に
来ず、**以前は Windows と macOS で HDF5 の中身がまったく検証されて
いませんでした**。どちらも無い場合は検査を飛ばさずエラーで止めます。

```sh
cmake --build build --target ofd_h5check   # 必要ならこれでビルドする
```

`tools/` に置いてあるのは意図的です。`sol/` に .c を足すと CPU ビルド
(`file(GLOB sol/*.c)`) にだけ入り、手書きリストの CUDA (`SOURCES2`) と
MPI (`SOURCES3`) が静かにリンクエラーになります
(`.claude/rules/build-targets.md`)。

#### 実装ごとの対応状況

| 実装 | `/timeseries` (瞬時値) | その他のグループ |
|---|---|---|
| CPU (`ofd`) | 対応 | 対応 |
| MPI (`ofd_mpi`) | 対応 | 対応 |
| CUDA (`ofd_cuda`) | 対応 | 対応 |
| CUDA+MPI (`ofd_cuda_mpi`) | 対応 | 対応 |

MPI 版は各ランクが部分領域しか持たないため、`mpi/comm.c` の
`comm_snapshot()` が時間ループ内で全域を rank 0 に集めてから書きます
(`/freqdomain` は従来どおり `comm_near3d()` の集約後)。
`comm_snapshot()` は全ランクが参加する集団操作なので、**rank 条件の中で
呼んではいけません** (デッドロックします)。

#### PC 間 (マルチノード) で動かすとき

ファイル入出力はすべて rank 0 に閉じている (入力 `.ofd` は rank 0 が読んで
`comm_broadcast()` で配り、`ofd.log` / `ofd.out` / `time_series_data.h5` も
rank 0 だけが書く) ので、**共有ファイルシステムは不要**です。rank 0 を置く
ノードに入力があればよく、成果物もそこに集まります。

ノードを跨ぐと、スナップショットの集約が実ネットワークを流れます。
表示用の時系列が不要・粗くてよい場合は `hdf5` キーで抑えてください。

```
hdf5 = 0        # 時系列を出さない (集約の通信も行われない)
hdf5 = 1 500    # 間隔を粗くする (間引いたステップでは通信もしない)
```

集約は次の 2 点で軽くしてあります。

- 送るのはローカル配列全体ではなく rank 0 が実際に読む範囲だけ
  (ABC の余白を含まない。PML 8 層・100³/2 分割で 41% 削減)
- rank 0 は全域配列を持たず、届いた分をその場で出力バッファへ書き込む
  (逐次ストリーミング集約)

GPU をノードごとに割り当てるには `-hosts` を使います
(`cuda_mpi/rank2device.cu` がグローバル rank をノード内デバイス番号へ写像)。
ノード間の H 面交換はデバイス→ホストへコピーしてから MPI に渡すので、
**CUDA-aware MPI は不要**です。

```
mpiexec -n 8 ofd_cuda_mpi -gpu -hosts 4 2 2 2 2 -p 2 2 2 model.ofd
```

CI ではノードを跨いだ実行そのものは行えませんが、`--mca btl tcp,self` で
共有メモリ転送を無効化し、**物理的に別ノードへ送るときと同じ転送経路**を
単一ランナーで通す検証を入れています
(`data/sample/mpi_network_check.sh`、`build-mpi` / `build-cuda` で実行)。

```sh
sh data/sample/mpi_network_check.sh /path/to/bin/ofd_mpi /tmp/mpi-network
```

異機種のノードを混ぜた場合、丸め順序の違いでビット一致は保証されません
(物理的な正しさは保たれます)。

dipole サンプルで、`/timeseries` `/freqdomain` `/geometry` のいずれも
**1 / 2 / 4 プロセスの MPI 実行が CPU 版とビット一致**することを
`h5diff` で確認しています。

### 発熱密度 (熱解析の入力、実験的)

4 実装 (`ofd` / `ofd_mpi` / `ofd_cuda` / `ofd_cuda_mpi`) とも、DFT 済み電磁界から
発熱密度 P_loss を計算し (共通の `power_loss()`、`sol/setupDft.c`)、
`ofd.log` と HDF5 の `/loss/P_loss` に書き出します。
**温度分布そのものは計算しません** (理由は下の制約を参照)。

発熱密度は各セル・各成分について

```
p = (1/2) σ_e |E|² + (1/2) σ_m |H|²   [W/m³]
```

で、σ_e は導電率 (material の 3 番目の値)、σ_m は磁気導電率 (同 5 番目) です。
分散材料 (`material = 2 ...`) は誘電率の虚部を σ_e = ω ε0 ε'' に直して使います。
平面波入射では、散乱界の DFT に入射界を足した全界で計算します。
二光子吸収 (`tpa`) の損失は含みません。
**材料は成分ごとの材料 ID 配列 (`iEx`..`iHz`) からセル毎に引きます**。
実行すると `ofd.log` に、セル体積で重み付けした総和が周波数ごとに出力されます:

```
Thermal: dissipated[0] = <値> (f=<周波数> Hz)
```

近傍界 DFT は入射スペクトルで正規化されている (`sol/setupDft.c`) ため、
この値は入射振幅 1 (平面波なら 1 V/m、給電なら 1 V) あたりの相対量です。検証は
`data/sample/thermal_slab.ofd` + `data/sample/thermal_material_check.sh` で、
σ を変えたときの 4 つの性質 (σ>0 で正 / 同一材料なら material id に依らず
一致 / σ=0 で 0 / σ 2 倍で 2 倍) を判定します。値そのものは
`data/sample/slab_loss_check.sh` が、損失板の吸収率を解析解と比べます
(±1%。実測は電気の損失 0.2082 / 解析解 0.2086、磁気の損失 0.1921 / 0.1924)。

```sh
sh data/sample/thermal_material_check.sh /path/to/bin/ofd /tmp/thermal
sh data/sample/slab_loss_check.sh        /path/to/bin/ofd /tmp/slab-loss
```

2026-12 より前の版は、磁気の損失が η0² (約 14 万) 倍に出ていました
(FDTD の H は η0 倍した値なのに割っていなかった)。平面波入射では散乱界だけの損失、
分散材料では 0 でした。給電 + 導電率だけの入力の値は変わりません。

現状は次の制約があります:

- **CUDA 版の発熱密度は実機 GPU では未確認**です (`-cpu` 実行と CI の代用層
  `data/sample/gpu_emu_check.sh` では、CPU での計算と一致することを確認済み)
- **P_loss は絶対値 (W/m³) ではなく入射振幅 1 あたりの相対量**です。
  実際の W/m³ にするには入射電力からの換算が要ります
- **温度分布は計算しません**。以前は 3 次元熱拡散
  (`updateTemperature`) を毎ステップ回していましたが、結果はどこにも
  出力されず捨てられていた上に、数値的にも物理的にも意味を持って
  いなかったため削除しました:
  - 時間刻みが FDTD の Dt (光学解析では ~1e-16 s) のままで、
    `T += Dt * P_loss` の増分 (~7e-18) が初期温度 20 の倍精度分解能
    (4.4e-15) に完全に吸収されていた
    (`thermal_slab.ofd` でも最後まで全セル T = 20 のまま)
  - 温度を周波数ごとに持っていた (温度は全周波数の発熱の合計で決まる
    単一のスカラー場)
  - ラプラシアンが一様格子 (平均 `(Xn[Nx]-Xn[0])/Nx` 等) 前提で、
    OpenFDTD が許す不等間隔メッシュに対応していなかった

  温度分布を出すには、熱拡散用の別の時間刻み (fs ではなく us〜s の
  オーダー)、入射電力からの絶対値換算、材料ごとの熱拡散係数、
  不等間隔格子のラプラシアンが要ります。ここで出力する P_loss が
  その入力になります

### 平面波励振の検証 (完全導体球 RCS)

平面波入射の散乱断面積を、完全導体球の Mie 厳密解と比較します
(`data/sample/sphere_rcs.ofd` + `data/sample/sphere_rcs_check.sh`)。

```sh
sh data/sample/sphere_rcs_check.sh /path/to/bin/ofd /tmp/rcs
```

半径 a = 0.05 m、ka = 3.0 の完全導体球に対し、Mie 級数から
後方 σ = 4.0901e-03 m²、前方 σ = 8.4797e-02 m² が期待値です。
球を直交格子で階段近似するため厳密一致はせず、実測比は Δ=λ/25 で
後方 1.13 / 前方 1.37 (Δ=λ/20 では 1.41 / 1.45 で、細かくすると Mie 解へ
近づく)。判定は 0.625〜1.6 倍と広めに取っています。

この検証を入れたのは、**平面波の波源設定が壊れると断面積が 0 や NaN になる
一方でログは `normal end` で終わる**ためです (実際に、ガウス微分パルスの幅
パラメータが 10⁴ 倍大きく入射波が事実上存在しない状態が長期間続き、
全周波数帯の平面波サンプルの断面積が恒等的に 0 になっていました)。
近傍界 DFT の正規化係数が 0 になる場合は `sol/setupDft.c` がエラーで停止します。

### ベクトル化更新経路 (`-vector`) の検証

界の更新には**独立した 2 つの実装**があり、実行時オプションで切り替えます。

| オプション | 実装 |
|---|---|
| `-no-vector` (既定) | セル毎に材料 ID (`iEx`..`iHz`) を引き、材料テーブル `C1/C2/D1/D2` の係数で更新する。PEC は `if` 分岐で特別扱いする |
| `-vector` | `setup_vector()` が全セル分の係数を配列 `K1Ex`..`K2Hz` に展開しておき、分岐なしで更新する。PEC は分岐ではなく `K1 = K2 = 0` という係数で表現する |

対象は `sol/update{Ex..Hz}.c` の 12 関数 (`_f_`/`_p_` × vector/no_vector) と
`sol/setup_vector.c`、および CUDA 側の同名カーネルです。4 実装すべてが
`-vector` を受け付けます。

同じ入力を両経路で流し、`ofd.log` の完全一致と HDF5 の界データの一致
(相対 1e-5) を判定します。

```sh
sh data/sample/vector_check.sh /path/to/bin/ofd /tmp/vector

# MPI / CUDA にも同じスクリプトを掛けられる
OFD_LAUNCHER="mpirun -n 2" OFD_ARGS="-p 1 1 2" \
  sh data/sample/vector_check.sh /path/to/bin/ofd_mpi /tmp/vector-mpi
OFD_ARGS="-cpu" sh data/sample/vector_check.sh /path/to/bin/ofd_cuda /tmp/vector-cuda
```

判定用に `data/sample/vector_lossy_feed.ofd` と
`data/sample/vector_lossy_pw.ofd` を置いています。**既存 27 サンプルでは
この検証が成立しない**ためです:

- 更新係数は `C1 = εr/denom, C2 = 1/denom` (H 側は `D1 = μr/denom,
  D2 = 1/denom`) なので、**真空では `C1 = C2 = 1`、PEC では `C1 = C2 = 0`**
  になります。つまり真空 + PEC だけの構成では、`C1` と `C2` (`D1` と `D2`)
  を取り違えても結果が 1 ビットも変わりません。`σ_m > 0` の材料は既存
  サンプルにひとつも無く、`debye.ofd` の損失材料は `material` に定義
  されているだけで `geometry` に配置されていませんでした
- 入射項は入射方向に依存します。既存サンプルが使う軸平行入射
  (`planewave = 90 0 1`) では入射界が `E = (0,0,1)`, `H = (0,1,0)` となり、
  **Ex / Ey / Hx / Hz の入射項が恒等的に 0** になります。さらに垂直偏波では
  入射 H の z 成分が、水平偏波では入射 E の z 成分が、方向に依らず厳密に 0
  になるため、6 成分を網羅するには斜め入射かつ両偏波が要ります

この 2 点を満たすよう、εr = 4 / μr = 2 の材料を実際に配置し、斜め入射
(θ=55°, φ=35°) を両偏波で流しています。`sol/update*.c` の係数参照 4 箇所
(回転項・入射 dfi 項・入射 fi 項・`_f_`/`_p_`) × 6 成分 = 24 通りに
意図的な取り違えを入れて、**24 通りすべてがこの検証で NG になる**ことを
確認しています (追加サンプルを外すと 24 通りとも素通りします)。

### PML 吸収境界の検証

`abc = 1 L M R0` の PML が実際に反射を抑えていることを、時間ゲート付きの
参照解比較で確かめます (`data/sample/pml_reflection.ofd` +
`data/sample/pml_reflection_check.sh`)。

```sh
sh data/sample/pml_reflection_check.sh /path/to/bin/ofd /tmp/pml

# MPI / CUDA にも同じスクリプトを掛けられる
OFD_LAUNCHER="mpirun -n 2" OFD_ARGS="-p 1 1 2" \
  sh data/sample/pml_reflection_check.sh /path/to/bin/ofd_mpi /tmp/pml-mpi
OFD_ARGS="-cpu" sh data/sample/pml_reflection_check.sh /path/to/bin/ofd_cuda /tmp/pml-cuda
```

一辺 24 セル + PML 8 層の領域と、同じセル幅で一辺 104 セルに広げた参照
(Mur) を走らせ、参照の境界反射が観測点へ戻る前 (150 ステップ) までの
観測点の時系列 (HDF5 の `/metadata/VPoint`) の差を比べます。判定は各点で
`max|V_pml - V_ref| / max|V_ref| <= 0.025`。実測は PML 0.010〜0.017、
同じ大きさの Mur-1st は 0.032〜0.080 です。時系列はソルバーと一緒に
ビルドされる `ofd_h5check -d` で読むので、h5dump の無い Windows / macOS
でも動きます。

この判定が捕まえるのは符号の誤り (発散) や損失の勾配の欠落のような
大きな壊れ方です。正常な PML でも角の領域と近傍界で 1% 程度の差が残る
ため、損失分布の添字 ±1 や σmax の定数倍といった細かい誤りは埋もれます。
そちらはユニットテスト `tests/test_pml.c` が式の単位で検出します
(理論反射率 `R(0) = exp(-2∫σ dx)` が R0 に戻ること、6 成分の分割界の
更新式、境界材料の引き継ぎ)。

なお PBC を指定すると PML は Mur-1st に置き換えられます
(`sol/input_data.c`)。

### 遠方界の利得の検証

ofd_post が出す利得 (`far1d.log` / `far2d.log` の E-abs[dB]) は、給電の入力電力
`Pin`、正規化係数 `farfactor`、等価面の電磁流、遠方界の積分をつないだ量です。
どこかの係数が違っても dB の値がずれるだけで正常に終わるので、損失の無い
半波長ダイポールについて、コードとは独立に決まる量で判定します
(`data/sample/dipole_gain.ofd` + `data/sample/dipole_gain_check.sh`)。

```sh
sh data/sample/dipole_gain_check.sh /path/to/bin/ofd /tmp/gain

# MPI / CUDA にも同じスクリプトを掛けられる (ofd_post はソルバーと同じ場所のもの、
# 別の場所なら OFD_POST で指定)
OFD_LAUNCHER="mpirun -n 2" OFD_ARGS="-p 1 1 2" \
  sh data/sample/dipole_gain_check.sh /path/to/bin/ofd_mpi /tmp/gain-mpi
OFD_ARGS="-cpu" sh data/sample/dipole_gain_check.sh /path/to/bin/ofd_cuda /tmp/gain-cuda
```

| 判定 | 期待値 | 根拠 | 実測 (2026-11) |
|---|---|---|---|
| (1/4π)∮G dΩ | 1 ± 3% | 損失が無いので放射電力 = 受け入れた電力 | 1.0007 |
| 同 (`matchingloss = 1`) | 1 − \|Γ\|² ± 3% | 分母が給電線からの電力 Pin/(1−\|Γ\|²)。Γ は ofd.log の 3 GHz の反射 | 0.6523 (期待 0.6518) |
| 正面 (θ = 90°) の利得 | 2.15 dBi ± 0.4 dB | 半波長ダイポールの指向性 1.64 | 2.34 dBi |
| 軸方向 (θ = 0°) | −20 dB 未満 | 零点 | −240 dB |
| far0d.log の正面 (θ = 90°, φ = 0°) | far1d と同じ ±0.01 dB | z 軸まわりの対称性 | 2.3362 / 2.3362 |
| far0d.log の RHCP / LHCP | E-abs − 3.0103 dB ±0.01 | 直線偏波は両円偏波に半分ずつ | −0.6741 / −0.6741 |

積分は far2d.log (θ, φ とも 10° 刻み) の台形則です。領域は dipole.ofd と同じセルで
±0.15 m に広げています。dipole.ofd の大きさ (先端から 0.5λ で Mur-1st) では
境界の反射で積分が 0.94 になります。遠方界の係数・入力電力の式に入れた 7 通りの
誤り (8π→4π、1/2 の欠落、不整合損の無視、Pin の虚部の欠落、電流の半ステップの
欠落、面素の誤りなど) はすべて NG になります。

### 平面波の全電界の検証

ソルバーは散乱界で解き、ofd_post が近傍界の表示で入射界 (`post/planewave.c`) を
足して全電界にします (`near1dnoinc = 0` / `near2dnoinc = 0`、既定)。入射界の
位相の基準点・向き・波数が違っても普通に終わるので、周期境界で無限に広い
完全導体の平板に平面波を垂直に当て、導体の法線上の線を解析解と比べます
(`data/sample/pec_plate.ofd` + `data/sample/pec_plate_check.sh`)。

```sh
sh data/sample/pec_plate_check.sh /path/to/bin/ofd /tmp/pec
```

| 判定 | 解析解 | 許容 | 実測 (2026-11) |
|---|---|---|---|
| 全電界 (導体の前) | \|E\| = 2\|sin kz\| (定在波) | ±0.1 | 0.053 (λ/20 の格子の数値分散) |
| 全電界 (導体の中) | 0 | < 1e-3 | 2e-7 |
| 散乱界 (全域) | \|Es\| = 1 | ±0.03 | 0.008 |

### 誘電体・磁性体の板の反射と透過の検証

媒質の中では入射波の時間微分 (`include/finc.h` の `dfi`) が散乱界の波源になります。
完全導体ではこの項の係数が 0 なので、上の検証では見えません。媒質の中で 1/4 波長の
厚さの板に垂直入射し、解析解 \|R\| = 0.6、\|T\| = 0.8 と比べます
(`data/sample/slab_rt.ofd` + `data/sample/slab_rt_check.sh`)。

```sh
sh data/sample/slab_rt_check.sh /path/to/bin/ofd /tmp/slab
```

| 媒質 | \|R\| (0.6 ±0.01) | \|T\| (0.8 ±0.01) | \|R\|² + \|T\|² (1 ±0.003) | 修正前の和 |
|---|---|---|---|---|
| εr = 4 | 0.5967 | 0.8025 | 0.9999 | 1.039 |
| μr = 4 | 0.6016 | 0.7988 | 0.9999 | 1.037 |

2026-12 までの版は `dfi` を半ステップ遅い時刻で取っていて、平面波を誘電体・磁性体に
当てる計算 (TPA を含む) に時間刻みの 1 次の誤差がありました。**該当する計算の値は変わります**。
給電点で励振する計算と、完全導体だけの散乱の値は変わりません。

線 (near1d) と面 (near2d) は入射界を別々のコードで足すので、両方を判定します。
入射界の符号・中心・波数 (5%)・位相の欠落、入射界を引く・noinc を反転する
変異はすべて NG になります。MPI / CUDA には `OFD_LAUNCHER` / `OFD_ARGS` で
同じスクリプトを掛けられます (CI の 5 ジョブで実行)。

### 後処理を HDF5 から読む (`ofd_post -h5`)

ofd_post は既定で `ofd.out` を読みます。`-h5` を付けると、代わりに
`time_series_data.h5` を読みます (`post/readhdf5.c`)。ソルバーは HDF5 に、後処理用の
グループ `/post` を追加で書きます (表示側の既存のパスは変えていません。
`include/ofd_hdf5.h`)。中身は次の 3 つです。

- 余白込みの近傍界 DFT。`/freqdomain` は物理領域だけですが、節点補間は境界で余白の H を読むので、こちらが要ります
- 給電の構造体
- 入力電力 `Pin`

```sh
ofd_post -h5 -n 4 dipole.ofd        # ofd.out の代わりに time_series_data.h5 を読む
sh data/sample/hdf5_post_check.sh /path/to/bin/ofd /tmp/h5post
```

`hdf5_post_check.sh` は 4 サンプル (dipole / dipole_couple / loop_load / sphere) で、
ofd.out から読んだ場合と HDF5 から読んだ場合とで、ofd_post の出力 (`*.log` と
`ev.ev2` / `ev.ev3`) がバイト単位で一致することを確かめます。CI の 5 ジョブで実行し、
MPI / CUDA の書き手 (集約後の配列) も含みます。HDF5 の出力を止めた (`hdf5 = 0`) 場合は
使えません。`/post` は gzip で圧縮して書くので、ファイルの増え方は dipole で 12%
(5.2 → 5.9 MB) です。

### コマンドラインの扱い

```sh
sh data/sample/cli_check.sh /path/to/bin/ofd /tmp/cli
```

誤った引数や入力で落ちないことと、終了コード (正常なら 0、入力の誤りなら 0 以外) を
`ofd` / `ofd_mpi` / `ofd_cuda` / `ofd_cuda_mpi` と `ofd_post` で確かめます。行末に置いた
値の無い `-out` や `-p` は無視します (以前は落ちていました)。

### スレッド数による結果の不変性

```sh
sh data/sample/thread_check.sh /path/to/bin/ofd /tmp/thread
```

8 通りのサンプル (dipole / sphere / debye / pml_reflection / tpa_slab /
dipole_couple / vector_lossy_feed とその `-vector`) を `-n 1` と `-n 4` で走らせ、
`ofd.log` (スレッド数・日時・所要時間の行を除く) と ofd_post の `*.log` が
一致することを確かめます。OpenMP の並列ループにデータ競合があると値がずれます
(`sol/average.c` の `reduction` を外すと複数のサンプルで不一致になることを確認済み)。
ofd.out のバイト比較では、違いは収束履歴の平均値 (reduction の加算順で最後の桁が
揺らぐ) だけで、ログの 6 桁には現れません。CI の CPU 3 ジョブと build-mpi (2 プロセス、
`OFD_LAUNCHER` / `OFD_ARGS` で指定) で実行します。CUDA 版は `-n` を持たず、`-cpu` 実行の
更新ループも OpenMP 化されていないので対象外です。

### .ofd をプログラムから作る (`datalib/`)

`datalib/ofd_datalib.c` は `.ofd` を書き出す C の関数群です。形状や寸法を変えながら
多数の入力を作るときに使います (`datalib/sample1.c`〜`sample3.c`)。

```bash
cc -Idatalib mymodel.c datalib/ofd_datalib.c -lm -o mymodel && ./mymodel   # .ofd ができる
sh data/sample/datalib_check.sh /path/to/bin/ofd /tmp/datalib              # サンプルの検証
```

- 実数は有効 12 桁で書きます (以前は 6 桁で、`1.93414489e14` が `1.93414e14` になっていました)。
- 上限 (区間・材料・形状などの個数) を超えると、メッセージを出して終了します。
  上限は `ofd_section_size()` などで広げられます。
- `ofd_far2dscale` の引数は `(min, max)` の 2 つです (`near2dscale` と同じ)。
- `tpa` / `waveamp` / `hdf5` / `plot3dgeom` を書く関数はありません。

### 二光子吸収 (TPA) 非線形材料

メタマテリアル装荷 Si 導波路の光活性化関数
(Honda, Shoji, Amemiya, Opt. Lett. **49**, 5811 (2024)。Si: β = 424 cm/GW)
を扱うための強度依存吸収 dI/dz = −β I² のモデルです (`sol/updateTpa.c`)。

入力キー (どちらも省略時は従来と完全に同一挙動):

```
tpa = <material_id> <β [cm/GW]>   # 複数行可。id は material の番号 (0=真空, 1=PEC, 2〜=ユーザー材料)
waveamp = <E0 [V/m]>              # 平面波を CW 正弦波 (振幅 E0) にする。角周波数は frequency1 の先頭値
```

物理式: E 更新後に各 E 成分へ一次減衰 `E *= 1/(1+γ)`,
`γ = Δt σ_NL/(2 ε0 εr)`, `σ_NL = (4/3) β εr ε0² c² |E|²` (瞬時値) を適用します
(→ `γ = (2/3) β ε0 c² Δt |E|²`, εr に依らない)。係数は CW 定常のサイクル平均が
dI/dz = −β I² (I = ½ n ε0 c E0²) を再現するよう調和平衡で導出しています
(導出全文は `sol/updateTpa.c` 冒頭コメント)。|E|² は Yee 格子上の
colocated 近似 (成分位置に他成分を 4 点平均) で評価します。
平面波入射 (散乱界定式化) では全電界 E_scat + E_inc に減衰を適用します。

検証 (`data/sample/tpa_slab.ofd` + `data/sample/tpa_slab_check.sh`):
真空 / λ/4 AR 層 / Si 相当 TPA スラブ (εr=12.1, L=2µm, β=2000 cm/GW 検証値) /
AR 層 / 真空 の擬似 1D 構成 (x,y は PBC)。AR 層により線形透過率 ≈ 1 かつ
スラブ内は前進波のみになるので、解析解は Fresnel/Fabry-Perot 補正なしで
`T = 1/(1 + β I0 L)`, `I0 = ½ ε0 c E0²`。実行すると `ofd.log` に
`TPA: transmission = <T> (I0=<I0> W/m^2)` が出力され、CI では振幅 3 点
(E0 = 5e7/1e8/1.5e8 V/m) で解析解との差 ±7% を判定します
(実測誤差は −2.7% / −4.1% / −2.5%)。
続けて座標軸を入れ替えた同じ問題 (電界が Y 向き / Z 向き) を解き、透過率が元の向きと
一致することも判定します (減衰と透過率の測定は電界の成分ごとに別の式のため)。

2026-12 に入射波の時間微分を直す前の誤差は ±1.6% でしたが、これは入射波の誤差と
粗い格子の誤差が打ち消し合ったものです (`tpa_slab.ofd` の z の刻みを 1 / 2 / 4 倍に
細かくしたときの透過率):

| 条件 | 修正前 | 修正後 | 解析解 |
|---|---|---|---|
| 吸収なし (β → 0) | 1.0133 / 1.0133 / 1.0074 | 0.9913 / 0.9981 / 0.9992 | 1 |
| β = 2000、E0 = 1e8 | 0.6468 / 0.5923 / 0.5899 | 0.6267 / 0.5819 / 0.5846 | 0.5855 (下記) |

細かい極限は 0.6532 ではなく `1/(1 + (4/3) β I0 L)` = 0.5855 に近づきます。媒質に分散が
無いモデルなので 3 次高調波が基本波と同じ速さで進み、波形の各点が
`dE/dz ∝ −E³` に従うためです (`TPA: transmission` は全電界のピークから測ります)。
`T = 1/(1 + β I0 L)` は高調波が積み上がらない場合の式で、既定の格子では数値分散が
その役をしています。

```sh
sh data/sample/tpa_slab_check.sh /path/to/bin/ofd /tmp/tpa

# MPI / CUDA のバイナリにも同じスクリプト・同じ期待値を掛けられる
OFD_LAUNCHER="mpirun --oversubscribe -n 2" OFD_ARGS="-p 1 1 2" \
  sh data/sample/tpa_slab_check.sh /path/to/bin/ofd_mpi /tmp/tpa-mpi
OFD_ARGS="-cpu" sh data/sample/tpa_slab_check.sh /path/to/bin/ofd_cuda /tmp/tpa-cuda

# 領域分割の取り方によらず結果が一致することの検証 (MPI 版)
sh data/sample/tpa_decomp_check.sh /path/to/bin/ofd_mpi /tmp/tpa-decomp
# 同じく 3 次元に広がる場で (TPA 層を x / y とも半分にした tpa_half、周期境界を y / z に回した pbc_yz、
# 分割面が交わる線の磁界を見る near_cross、コイル負荷の inductor を含む 12 サンプル)
sh data/sample/decomp_check.sh /path/to/bin/ofd_mpi /tmp/decomp
```

#### 実装ごとの対応状況

| 実装 | TPA | 備考 |
|---|---|---|
| CPU (`ofd`) | 対応 | CI (3 OS) で解析解 ±7% を判定 |
| MPI (`ofd_mpi`) | 対応 | 7 通りの領域分割で CPU 版と完全一致。CI (`build-mpi`) で分割不変性と解析解を判定 |
| CUDA (`ofd_cuda`) | 対応 | `-cpu` 実行で解析解 3 点合格。CI (`build-cuda`) で判定。実機 GPU は 2026-08-21 に RTX 3060 (CUDA 13.1, Windows) で dipole が CPU 版と一致することを確認 |
| CUDA+MPI (`ofd_cuda_mpi`) | 対応 | `-cpu` 実行で 5 通りの領域分割が `ofd_cuda` と完全一致 (0.626707)、解析解 3 点合格 |

MPI 版では `updateTpa` が `|E|²` の colocated 近似のために隣接セルの E 成分を
読むため、領域分割時は E のハローを交換してから適用します (`mpi/comm_E.c`)。
この FDTD の領域分割では E 更新が読むのは H の近傍だけなので、既存の
`comm_X/Y/Z` は H 面しか交換していませんでした — TPA が E ハローを必要とする
最初の処理です。

`updateTpa` は Ex → Ey → Ez の順に減衰し、後の成分は減衰後の前の成分を読むので、
MPI 版は成分の間で交換します (Ey/Ez の交換 → Ex を減衰 → Ex の交換 → Ey を減衰 →
Ey の交換 → Ez を減衰)。以前は 3 成分を先にまとめて交換していて、領域境界の隣接値
だけが減衰前になっていました。上の平板は x / y に一様で Ex しか無いので結果は
一致していましたが、TPA 層を x の半分だけにすると x 分割で透過率が 6 桁目でずれて
いました (0.575055 → 0.575053)。`data/sample/decomp_check.sh` の `tpa_half`
(TPA 層を x / y とも半分にした柱。Ey / Ez も立つ) がこの場合を検証します。

領域を **2 方向以上に分けた MPI 実行** (`-p 1 2 2` / `2 2 2` など) では、以前は、分割面が
交わる線の上で近傍界の磁界 (`near1d.log` / `near2d.log`、`ofd.out`) と HDF5 の
`/timeseries/H` が誤っていました (rank 0 への集約が、正しい値を隣のランクの古い袖の値で
上書きしていた)。計算そのものと、電界・遠方界・インピーダンスは正しい値です。
1 方向だけの分割では起きません。`near_cross` がこの場合を検証します。

検証結果 (`data/sample/tpa_slab.ofd`、透過率は CPU 版と完全一致):

| 実行 | 透過率 |
|---|---|
| CPU (`ofd`) | 0.626707 |
| MPI `-p 1 1 1` / `1 1 2` / `2 2 1` | 0.626707 |

MPI 2 プロセスでの解析解検証も CPU 版と同じ誤差 (−2.69% / −4.06% / −2.51%) で
3 点とも合格します。

CUDA 版では `waveamp` の CW 波源も同時に対応しました。`include/finc_cuda.h` は
ガウス微分パルスしか実装しておらず、CW 波源 (TPA と同時に追加された機能) が
GPU 側へ反映されていなかったためです。CW パラメータは `param_t` の
`waveAmp` / `waveOmega` 経由でデバイスへ渡します。

CUDA 版の検証は `ofd_cuda -cpu` (GPU を使わない実行モード) で行っています。
セル毎の演算は `__host__ __device__` の共通関数なので GPU カーネルと同じ式を
通ります。実機 GPU での実行は 2026-08-21 に Windows (MSVC 14.36 + CUDA 13.1 +
MS-MPI 10.1, RTX 3060) で確認しました — `ofd_cuda` と `mpiexec -n 2 ofd_cuda_mpi`
が dipole で収束し、インピーダンス表が CPU 版と表示精度で一致します
(収束履歴は float の総和順序で 6 桁目のみ異なる)。このとき見つかった
「HDM (既定) で HDF5 スナップショットが device メモリを host から読んで
0xC0000005 で落ちる」バグは修正済みです (`-cpu` と UM では出ないため CI では
検出できませんでした)。CI 自体は今も GPU の無いランナーで `-cpu` 実行です。

Windows (MSVC) での CUDA / MPI ビルドは CUDA Toolkit を管理者権限なしで
展開した環境でも通ります。手順は OpenFDTD-X の
`docs/windows-cuda-mpi-build.md` を参照してください (CUDA 13 は sm_60/70 を
サポートしないため、`-DCMAKE_CUDA_ARCHITECTURES=<実機の値>` を渡すか、
既定 (nvcc 13 以降は 75) に任せます)。

#### 実機 GPU での確認手順 (GPU 側を変更したとき)

CI のランナーには GPU が無いので、`cuda/` / `cuda_mpi/` を変更したら実機で
**HDM (既定。`-cpu` も `-um` も付けない)** のまま一度走らせてください。HDM は
場の配列が device にだけあるため、host から読むコードがあるとここでしか
落ちません (HDF5 スナップショットと TPA の透過率測定で実際にありました)。

実機に持っていく前に、GPU の無い環境でも次で大半の誤りを見つけられます (CI でも実行):

```sh
sh tests/gpu_emu/build.sh /tmp/gpu-emu        # g++ と mpicxx だけで作る (CUDA 不要)
sh data/sample/gpu_emu_check.sh /tmp/gpu-emu /tmp/gpu-emu-check
```

`.cu` を CUDA の代用層 (`tests/gpu_emu/`) と一緒に C++ としてビルドし、カーネルを CPU 上で
走らせて `-cpu` と比べます。HDM の device メモリを host から触る・確保範囲の外を触る・
転送の向きや `d_Param` の転送漏れ・grid の不足を検出します。実機の丸め、同時実行でだけ
起きる競合、ドライバの問題は見られないので、下の実機確認は省けません。

まとめて走らせるには `data/sample/gpu_check.sh` を使います (下の 1〜5 に加えて
`-cpu` との透過率の比較までを行い、`<作業>/gpu_check_summary.txt` に結果を残します。
MPI のランチャは `mpirun` / `mpiexec` を自動で選びます):

```sh
sh data/sample/gpu_check.sh /path/to/bin /tmp/gpu-check   # 最後に "GPU check passed"
```

個別に走らせる場合の内訳は次のとおりです。
Windows では Git Bash で実行します (`sh` / `awk` / `grep` / `cmp` を使います)。
MS-MPI の `mpiexec` は `--oversubscribe` を受け付けないので、`MPIRUN_OPTS` に
空白 1 文字を渡して既定のオプションを消します。

```sh
B=/path/to/bin          # ofd_cuda(.exe) / ofd_cuda_mpi(.exe) / ofd_post(.exe) /
                        # ofd_h5check(.exe) のある場所

# 1. TPA の解析解 (平面波 + TPA + 観測点。透過率測定が device の E を読む経路)
sh data/sample/tpa_slab_check.sh "$B/ofd_cuda.exe" /tmp/gpu-tpa
OFD_ARGS="-um" sh data/sample/tpa_slab_check.sh "$B/ofd_cuda.exe" /tmp/gpu-tpa-um

# 2. CUDA+MPI の領域分割 (TPA の成分間の E 交換。分割は GPU 1 枚でも走る)
MPIRUN=mpiexec MPIRUN_OPTS=" " DECOMP_LIST="1 1 1;1 1 2;2 1 1;1 2 1;1 2 2" \
  sh data/sample/tpa_decomp_check.sh "$B/ofd_cuda_mpi.exe" /tmp/gpu-tpa-decomp
MPIRUN=mpiexec MPIRUN_OPTS=" " DECOMP_LIST="1 1 1;1 1 2;2 1 1;1 2 1;1 2 2" CONV_TOL=1e-4 \
  sh data/sample/decomp_check.sh "$B/ofd_cuda_mpi.exe" /tmp/gpu-decomp

# 3. HDF5 から後処理 (スナップショットを host へ写す経路)
sh data/sample/hdf5_post_check.sh "$B/ofd_cuda.exe" /tmp/gpu-h5post

# 4. 発熱密度 (近傍界 DFT を host へ写す経路)
sh data/sample/thermal_material_check.sh "$B/ofd_cuda.exe" /tmp/gpu-thermal

# 5. 板の反射・透過 (入射波 finc_cuda.h) と発熱密度の絶対値
sh data/sample/slab_rt_check.sh "$B/ofd_cuda.exe" /tmp/gpu-slab
sh data/sample/slab_loss_check.sh "$B/ofd_cuda.exe" /tmp/gpu-slab-loss
```

合格の基準:

- どの実行も `normal end` まで進むこと (0xC0000005 などで落ちないこと)
- 1 の 3 点が解析解の ±7% に入ること。透過率は `-cpu` の値 (0.626707) と
  float の精度の範囲 (6 桁目まで) で一致すること
- 2 / 3 / 4 / 5 が `passed` で終わること。2 の透過率は分割によらず同じ値になること
  (観測点 1 点の値の最大なので総和の順序に依存しない)

確認したら、日付・環境・結果を上の段落と CLAUDE.md / AGENTS.md の CI の節に
追記してください。

| 実行 | 透過率 |
|---|---|
| CPU (`ofd`) | 0.626707 |
| CUDA (`ofd_cuda -cpu`) | 0.626707 |

MPI 版で TPA を使うには**並列 MPI ビルド用の HDF5 は不要**です。

## ビルド

必要環境: C99 コンパイラ / CMake 3.18+ / libhdf5

```sh
# CPU 版 (ofd, ofd_post → bin/)
cmake -B build -DCMAKE_BUILD_TYPE=Release -DWITH_CUDA=OFF -DWITH_MPI=OFF
cmake --build build -j

# オプション
#   -DWITH_MPI=ON   … ofd_mpi (要 MPI)
#   -DWITH_CUDA=ON  … ofd_cuda (要 CUDA Toolkit)
```

macOS では Homebrew の libomp/hdf5 を使用します
(`.github/workflows/ci.yml` の build-macos ジョブ参照)。

## 実行

```sh
cd /tmp && cp /path/to/data/sample/dipole.ofd .
/path/to/bin/ofd -n 4 dipole.ofd        # -n = OpenMP スレッド数
grep "normal end" ofd.log
/path/to/bin/ofd_post -n 4 dipole.ofd   # ev.ev2/ev.ev3 等を生成
```

## Python 版 (`python/`)

C 版と同じ `.ofd` を読む、別に書かれた実装です (numba、MPI、CUDA)。

```bash
pip install -r python/requirements.txt          # MPI (OpenMPI など) も必要
python python/ofd.py -n 4 model.ofd             # ofd.log と ofd.npz ができる
python python/ofd_post.py model.ofd             # 同じディレクトリで作図
python python/tests/compare_c.py bin/ofd /tmp/compare-c   # C 版と結果を比べる
```

- 給電・平面波・PML・周期境界・分散性媒質などの 23 件の入力で、C 版と 0.2% 以内で
  一致することを CI で確かめています。
- `tpa` / `waveamp` には対応していません。これらを含む入力はエラーで止まります
  (以前は無視して、TPA の無い計算を最後まで走らせていました)。
- 後処理のログ (`feed` / `point` / `far0d` / `far1d` / `far2d` / `near1d` / `near2d.log`) も C 版と一致します。
  例外は周期境界の遠方界で、C 版は周期境界の面を積分に含め、Python 版は除きます。
- 値が 0 の負荷 `C` / `L` と、偏波が 1 / 2 以外の `planewave` は、Python 版ではエラーにします
  (C 版は止まらず、結果が NaN や 0 になります)。
- `far1ddb = 0` / `far2ddb = 0` の図は、C 版が振幅、Python 版がその 2 乗 (利得、または断面積 [m²])
  を描きます。ログは常に dB なので同じです。
- GPU 版 (`-gpu`) は、CI では `numba.cuda` の代用層で全カーネルを走らせ、CPU 版と
  一致することを確かめています (`python python/tests/gpu_emu_check.py <作業>`)。
  実機の GPU ではまだ確認していません。

## CI / Release

- push / PR ごとに次の 6 ジョブを実行する
  - `build-cpu` / `build-macos` / `build-windows` — Linux (gcc) / macOS
    (AppleClang) / Windows (MSVC) で CPU ビルド + dipole サンプルの
    スモーク実行 (`normal end` 判定) + TPA スラブ検証 (解析解 ±7% 判定) +
    ベクトル化更新経路の一致検証 + HDF5 構成の検査。
    Linux / macOS では発熱密度のセル毎材料検証、
    Linux ではさらに平面波散乱の Mie 検証 (完全導体球 RCS) を実行
  - `build-mpi` — `ofd_mpi` をビルドし、dipole の 1/2 プロセス一致、
    TPA の領域分割不変性 (5 通り)、3 次元の問題の領域分割不変性
    (ログ・後処理・発熱密度の分布)、2 プロセスでの解析解と発熱密度、
    2 プロセスでのベクトル化経路の一致と HDF5 構成を判定
  - `build-cuda` — `ofd_cuda` と `ofd_cuda_mpi` を nvcc でビルドし、
    `-cpu` 実行で解析解・領域分割不変性・ベクトル化経路の一致・
    HDF5 構成・発熱密度を判定。GPU カーネルは CUDA の代用層
    (`data/sample/gpu_emu_check.sh`) で実行する (ランナーに GPU は無い)
  - `test-python` — Python 版の pytest と、C 版との結果の比較
- ビルド成果物は artifact (`ofd-linux-x64` / `ofd-macos-arm64`) に保存
- `v*` タグを push すると GitHub Release に `ofd-<platform>.tar.gz` が
  自動添付されます (OpenFDTD-X や nightly 統合テストの取得元)

## 姉妹リポジトリ

| リポジトリ | 手法 | バイナリ |
|---|---|---|
| [OpenRCWA](https://github.com/Sirokujira/OpenRCWA) | 周期構造 RCWA | `orcwa` |
| [OpenBPM](https://github.com/Sirokujira/OpenBPM) | 導波路 BPM | `obpm` |
| [OpenFDTD-X](https://github.com/Sirokujira/OpenFDTD-X) | Qt6 GUI | `openfdtd_x` |

## Reference

- OpenFDTD — http://www.e-em.co.jp/OpenFDTD/
