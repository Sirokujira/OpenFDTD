#!/bin/sh
# gpu_check.sh — 実機 GPU での確認を 1 コマンドで走らせる (README「実機 GPU での確認手順」)
#
# CI のランナーには GPU が無く、CUDA 版は -cpu でしか走らない。HDM (既定) では
# 場の配列が device にだけあるので、host から場を読むコードはここでしか落ちない
# (HDF5 スナップショット、TPA の透過率測定で実際にあった)。cuda/ / cuda_mpi/ を
# 変更したら GPU のある機械でこれを一度走らせる。
#
# 実行するもの (すべて -cpu を付けない GPU 実行。2 の -um だけ Unified Memory):
#   1. tpa_slab_check   ofd_cuda       HDM   解析解の ±7%
#   2. tpa_slab_check   ofd_cuda -um   UM    同上
#   3. tpa_slab_check   ofd_cuda -cpu  CPU   1 / 2 の比較の基準
#      → 1 / 2 の透過率が 3 と相対 1e-5 以内 (float の 6 桁目まで) で一致すること
#   4. tpa_decomp_check ofd_cuda_mpi   HDM   TPA の成分間 E 交換 (分割によらず一致)
#   5. decomp_check     ofd_cuda_mpi   HDM   3 次元の問題で分割によらず一致
#      (1 2 2 = 4 プロセスも見る。2 方向以上に分けたときだけ出る集約の誤りがあったため)
#   6. hdf5_post_check  ofd_cuda       HDM   スナップショットを host へ写す経路
#   7. thermal_material_check ofd_cuda HDM   発熱密度 (近傍界 DFT を host へ写す経路)
#   8. slab_rt_check    ofd_cuda       HDM   誘電体・磁性体の板の反射と透過 (入射波 finc_cuda.h)
#   9. slab_loss_check  ofd_cuda       HDM   発熱密度の絶対値 (損失板の吸収率の解析解)
# ofd_cuda_mpi が無ければ 4 / 5 は飛ばす (SKIP と表示する)。
#
# 使い方 : gpu_check.sh <ofd_cuda / ofd_cuda_mpi / ofd_post / ofd_h5check のあるディレクトリ> [作業ディレクトリ]
#
# Windows では Git Bash から実行する。実行ファイルの .exe は自動で付ける。
# MPI のランチャは mpirun があればそれを (--oversubscribe 付きで)、無くて mpiexec
# (MS-MPI) があればそれを (オプション無しで) 使う。MPIRUN / MPIRUN_OPTS で上書きできる。
#
# 環境変数:
#   CUDA_VISIBLE_DEVICES … 使う GPU を選ぶ (CUDA の標準の変数。-device は ofd_cuda_mpi に無い)
#   DECOMP_LIST … 4 / 5 の分割 (既定: "1 1 1;1 1 2;2 1 1;1 2 1;1 2 2")
#
# 結果は <作業ディレクトリ>/gpu_check_summary.txt にも書く。不具合の報告には
# これと各段の作業ディレクトリの ofd.log を添える。
# 終了コード: すべて合格で 0、1 つでも不合格で 1、引数の誤りで 2

if [ -z "$1" ]; then
	echo "Usage: gpu_check.sh <bindir> [workdir]" >&2
	exit 2
fi

BIN="$(cd "$1" && pwd)" || exit 2
mkdir -p "${2:-gpu-check}" || exit 2
WORK="$(cd "${2:-gpu-check}" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
SUMMARY="$WORK/gpu_check_summary.txt"

exe() {
	if [ -f "$BIN/$1.exe" ]; then echo "$BIN/$1.exe"
	elif [ -f "$BIN/$1" ]; then echo "$BIN/$1"
	fi
}
CUDA="$(exe ofd_cuda)"
CUDA_MPI="$(exe ofd_cuda_mpi)"
POST="$(exe ofd_post)"

if [ -z "$CUDA" ]; then
	echo "*** $BIN に ofd_cuda が無い" >&2
	exit 2
fi
if [ -z "$POST" ]; then
	echo "*** $BIN に ofd_post が無い" >&2
	exit 2
fi
if [ -n "$CUDA_MPI" ] && [ -z "$(exe ofd_h5check)" ]; then
	echo "*** $BIN に ofd_h5check が無い (cmake --build <ビルド先> --target ofd_h5check)" >&2
	exit 2
fi

if [ -z "${MPIRUN:-}" ]; then
	if command -v mpirun > /dev/null 2>&1; then
		MPIRUN=mpirun
		MPIRUN_OPTS="${MPIRUN_OPTS:---oversubscribe}"
	elif command -v mpiexec > /dev/null 2>&1; then
		MPIRUN=mpiexec
		# 空白 1 文字: 各スクリプトの既定 (--oversubscribe) を消す。MS-MPI は受け付けない
		MPIRUN_OPTS="${MPIRUN_OPTS:- }"
	fi
fi
export MPIRUN MPIRUN_OPTS
export DECOMP_LIST="${DECOMP_LIST:-1 1 1;1 1 2;2 1 1;1 2 1;1 2 2}"
export OFD_POST="$POST"

: > "$SUMMARY"
say() {
	echo "$*"
	echo "$*" >> "$SUMMARY"
}

say "# gpu_check $(date '+%Y-%m-%d %H:%M:%S')"
say "bin      : $BIN"
say "ofd_cuda : $CUDA"
say "cuda_mpi : ${CUDA_MPI:-(無し)}"
say "mpirun   : ${MPIRUN:-(無し)} ${MPIRUN_OPTS:-}"
if command -v nvidia-smi > /dev/null 2>&1; then
	nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null |
		sed 's/^/gpu      : /' | tee -a "$SUMMARY"
fi
say ""

fail=0
# run <名前> <コマンド...> : 出力を <作業>/<名前>.txt に残して合否を記録する
run() {
	name="$1"
	shift
	rc=0
	"$@" > "$WORK/$name.txt" 2>&1 || rc=$?
	if [ "$rc" -eq 0 ]; then
		r=PASS
	else
		r="FAIL (exit $rc)"
		fail=1
	fi
	say "[$r] $name"
	sed 's/^/       /' "$WORK/$name.txt" | grep -v '^       $' | tail -8 | tee -a "$SUMMARY"
}

# 1-3. TPA の解析解 (平面波 + TPA + 観測点。透過率測定が device の E を読む経路)
run tpa_hdm env OFD_ARGS="" sh "$HERE/tpa_slab_check.sh" "$CUDA" "$WORK/tpa_hdm"
run tpa_um  env OFD_ARGS="-um" sh "$HERE/tpa_slab_check.sh" "$CUDA" "$WORK/tpa_um"
run tpa_cpu env OFD_ARGS="-cpu" sh "$HERE/tpa_slab_check.sh" "$CUDA" "$WORK/tpa_cpu"

# GPU 実行の透過率が -cpu と float の精度で一致するか (相対 1e-5)
tvals() { grep '^waveamp=' "$WORK/$1.txt" | sed 's/.*T_fdtd=\([^ ]*\).*/\1/'; }
for m in tpa_hdm tpa_um; do
	a="$(tvals $m | tr '\n' ' ')"
	b="$(tvals tpa_cpu | tr '\n' ' ')"
	res=$(echo "$a|$b" | awk -F'|' '{
		na = split($1, x, " "); nb = split($2, y, " ")
		if (na != 3 || nb != 3) { print "FAIL (透過率が 3 点そろわない)"; exit }
		worst = 0
		for (i = 1; i <= 3; i++) {
			d = (x[i] - y[i]) / y[i]; if (d < 0) d = -d
			if (d > worst) worst = d
		}
		printf "%s (最大相対差 %.2e)", (worst <= 1e-5) ? "PASS" : "FAIL", worst
	}')
	case "$res" in FAIL*) fail=1 ;; esac
	say "[${res%% *}] ${m}_vs_cpu  ${res#* }"
	say "       $m : $a"
	say "       cpu : $b"
done

# 4-5. CUDA+MPI の領域分割 (分割は GPU 1 枚でも走る)
if [ -n "$CUDA_MPI" ] && [ -n "${MPIRUN:-}" ]; then
	run tpa_decomp sh "$HERE/tpa_decomp_check.sh" "$CUDA_MPI" "$WORK/tpa_decomp"
	run decomp env OFD_ARGS="" CONV_TOL=1e-4 sh "$HERE/decomp_check.sh" "$CUDA_MPI" "$WORK/decomp"
else
	say "[SKIP] tpa_decomp / decomp (ofd_cuda_mpi か mpirun/mpiexec が無い)"
fi

# 6. HDF5 から後処理 (スナップショットを host へ写す経路)
run hdf5_post env OFD_ARGS="" sh "$HERE/hdf5_post_check.sh" "$CUDA" "$WORK/hdf5_post"

# 7. 発熱密度
run thermal env OFD_ARGS="" sh "$HERE/thermal_material_check.sh" "$CUDA" "$WORK/thermal"

# 8-9. 板の反射・透過と、発熱密度の絶対値
run slab_rt   env OFD_ARGS="" sh "$HERE/slab_rt_check.sh"   "$CUDA" "$WORK/slab_rt"
run slab_loss env OFD_ARGS="" sh "$HERE/slab_loss_check.sh" "$CUDA" "$WORK/slab_loss"

say ""
if [ "$fail" -ne 0 ]; then
	say "*** GPU check FAILED — $SUMMARY と各段の ofd.log ($WORK/*/) を見る"
	exit 1
fi
say "GPU check passed"
exit 0
