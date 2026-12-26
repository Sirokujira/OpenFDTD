#!/bin/sh
# gpu_emu_check.sh — GPU カーネルを CPU 上の代用層で走らせ、-cpu 実行と一致するかの検証 (CI 用)
#
# `ofd_cuda -cpu` はカーネルを通らないので、GPU 側のコード (kernel<<<>>> とその起動、
# device メモリの受け渡し) は CI で一度も実行されていなかった。tests/gpu_emu/build.sh で
# 作った実行ファイルは GPU モードのカーネルを CPU 上で実際に走らせ、HDM の device メモリを
# host から触る・確保した範囲の外を触る・転送の向きを間違える、を検出して異常終了する
# (検出できるもの・できないものは tests/gpu_emu/cuda_emu.h)。
#
# 見るもの:
#   1. 各入力を次のモードで走らせ、-cpu と同じ結果になること
#        hdm (既定) / um (-um) / rev (hdm、スレッドを逆順、ブロック 1) / vec (-vector)
#        x2 y2 z2 (ofd_cuda_mpi を x / y / z に 2 分割。hdm、ブロック 1)
#      ブロック 1 は grid の計算の不足を見つけるため (cuda_emu.h の EMU_BLOCK1)
#      カーネルと -cpu は同じ __host__ __device__ 関数を通るので、場から求めた値は
#      ビット単位で一致する。違ってよいのは収束履歴 (平均値) だけ (単精度の和の順序)
#   2. ソースにある全カーネルが 1 回以上起動されたこと (検査の漏れを防ぐ)
#
# 使い方 : gpu_emu_check.sh <build.sh の出力ディレクトリ> <作業ディレクトリ>
#
# 環境変数:
#   MPIRUN / MPIRUN_OPTS … 既定 mpirun / --oversubscribe
#   CASES                … 走らせる入力の名前 (空白区切り。既定は全部。絞ると全カーネルの確認は省く)
#   JOBS                 … 同時に走らせる入力の数 (既定: 論理 CPU 数の半分。MPI の 2 プロセス分)
#   CONV_TOL             … 収束履歴の相対許容差 (既定 1e-4。decomp_check.sh の CUDA 版と同じ)

set -e

if [ -z "$1" ] || [ -z "$2" ]; then
	echo "Usage: gpu_emu_check.sh <emu bindir> <workdir>" >&2
	exit 2
fi
BIN="$(cd "$1" && pwd)"
mkdir -p "$2"
WORK="$(cd "$2" && pwd)"
SRCDIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SRCDIR/../.." && pwd)"
MPIRUN="${MPIRUN:-mpirun}"
MPIRUN_OPTS="${MPIRUN_OPTS:---oversubscribe}"
CONV_TOL="${CONV_TOL:-1e-4}"
TRACE="$WORK/launches.txt"
JOBS="${JOBS:-$(( ($(nproc 2>/dev/null || echo 2) + 1) / 2 ))}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"

for f in ofd_cuda ofd_cuda_mpi ofd_h5check; do
	if [ ! -x "$BIN/$f" ]; then
		echo "*** $BIN/$f が無い (tests/gpu_emu/build.sh で作る)" >&2
		exit 2
	fi
done
rm -f "$TRACE"

# make_input <名前> : 入力を標準出力へ。sed で書き換える行が無くなったら気付けるように
# 書き換え後の行を呼び出し側の need で確かめる
make_input() {
	case "$1" in
	pbc_yz)   sed -e 's/^planewave = 0 0 1/planewave = 90 0 1/' -e 's/^pbc = 1 1 0/pbc = 0 1 1/' "$SRCDIR/pbc.ofd" ;;
	loop_L)   sed 's/^load = Y -0.0125 0 0 R 100/load = Y -0.0125 0 0 L 1e-8/' "$SRCDIR/loop_load.ofd" ;;
	tpa_half) sed 's/^geometry = 3 1 0 0\.4e-6 0 0\.4e-6 /geometry = 3 1 0 0.2e-6 0 0.2e-6 /' "$SRCDIR/tpa_slab.ofd" ;;
	*)        cat "$SRCDIR/$1.ofd" ;;
	esac | sed "s/^solver = .*/solver = $2/"
}

need() {
	case "$1" in
	pbc_yz)   grep -q '^pbc = 0 1 1' "$2" && grep -q '^planewave = 90 0 1' "$2" ;;
	loop_L)   grep -q '^load = .* L 1e-8' "$2" ;;
	tpa_half) grep -q '^geometry = 3 1 0 0\.2e-6 0 0\.2e-6 ' "$2" ;;
	esac
}

# 結果の比較 : $1 = 基準, $2 = 対象
#   ofd.out : 違うバイトの範囲が収束履歴 (Eiter / Hiter = 16 バイト × 出力回数) に収まること
#   ofd.log : 収束履歴は許容差付き、ほかはモードの表示・メモリ量・日時・時間の行を除いて一致
#   /loss/P_loss : 一致
# 発熱密度の分布 (HDF5 の /loss/P_loss)。frequency2 の無い入力には無いので none とする
dump_loss() {
	echo /loss/P_loss | "$BIN/ofd_h5check" -d "$1/time_series_data.h5" > "$1/ploss.txt" 2> /dev/null || echo none > "$1/ploss.txt"
}

same() {
	nit=$(conv "$1/ofd.log" | wc -l)
	[ "$(wc -c < "$1/ofd.out")" -eq "$(wc -c < "$2/ofd.out")" ] || { echo "ofd.out の大きさが違う"; return 1; }
	span=$(cmp -l "$1/ofd.out" "$2/ofd.out" | awk 'NR == 1 { a = $1 } { b = $1 } END { print NR ? b - a + 1 : 0 }')
	[ "$span" -le $((16 * nit)) ] || { echo "ofd.out が収束履歴以外でも違う (範囲 $span バイト)"; return 1; }
	body "$1/ofd.log" > "$1/body.txt"
	body "$2/ofd.log" > "$2/body.txt"
	cmp -s "$1/body.txt" "$2/body.txt" || { echo "ofd.log が違う"; diff "$1/body.txt" "$2/body.txt" | head -6; return 1; }
	conv "$1/ofd.log" > "$1/conv.txt"
	conv "$2/ofd.log" > "$2/conv.txt"
	awk -v tol="$CONV_TOL" '
		NR == FNR { a[FNR] = $0; n = FNR; next }
		{ split(a[FNR], r, " "); m = FNR
		  if (r[1] != $1) bad = 1
		  for (c = 2; c <= 3; c++) { d = r[c] - $c; if (d < 0) d = -d; if (!(d <= tol * r[c] + 2e-6)) bad = 1 } }
		END { exit (bad || m != n) ? 1 : 0 }' "$1/conv.txt" "$2/conv.txt" || { echo "収束履歴が違う"; return 1; }
	dump_loss "$1"
	dump_loss "$2"
	cmp -s "$1/ploss.txt" "$2/ploss.txt" || { echo "/loss/P_loss (発熱密度) が違う"; return 1; }
}
conv() { awk 'NF == 3 && $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9.e+-]+$/ && $3 ~ /^[0-9.e+-]+$/' "$1"; }
body() {
	grep -v -E -e 'process=' -e 'thread=' -e '^ *GPU' -e 'Memory size' -e '^  part-' -e '^  total ' \
	        -e '^<<<' -e '^ *$' -e '^(Mon|Tue|Wed|Thu|Fri|Sat|Sun) ' "$1" |
	awk 'NF == 3 && $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9.e+-]+$/ && $3 ~ /^[0-9.e+-]+$/ { next } { print }'
}

# run_case <名前> <solver の行> : 全モードを走らせて比べる。不合格なら $WORK/<名前>/failed を作る
run_case() {
	b="$1"
	result=""
	rm -f "$WORK/$b/failed"
	for m in cpu hdm um rev vec x2 y2 z2; do
		d="$WORK/$b/$m"
		mkdir -p "$d"
		rm -f "$d"/*.log "$d/ofd.out" "$d/time_series_data.h5"
		make_input "$b" "$2" > "$d/run.ofd"
		need "$b" "$d/run.ofd" || { echo "*** $b : 書き換える行が見つからない"; touch "$WORK/$b/failed"; return 0; }
		run="$BIN/ofd_cuda"
		order=forward
		unset EMU_BLOCK1
		case "$m" in rev|?2) export EMU_BLOCK1=1 ;; esac
		case "$m" in
		cpu) run="$run -cpu" ;;
		um)  run="$run -um" ;;
		rev) order=reverse ;;
		vec) run="$run -vector" ;;
		x2)  run="$MPIRUN $MPIRUN_OPTS -n 2 $BIN/ofd_cuda_mpi -p 2 1 1" ;;
		y2)  run="$MPIRUN $MPIRUN_OPTS -n 2 $BIN/ofd_cuda_mpi -p 1 2 1" ;;
		z2)  run="$MPIRUN $MPIRUN_OPTS -n 2 $BIN/ofd_cuda_mpi -p 1 1 2" ;;
		esac
		# $run は複数語に分解させたいので意図的にクォートしない
		# MALLOC_PERTURB_ (glibc) : 未初期化メモリを -cpu とほかで違う値にして、
		# 未初期化の値が ofd.out に出たら必ず差になるようにする (環境任せにしない)
		perturb=170
		[ "$m" = cpu ] && perturb=85
		if ! (cd "$d" && MALLOC_PERTURB_=$perturb EMU_TRACE="$TRACE" EMU_ORDER=$order $run run.ofd > run.txt 2>&1) ||
		   ! grep -q "normal end" "$d/ofd.log"; then
			echo "*** $b $m : 異常終了 : $(grep -m1 'cuda_emu' "$d/run.txt" || tail -1 "$d/run.txt")"
			touch "$WORK/$b/failed"
			[ "$m" = cpu ] && return 0
			continue
		fi
		[ "$m" = cpu ] && continue
		if msg=$(same "$WORK/$b/cpu" "$d"); then
			result="$result $m"
		else
			echo "*** $b $m : -cpu と違う : $msg"
			touch "$WORK/$b/failed"
		fi
	done
	echo "$b : -cpu と一致 :$result"
	touch "$WORK/$b/finished"
}

status=0
names=""
nrun=0
# 名前:solver の行。経路の代表:
#   dipole 給電 + Mur / dipole_couple 観測点 / loop_L インダクタ / sphere 平面波 /
#   debye 分散 / pml_reflection PML / pbc, pbc_yz 周期境界 / tpa_half TPA /
#   vector_lossy_* 損失媒質 (-vector の係数)
for c in "dipole:300 50 0" "dipole_couple:200 50 0" "loop_L:200 50 0" "sphere:300 50 0" "debye:200 50 0" \
         "pml_reflection:150 50 0" "pbc:300 50 0" "pbc_yz:300 50 0" "tpa_half:1000 250 0" \
         "vector_lossy_feed:200 50 0" "vector_lossy_pw:200 50 0"; do
	b=${c%%:*}
	if [ -n "${CASES:-}" ]; then
		case " $CASES " in *" $b "*) ;; *) continue ;; esac
	fi
	names="$names $b"
	mkdir -p "$WORK/$b"
	rm -f "$WORK/$b/finished"
	run_case "$b" "${c#*:}" > "$WORK/$b/result.txt" 2>&1 &
	nrun=$((nrun + 1))
	[ $((nrun % JOBS)) -eq 0 ] && wait
done
wait
[ "$nrun" -gt 0 ] || { echo "*** CASES に合う入力が無い" >&2; exit 2; }
for b in $names; do
	cat "$WORK/$b/result.txt"
	# finished が無い = 途中で止まった
	if [ -f "$WORK/$b/failed" ] || [ ! -f "$WORK/$b/finished" ]; then
		status=1
	fi
done

# 全カーネルが動いたか
if [ -z "${CASES:-}" ]; then
nk=0
for k in $(cat "$ROOT"/cuda/*.cu "$ROOT"/cuda_mpi/*.cu | grep -oE '[A-Za-z_0-9]+<<<' | sed 's/<<<//' | sort -u); do
	nk=$((nk + 1))
	grep -q "^$k " "$TRACE" || { echo "*** カーネル $k が一度も起動されていない"; status=1; }
done
echo "kernels launched : $nk 種類を確認"
fi

if [ "$status" -ne 0 ]; then
	echo "*** GPU emulation check FAILED"
else
	echo "GPU emulation check passed"
fi
exit $status
