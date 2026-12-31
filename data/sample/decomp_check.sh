#!/bin/sh
# decomp_check.sh — MPI の領域分割によらず結果が一致することの検証 (3 次元の問題、CI 用)
#
# tpa_decomp_check.sh は TPA の平板 (z 方向に進む平面波) だけを見るので、
# x / y 方向に一様な場しか通らない。x / y 分割のハロー交換を壊しても
# (Hz を受け取らない、送る面を 1 つずらす) 透過率は変わらず、検出できなかった
# (2026-11 の変異試験)。ここでは場が 3 次元に広がるサンプルを分割を変えて走らせ、
# 1 プロセスの結果と次が一致することを確かめる:
#   - ofd.log (プロセス数・スレッド数・GPU の一覧とメモリ量・日時・所要時間の行を除く。収束履歴・
#     インピーダンス表などが入る)
#   - HDF5 の /loss/P_loss (発熱密度の分布。ofd_h5check で読む。各ランクが担当節点を
#     計算して mpi/comm.c の comm_loss() が集める。frequency2 の無い入力では両方に無いこと)
#   - HDF5 の /timeseries/E, /timeseries/H (途中経過の場。near_cross だけ)
#   - ofd_post の *.log (遠方界・近傍界・給電・観測点の数値)
#
# 収束履歴の平均値 (<E> <H>) は各ランクの部分和を Allreduce で足すので、加算順で
# 揺らぐ。CPU / MPI は倍精度で 15 桁目 (tpa_half の -p 1 1 2)、CUDA 版は単精度で
# 足すので相対 1e-6 程度動く (dipole_couple で 4.444615 / 4.444625)。収束履歴だけは
# 許容差 (CONV_TOL) 付きで比べ、他の行は
# 完全一致を求める (平均値の Allreduce を壊すと桁違いにずれるので検出できる)。
#
# サンプル : dipole (給電・Mur) / sphere (平面波) / dipole_couple (PML・観測点) /
#   loop_load (負荷) / pbc (周期境界 x, y) / pbc_yz (pbc を回して周期境界 y, z。
#   平面波は x 方向に進む。z 分割の周期境界の交換 comm_Z(1) を通る) /
#   pml_reflection (PML・観測点 4 つ) /
#   vector_lossy_pw (電気・磁気損失のブロック。分割面がブロックを横切る。発熱密度用) /
#   thermal_slab (損失のある平板が x / y の端まである。端の面の発熱密度の集約漏れ用) /
#   tpa_half (tpa_slab の TPA 層を x / y とも半分 (1/4 の柱) にしたもの。場が x / y に
#   一様でなくなり Ey / Ez も立つので、TPA だけが使う E のハロー交換 mpi/comm_E.c と
#   成分の間の交換の順序 (mpi/solve.c) を通る。x だけ半分では Ey が対称性で 0 になり、
#   Ey の交換を省いても見えなかった) /
#   near_cross (vector_lossy_pw に、分割面が交わる線を通る 3 面の磁界を足したもの。2 方向以上に
#   分けたとき、集約が隣のランクの担当分を袖の値で上書きしていた。1 方向の分割では見えない) /
#   inductor (コイル負荷 load = ... L を X / Y / Z 向きに 1 つずつ、分割面の上と片側だけに置いたもの。
#   rank 0 が読んだ値を mpi/comm.c の comm_broadcast() が配る。ほかのサンプルにはコイルが無い。
#   セルの大きさを方向ごとに変えて、dx / dy / dz の取り違えも見えるようにしている)
#
# 使い方 : decomp_check.sh <ソルバー(絶対パス)> [作業ディレクトリ]
#
# 環境変数:
#   MPIRUN      … mpirun コマンド (既定 mpirun)
#   MPIRUN_OPTS … mpirun のオプション (既定 --oversubscribe)
#   OFD_ARGS    … ソルバーに渡す追加オプション (例: "-cpu")
#   OFD_POST    … 後処理 (既定: ソルバーと同じ場所の ofd_post)
#   OFD_H5CHECK … HDF5 を読む道具 (既定: ソルバーと同じ場所の ofd_h5check)
#   DECOMP_LIST … 試す分割の一覧 (既定は下記。先頭が基準)
#   CONV_TOL    … 収束履歴の相対許容差 (既定 1e-5。CUDA 版は単精度の和なので CI では 1e-4)

set -e

OFD="$1"
WORK="${2:-.}"
EXTRA="${OFD_ARGS:-}"
MPIRUN="${MPIRUN:-mpirun}"
MPIRUN_OPTS="${MPIRUN_OPTS:---oversubscribe}"
DECOMP_LIST="${DECOMP_LIST:-1 1 1;2 1 1;1 2 1;1 1 2;2 2 2}"
CONV_TOL="${CONV_TOL:-1e-5}"
SRCDIR="$(cd "$(dirname "$0")" && pwd)"

if [ -z "$OFD" ]; then
	echo "Usage: decomp_check.sh <ofd_mpi> [workdir]" >&2
	exit 2
fi

POST="${OFD_POST:-$(dirname "$OFD")/ofd_post}"
if [ ! -x "$POST" ] && [ -x "$POST.exe" ]; then
	POST="$POST.exe"
fi
if [ ! -x "$POST" ]; then
	echo "*** ofd_post not found : $POST" >&2
	exit 1
fi

# ofd.log からプロセス数・スレッド数・メモリ量 (rank 0 の分)・日時・所要時間の行を除く
H5CHECK="${OFD_H5CHECK:-$(dirname "$OFD")/ofd_h5check}"
if [ ! -x "$H5CHECK" ] && [ -x "$H5CHECK.exe" ]; then
	H5CHECK="$H5CHECK.exe"
fi
if [ ! -x "$H5CHECK" ]; then
	echo "*** ofd_h5check not found : $H5CHECK (cmake --build build --target ofd_h5check)" >&2
	exit 1
fi

# 発熱密度の分布。パスは標準入力で渡す (Git Bash のパス変換対策, tools/h5check.c)
dump_loss() {
	echo /loss/P_loss | "$H5CHECK" -d "$1/time_series_data.h5" > "$1/ploss.txt" 2> /dev/null || echo none > "$1/ploss.txt"
}

# 途中経過の場 (大きいので行数とチェックサムだけ残す)
dump_snapshot() {
	for q in E H; do
		echo /timeseries/$q | "$H5CHECK" -d "$1/time_series_data.h5" | cksum
	done > "$1/snapshot.txt"
}

filter_log() {
	grep -v -E -e 'process=' -e 'thread=' -e '^ *GPU' -e 'Memory size' -e '^  part-' -e '^  total ' \
	        -e '^(Mon|Tue|Wed|Thu|Fri|Sat|Sun) ' "$1" |
	awk 'NF == 3 && $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9.e+-]+$/ && $3 ~ /^[0-9.e+-]+$/ { next } { print }'
}

# 収束履歴 (step <E> <H>) の行だけ取り出す
conv_log() {
	awk 'NF == 3 && $1 ~ /^[0-9]+$/ && $2 ~ /^[0-9.e+-]+$/ && $3 ~ /^[0-9.e+-]+$/ { print }' "$1"
}

# 収束履歴を比べる (行数・step が同じで、各値の差が 相対 $CONV_TOL + 絶対 2e-6 以下)。
# 絶対の分は小数 6 桁で出る小さい値の最後の桁の丸め (CUDA 版の pbc で 0.073404 / 0.073405)。
# 外れたら最大の相対差を表示する
conv_same() {
	awk -v tol="$CONV_TOL" '
	     NR == FNR { a[FNR] = $0; n = FNR; next }
	     { split(a[FNR], r, " ")
	       if ((FNR > n) || (r[1] != $1)) bad = 1
	       for (c = 2; c <= 3; c++) {
	         d = r[c] - $c; if (d < 0) d = -d
	         m = (r[c] < 0) ? -r[c] : r[c]
	         if (d > tol * m + 2e-6) bad = 1
	         if ((m > 0) && (d / m > dmax)) dmax = d / m
	       }
	       m2 = FNR }
	     END { if (m2 != n) bad = 1
	           if (bad) printf "    convergence : max relative difference %.2e (lines %d / %d, tolerance %s)\n", dmax, n, m2, tol
	           exit bad ? 1 : 0 }' "$1" "$2"
}

status=0
for b in dipole sphere dipole_couple loop_load pbc pbc_yz pml_reflection vector_lossy_pw thermal_slab tpa_half near_cross inductor; do
	ref=""
	OLDIFS=$IFS
	IFS=';'
	for p in $DECOMP_LIST; do
		IFS=$OLDIFS
		[ -n "$p" ] || continue
		n=$(echo "$p" | awk '{print $1 * $2 * $3}')
		tag=$(echo "$p" | tr -d ' ')
		d="$WORK/$b/p$tag"
		mkdir -p "$d"
		if [ "$b" = "tpa_half" ]; then
			sed 's/^geometry = 3 1 0 0\.4e-6 0 0\.4e-6 /geometry = 3 1 0 0.2e-6 0 0.2e-6 /' "$SRCDIR/tpa_slab.ofd" > "$d/run.ofd"
			grep -q '^geometry = 3 1 0 0\.2e-6 0 0\.2e-6 ' "$d/run.ofd" || { echo "*** tpa_half : tpa_slab.ofd の TPA 層の行が見つからない" >&2; exit 1; }
		elif [ "$b" = "pbc_yz" ]; then
			sed -e 's/^planewave = 0 0 1/planewave = 90 0 1/' -e 's/^pbc = 1 1 0/pbc = 0 1 1/' "$SRCDIR/pbc.ofd" > "$d/run.ofd"
			grep -q '^pbc = 0 1 1' "$d/run.ofd" && grep -q '^planewave = 90 0 1' "$d/run.ofd" ||
				{ echo "*** pbc_yz : pbc.ofd の planewave / pbc の行が見つからない" >&2; exit 1; }
		elif [ "$b" = "near_cross" ]; then
			sed -e 's/^solver = .*/solver = 100 50 1e-3/' -e '/^end/d' "$SRCDIR/vector_lossy_pw.ofd" > "$d/run.ofd"
			printf 'plotnear2d = H X 0\nplotnear2d = H Y 0\nplotnear2d = H Z 0\nend\n' >> "$d/run.ofd"
		elif [ "$b" = "inductor" ]; then
			cat > "$d/run.ofd" <<'EOS'
OpenFDTD 4 2
title = inductor
xmesh = -0.03 12 0.03
ymesh = -0.03 10 0.03
zmesh = -0.03 14 0.03
feed = Z 0.0051 0.0001 0.0024 1 0 50
load = X 0.0024 0.0001 0.0001 L 2e-9
load = Y 0.0099 0.0031 0.0001 L 5e-9
load = Z 0.0001 0.0001 -0.0024 L 1e-8
load = Z -0.0149 0.0001 0.0024 L 3e-9
point = Z -0.0099 0.0001 0.0024
frequency1 = 2e9 4e9 4
frequency2 = 3e9 3e9 0
solver = 300 50 0
plotpoint = 1
plotnear2d = E Z 0
end
EOS
		else
			cp "$SRCDIR/$b.ofd" "$d/run.ofd"
		fi
		# 前回の結果を消す (同じ作業ディレクトリで再実行したとき、ソルバーが起動しなくても
		# 古い ofd.log の "normal end" で合格してしまう)
		rm -f "$d"/*.log "$d/ofd.out" "$d/time_series_data.h5"
		# $MPIRUN_OPTS / $EXTRA / $p は複数語に分解させたいので意図的にクォートしない
		(cd "$d" && $MPIRUN $MPIRUN_OPTS -n "$n" "$OFD" $EXTRA -p $p -n 1 run.ofd > /dev/null 2>&1) || true
		if ! grep -q "normal end" "$d/ofd.log" 2>/dev/null; then
			echo "*** $b -p $p : solver failed" >&2
			status=1
			IFS=';'
			continue
		fi
		(cd "$d" && "$POST" -n 1 run.ofd > post.txt 2>&1) || true
		filter_log "$d/ofd.log" > "$d/ofd.filtered"
		conv_log "$d/ofd.log" > "$d/ofd.conv"
		dump_loss "$d"
		[ "$b" != near_cross ] || dump_snapshot "$d"
		if { [ "$b" = vector_lossy_pw ] || [ "$b" = thermal_slab ]; } && ! awk '$1 > 0 { n++ } END { exit (n > 0) ? 0 : 1 }' "$d/ploss.txt"; then
			echo "*** $b -p $p : 損失のある材料の発熱密度が正でない (/loss/P_loss)" >&2
			status=1
		fi
		if [ -z "$ref" ]; then
			ref="$d"
			IFS=';'
			continue
		fi
		bad=""
		cmp -s "$ref/ofd.filtered" "$d/ofd.filtered" || bad="$bad ofd.log"
		conv_same "$ref/ofd.conv" "$d/ofd.conv" > "$d/conv.txt" || bad="$bad convergence"
		cmp -s "$ref/ploss.txt" "$d/ploss.txt" || bad="$bad /loss/P_loss"
		[ "$b" != near_cross ] || cmp -s "$ref/snapshot.txt" "$d/snapshot.txt" || bad="$bad /timeseries"
		nlog=1
		for f in "$ref"/*.log; do
			g=$(basename "$f")
			[ "$g" = "ofd.log" ] && continue
			nlog=$((nlog + 1))
			cmp -s "$f" "$d/$g" || bad="$bad $g"
		done
		if [ -n "$bad" ]; then
			echo "$b -p $p : differ from -p $(basename "$ref" | sed 's/^p//') :$bad -> NG"
			cat "$d/conv.txt"
			diff "$ref/ofd.filtered" "$d/ofd.filtered" | head -6 || true
			status=1
		else
			echo "$b -p $p : $nlog logs + P_loss identical -> OK"
		fi
		IFS=';'
	done
	IFS=$OLDIFS
done

if [ "$status" -ne 0 ]; then
	echo "*** decomposition check FAILED"
else
	echo "decomposition check passed"
fi
exit $status
