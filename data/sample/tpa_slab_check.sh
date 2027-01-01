#!/bin/sh
# tpa_slab_check.sh — TPA スラブ検証 (CI 用)
#
# data/sample/tpa_slab.ofd の waveamp を 3 点掃引して実行し、
# ofd.log の "TPA: transmission = ..." を解析解 T = 1/(1 + β I0 L) と
# 比較する (許容誤差 ±7%、期待値の導出は tpa_slab.ofd のコメント参照)。
#
# 続けて、座標軸を入れ替えた同じ問題 (E が Y で x 方向に進む / E が Z で y 方向に進む) を
# waveamp = 1.0e8 で解き、透過率が元の向き (E が X で z 方向に進む) と相対 1e-5 以内で
# 一致することを見る。TPA の減衰と透過率の測定は E の成分ごとに別の式なので、元の
# 向きだけでは Y / Z の誤り (観測点の成分や入射波の取り違え) が見えない。
#
# 使い方 : tpa_slab_check.sh <ofd 実行ファイル(絶対パス)> [作業ディレクトリ]
#
# 環境変数 (どちらも省略時は従来と完全に同じ動作):
#   OFD_LAUNCHER … 実行ファイルの前に置くコマンド。MPI 版の検証に使う
#                  例: OFD_LAUNCHER="mpirun --oversubscribe -n 2"
#   OFD_ARGS     … 実行ファイルに渡す追加オプション
#                  例: OFD_ARGS="-cpu -p 1 1 2"
# 解析解 (期待値) はソルバーの実装に依らないので、CPU / MPI / CUDA /
# CUDA+MPI のどのバイナリでもこのスクリプト 1 本で判定できる。

set -e

OFD="$1"
WORK="${2:-.}"
LAUNCHER="${OFD_LAUNCHER:-}"
EXTRA="${OFD_ARGS:-}"
SRC="$(cd "$(dirname "$0")" && pwd)/tpa_slab.ofd"
TOL=0.07

if [ -z "$OFD" ]; then
	echo "Usage: tpa_slab_check.sh <ofd> [workdir]" >&2
	exit 2
fi

mkdir -p "$WORK"

status=0
# "waveamp 解析解T" の組 (tpa_slab.ofd : β=2000cm/GW, L=2um, I0=(1/2)ε0c E0^2)
for pair in "5.0e7 0.882830" "1.0e8 0.653217" "1.5e8 0.455687"; do
	amp=${pair% *}
	texp=${pair#* }
	sed "s/^waveamp = .*/waveamp = $amp/" "$SRC" > "$WORK/tpa_run.ofd"
	rm -f "$WORK/ofd.log"   # 前回・前の振幅のログを読まないように
	# $LAUNCHER / $EXTRA は複数語に分解させたいので意図的にクォートしない
	(cd "$WORK" && $LAUNCHER "$OFD" $EXTRA -n 2 tpa_run.ofd > /dev/null)
	if ! grep -q "normal end" "$WORK/ofd.log" 2>/dev/null; then
		echo "*** waveamp=$amp : no 'normal end' in $WORK/ofd.log" >&2
		exit 1
	fi
	t=$(grep "TPA: transmission" "$WORK/ofd.log" | tail -1 | awk '{print $4}')
	if [ -z "$t" ]; then
		echo "*** no 'TPA: transmission' line in $WORK/ofd.log" >&2
		exit 1
	fi
	res=$(awk -v t="$t" -v e="$texp" -v tol="$TOL" \
		'BEGIN{d=(t-e)/e; a=(d<0)?-d:d; printf "%s %+.2f%%", (a<=tol)?"OK":"NG", d*100}')
	echo "waveamp=$amp T_fdtd=$t T_analytic=$texp -> $res"
	case "$res" in NG*) status=1 ;; esac
	[ "$amp" != 1.0e8 ] || tref="$t"
done

# 座標軸の入れ替え : (x, y, z) -> (y, z, x) と (z, x, y)
# (Windows では .ofd が CRLF で取り出されるので、行末の値を動かす前に CR を取る)
for e in Y Z; do
	if [ "$e" = Y ]; then
		awk '{ sub(/\r$/, "") } /^geometry/ { print "geometry =", $3, $4, $9, $10, $5, $6, $7, $8; next } { print }' "$SRC" |
		sed -e 's/^xmesh/new_y/' -e 's/^ymesh/new_z/' -e 's/^zmesh/xmesh/' -e 's/^new_y/ymesh/' -e 's/^new_z/zmesh/' \
		    -e 's/^planewave = .*/planewave = 90 180 2/' -e 's/^pbc = .*/pbc = 0 1 1/' \
		    -e 's/^point = .*/point = Y 3.0e-6 0.2e-6 0.2e-6 +X/' > "$WORK/tpa_run.ofd"
	else
		awk '{ sub(/\r$/, "") } /^geometry/ { print "geometry =", $3, $4, $7, $8, $9, $10, $5, $6; next } { print }' "$SRC" |
		sed -e 's/^xmesh/new_z/' -e 's/^ymesh/new_x/' -e 's/^zmesh/ymesh/' -e 's/^new_z/zmesh/' -e 's/^new_x/xmesh/' \
		    -e 's/^planewave = .*/planewave = 90 270 1/' -e 's/^pbc = .*/pbc = 1 0 1/' \
		    -e 's/^point = .*/point = Z 0.2e-6 3.0e-6 0.2e-6 +Y/' > "$WORK/tpa_run.ofd"
	fi
	rm -f "$WORK/ofd.log"
	(cd "$WORK" && $LAUNCHER "$OFD" $EXTRA -n 2 tpa_run.ofd > /dev/null)
	t=$(grep "TPA: transmission" "$WORK/ofd.log" 2>/dev/null | tail -1 | awk '{print $4}')
	res=$(awk -v t="$t" -v e="$tref" \
		'BEGIN{d=(t-e)/e; a=(d<0)?-d:d; printf "%s %.1e", (t>0 && a<=1e-5)?"OK":"NG", a}')
	echo "E=$e (rotated) T_fdtd=$t T(E=X)=$tref -> $res"
	case "$res" in NG*) status=1 ;; esac
done

if [ "$status" -ne 0 ]; then
	echo "*** TPA validation FAILED (tolerance ${TOL})" >&2
else
	echo "TPA validation passed (tolerance ${TOL})"
fi
exit $status
