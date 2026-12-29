#!/bin/sh
# slab_loss_check.sh — 発熱密度 (Thermal: dissipated) の絶対値の検証 (CI 用)
#
# 無限に広い損失板 (厚さ d = 12.5 mm) に平面波 (3 GHz) を垂直に当て、ofd.log の
# "Thermal: dissipated[0]" を入射電力 A / (2 η0) (振幅 1 V/m、A = 入力の x-y 面積) で
# 割った吸収率を解析解 1 - |R|^2 - |T|^2 と比べる。入力は slab_rt.ofd の材料だけを変える。
#
#   eps  : εr = 1, σ  = 0.05 S/m
#   mu   : μr = 1, σm = 0.05 η0^2 = 7096.29 Ω/m  (双対なので吸収率は同じ)
#   disp : 分散材料 (type = 2) einf = 1, ae = σ/ε0  (eps と同じ材料の別の書き方)
#
# 解析解 (n^2 = 1 - jσ/(ωε0)、r = (1-n)/(1+n)、e = exp(-j k0 n d)、
#         R = r (1 - e^2) / (1 - r^2 e^2)、T = (1 - r^2) e / (1 - r^2 e^2)):
#   d = 12.50 mm : 0.19244
#   d = 13.75 mm : 0.20858
# 電気の損失は、板の表面に載る E の辺にも板の材料が入る (sol/setupId.c) ので、
# FDTD の板は 1 セル (1.25 mm) 厚い。mu は面の中心の H なので d のまま。
#
# 実測 (2026-12) : eps 0.2082、mu 0.1921、disp 0.2082。
#   平面波は散乱界で解くので、入射界を足さないと eps は 0.0023 になる。
#   FDTD の H は η0 倍した値なので、η0^2 で割らないと mu は 2.7e4 になる。
#
# 使い方 : slab_loss_check.sh <ソルバー(絶対パス)> [作業ディレクトリ]
#
# 環境変数 (slab_rt_check.sh と同じ): OFD_LAUNCHER / OFD_ARGS

set -e

OFD="$1"
WORK="${2:-.}"
LAUNCHER="${OFD_LAUNCHER:-}"
EXTRA="${OFD_ARGS:-}"
SRC="$(cd "$(dirname "$0")" && pwd)/slab_rt.ofd"

if [ -z "$OFD" ]; then
	echo "Usage: slab_loss_check.sh <ofd> [workdir]" >&2
	exit 2
fi

status=0
# 名前、材料、解析解
for c in "eps 0.20858 1 1 0.05 1 0" "mu 0.19244 1 1 0 1 7096.29" "disp 0.20858 2 1 5.64705e9 0 0"; do
	set -- $c
	name="$1"; ref="$2"; shift 2
	mkdir -p "$WORK/$name"
	sed "s/^material = .*/material = $*/" "$SRC" > "$WORK/$name/run.ofd"
	# $LAUNCHER / $EXTRA は複数語に分解させたいので意図的にクォートしない
	(cd "$WORK/$name" && $LAUNCHER "$OFD" $EXTRA -n 2 run.ofd > /dev/null)
	grep -q "normal end" "$WORK/$name/ofd.log" || { echo "*** solver failed" >&2; exit 1; }
	awk -v name="$name" -v ref="$ref" '
	/^Thermal: dissipated\[0\] =/ { v = $4; found = 1 }
	END {
		if (!found) { printf "*** %s : no Thermal line\n", name; exit 1 }
		a = v / (0.005 * 0.005 / (2 * 376.7303))
		ok = (a > 0.99 * ref) && (a < 1.01 * ref)
		printf "%-4s : absorbed = %.5f (exact %.5f +-1%%) -> %s\n", name, a, ref, ok ? "OK" : "NG"
		exit ok ? 0 : 1
	}' "$WORK/$name/ofd.log" || status=1
done

if [ "$status" -ne 0 ]; then
	echo "*** slab loss check FAILED"
else
	echo "slab loss check passed"
fi
exit $status
