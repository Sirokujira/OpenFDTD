#!/bin/sh
# slab_rt_check.sh — 平面波を誘電体・磁性体の板に当てたときの反射と透過の検証 (CI 用)
#
# data/sample/slab_rt.ofd (媒質の中で 1/4 波長の厚さの無限に広い板に垂直入射) を
# εr = 4 と μr = 4 の 2 通りで走らせ、解析解 |R| = 0.6、|T| = 0.8 と比べる
# (導出は .ofd のコメント)。実測 (2026-12):
#            |R|     |T|     |R|^2 + |T|^2
#   εr = 4   0.5967  0.8025  0.9999
#   μr = 4   0.6016  0.7988  0.9999
#   入射波の微分を半ステップ遅い時刻で取ると |T| = 0.826 / 0.821、和 = 1.039 / 1.037
#
# 使い方 : slab_rt_check.sh <ソルバー(絶対パス)> [作業ディレクトリ]
#
# 環境変数 (pec_plate_check.sh と同じ): OFD_LAUNCHER / OFD_ARGS / OFD_POST

set -e

OFD="$1"
WORK="${2:-.}"
LAUNCHER="${OFD_LAUNCHER:-}"
EXTRA="${OFD_ARGS:-}"
SRC="$(cd "$(dirname "$0")" && pwd)/slab_rt.ofd"

if [ -z "$OFD" ]; then
	echo "Usage: slab_rt_check.sh <ofd> [workdir]" >&2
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

status=0
for c in "eps 1 4 0 1 0" "mu 1 1 0 4 0"; do
	name="${c%% *}"
	mat="${c#* }"
	mkdir -p "$WORK/$name/total" "$WORK/$name/scat"
	sed "s/^material = .*/material = $mat/" "$SRC" > "$WORK/$name/total/run.ofd"
	# $LAUNCHER / $EXTRA は複数語に分解させたいので意図的にクォートしない
	(cd "$WORK/$name/total" && $LAUNCHER "$OFD" $EXTRA -n 2 run.ofd > /dev/null)
	grep -q "normal end" "$WORK/$name/total/ofd.log" || { echo "*** solver failed" >&2; exit 1; }
	(cd "$WORK/$name/total" && "$POST" -n 2 run.ofd > post.txt 2>&1)
	# 散乱界 : 同じ ofd.out を near1dnoinc = 1 で後処理だけやり直す
	sed 's/^near1dnoinc = .*/near1dnoinc = 1/' "$WORK/$name/total/run.ofd" > "$WORK/$name/scat/run.ofd"
	cp "$WORK/$name/total/ofd.out" "$WORK/$name/scat/"
	(cd "$WORK/$name/scat" && "$POST" -n 2 run.ofd > post.txt 2>&1)
	for d in total scat; do
		[ -s "$WORK/$name/$d/near1d.log" ] || { echo "*** $name $d : near1d.log not written" >&2; exit 1; }
	done

	# near1d.log : 2 行のヘッダの後に  No. X Y Z |E| Ex ...
	awk -v name="$name" '
	FNR == 1 { file++ }
	FNR > 2 && NF > 8 {
		if (file == 1 && $4 < -0.005)  { t += $5; nt++ }
		if (file == 2 && $4 >  0.0175) { r += $5; nr++ }
	}
	function near(v, ref, tol) { return (v - ref < tol) && (ref - v < tol) }
	END {
		if (nt < 20 || nr < 40) { printf "*** %s : too few points (T %d, R %d)\n", name, nt, nr; exit 1 }
		t /= nt; r /= nr; p = r * r + t * t
		ok = near(r, 0.6, 0.01) && near(t, 0.8, 0.01) && near(p, 1, 0.003)
		printf "%-3s : |R| = %.4f (0.6 +-0.01)  |T| = %.4f (0.8 +-0.01)  |R|^2+|T|^2 = %.4f (1 +-0.003) -> %s\n", name, r, t, p, ok ? "OK" : "NG"
		exit ok ? 0 : 1
	}' "$WORK/$name/total/near1d.log" "$WORK/$name/scat/near1d.log" || status=1
done

if [ "$status" -ne 0 ]; then
	echo "*** slab R/T check FAILED"
else
	echo "slab R/T check passed"
fi
exit $status
