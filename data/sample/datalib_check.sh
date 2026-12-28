#!/bin/sh
# datalib_check.sh — datalib (.ofd を作る C API) のサンプルの検証 (CI 用)
#
# datalib/sample1.c〜3.c を走らせ、できた .ofd をソルバーと ofd_post に通す:
#   sample1 … 手書きの data/sample/1st_sample.ofd と同じ問題
#   sample3 … 手書きの data/sample/cube.ofd と同じ問題 (使わない材料が 1 つ多く、
#             plotfar1d の分割数が違うので、その 2 つは比べない)
#     → ofd.log (日時・題名・所要時間の行を除く) と ofd_post の *.log が一致すること
#   sample2 … プログラムの中から ofd / ofd_post を 5 回呼ぶ
#     → 5 回とも normal end で、反射板との距離ごとに入力インピーダンスが違うこと
# API の 1 つずつは tests/test_datalib.c が見る。
#
# 使い方 : datalib_check.sh <ソルバー(絶対パス)> [作業ディレクトリ]
# (ofd_post と datalib_sample1〜3 がソルバーと同じ場所にあること)

set -e

OFD="$1"
WORK="${2:-.}"
SRCDIR="$(cd "$(dirname "$0")" && pwd)"

if [ -z "$OFD" ]; then
	echo "Usage: datalib_check.sh <ofd> [workdir]" >&2
	exit 2
fi

BIN="$(dirname "$OFD")"
EXE=""
[ -x "$BIN/ofd_post.exe" ] && EXE=".exe"
for f in ofd_post datalib_sample1 datalib_sample2 datalib_sample3; do
	[ -x "$BIN/$f$EXE" ] || { echo "*** not found : $BIN/$f$EXE" >&2; exit 1; }
done

filter_log() {
	tr -d '\r' < "$1" |
	grep -v -E -e '^  part-' -e '^  total ' -e '^Title = ' -e '^No. of Materials ' \
	        -e '^(Mon|Tue|Wed|Thu|Fri|Sat|Sun) '
}

# solve <ディレクトリ> <.ofd>
solve() {
	(cd "$1" && "$OFD" -n 2 "$2" > solver.txt 2>&1 && "$BIN/ofd_post$EXE" -n 1 "$2" > post.txt 2>&1) || true
	grep -q "normal end" "$1/ofd.log" 2> /dev/null || { echo "*** $1/$2 : solver failed" >&2; return 1; }
	filter_log "$1/ofd.log" > "$1/ofd.filtered"
}

status=0
rm -rf "$WORK/api1" "$WORK/api2" "$WORK/api3" "$WORK/ref1" "$WORK/ref3"
mkdir -p "$WORK/api1" "$WORK/api2" "$WORK/api3" "$WORK/ref1" "$WORK/ref3"

for c in 1:1st_sample 3:cube; do
	n=${c%%:*}
	ref=${c#*:}
	(cd "$WORK/api$n" && "$BIN/datalib_sample$n$EXE" > gen.txt)
	cp "$SRCDIR/$ref.ofd" "$WORK/ref$n/"
	solve "$WORK/api$n" "sample$n.ofd" && solve "$WORK/ref$n" "$ref.ofd" || { status=1; continue; }
	bad=""
	cmp -s "$WORK/api$n/ofd.filtered" "$WORK/ref$n/ofd.filtered" || bad="$bad ofd.log"
	nlog=1
	for f in "$WORK/ref$n"/*.log; do
		g=$(basename "$f")
		[ "$g" = "ofd.log" ] && continue
		[ "$n$g" = "3far1d.log" ] && continue
		nlog=$((nlog + 1))
		cmp -s "$f" "$WORK/api$n/$g" || bad="$bad $g"
	done
	# far2d / near1d / near2d まで出ているはず (ofd_post が動かないと 1 つだけになる)
	[ "$nlog" -ge 4 ] || bad="$bad (only $nlog logs)"
	if [ -n "$bad" ]; then
		echo "sample$n vs $ref.ofd : differ :$bad -> NG"
		diff "$WORK/api$n/ofd.filtered" "$WORK/ref$n/ofd.filtered" | head -6
		status=1
	else
		echo "sample$n vs $ref.ofd : $nlog logs identical -> OK"
	fi
done

# sample2 はカレントディレクトリの ofd / ofd_post を呼ぶ
cp "$BIN/ofd$EXE" "$BIN/ofd_post$EXE" "$WORK/api2/"
(cd "$WORK/api2" && "$BIN/datalib_sample2$EXE" > gen.txt 2>&1) || true
nend=$(grep -c "normal end" "$WORK/api2/sample2.log" 2> /dev/null || true)
# 2 GHz の Rin を 5 回分集め、すべて異なること
nrin=$(tr -d '\r' < "$WORK/api2/sample2.log" | awk '$1 == "2.00000e+09" && NF == 7 { print $2 }' | sort -u | wc -l | tr -d ' ')
if [ "$nend" = "5" ] && [ "$nrin" = "5" ]; then
	echo "sample2 : 5 runs, 5 different impedances -> OK"
else
	echo "sample2 : normal end = $nend / 5, different impedances = $nrin / 5 -> NG"
	status=1
fi

if [ "$status" -ne 0 ]; then
	echo "*** datalib check FAILED"
else
	echo "datalib check passed"
fi
exit $status
