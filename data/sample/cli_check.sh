#!/bin/sh
# cli_check.sh — コマンドラインの扱い (オプション・エラー・終了コード) の検証 (CI 用)
#
# ほかの検証は正しい引数でしか起動しない。GUI (OpenFDTD-X) は終了コードと
# ログで成否を判断するので、誤った引数や入力で落ちたり、0 で終わったりしないこと。
# 実際に、値の無い -out と -p (MPI) が NULL を読んで落ちていた。
#
# 確かめること:
#   ソルバーと ofd_post の両方
#     --help / --version は 0 で終わる。無い入力・先頭行の誤った入力は 0 以外
#     行末の -out (値が無い) は無視して最後まで走る
#     -out <file> で出力 (ofd_post は入力) のファイル名が変わる
#   ソルバー : 書けない -out は 0 以外。-n 0、行末の -n / -device / -p で走る
#              plot3dgeom = 1 は形状の図だけを書いて計算しない
#   ofd_post : -out の指すファイルが無ければ 0 以外。-html で ev2d.htm / ev3d.htm
#
# 使い方 : cli_check.sh <ソルバー(絶対パス)> [作業ディレクトリ]
# 環境変数 : OFD_LAUNCHER / OFD_ARGS / OFD_POST (hdf5_post_check.sh と同じ)

OFD="$1"
WORK="${2:-.}"
LAUNCHER="${OFD_LAUNCHER:-}"
EXTRA="${OFD_ARGS:-}"
SRCDIR="$(cd "$(dirname "$0")" && pwd)"

if [ -z "$OFD" ]; then
	echo "Usage: cli_check.sh <ofd> [workdir]" >&2
	exit 2
fi
POST="${OFD_POST:-$(dirname "$OFD")/ofd_post}"
if [ ! -x "$POST" ] && [ -x "$POST.exe" ]; then
	POST="$POST.exe"
fi

mkdir -p "$WORK" && cd "$WORK" || exit 2
rm -f ./*.log ./*.out ./*.htm ./*.ev2 ./*.ev3
sed 's/^solver = .*/solver = 20 10 0/' "$SRCDIR/dipole.ofd" > in.ofd
sed '1s/.*/NotFDTD 4 2/' in.ofd > header.ofd
sed 's/^end/plot3dgeom = 1/' in.ofd > geom.ofd
echo end >> geom.ofd

status=0
# try <名前> <ok|ng> <出力に含まれるべき文字列 ("" なら見ない)> <コマンド...>
# シグナルで落ちたとき (シェルでは 128 以上) は、どちらの期待でも不合格
try() {
	name="$1"; want="$2"; text="$3"
	shift 3
	"$@" > cli.txt 2>&1 < /dev/null
	rc=$?
	r=OK
	if [ "$rc" -ge 128 ]; then r=NG
	elif [ "$want" = ok ] && [ "$rc" -ne 0 ]; then r=NG
	elif [ "$want" = ng ] && [ "$rc" -eq 0 ]; then r=NG
	elif [ -n "$text" ] && ! grep -q -e "$text" cli.txt; then r=NG
	fi
	echo "$name : exit $rc -> $r"
	if [ "$r" = NG ]; then
		tail -5 cli.txt
		status=1
	fi
}
# file <名前> <あるべきファイル>
file() {
	if [ -s "$2" ]; then
		echo "$1 : $2 -> OK"
	else
		echo "$1 : $2 が無い -> NG"
		status=1
	fi
}

# $LAUNCHER / $EXTRA は複数語に分解させたいので意図的にクォートしない
sol() { n="$1"; w="$2"; t="$3"; shift 3; try "$n" "$w" "$t" $LAUNCHER "$OFD" $EXTRA "$@"; }

try "--help"         ok "Usage"        $LAUNCHER "$OFD" --help
try "--version"      ok "OpenFDTD Ver" $LAUNCHER "$OFD" --version
try "no argument"    ok "Usage"        $LAUNCHER "$OFD"
sol "missing input"  ng "open error"   none.ofd
sol "wrong header"   ng "not OpenFDTD" header.ofd
sol "-out dir error" ng "open error"   -out nodir/x.out in.ofd
sol "plot3dgeom"     ng ""             geom.ofd
if [ -f ofd.out ] || ! [ -s geom3d.htm ]; then
	echo "plot3dgeom : 形状の図だけにならない -> NG"
	status=1
fi
sol "-out x.out"     ok "normal end"   -out x.out in.ofd
file "-out x.out" x.out
sol "-out (last)"    ok "normal end"   in.ofd -out
file "-out (last)" ofd.out
cmp -s x.out ofd.out || { echo "x.out と ofd.out が違う -> NG"; status=1; }
case "$OFD" in
*cuda_mpi*)
	sol "-hosts (last)" ok "normal end" in.ofd -hosts
	sol "-hosts 999"    ok "normal end" in.ofd -hosts 999
	;;
*cuda*)
	sol "-device (last)" ok "normal end" in.ofd -device
	;;
*)
	sol "-n 0"           ok "normal end" -n 0 in.ofd
	sol "-n (last)"      ok "normal end" in.ofd -n
	;;
esac
case "$OFD" in
*mpi*)
	sol "-p (last)"     ok "normal end" in.ofd -p
	sol "-p 1 (last)"   ok "normal end" in.ofd -p 1
	sol "-p 1 1 (last)" ok "normal end" in.ofd -p 1 1
	;;
esac

if [ -x "$POST" ]; then
	try "post --help"        ok "Usage"        "$POST" --help
	try "post --version"     ok "Ver"          "$POST" --version
	try "post no argument"   ok "Usage"        "$POST"
	try "post missing input" ng "open error"   "$POST" none.ofd
	try "post wrong header"  ng "not OpenFDTD" "$POST" header.ofd
	try "post -out missing"  ng "open error"   "$POST" -out none.out in.ofd
	try "post -n (last)"     ok ""             "$POST" in.ofd -n
	file "post -n (last)" ev.ev2
	mv ev.ev2 a.ev2
	try "post -out x.out"    ok ""             "$POST" -n 0 -out x.out in.ofd
	cmp -s a.ev2 ev.ev2 || { echo "post -out x.out : 図が違う -> NG"; status=1; }
	try "post -out (last)"   ok ""             "$POST" in.ofd -out
	try "post -html"         ok ""             "$POST" -html in.ofd
	file "post -html" ev2d.htm
	file "post -html" ev3d.htm
else
	echo "*** ofd_post not found : $POST" >&2
	status=1
fi

if [ "$status" -ne 0 ]; then
	echo "*** CLI check FAILED" >&2
	exit 1
fi
echo "CLI check passed"
