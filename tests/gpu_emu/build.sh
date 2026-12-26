#!/bin/sh
# build.sh — GPU モードを CPU 上で走らせる ofd_cuda / ofd_cuda_mpi を作る (テスト専用)
#
# .cu を cuda_emu.h (CUDA の代用層) と一緒に普通の C++ としてコンパイルする。
# CUDA Toolkit も GPU も要らない。何を検出できて何ができないかは cuda_emu.h を参照。
#
# ソースの一覧は CMakeLists.txt の SOURCES2 / CUDA_SOURCES / CUDA_SOURCES2 / MPI_SOURCES2 を
# そのまま読む (ここに写しを持つと食い違うため)。
#
# 使い方 : build.sh <出力ディレクトリ>
#   <出力>/ofd_cuda と <出力>/ofd_h5check、mpicxx があれば <出力>/ofd_cuda_mpi ができる
# 環境変数: CC / CXX (既定 gcc / g++)、MPICC / MPICXX、EMU_CFLAGS (既定 -O2 -g)、JOBS

set -e

if [ -z "$1" ]; then
	echo "Usage: build.sh <outdir>" >&2
	exit 2
fi
mkdir -p "$1"
OUT="$(cd "$1" && pwd)"
EMU="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$EMU/../.." && pwd)"
# _ID32 は CMakeLists.txt が全体に定義しているもの
FLAGS="${EMU_CFLAGS:--O2 -g} -D_ID32"
JOBS="${JOBS:-$(nproc 2>/dev/null || echo 2)}"

H5FLAGS="$(pkg-config --cflags hdf5-serial 2>/dev/null || pkg-config --cflags hdf5 2>/dev/null || true)"
H5LIBS="$(pkg-config --libs hdf5-serial 2>/dev/null || pkg-config --libs hdf5 2>/dev/null || echo -lhdf5)"

# CMakeLists.txt の set(<名前> ...) の中のファイルを並べる
list() {
	awk -v name="$1" '
		$0 ~ "set\\(" name "$" || $0 ~ "set\\(" name "[ \t\r]*$" { on = 1; next }
		on && /^[ \t]*\)/ { exit }
		on && !/^[ \t]*#/ { sub(/.*CMAKE_SOURCE_DIR}\//, ""); sub(/[ \t\r]*$/, ""); if ($0 != "") print }
	' "$ROOT/CMakeLists.txt"
}

# compile <種類の接頭辞> <C> <C++> <ファイル...>  : 1 ファイル 1 行の指示を並べて並列に実行する
compile() {
	obj="$OUT/obj-$1"; cc="$2"; cxx="$3"; shift 3
	mkdir -p "$obj"
	rm -f "$obj"/*.o "$obj/cmds"
	for f in "$@"; do
		o="$obj/$(echo "$f" | tr '/' '_').o"
		case "$f" in
		*.cu)
			c="$obj/$(echo "$f" | tr '/' '_').cpp"
			# kernel<<<cfg>>>(...) → emu_launch("kernel", kernel, cfg)(...)
			# xxxBlock = <値>;      → xxxBlock = emu_block(<値>);   (EMU_BLOCK1、cuda_emu.h)
			{ echo "#line 1 \"$ROOT/$f\""
			  sed 's/\([A-Za-z_][A-Za-z_0-9]*\)<<<\(.*\)>>>(/emu_launch("\1", \1, \2)(/
			       s/^\([ \t]*[a-zA-Z0-9]*Block\) = \(.*\);/\1 = emu_block(\2);/' "$ROOT/$f"; } > "$c"
			echo "$cxx -std=c++17 $FLAGS -w -fopenmp -include '$EMU/cuda_emu.h' -I'$EMU' -I'$ROOT/include' -I'$ROOT/cuda' $H5FLAGS -c '$c' -o '$o'" >> "$obj/cmds" ;;
		*.cpp)
			echo "$cxx -std=c++17 $FLAGS -Wall -I'$EMU' -I'$ROOT/include' -c '$ROOT/$f' -o '$o'" >> "$obj/cmds" ;;
		*)
			echo "$cc $FLAGS -w -fopenmp -I'$ROOT/include' $H5FLAGS -c '$ROOT/$f' -o '$o'" >> "$obj/cmds" ;;
		esac
	done
	tr '\n' '\0' < "$obj/cmds" | xargs -0 -n 1 -P "$JOBS" sh -c
}

CXX="${CXX:-g++}"
# shellcheck disable=SC2046
compile cuda "${CC:-gcc}" "$CXX" $(list SOURCES2) $(list CUDA_SOURCES) src/cuda_Main.cu tests/gpu_emu/cuda_emu.cpp
$CXX -fopenmp "$OUT"/obj-cuda/*.o -o "$OUT/ofd_cuda" $H5LIBS -lm
echo "$OUT/ofd_cuda"

# gpu_emu_check.sh が HDF5 の中身を比べるのに使う道具
# shellcheck disable=SC2086
${CC:-gcc} $FLAGS $H5FLAGS "$ROOT/tools/h5check.c" -o "$OUT/ofd_h5check" $H5LIBS
echo "$OUT/ofd_h5check"

MPICXX="${MPICXX:-mpicxx}"
if command -v "$MPICXX" > /dev/null 2>&1; then
	mcu="$(cd "$ROOT" && echo cuda_mpi/*.cu)"
	# shellcheck disable=SC2046,SC2086
	compile mpi "${MPICC:-mpicc} -D_MPI" "$MPICXX -D_MPI" $(list SOURCES2) $(list MPI_SOURCES2) $(list CUDA_SOURCES2) $mcu \
		src/cuda_mpi_Main.cu tests/gpu_emu/cuda_emu.cpp
	$MPICXX -fopenmp "$OUT"/obj-mpi/*.o -o "$OUT/ofd_cuda_mpi" $H5LIBS -lm
	echo "$OUT/ofd_cuda_mpi"
fi
