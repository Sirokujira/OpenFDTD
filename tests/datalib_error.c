/*
datalib_error.c

datalib (datalib/ofd_datalib.c) が上限を超えた呼び出しや誤った引数で止まることの確認。

datalib は誤りを見つけると exit(1) するので、1 件ごとに別プロセスで走らせる:
    ofd_datalib_error <名前>
終了コード : 0 = 止まるべき呼び出しで exit() した / それ以外 = 不合格
  (止まらずに戻ってきた、止まるべきでない準備中に止まった、異常終了した)
名前の一覧は CMakeLists.txt の foreach と対応させること。
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "ofd_datalib.h"

static int expected = 0;      /* 1 : ここから先は止まるべき */

static void at_exit(void)
{
	fflush(stdout);
	fflush(stderr);
	_Exit(expected ? 0 : 2);
}

int main(int argc, char *argv[])
{
	const char *s = (argc > 1) ? argv[1] : "";
	const double g[8] = {0};
	atexit(at_exit);
	ofd_init();

#define IS(name) (!strcmp(s, name))
	/* 上限 2 まで入れてから、3 つ目で止まる */
#define LIMIT(name, size, call) \
	else if (IS(name)) { size(2); call; call; expected = 1; call; }

	if (0) {}
	LIMIT("material",   ofd_material_size, ofd_material(2, 0, 1, 0, ""))
	LIMIT("dispersion", ofd_material_size, ofd_material_dispersion(2, 0, 0, 0, ""))
	LIMIT("geometry",   ofd_geometry_size, ofd_geometry(1, 1, 0, 0, 0, 0, 0, 0))
	LIMIT("geometry8",  ofd_geometry_size, ofd_geometry_array(1, 31, g))
	LIMIT("feed",       ofd_feed_size,     ofd_feed('X', 0, 0, 0, 1, 0, 50))
	LIMIT("load",       ofd_load_size,     ofd_load('X', 0, 0, 0, 'R', 50))
	LIMIT("point",      ofd_point_size,    ofd_point('X', 0, 0, 0, "+X"))
	LIMIT("far1d",      ofd_far1d_size,    ofd_plotfar1d('X', 72, 0))
	LIMIT("near1d",     ofd_near1d_size,   ofd_plotnear1d("E", 'X', 0, 0))
	LIMIT("near2d",     ofd_near2d_size,   ofd_plotnear2d("E", 'X', 0))
	LIMIT("xdivision1", ofd_section_size,  ofd_xdivision1(1))
	LIMIT("ydivision1", ofd_section_size,  ofd_ydivision1(1))
	LIMIT("zdivision1", ofd_section_size,  ofd_zdivision1(1))
	/* 節点は区間の数 + 1 個まで */
	LIMIT("xsection1",  ofd_section_size,  ofd_xsection1(0); if (!expected) ofd_ysection1(0); else ofd_xsection1(0))
	LIMIT("ysection1",  ofd_section_size,  ofd_ysection1(0); if (!expected) ofd_xsection1(0); else ofd_ysection1(0))
	LIMIT("zsection1",  ofd_section_size,  ofd_zsection1(0); if (!expected) ofd_xsection1(0); else ofd_zsection1(0))
	else if (IS("xsection"))  { ofd_section_size(2); ofd_xsection(3, 0., 1., 2.); expected = 1; ofd_xsection(4, 0., 1., 2., 3.); }
	else if (IS("ysection"))  { ofd_section_size(2); ofd_ysection(3, 0., 1., 2.); expected = 1; ofd_ysection(4, 0., 1., 2., 3.); }
	else if (IS("zsection"))  { ofd_section_size(2); ofd_zsection(3, 0., 1., 2.); expected = 1; ofd_zsection(4, 0., 1., 2., 3.); }
	else if (IS("xdivision")) { ofd_section_size(2); ofd_xdivision(2, 1, 1); expected = 1; ofd_xdivision(3, 1, 1, 1); }
	else if (IS("ydivision")) { ofd_section_size(2); ofd_ydivision(2, 1, 1); expected = 1; ofd_ydivision(3, 1, 1, 1); }
	else if (IS("zdivision")) { ofd_section_size(2); ofd_zdivision(2, 1, 1); expected = 1; ofd_zdivision(3, 1, 1, 1); }
	/* 成分名は 2 文字まで (E, H, Ex など) */
	else if (IS("near1d_name")) { ofd_plotnear1d("Ex", 'X', 0, 0); expected = 1; ofd_plotnear1d("Exy", 'X', 0, 0); }
	else if (IS("near2d_name")) { ofd_plotnear2d("Ex", 'X', 0);    expected = 1; ofd_plotnear2d("Exy", 'X', 0); }
	/* 節点の数と分割の数が合わない / 出力先を開けない */
	else if (!strncmp(s, "mesh_", 5) || IS("open")) {
		ofd_xsection(2, 0., 1.); ofd_xdivision(1, 4);
		ofd_ysection(2, 0., 1.); ofd_ydivision(1, 4);
		ofd_zsection(2, 0., 1.); ofd_zdivision(1, 4);
		if (IS("mesh_x")) ofd_xsection(3, 0., 1., 2.);
		if (IS("mesh_y")) ofd_ysection(3, 0., 1., 2.);
		if (IS("mesh_z")) ofd_zsection(3, 0., 1., 2.);
		expected = 1;
		ofd_outdata(IS("open") ? "no_such_directory/x.ofd" : "ofd_datalib_error.ofd");
	}
	else {
		fprintf(stderr, "unknown case : %s\n", s);
		_Exit(3);
	}

	fprintf(stderr, "*** %s : 止まるべき呼び出しから戻ってきた\n", s);
	fflush(stderr);
	_Exit(1);
}
