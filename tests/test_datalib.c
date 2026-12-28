/*
test_datalib.c

.ofd を作る C API (datalib/ofd_datalib.c) のテスト。

datalib の約束は「渡した値が、ソルバーと ofd_post にそのまま届く .ofd を書く」
ことなので、書いた .ofd を本物の読み手 input_data() / post_data() に通し、読まれた
値を API に渡した値と比べる。期待値はすべて API に渡した値で、datalib の出力文字列は
使わない (読み手が値として残さない feed / load / point の座標だけは、README の
入力形式どおりの行があることを見る)。

確かめていること:
  - 全 API の値が届くこと。各引数に違う値を渡すので、順序の取り違えも分かる
  - 有効数字 9 桁の周波数や座標が丸まらないこと (以前は %g で 6 桁に丸めていた)
  - far2dscale (min max の 2 つ)。以前は定義だけ引数が 3 つで、ヘッダどおりに
    呼ぶと未定義の値を読んでいた
  - 何も呼ばなければ、後処理の設定は post_data() の既定値と同じになること
  - ofd_init() を繰り返すと前の内容が残らず、作り直せること (sample2.c の使い方。
    解放漏れは CI の AddressSanitizer が見る)
  - *_size() で上限を広げても入れた内容が残り、上限を超えて使えること
上限を超えたときに止まることは tests/datalib_error.c が見る。
*/

#include "ofd.h"
#include "ofd_prototype.h"
#include "ofd_test.h"

#undef NINT      /* ofd.h と ofd_datalib.h の両方にある */
#include "ofd_datalib.h"

#include <stdlib.h>
#include <string.h>

int post_data(FILE *fp);

#define TMPDL "ofd_test_datalib.ofd"

static void free_input(void)
{
	free(Material); Material = NULL; NMaterial = 0;
	free(Geometry); Geometry = NULL; NGeometry = 0;
	free(Feed); Feed = NULL; NFeed = 0;
	free(Point); Point = NULL; NPoint = 0;
	free(Inductor); Inductor = NULL; NInductor = 0;
	free(Tpa); Tpa = NULL; NTpa = 0;
	free(Freq1); Freq1 = NULL; NFreq1 = 0;
	free(Freq2); Freq2 = NULL; NFreq2 = 0;
	free(Xn); free(Yn); free(Zn); free(Xc); free(Yc); free(Zc);
	Xn = Yn = Zn = Xc = Yc = Zc = NULL;
	free(Gline); Gline = NULL;
	free(MGline); MGline = NULL;
	NGline = 0;
	IPlanewave = 0;
	PBCx = PBCy = PBCz = 0;
	iABC = 0;
}

static void free_post(void)
{
	free(Far1d);  Far1d = NULL;
	free(Near1d); Near1d = NULL;
	free(Near2d); Near2d = NULL;
	NFar1d = NFar2d = NNear1d = NNear2d = 0;
}

/* 書いた .ofd をソルバーと後処理の読み手に通す。両方が受け付ければ 0 */
static int load(void)
{
	free_input();
	free_post();
	ofd_outdata(TMPDL);
	FILE *fp = fopen(TMPDL, "r");
	if (fp == NULL) return -1;
	int ret = input_data(fp);
	rewind(fp);
	ret += post_data(fp);
	fclose(fp);
	return ret;
}

/* .ofd に line と同じ行があるか (行末の空白は無視) */
static int has_line(const char *line)
{
	char s[BUFSIZ];
	int found = 0;
	FILE *fp = fopen(TMPDL, "r");
	if (fp == NULL) return 0;
	while (fgets(s, sizeof(s), fp) != NULL) {
		size_t n = strlen(s);
		while ((n > 0) && ((s[n - 1] == '\n') || (s[n - 1] == '\r') || (s[n - 1] == ' '))) s[--n] = '\0';
		if (!strcmp(s, line)) found++;
	}
	fclose(fp);
	return found == 1;
}

static void base_mesh(void)
{
	ofd_xsection(3, -0.05, -0.0125, 0.0125);
	ofd_xdivision(2, 10, 6);
	ofd_ysection(2, -0.04, 0.04);
	ofd_ydivision(1, 8);
	ofd_zsection(2, 0.0, 0.02);
	ofd_zdivision(1, 5);
}

/* ---- ソルバーのキー ---- */
static void test_solver_keys(void)
{
	ofd_init();
	ofd_title("datalib test : a = b");
	base_mesh();
	ofd_material(2.34567891, 0.0123456789, 1.5, 0.25, "resin");      /* id = 2 */
	ofd_material_dispersion(5.5, -1.25e16, 2.5e14, -3.75e15, "");    /* id = 3 */
	ofd_geometry(2, 1, -0.031, -0.011, -0.021, 0.022, 0.003, 0.013);
	ofd_geometry_name("block");
	const double g8[8] = {0.001, 0.016, -0.012, 0.011, 0.004, 0.005, 0.006, 0.007};
	const int shape8[9] = {31, 32, 33, 41, 42, 43, 51, 52, 53};
	for (int n = 0; n < 9; n++) ofd_geometry_array(3, shape8[n], g8);
	ofd_feed('Z', -0.0125, 0.01, 0.006, 1.5, 2.5e-10, 75);
	ofd_feed('X', 0.0, -0.01, 0.008, -0.5, 0, 50);
	ofd_load('Y', 0.0, 0.0, 0.004, 'L', 1.25e-8);
	ofd_point('Z', -0.0125, 0.02, 0.01, "-Y");
	ofd_point('Y', 0.0, -0.02, 0.012, "ignored");
	ofd_rfeed(12.5);
	ofd_pml(7, 2.5, 1e-6);
	ofd_frequency1(1.93414489e9, 2.5e9, 4);
	ofd_frequency2(2.12345678e9, 2.2e9, 2);
	ofd_solver(300, 25, 2.5e-4);
	ofd_timestep(1.23456789e-12);
	ofd_pulsewidth(3.45678912e-10);

	CHECK(load() == 0);
	if (Xn == NULL) return;

	CHECK(!strcmp(Title, "datalib test : a = b"));
	CHECK((Nx == 16) && (Ny == 8) && (Nz == 5));
	CHECK_NEAR(Xn[0], -0.05, 1e-15);
	CHECK_NEAR(Xn[10], -0.0125, 1e-15);
	CHECK_NEAR(Xn[16], 0.0125, 1e-15);
	CHECK_NEAR(Yn[0], -0.04, 1e-15);
	CHECK_NEAR(Yn[8], 0.04, 1e-15);
	CHECK_NEAR(Zn[5], 0.02, 1e-15);

	/* 0 : 真空, 1 : PEC は読み手が作る */
	CHECK(NMaterial == 4);
	CHECK(Material[2].type == 1);
	CHECK_NEAR(Material[2].epsr, 2.34567891, 1e-11);
	CHECK_NEAR(Material[2].esgm, 0.0123456789, 1e-13);
	CHECK_NEAR(Material[2].amur, 1.5, 0);
	CHECK_NEAR(Material[2].msgm, 0.25, 0);
	CHECK(Material[3].type == 2);
	CHECK_NEAR(Material[3].einf, 5.5, 0);
	CHECK_NEAR(Material[3].ae, -1.25e16, 0);
	CHECK_NEAR(Material[3].be, 2.5e14, 0);
	CHECK_NEAR(Material[3].ce, -3.75e15, 0);

	CHECK(NGeometry == 10);
	const double g6[6] = {-0.031, -0.011, -0.021, 0.022, 0.003, 0.013};
	CHECK((Geometry[0].m == 2) && (Geometry[0].shape == 1));
	for (int i = 0; i < 6; i++) CHECK_NEAR(Geometry[0].g[i], g6[i], 1e-15);
	for (int n = 0; n < 9; n++) {
		CHECK((Geometry[n + 1].m == 3) && (Geometry[n + 1].shape == shape8[n]));
		for (int i = 0; i < 8; i++) CHECK_NEAR(Geometry[n + 1].g[i], g8[i], 1e-15);
	}
	CHECK(has_line("name = block"));
	CHECK(has_line("material = 1 2.34567891 0.0123456789 1.5 0.25 resin"));

	CHECK(NFeed == 2);
	CHECK((Feed[0].dir == 'Z') && (Feed[1].dir == 'X'));
	CHECK_NEAR(Feed[0].volt, 1.5, 0);
	CHECK_NEAR(Feed[0].delay, 2.5e-10, 1e-25);
	CHECK_NEAR(Feed[0].z0, 75, 0);
	CHECK_NEAR(Feed[1].volt, -0.5, 0);
	CHECK(has_line("feed = Z -0.0125 0.01 0.006 1.5 2.5e-10 75"));
	CHECK(has_line("load = Y 0 0 0.004 L 1.25e-08"));
	CHECK(has_line("point = Z -0.0125 0.02 0.01 -Y"));
	CHECK(has_line("point = Y 0 -0.02 0.012"));
	CHECK(NInductor == 1);
	CHECK(IPlanewave == 0);

	/* 伝搬方向 -Y : 1 番目の観測点の j - 1, j + 1 が後ろに足される */
	CHECK(NPoint == 2);
	CHECK(Point[2].j == Point[0].j - 1);
	CHECK(Point[3].j == Point[0].j + 1);

	CHECK_NEAR(rFeed, 12.5, 0);
	CHECK((iABC == 1) && (cPML.l == 7));
	CHECK_NEAR(cPML.m, 2.5, 0);
	CHECK_NEAR(cPML.r0, 1e-6, 1e-21);

	CHECK((NFreq1 == 5) && (NFreq2 == 3));
	CHECK_NEAR(Freq1[0], 1.93414489e9, 1e-3);
	CHECK_NEAR(Freq1[4], 2.5e9, 1e-3);
	CHECK_NEAR(Freq2[0], 2.12345678e9, 1e-3);
	CHECK_NEAR(Freq2[2], 2.2e9, 1e-3);

	CHECK((Solver.maxiter == 300) && (Solver.nout == 25));
	CHECK_NEAR(Solver.converg, 2.5e-4, 1e-19);
	CHECK_NEAR(Dt * 1e12, 1.23456789, 1e-10);
	CHECK_NEAR(Tw * 1e10, 3.45678912, 1e-10);
}

/* ---- 後処理のキー ---- */
static void test_post_keys(void)
{
	ofd_init();
	base_mesh();
	ofd_planewave(35.5, 47.25, 2);
	ofd_pbc(1, 0, 1);
	ofd_frequency1(3e9, 3e9, 0);
	ofd_solver(100, 10, 0);

	ofd_matchingloss(1);
	ofd_plotiter(1);
	ofd_plotfeed(1);
	ofd_plotpoint(1);
	ofd_plotsmith(1);
	ofd_plotzin(1, 0, 0, 0);
	ofd_plotyin(2, -11, 12, 3);
	ofd_plotref(2, -21, 22, 4);
	ofd_plotspara(2, -31, 32, 5);
	ofd_plotcoupling(2, -41, 42, 6);
	ofd_freqdiv(7);
	ofd_plotfar0d(61.5, 62.5, 2, -51, 52, 8);
	ofd_plotfar1d('X', 72, 0);
	ofd_plotfar1d('V', 36, 33.5);
	ofd_plotfar1d('H', 18, 44.5);
	ofd_far1dstyle(1);
	ofd_far1dcomponent(0, 1, 1);
	ofd_far1ddb(0);
	ofd_far1dnorm(1);
	ofd_far1dscale(-61, 62, 9);
	ofd_plotfar2d(18, 36);
	ofd_far2dcomponent(0, 1, 0, 1, 1, 0, 1);
	ofd_far2ddb(0);
	ofd_far2dscale(-71.5, 72.5);
	ofd_far2dobj(0.75);
	ofd_plotnear1d("Ex", 'Y', 0.011, 0.012);
	ofd_plotnear1d("H", 'Z', 0.013, 0.014);
	ofd_near1ddb(1);
	ofd_near1dscale(-81, 82, 10);
	ofd_near1dnoinc(1);
	ofd_plotnear2d("Hz", 'X', 0.015);
	ofd_plotnear2d("E", 'Y', 0.016);
	ofd_near2ddim(0, 1);
	ofd_near2dframe(20);
	ofd_near2ddb(1);
	ofd_near2dscale(-91, 92);
	ofd_near2dcontour(3);
	ofd_near2dobj(0);
	ofd_near2dnoinc(1);
	ofd_near2dzoom(0.21, 0.22, 0.23, 0.24);

	CHECK(load() == 0);

	CHECK((IPlanewave == 1) && (Planewave.pol == 2) && (NFeed == 0));
	CHECK_NEAR(Planewave.theta, 35.5, 0);
	CHECK_NEAR(Planewave.phi, 47.25, 0);
	CHECK((PBCx == 1) && (PBCy == 0) && (PBCz == 1) && (iABC == 0));

	CHECK((MatchingLoss == 1) && (Piter == 1) && (Pfeed == 1) && (Ppoint == 1));
	for (int i = 0; i < 6; i++) CHECK(IFreq[i] == 1);
	CHECK(FreqScale[1].user == 0);
	for (int i = 2; i < 6; i++) {       /* yin, ref, spara, coupling */
		CHECK((FreqScale[i].user == 1) && (FreqScale[i].div == i + 1));
		CHECK_NEAR(FreqScale[i].min, -(10 * (i - 1) + 1), 0);
		CHECK_NEAR(FreqScale[i].max, 10 * (i - 1) + 2, 0);
	}
	CHECK(Freqdiv == 7);

	CHECK((IFar0d == 1) && (Far0dScale.user == 1) && (Far0dScale.div == 8));
	CHECK((Far0d[0] == 61.5) && (Far0d[1] == 62.5));
	CHECK((Far0dScale.min == -51) && (Far0dScale.max == 52));

	CHECK(NFar1d == 3);
	if (NFar1d == 3) {
		CHECK((Far1d[0].dir == 'X') && (Far1d[0].div == 72));
		CHECK((Far1d[1].dir == 'V') && (Far1d[1].div == 36) && (Far1d[1].angle == 33.5));
		CHECK((Far1d[2].dir == 'H') && (Far1d[2].div == 18) && (Far1d[2].angle == 44.5));
	}
	CHECK((Far1dStyle == 1) && (Far1dNorm == 1));
	CHECK((Far1dComp[0] == 0) && (Far1dComp[1] == 1) && (Far1dComp[2] == 1));
	CHECK((Far1dScale.db == 0) && (Far1dScale.user == 1) && (Far1dScale.div == 9));
	CHECK((Far1dScale.min == -61) && (Far1dScale.max == 62));

	CHECK((NFar2d == 1) && (Far2d.divtheta == 18) && (Far2d.divphi == 36));
	const int comp2[7] = {0, 1, 0, 1, 1, 0, 1};
	for (int i = 0; i < 7; i++) CHECK(Far2dComp[i] == comp2[i]);
	CHECK((Far2dScale.db == 0) && (Far2dScale.user == 1));
	CHECK((Far2dScale.min == -71.5) && (Far2dScale.max == 72.5));
	CHECK(has_line("far2dscale = -71.5 72.5"));
	CHECK(Far2dObj == 0.75);

	CHECK(NNear1d == 2);
	if (NNear1d == 2) {
		CHECK(!strcmp(Near1d[0].cmp, "Ex") && (Near1d[0].dir == 'Y'));
		CHECK((Near1d[0].pos1 == 0.011) && (Near1d[0].pos2 == 0.012));
		CHECK(!strcmp(Near1d[1].cmp, "H") && (Near1d[1].dir == 'Z'));
		CHECK((Near1d[1].pos1 == 0.013) && (Near1d[1].pos2 == 0.014));
	}
	CHECK((Near1dScale.db == 1) && (Near1dScale.user == 1) && (Near1dScale.div == 10));
	CHECK((Near1dScale.min == -81) && (Near1dScale.max == 82) && (Near1dNoinc == 1));

	CHECK(NNear2d == 2);
	if (NNear2d == 2) {
		CHECK(!strcmp(Near2d[0].cmp, "Hz") && (Near2d[0].dir == 'X') && (Near2d[0].pos0 == 0.015));
		CHECK(!strcmp(Near2d[1].cmp, "E") && (Near2d[1].dir == 'Y') && (Near2d[1].pos0 == 0.016));
	}
	CHECK((Near2dDim[0] == 0) && (Near2dDim[1] == 1) && (Near2dFrame == 20));
	CHECK((Near2dScale.db == 1) && (Near2dScale.user == 1));
	CHECK((Near2dScale.min == -91) && (Near2dScale.max == 92));
	CHECK((Near2dContour == 3) && (Near2dObj == 0) && (Near2dNoinc == 1) && (Near2dIzoom == 1));
	CHECK((Near2dHzoom[0] == 0.21) && (Near2dHzoom[1] == 0.22));
	CHECK((Near2dVzoom[0] == 0.23) && (Near2dVzoom[1] == 0.24));
}

/* ---- ofd_init() のやり直しと既定値。直前の test_post_keys() の設定が残らないこと ---- */
static void test_reinit(void)
{
	ofd_init();
	base_mesh();
	ofd_feed('Z', 0, 0, 0.01, 1, 0, 50);
	ofd_solver(100, 10, 1e-3);
	/* 図は出すが、書式は何も指定しない (既定値の行も .ofd に出る) */
	ofd_plotfar1d('Z', 36, 0);
	ofd_plotfar2d(18, 36);
	ofd_plotnear1d("E", 'X', 0, 0);
	ofd_plotnear2d("E", 'X', 0);
	CHECK(load() == 0);

	CHECK((NMaterial == 2) && (NGeometry == 0) && (NFeed == 1) && (NPoint == 0));
	CHECK((IPlanewave == 0) && (iABC == 0) && (PBCx == 0) && (PBCz == 0));
	CHECK((MatchingLoss == 0) && (Piter == 0) && (Pfeed == 0) && (Ppoint == 0) && (IFar0d == 0));
	for (int i = 0; i < 6; i++) CHECK(IFreq[i] == 0);
	CHECK((NFar1d == 1) && (NFar2d == 1) && (NNear1d == 1) && (NNear2d == 1));

	/* post_data() の既定値 (test_postdata.c が別に固定している) と同じ */
	CHECK((Freqdiv == 10) && (Far1dStyle == 0) && (Far1dNorm == 0) && (Far1dComp[0] == 1) && (Far1dComp[1] == 0));
	CHECK((Far1dScale.db == 1) && (Far1dScale.user == 0));
	CHECK((Far2dScale.db == 1) && (Far2dScale.user == 0) && (Far2dComp[0] == 1) && (Far2dComp[6] == 0) && (Far2dObj == 0.5));
	CHECK((Near1dScale.db == 0) && (Near1dScale.user == 0) && (Near1dNoinc == 0));
	CHECK((Near2dDim[0] == 1) && (Near2dDim[1] == 1) && (Near2dFrame == 0));
	CHECK((Near2dScale.db == 0) && (Near2dScale.user == 0) && (Near2dContour == 0));
	CHECK((Near2dObj == 1) && (Near2dNoinc == 0) && (Near2dIzoom == 0));

	/* 分割数 0 は 1 とみなす */
	ofd_xdivision(2, 0, 6);
	ofd_ydivision(1, 0);
	ofd_zdivision(1, 0);
	CHECK(load() == 0);
	CHECK((Nx == 7) && (Ny == 1) && (Nz == 1));
}

/* ---- 1 個ずつ足す API と、上限の変更 ---- */
static void test_sizes(void)
{
	ofd_init();
	/* 小さい上限で 1 つ入れてから広げる : 入れた内容が残り、広げた分まで使える */
	ofd_section_size(1);
	ofd_material_size(1);
	ofd_geometry_size(1);
	ofd_feed_size(1);
	ofd_load_size(1);
	ofd_point_size(1);
	ofd_far1d_size(1);
	ofd_near1d_size(1);
	ofd_near2d_size(1);
	for (int n = 0; n < 3; n++) {
		if (n == 1) {
			ofd_section_size(3);
			ofd_material_size(3);
			ofd_geometry_size(3);
			ofd_feed_size(3);
			ofd_load_size(3);
			ofd_point_size(3);
			ofd_far1d_size(3);
			ofd_near1d_size(3);
			ofd_near2d_size(3);
		}
		ofd_xsection1(0.01 * n);
		ofd_ysection1(0.02 * n);
		ofd_zsection1(0.03 * n);
		ofd_xdivision1(n + 2);
		ofd_ydivision1(n + 3);
		ofd_zdivision1((n == 1) ? 0 : n + 4);     /* 0 は 1 とみなす */
		ofd_material(2 + n, 0, 1, 0, (n == 0) ? "first" : "");
		ofd_geometry(2 + n, 2, 0, 0.01, 0, 0.02, 0, 0.01 * (n + 1));
		ofd_feed('Z', 0.01 * n, 0.02, 0.03, n + 1, 0, 50);
		ofd_load('X', 0.01, 0.02 * n, 0.03, 'C', 1e-12 * (n + 1));
		ofd_point('Y', 0.01, 0.02, 0.03 * n, "+X");
		ofd_plotfar1d('Y', 10 + n, 0);
		ofd_plotnear1d("Hy", 'X', 0.01 * n, 0);
		ofd_plotnear2d("Ez", 'Z', 0.01 * n);
	}
	ofd_xsection1(0.03);
	ofd_ysection1(0.06);
	ofd_zsection1(0.09);
	ofd_solver(100, 10, 1e-3);

	CHECK(load() == 0);
	CHECK((Nx == 2 + 3 + 4) && (Ny == 3 + 4 + 5) && (Nz == 4 + 1 + 6));
	CHECK((NMaterial >= 5) && (NFeed == 3) && (NPoint == 3));
	CHECK((NFar1d == 3) && (NNear1d == 3) && (NNear2d == 3));
	if ((Nx != 9) || (NMaterial < 5) || (NFar1d != 3) || (NNear1d != 3) || (NNear2d != 3)) return;
	CHECK_NEAR(Zn[4], 0.03, 1e-15);
	CHECK_NEAR(Zn[5], 0.06, 1e-15);
	CHECK_NEAR(Zn[11], 0.09, 1e-15);
	CHECK(has_line("material = 1 2 0 1 0 first"));
	CHECK(has_line("load = X 0.01 0.04 0.03 C 3e-12"));
	CHECK(has_line("point = Y 0.01 0.02 0 +X"));
	for (int n = 0; n < 3; n++) {
		CHECK(Material[2 + n].epsr == 2 + n);
		CHECK((Geometry[n].m == 2 + n) && (Geometry[n].shape == 2));
		CHECK_NEAR(Geometry[n].g[5], 0.01 * (n + 1), 1e-15);
		CHECK(Feed[n].volt == n + 1);
		CHECK(Far1d[n].div == 10 + n);
		CHECK_NEAR(Near1d[n].pos1, 0.01 * n, 1e-15);
		CHECK_NEAR(Near2d[n].pos0, 0.01 * n, 1e-15);
	}
}

/* ---- 区間の既定の上限 (1000) まで使った長い行が、途中で切れずに読まれること ----
   以前の読み手は行バッファが BUFSIZ (MSVC では 512 バイト) で、トークンは 1000 個まで
   (ちょうど上限を超えると配列の外に書いていた) */
static void test_long_mesh(void)
{
	ofd_init();
	for (int i = 0; i < 1000; i++) {
		ofd_xsection1(0.001234567 * i);
		ofd_xdivision1(1 + i % 2);
	}
	ofd_xsection1(1.234567);
	ofd_ysection(2, 0.0, 0.01);
	ofd_ydivision(1, 2);
	ofd_zsection(2, 0.0, 0.01);
	ofd_zdivision(1, 2);
	ofd_feed('Z', 0.5, 0.005, 0.005, 1, 0, 50);
	ofd_solver(100, 10, 1e-3);
	CHECK(load() == 0);
	CHECK(Nx == 1500);
	if (Nx != 1500) return;
	CHECK_NEAR(Xn[1], 0.001234567, 1e-12);
	CHECK_NEAR(Xn[1498], 0.001234567 * 999, 1e-12);
	CHECK_NEAR(Xn[1500], 1.234567, 1e-12);

	/* 読み手のトークン数の上限 (4000) を超えた行は、切り詰めて読まずに誤りにする */
	ofd_section_size(2100);
	for (int i = 0; i < 1050; i++) {
		ofd_xsection1(1.25 + 0.01 * i);
		ofd_xdivision1(1);
	}
	CHECK(load() == 1);
}

/* NINT (ofd_datalib.h) : 長さ / セル幅 を最も近い整数に。符号は無視する */
static void test_nint(void)
{
	CHECK(NINT(0.05, 0.005) == 10);
	CHECK(NINT(-0.05, 0.005) == 10);
	CHECK(NINT(0.0524, 0.005) == 10);
	CHECK(NINT(0.0526, 0.005) == 11);
}

void test_datalib(void)
{
	char title0[256];
	memcpy(title0, Title, sizeof(title0));

	test_solver_keys();
	test_post_keys();
	test_reinit();
	test_sizes();
	test_long_mesh();
	test_nint();

	ofd_init();      /* 名前などを解放する */
	remove(TMPDL);
	free_input();
	free_post();
	memcpy(Title, title0, sizeof(title0));
}
