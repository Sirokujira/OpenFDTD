/*
test_postplot.c

ofd_post の作図のうち、図に描いた線・面の値そのもののテスト
(post/plot2dFeed.c, post/plot2dPoint.c, post/plot2dFreq0.c, post/outputNear2d.c)。

feed.log / near2d.log などの数値は python/tests/compare_c.py が Python 版と比べて
いるが、図 (ev.ev2) の中身は「両経路で同じ」「落ちない」ことしか見ていなかった。
近傍界の動画 (near2dframe) はサンプルにも無く、一度も実行されていなかった。
期待値は入力形式の約束から作る:

  図の枠       x : 0.12 W .. 0.90 W、y : 0.10 H .. 0.90 H
  波形         縦軸は log10|v| で、上端 = 最大値を 10 のべきに切り上げた値、
               下端 = その 8 桁下 (それより小さい値は下端に切り詰める)
  スペクトル   縦軸は 0..1 で、全周波数の最大値で正規化する
  周波数特性   "2 min max div" の指定スケールでは min が下端、max が上端、
               横の内側の線が div - 1 本
  動画         1 番目の面・1 番目の周波数だけを near2dframe ページに分けて描く。
               k 枚目は成分の瞬時値 |f| cos(arg f + 2πk/N) (成分名 "E" は 3 成分の
               瞬時値の大きさ)。自動スケールの上端は全ページを通した最大値で、
               下端は 0 (線形) か上端 - 40 dB。位相の図は描かない
*/

#include "ofd.h"
#include "complex.h"
#include "ofd_prototype.h"
#include "ev.h"
#include "ofd_test.h"

#include <stdlib.h>
#include <string.h>

#define TMPEV2 "ofd_test_postplot.ev2"
#define MAXREC 4000

extern unsigned char ev2d_rgb[3];

typedef struct { int idx, page, rgb[3]; double v[8]; } rec_t;
static rec_t *rec;
static int nrec, npage;

/* 描いた図を ev2 に書いて読み直す (文字列の行は飛ばす) */
static void flush_ev2(void)
{
	nrec = npage = 0;
	ev2d_file(1, TMPEV2);
	ev2d_output();
	FILE *fp = fopen(TMPEV2, "r");
	if (fp == NULL) return;
	char line[1024];
	int idx, rgb[3] = {0, 0, 0};
	while (fgets(line, sizeof(line), fp)) {
		char *p;
		idx = (int)strtol(line, &p, 10);
		if      (idx == -1) npage++;
		else if (idx == -2) for (int k = 0; k < 3; k++) rgb[k] = (int)strtol(p, &p, 10);
		else if (idx == -3) {if (fgets(line, sizeof(line), fp) == NULL) break;}
		else if (nrec < MAXREC) {
			rec_t *r = &rec[nrec++];
			r->idx = idx;
			r->page = npage - 1;
			memcpy(r->rgb, rgb, sizeof(rgb));
			for (int k = 0; k < 8; k++) r->v[k] = (k < 2 * idx) ? strtod(p, &p) : 0;
		}
	}
	fclose(fp);
	remove(TMPEV2);
}

static int near(double a, double b) { return fabs(a - b) < 2e-5; }

/* page の中に、この色の折れ線 (y[0..n-1] を x の等間隔で枠に写したもの) があるか。
   y は枠の高さに対する割合 (0..1) */
static int has_curve(int page, int r, int g, int b, int n, const double y[])
{
	const double x1 = 0.12 * Width2d, x2 = 0.90 * Width2d, y1 = 0.10 * Height2d, y2 = 0.90 * Height2d;
	for (int m = 0; m + n - 1 <= nrec; m++) {
		int ok = 1;
		for (int i = 0; (i < n - 1) && ok; i++) {
			const rec_t *p = &rec[m + i];
			ok = (p->idx == 2) && (p->page == page) &&
			     (p->rgb[0] == r) && (p->rgb[1] == g) && (p->rgb[2] == b) &&
			     near(p->v[0], x1 + (x2 - x1) * i / (n - 1)) &&
			     near(p->v[2], x1 + (x2 - x1) * (i + 1) / (n - 1)) &&
			     near(p->v[1], y1 + (y2 - y1) * y[i]) &&
			     near(p->v[3], y1 + (y2 - y1) * y[i + 1]);
		}
		if (ok) return 1;
	}
	return 0;
}

/* page の灰色の内側の線のうち、水平なものの数 */
static int hgrid(int page)
{
	int n = 0;
	for (int m = 0; m < nrec; m++) {
		n += (rec[m].page == page) && (rec[m].idx == 2) && (rec[m].rgb[0] == 192) &&
		     (rec[m].v[1] == rec[m].v[3]);
	}
	return n;
}

static void newfig(void)
{
	Width2d = 1.5;
	Height2d = 1.0;
	Fontsize2d = 0.03;
	ev2d_init(Width2d, Height2d);
}

/* ---------------------------------------------------------------- */
/* 給電点・観測点の波形とスペクトル                                 */
/* ---------------------------------------------------------------- */

#define NT 5

/* 波形 1 本の期待値 : 上端が 10^top */
static void wave(const double v[], double top, double y[])
{
	for (int i = 0; i < NT; i++) {
		const double a = (v[i] != 0) ? log10(fabs(v[i])) : -100;
		y[i] = (a - (top - 8)) / 8;
		if (y[i] < 0) y[i] = 0;
	}
}

static void test_waveform(void)
{
	/* 給電点 2 つ、配列は maxiter + 1 = 8 個ずつ (有効なのは先頭の Ntime 個) */
	const double v[2][NT] = {{0, 0.5, -2, 1e-3, 1e-12}, {0, 0.05, -0.02, 3e-4, 0}};
	const double c[2][NT] = {{0, 3e-3, -4e-3, 0, 2e-6}, {7e-5, 0, 1e-5, -2e-5, 0}};
	const double vtop[2] = {1, -1}, ctop[2] = {-2, -4};   /* 2 → 10、0.05 → 0.1、4e-3 → 0.01、7e-5 → 1e-4 */
	const int stride = 8;

	Solver.maxiter = stride - 1;
	Ntime = NT;
	Dt = 1e-10;
	NFeed = NPoint = 2;
	VFeed  = (double *)malloc(2 * stride * sizeof(double));
	IFeed  = (double *)malloc(2 * stride * sizeof(double));
	VPoint = (double *)malloc(2 * stride * sizeof(double));
	for (int n = 0; n < 2 * stride; n++) VFeed[n] = IFeed[n] = VPoint[n] = 1e6;   /* 有効でない所は読まない */
	for (int m = 0; m < 2; m++) {
		for (int i = 0; i < NT; i++) {
			VFeed[m * stride + i] = v[m][i];
			IFeed[m * stride + i] = c[m][i];
			VPoint[m * stride + i] = v[1 - m][i];
		}
	}
	NFreq1 = 3;
	Freq1 = (double *)malloc(NFreq1 * sizeof(double));
	for (int i = 0; i < NFreq1; i++) Freq1[i] = (1 + i) * 1e9;

	newfig();
	plot2dFeed();
	plot2dPoint();
	flush_ev2();
	/* 波形 2 + スペクトル 2 を、給電点・観測点のそれぞれで */
	CHECK(npage == 8);
	for (int m = 0; m < 2; m++) {
		double y[NT];
		wave(v[m], vtop[m], y);
		CHECK(has_curve(m, 255, 0, 0, NT, y));
		wave(c[m], ctop[m], y);
		CHECK(has_curve(m, 0, 0, 255, NT, y));
		wave(v[1 - m], vtop[1 - m], y);
		CHECK(has_curve(4 + m, 0, 0, 0, NT, y));

		/* スペクトル |Σ v e^{-jωt}| / 最大 */
		for (int k = 0; k < 3; k++) {
			const double *f = (k == 0) ? v[m] : (k == 1) ? c[m] : v[1 - m];
			double s[3], smax = 0;
			for (int q = 0; q < 3; q++) {
				double re = 0, im = 0;
				for (int i = 0; i < NT; i++) {
					const double wt = 2 * PI * Freq1[q] * i * Dt;
					re += f[i] * cos(wt);
					im += f[i] * sin(wt);
				}
				s[q] = sqrt(re * re + im * im);
				if (s[q] > smax) smax = s[q];
			}
			for (int q = 0; q < 3; q++) s[q] /= smax;
			CHECK(fabs(s[0] - s[2]) > 0.01);        /* 周波数で違う値になっている */
			CHECK(has_curve((k < 2) ? 2 + m : 6 + m, (k == 0) ? 255 : 0, 0, (k == 1) ? 255 : 0, 3, s));
		}
	}

	/* 1 ステップしか無い、給電点・観測点が無いときは描かない */
	newfig();
	Ntime = 1;
	plot2dFeed();
	plot2dPoint();
	Ntime = NT;
	NFeed = NPoint = 0;
	plot2dFeed();
	plot2dPoint();
	flush_ev2();
	CHECK(npage == 0);

	free(VFeed); free(IFeed); free(VPoint); free(Freq1);
	VFeed = IFeed = VPoint = Freq1 = NULL;
	NFreq1 = 0;
	remove(FN_feed);
	remove(FN_point);
}

/* ---------------------------------------------------------------- */
/* 周波数特性の指定スケール                                         */
/* ---------------------------------------------------------------- */

static void test_userscale(void)
{
	const double freq[3] = {1e9, 2e9, 3e9}, z0[1] = {50};
	const d_complex_t zin[3] = {d_complex(50, 10), d_complex(80, -20), d_complex(20, 40)};
	const d_complex_t s[3] = {d_complex(0.5, 0), d_complex(0, 0.1), d_complex(-0.2, 0.1)};
	double c0[3] = {0.5, 0.1, 0.02}, *c1[1], **c2[1];
	c1[0] = c0;
	c2[0] = c1;
	scale_t scale;
	scale.db = 0;
	scale.user = 1;
	double y[3];

	newfig();
	scale.min = -50; scale.max = 100; scale.div = 6;
	plot2dZin(1, 3, zin, scale, 4, freq, "t", Width2d, Height2d, Fontsize2d);
	scale.min = -0.03; scale.max = 0.03; scale.div = 3;
	plot2dYin(1, 3, zin, scale, 4, freq, "t", Width2d, Height2d, Fontsize2d);
	scale.min = -40; scale.max = 0; scale.div = 8;
	plot2dRef(1, 3, zin, z0, scale, 4, freq, "t", Width2d, Height2d, Fontsize2d);
	plot2dSpara(1, 3, s, scale, 4, freq, "t", Width2d, Height2d, Fontsize2d);
	scale.min = -50; scale.max = 10; scale.div = 5;
	plot2dCoupling(1, 1, 3, c2, scale, 4, freq, "t", Width2d, Height2d, Fontsize2d);
	flush_ev2();
	CHECK(npage == 5);

	for (int i = 0; i < 3; i++) y[i] = (zin[i].r + 50) / 150;
	CHECK(has_curve(0, 255, 0, 0, 3, y));
	for (int i = 0; i < 3; i++) y[i] = (zin[i].i + 50) / 150;
	CHECK(has_curve(0, 0, 0, 255, 3, y));
	/* Y = 1/Z = conj(Z) / |Z|^2 */
	for (int i = 0; i < 3; i++) y[i] = (zin[i].r / d_norm(zin[i]) + 0.03) / 0.06;
	CHECK(has_curve(1, 255, 0, 0, 3, y));
	for (int i = 0; i < 3; i++) y[i] = (-zin[i].i / d_norm(zin[i]) + 0.03) / 0.06;
	CHECK(has_curve(1, 0, 0, 255, 3, y));
	for (int i = 0; i < 3; i++) {
		const double a = zin[i].r, b = zin[i].i;
		y[i] = (10 * log10(((a - 50) * (a - 50) + b * b) / ((a + 50) * (a + 50) + b * b)) + 40) / 40;
	}
	CHECK(has_curve(2, 0, 0, 0, 3, y));
	for (int i = 0; i < 3; i++) y[i] = (10 * log10(d_norm(s[i])) + 40) / 40;
	CHECK(has_curve(3, 255, 0, 0, 3, y));
	for (int i = 0; i < 3; i++) y[i] = (20 * log10(c0[i]) + 50) / 60;
	CHECK(has_curve(4, 255, 0, 0, 3, y));

	CHECK(hgrid(0) == 6 - 1);
	CHECK(hgrid(1) == 3 - 1);
	CHECK(hgrid(3) == 8 - 1);
	CHECK(hgrid(4) == 5 - 1);
}

/* ---------------------------------------------------------------- */
/* 近傍界の動画                                                     */
/* ---------------------------------------------------------------- */

#define N1 3
#define N2 2
#define NN ((N1 + 1) * (N2 + 1))

/* 節点 (i, j) の値。面・周波数の番号 q で変える */
static d_complex_t fld(int q, int m, int i, int j)
{
	const double a = (1 + m) * (1 + 0.7 * i + 0.4 * j) + 5 * q;
	const double p = 0.3 + 0.9 * i - 0.5 * j + m;
	return d_complex(a * cos(p), a * sin(p));
}

/* 期待値 : k 枚目の節点の値 (comp = 0/1/2 : X/Y/Z、3 : 大きさ) */
static double inst(int comp, int i, int j, int k, int frame)
{
	double v[3];
	for (int m = 0; m < 3; m++) {
		const d_complex_t f = fld(0, m, i, j);
		/* Re(f e^{jωt}) */
		const double wt = 2 * PI * k / frame;
		v[m] = f.r * cos(wt) - f.i * sin(wt);
	}
	return (comp < 3) ? v[comp] : sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static void check_frame(const char cmp[], int comp, int db, int user, int zoom, double ctr)
{
	const int frame = 5;
	const int i0 = zoom ? 1 : 0, ni = N1 - i0;

	Near2dFrame = frame;
	Near2dScale.db = db;
	Near2dScale.user = user;
	Near2dScale.min = 1;
	Near2dScale.max = 6;
	Near2dContour = 1;           /* 1 セル 1 色 */
	Near2dIzoom = zoom;
	Near2dHzoom[0] = Xn[1]; Near2dHzoom[1] = Xn[N1];
	Near2dVzoom[0] = Yn[0]; Near2dVzoom[1] = Yn[N2];
	strcpy(Near2d[0].cmp, cmp);
	strcpy(Near2d[1].cmp, cmp);

	newfig();
	outputNear2d();
	flush_ev2();
	CHECK(npage == frame);       /* 2 番目の面・周波数と、位相の図は無い */

	double vmax = 0;
	for (int k = 0; k < frame; k++) {
		for (int i = i0; i <= N1; i++) for (int j = 0; j <= N2; j++) vmax = MAX(vmax, inst(comp, i, j, k, frame) / ctr);
	}
	const double hi = user ? 6 : db ? 20 * log10(vmax) : vmax;
	const double lo = user ? 1 : db ? hi - 40 : 0;

	/* 図の倍率 : 幅の 0.7 倍・高さの 0.8 倍に収まる大きい方 */
	const double fx = 0.7 * Width2d / (Xn[N1] - Xn[i0]), fy = 0.8 * Height2d / (Yn[N2] - Yn[0]);
	const double fc = MIN(fx, fy);
	int m = 0, ok = 1, ncolor = 0;
	for (int k = 0; k < frame; k++) {
		while ((m < nrec) && (rec[m].page < k)) m++;
		for (int i = i0; i < N1; i++) {
			for (int j = 0; j < N2; j++, m++) {
				double av = 0;
				for (int a = 0; a < 2; a++) {
					for (int b = 0; b < 2; b++) {
						const double v = inst(comp, i + a, j + b, k, frame) / ctr;
						av += (db ? 20 * log10(MAX(v, 1e-10)) : v) / 4;
					}
				}
				if (m >= nrec) {ok = 0; continue;}
				ev2d_setColorV((av - lo) / (hi - lo), 1);
				const rec_t *r = &rec[m];
				ok &= (r->idx == 4) && (r->page == k) &&
				      (r->rgb[0] == ev2d_rgb[0]) && (r->rgb[1] == ev2d_rgb[1]) && (r->rgb[2] == ev2d_rgb[2]) &&
				      near(r->v[0], Width2d / 2 + fc * (Xn[i] - (Xn[i0] + Xn[N1]) / 2)) &&
				      near(r->v[1], Height2d / 2 + fc * (Yn[j] - (Yn[0] + Yn[N2]) / 2));
				ncolor += (r->rgb[0] != rec[0].rgb[0]) || (r->rgb[1] != rec[0].rgb[1]) || (r->rgb[2] != rec[0].rgb[2]);
			}
		}
	}
	CHECK(ok);
	CHECK(ncolor > ni * N2);     /* 全部同じ色の図で通っていないこと */
}

static void test_animation(void)
{
	Nx = N1; Ny = N2; Nz = 1;
	Xn = (double *)malloc((Nx + 1) * sizeof(double));
	Yn = (double *)malloc((Ny + 1) * sizeof(double));
	Zn = (double *)malloc((Nz + 1) * sizeof(double));
	Xn[0] = -0.1; Xn[1] = 0.05; Xn[2] = 0.1; Xn[3] = 0.3;
	Yn[0] = 0; Yn[1] = 0.1; Yn[2] = 0.15;
	Zn[0] = 0; Zn[1] = 0.1;
	NFreq2 = 2;
	Freq2 = (double *)malloc(NFreq2 * sizeof(double));
	Freq2[0] = 1e9; Freq2[1] = 2e9;
	NNear2d = 2;
	Near2d = (near2d_t *)calloc(NNear2d, sizeof(near2d_t));
	Near2d[0].dir = Near2d[1].dir = 'Z';
	Near2d[1].id0 = 1;
	IPlanewave = 0;
	Near2dObj = 0;
	Near2dDim[0] = 1;
	Near2dDim[1] = 0;
	d_complex_t **p[6] = {&Near2dEx, &Near2dEy, &Near2dEz, &Near2dHx, &Near2dHy, &Near2dHz};
	for (int c = 0; c < 6; c++) {
		*p[c] = (d_complex_t *)malloc(4 * NN * sizeof(d_complex_t));
		int adr = 0;
		for (int q = 0; q < 4; q++) {
			for (int i = 0; i <= N1; i++) {
				for (int j = 0; j <= N2; j++) (*p[c])[adr++] = fld(q, c % 3, i, j);
			}
		}
	}

	check_frame("Ex", 0, 0, 0, 0, 1);
	check_frame("Ey", 1, 0, 1, 0, 1);
	check_frame("Ez", 2, 1, 0, 0, 1);
	check_frame("E",  3, 0, 0, 1, 1);
	check_frame("Hy", 1, 1, 0, 0, ETA0);   /* H は η0 倍で持っている */

	for (int c = 0; c < 6; c++) {
		free(*p[c]);
		*p[c] = NULL;
	}
	free(Near2d); free(Freq2); free(Xn); free(Yn); free(Zn);
	Near2d = NULL;
	Freq2 = Xn = Yn = Zn = NULL;
	NNear2d = NFreq2 = Near2dFrame = Near2dIzoom = Near2dContour = 0;
	Nx = Ny = Nz = 0;
	remove(FN_near2d);
}

void test_postplot(void)
{
	rec = (rec_t *)malloc(MAXREC * sizeof(rec_t));
	strcpy(Title, "post plot");
	test_waveform();
	test_userscale();
	test_animation();
	free(rec);
	rec = NULL;
}
