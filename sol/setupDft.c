/*
setupDft.c

setup DFT factor, power loss density (from near field DFT)
*/

#include "ofd.h"
#include "complex.h"
#include "ofd_prototype.h"
#include "finc.h"

void setupDft(void)
{
	if (NFreq2 <= 0) return;
	if (Solver.maxiter <= 0) return;

	// normalizing factor
	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		double omega = 2 * PI * Freq2[ifreq];
		d_complex_t csum = d_complex(0, 0);
		for (int itime = 0; itime <= Solver.maxiter; itime++) {
			double t = itime * Dt;
			double fi = 0;
			if (NFeed) {
				fi = vfeed(t, Tw, 0);
			}
			else if (IPlanewave) {
				const double x0 = (Xn[0] + Xn[Nx]) / 2;
				const double y0 = (Yn[0] + Yn[Ny]) / 2;
				const double z0 = (Zn[0] + Zn[Nz]) / 2;
				real_t fi_, dfi;
				finc(x0, y0, z0, t, Planewave.r0, Planewave.ri, 1, Planewave.ai, Dt, &fi_, &dfi);
				fi = fi_;
			}
			const double phase = omega * t;
			csum = d_add(csum, d_rmul(fi, d_exp(-phase)));
		}
		cFdft[ifreq] = csum;

		// 正規化係数が 0 だと以下の除算で inf/NaN になり、近傍界 DFT が
		// 静かに壊れる (ログは正常終了し、散乱断面積などが 0 や NaN になる)。
		// 波源のスペクトルがその周波数に乗っていないという入力の問題なので、
		// ここで止めて原因を告げる。
		if (d_abs(cFdft[ifreq]) <= 0) {
			fprintf(stderr,
				"*** DFT normalization failed at f=%.6e Hz : "
				"the source has no spectral content there.\n"
				"    (check the frequency2 range against the source waveform; "
				"a CW source can be forced with the waveamp key)\n",
				Freq2[ifreq]);
			exit(1);
		}
	}

	// DFT factor
	for (int itime = 0; itime <= Solver.maxiter; itime++) {
		for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
			const double omega = 2 * PI * Freq2[ifreq];
			const double hphase = omega * (itime + 0.5) * Dt;
			const double ephase = omega * (itime + 1.0) * Dt;
			const int id = (itime * NFreq2) + ifreq;
			cHdft[id] = d_div(d_exp(-hphase), cFdft[ifreq]);
			cEdft[id] = d_div(d_exp(-ephase), cFdft[ifreq]);
		}
	}
}


// |a + 入射界|^2。a は散乱界の DFT (float の実部と虚部)。二乗は double で取る。
//
// 平面波入射は散乱界で解くので、近傍界 DFT には入射界が入っていない。
// (x,y,z) は成分の定義位置、pol は入射界の成分 (Planewave.ei / hi)。位相の基準は
// 後処理 (post/planewave.c) と同じ解析領域の中心で、給電の場合は a がそのまま全界。
static double totalfield2(float re, float im, double kwave, const double c[3], double pol, double x, double y, double z)
{
	double r = re;
	double i = im;
	if (IPlanewave) {
		const double phase = kwave * ((x - c[0]) * Planewave.ri[0]
		                            + (y - c[1]) * Planewave.ri[1]
		                            + (z - c[2]) * Planewave.ri[2]);
		r += pol * cos(phase);
		i -= pol * sin(phase);
	}
	return (r * r) + (i * i);
}


// 発熱密度 (4 実装で共用)
//
// 節点 [i0,i1] x [j0,j1] x [k0,k1] (両端を含む) の発熱密度
//   p = (1/2) σ_e |E|^2 + (1/2) σ_m |H|^2
// を近傍界 DFT (cEx_r 等) から求め、{NFreq2, i, j, k} の順に詰めた配列を
// malloc して返す (呼び出し側で free すること)。NFreq2 = 0 なら NULL。
//
// σ_e は導電率 [S/m] (material の esgm)、σ_m は磁気導電率 [Ω/m] (同 msgm) で、
// FDTD の損失項そのものなので μ'' を別に与える必要はない (σ_m = ω μ'')。
// 分散材料 (type = 2) は eps(ω) = einf + ae / (jω) + be / (ce + jω) の虚部から
// σ_e = ω ε0 ε'' = ε0 (ae + be ω^2 / (ce^2 + ω^2)) とする。
// E と H は全界 (平面波入射では散乱界 + 入射界)。
// **FDTD の H は η0 倍した値** (|E| と同じ単位) なので、H の項は η0^2 で割る。
// 二光子吸収 (tpa) の損失は入らない。
// Yee 格子では 6 成分がそれぞれ別の位置にあり、材料 ID も成分ごとに独立の
// 配列 (iEx..iHz) を持つので、成分ごとに自分の位置の材料を引く。
// PEC (id = 1) は場が 0 なので寄与しない。
//
// 近傍界 DFT も材料 ID も host から読める必要がある。GPU 版は memcopy3_gpu()
// の後、材料 ID を解放する前に呼ぶこと。
double *power_loss(int i0, int i1, int j0, int j1, int k0, int k1)
{
	if (NFreq2 <= 0) return NULL;

	const int64_t nj = j1 - j0 + 1;
	const int64_t nk = k1 - k0 + 1;
	const int64_t nbox = (i1 - i0 + 1) * nj * nk;

	double *p = (double *)malloc((size_t)(NFreq2 * nbox) * sizeof(double));
	double *esgm = (double *)malloc((size_t)NMaterial * sizeof(double));
	double *msgm = (double *)malloc((size_t)NMaterial * sizeof(double));
	if ((p == NULL) || (esgm == NULL) || (msgm == NULL)) {
		fprintf(stderr, "*** power loss array malloc error (NFreq2=%d nodes=%zu)\n", NFreq2, (size_t)nbox);
		fflush(stderr);
		exit(1);
	}

	const double c[3] = {(Xn[0] + Xn[Nx]) / 2, (Yn[0] + Yn[Ny]) / 2, (Zn[0] + Zn[Nz]) / 2};

	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		const double omega = 2 * PI * Freq2[ifreq];
		const double kwave = omega / C;
		for (int64_t m = 0; m < NMaterial; m++) {
			esgm[m] = Material[m].esgm;
			if (Material[m].type == 2) {
				const double ce = Material[m].ce;
				esgm[m] = EPS0 * (Material[m].ae + (Material[m].be * omega * omega / ((ce * ce) + (omega * omega))));
			}
			msgm[m] = Material[m].msgm / (ETA0 * ETA0);
		}

		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (    i = i0; i <= i1; i++) {
		for (int j = j0; j <= j1; j++) {
		for (int k = k0; k <= k1; k++) {
			const int64_t m = NA(i, j, k);
			const int64_t n = (ifreq * NN) + m;
			const double x = Xn[i], y = Yn[j], z = Zn[k];
			double sum = 0;

			// 端の節点では面の外側の半セルに成分が無い (Xc[Nx] 等は存在しない)。
			// そこの DFT は 0 なので読み飛ばす
			double s;
			if ((i < Nx) && ((s = esgm[iEx[m]]) != 0))
				sum += s * totalfield2(cEx_r[n], cEx_i[n], kwave, c, Planewave.ei[0], Xc[i], y, z);
			if ((j < Ny) && ((s = esgm[iEy[m]]) != 0))
				sum += s * totalfield2(cEy_r[n], cEy_i[n], kwave, c, Planewave.ei[1], x, Yc[j], z);
			if ((k < Nz) && ((s = esgm[iEz[m]]) != 0))
				sum += s * totalfield2(cEz_r[n], cEz_i[n], kwave, c, Planewave.ei[2], x, y, Zc[k]);
			if ((j < Ny) && (k < Nz) && ((s = msgm[iHx[m]]) != 0))
				sum += s * totalfield2(cHx_r[n], cHx_i[n], kwave, c, Planewave.hi[0], x, Yc[j], Zc[k]);
			if ((k < Nz) && (i < Nx) && ((s = msgm[iHy[m]]) != 0))
				sum += s * totalfield2(cHy_r[n], cHy_i[n], kwave, c, Planewave.hi[1], Xc[i], y, Zc[k]);
			if ((i < Nx) && (j < Ny) && ((s = msgm[iHz[m]]) != 0))
				sum += s * totalfield2(cHz_r[n], cHz_i[n], kwave, c, Planewave.hi[2], Xc[i], Yc[j], z);

			p[(ifreq * nbox) + ((((i - i0) * nj) + (j - j0)) * nk) + (k - k0)] = 0.5 * sum;
		}
		}
		}
	}

	free(esgm);
	free(msgm);

	return p;
}


// 発熱密度 (全域, {NFreq2, Nx+1, Ny+1, Nz+1}) をセル体積で重み付けして積算し、
// 周波数ごとにログへ出す。DFT は入射振幅 1 あたりなので絶対的な W ではなく
// 相対量だが、損失材料が無ければ 0、同じ形状・材料定数なら material id の
// 付け方に依らず一致する (data/sample/thermal_material_check.sh が判定に使う)。
void power_loss_log(FILE *fp, const double *p)
{
	if (p == NULL) return;

	const int64_t nj = Ny + 1;
	const int64_t nk = Nz + 1;
	const int64_t nbox = (Nx + 1) * nj * nk;

	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		double psum = 0;
		for (int i = 0; i < Nx; i++) {
		for (int j = 0; j < Ny; j++) {
		for (int k = 0; k < Nz; k++) {
			const double dv = (Xn[i + 1] - Xn[i])
			                * (Yn[j + 1] - Yn[j])
			                * (Zn[k + 1] - Zn[k]);
			psum += p[(ifreq * nbox) + (((i * nj) + j) * nk) + k] * dv;
		}
		}
		}
		fprintf(fp,     "Thermal: dissipated[%d] = %.6e (f=%.6e Hz)\n", ifreq, psum, Freq2[ifreq]);
		fprintf(stdout, "Thermal: dissipated[%d] = %.6e (f=%.6e Hz)\n", ifreq, psum, Freq2[ifreq]);
	}
	fflush(fp);
	fflush(stdout);
}
