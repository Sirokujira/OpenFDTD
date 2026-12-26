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


// 発熱密度 (4 実装で共用)
//
// 節点 [i0,i1] x [j0,j1] x [k0,k1] (両端を含む) の発熱密度
//   p = (1/2) σ_e |E|^2 + (1/2) σ_m |H|^2
// を近傍界 DFT (cEx_r 等) から求め、{NFreq2, i, j, k} の順に詰めた配列を
// malloc して返す (呼び出し側で free すること)。NFreq2 = 0 なら NULL。
//
// σ_e は導電率 [S/m] (material の esgm)、σ_m は磁気導電率 [Ω/m] (同 msgm) で、
// FDTD の損失項そのものなので μ'' を別に与える必要はない (σ_m = ω μ'')。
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
	for (int64_t m = 0; m < NMaterial; m++) {
		esgm[m] = Material[m].esgm;
		msgm[m] = Material[m].msgm;
	}

	for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (    i = i0; i <= i1; i++) {
		for (int j = j0; j <= j1; j++) {
		for (int k = k0; k <= k1; k++) {
			const int64_t m = NA(i, j, k);
			const int64_t n = (ifreq * NN) + m;

			// DFT 配列は float。二乗は double で取る
			const double ex2 = ((double)cEx_r[n] * cEx_r[n]) + ((double)cEx_i[n] * cEx_i[n]);
			const double ey2 = ((double)cEy_r[n] * cEy_r[n]) + ((double)cEy_i[n] * cEy_i[n]);
			const double ez2 = ((double)cEz_r[n] * cEz_r[n]) + ((double)cEz_i[n] * cEz_i[n]);
			const double pe = (esgm[iEx[m]] * ex2)
			                + (esgm[iEy[m]] * ey2)
			                + (esgm[iEz[m]] * ez2);

			const double hx2 = ((double)cHx_r[n] * cHx_r[n]) + ((double)cHx_i[n] * cHx_i[n]);
			const double hy2 = ((double)cHy_r[n] * cHy_r[n]) + ((double)cHy_i[n] * cHy_i[n]);
			const double hz2 = ((double)cHz_r[n] * cHz_r[n]) + ((double)cHz_i[n] * cHz_i[n]);
			const double pm = (msgm[iHx[m]] * hx2)
			                + (msgm[iHy[m]] * hy2)
			                + (msgm[iHz[m]] * hz2);

			p[(ifreq * nbox) + ((((i - i0) * nj) + (j - j0)) * nk) + (k - k0)] = 0.5 * (pe + pm);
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
