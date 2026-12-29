/*
finc_cuda.h (CUDA)

incidence function
波形 : 既定はガウス微分パルス。waveamp キー指定時 (WaveAmp > 0) は
CW 正弦波 (振幅 WaveAmp [V/m], 角周波数 WaveOmega) に切り替わる。
CPU 版 include/finc.h と同じ式を実装する (TPA 等の非線形解析では
振幅の絶対値が意味を持つため、両者がずれてはいけない)。

CW のパラメータはホスト側グローバル (WaveAmp/WaveOmega) をデバイスから
参照できないので、param_t の waveAmp/waveOmega 経由で渡す。
*/

// CW 立ち上げ周期数 (raised-cosine ランプ : 立ち上がり過渡の帯域を抑える)
// CPU 版 include/finc.h の FINC_CW_RAMP_CYCLES と同じ値にすること
#define FINC_CUDA_CW_RAMP_CYCLES ((real_t)5.0)

__host__ __device__ __forceinline__
static void finc_cuda_cw(
	real_t x, real_t y, real_t z, real_t t,
	const real_t r0[], const real_t ri[], real_t fc, real_t ai, real_t dt,
	real_t wamp, real_t womega,
	real_t *fi, real_t *dfi)
{
	const real_t c = (real_t)2.99792458e8;
	const real_t pi = (real_t)3.14159265358979323846;

	t -= ((x - r0[0]) * ri[0]
	    + (y - r0[1]) * ri[1]
	    + (z - r0[2]) * ri[2]) / c;

	// CW 正弦波源 (waveamp キー指定時)
	// f(t) = E0 * s(t) * sin(ωt), s(t) : raised-cosine ランプ (0 <= t <= tr)
	if (wamp > 0) {
		const real_t tr = FINC_CUDA_CW_RAMP_CYCLES * (2 * pi / womega);
		const real_t tm = t - ((real_t)0.5 * dt);
		*fi  = 0;
		*dfi = 0;
		if (t > 0) {
			const real_t s = (t < tr) ? (real_t)0.5 * (1 - (real_t)cos(pi * t / tr)) : 1;
			*fi = wamp * fc * s * (real_t)sin(womega * t);
		}
		if (tm > 0) {
			const real_t s  = (tm < tr) ? (real_t)0.5 * (1 - (real_t)cos(pi * tm / tr)) : 1;
			const real_t ds = (tm < tr) ? (real_t)0.5 * (pi / tr) * (real_t)sin(pi * tm / tr) : 0;
			*dfi = dt * wamp * fc * ((ds * (real_t)sin(womega * tm))
			                       + (s * womega * (real_t)cos(womega * tm)));
		}
		return;
	}

	const real_t at = ai * t;
	const real_t ex = (at * at < 16) ? (real_t)exp(-at * at) : 0;
	*fi = at * ex * fc;
	// dfi は 1 ステップの増分 fi(t) - fi(t - dt) : 区間の中点の微分 (finc.h と同じ)
	const real_t am = ai * (t - ((real_t)0.5 * dt));
	const real_t em = (am * am < 16) ? (real_t)exp(-am * am) : 0;
	*dfi = dt * ai * (1 - 2 * am * am) * em * fc;
}


// 既存の呼び出し互換 : param_t を持たない箇所向け (CW 無効 = 従来のパルス)
__host__ __device__ __forceinline__
static void finc_cuda(
	real_t x, real_t y, real_t z, real_t t,
	const real_t r0[], const real_t ri[], real_t fc, real_t ai, real_t dt,
	real_t *fi, real_t *dfi)
{
	finc_cuda_cw(x, y, z, t, r0, ri, fc, ai, dt, 0, 0, fi, dfi);
}
