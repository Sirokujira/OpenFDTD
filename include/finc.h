/*
finc.h

incidence function (gauss derivative)
波形 : 既定はガウス微分パルス。waveamp キー指定時 (WaveAmp > 0) は
CW 正弦波 (振幅 WaveAmp [V/m], 角周波数 WaveOmega) に切り替わる。
TPA 等の非線形解析では振幅の絶対値が意味を持つため CW 波源を用いる。

fi  : 時刻 t の波形
dfi : 1 ステップの増分 fi(t) - fi(t - dt)。区間の中点の微分 dt * f'(t - dt/2) で求める
      (dt の 2 次精度)。更新式 (update*_p_*) は E^n - E^(n-1) に対応する入射波の
      増分を要るので、t で微分すると誘電体・磁性体で dt の 1 次の誤差になる
      (検証 : data/sample/slab_rt_check.sh)
注意 : 本ヘッダは ofd.h (WaveAmp/WaveOmega の宣言) の後に include すること。
*/

#include <math.h>

// CW 立ち上げ周期数 (raised-cosine ランプ : 立ち上がり過渡の帯域を抑える)
#define FINC_CW_RAMP_CYCLES (5.0)

static inline void finc(
	double x, double y, double z, double t,
	const double r0[], const double ri[], double fc, double ai, double dt,
	real_t *fi, real_t *dfi)
{
	const double c = 2.99792458e8;

	t -= ((x - r0[0]) * ri[0]
	    + (y - r0[1]) * ri[1]
	    + (z - r0[2]) * ri[2]) / c;

	// CW 正弦波源 (waveamp キー指定時)
	// f(t) = E0 * s(t) * sin(ωt), s(t) : raised-cosine ランプ (0 <= t <= tr)
	if (WaveAmp > 0) {
		const double tr = FINC_CW_RAMP_CYCLES * (2 * PI / WaveOmega);
		const double tm = t - (0.5 * dt);
		*fi  = 0;
		*dfi = 0;
		if (t > 0) {
			const double s = (t < tr) ? 0.5 * (1 - cos(PI * t / tr)) : 1;
			*fi = (real_t)(WaveAmp * fc * s * sin(WaveOmega * t));
		}
		if (tm > 0) {
			const double s  = (tm < tr) ? 0.5 * (1 - cos(PI * tm / tr)) : 1;
			const double ds = (tm < tr) ? 0.5 * (PI / tr) * sin(PI * tm / tr) : 0;
			*dfi = (real_t)(dt * WaveAmp * fc * ((ds * sin(WaveOmega * tm))
			                                   + (s * WaveOmega * cos(WaveOmega * tm))));
		}
		return;
	}

	const double at = ai * t;
	const double ex = (at * at < 16) ? exp(-at * at) : 0;
	//const double ex = exp(-at * at);
	*fi = (real_t)(at * ex * fc);
	const double am = ai * (t - (0.5 * dt));
	const double em = (am * am < 16) ? exp(-am * am) : 0;
	*dfi = (real_t)(dt * ai * (1 - 2 * am * am) * em * fc);
}
