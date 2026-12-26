#include "ofd.h"
#include "complex.h"
#include "ofd_prototype.h"
#include "ev.h"
#include "finc.h"

#include "hdf5.h"
#include "ofd_hdf5.h"

void solve(int io, double *tdft, FILE *fp) {
    // HDF5 出力は sol/outputHdf5.c に集約している
    // (従来は sol/mpi/cuda/cuda_mpi の 4 つの solve に同じコードが重複していた)

    double fmax[] = {0, 0};
    char str[BUFSIZ];
    int converged = 0;

    // initial field
    initfield();

    // TPA (二光子吸収) : material id -> β テーブル作成 (sol/updateTpa.c)
    if (NTpa) {
        setupTpa();
    }

    // TPA 検証用の透過率測定 : CW 波源 (waveamp) + 平面波 + point がある場合、
    // 最終 1 周期の point #1 位置の全電界振幅 |E_tot| から T = (|E_t|/E0)^2 を求める
    // (point #1 の方向成分が入射偏波と一致していること。data/sample/tpa_slab.ofd 参照)
    const int tpaMon = (NTpa && IPlanewave && (WaveAmp > 0) && (NPoint > 0));
    double tpaEmax = 0;
    int tpaStart = INT_MAX;
    if (tpaMon) {
        const int nper = (int)(2 * PI / (WaveOmega * Dt)) + 1;  // 1 周期のステップ数
        tpaStart = Solver.maxiter - nper;
    }

    // 発熱密度 (ログの Thermal: dissipated と HDF5 の /loss/P_loss に使う)
    //
    // 温度分布そのものは計算しない。以前は 3 次元熱拡散 (updateTemperature) を
    // 毎ステップ回していたが、結果はどこにも出力されず捨てられていた上に、
    // 数値的にも物理的にも意味を持っていなかったので計算ごと外した:
    //
    //  - 時間刻みが FDTD の Dt (光学解析では ~1e-16 s) のままだった。
    //    T += Dt * P_loss は 1 ステップあたり ~7e-18 しか足されず、初期温度 20 の
    //    倍精度分解能 (20 * 2.2e-16 = 4.4e-15) に完全に吸収される。実際
    //    thermal_slab.ofd でも最後まで全セルが初期値のまま (T = [20, 20]) だった。
    //  - 温度を周波数ごとに持っていた。温度は全周波数の発熱の合計で決まる
    //    単一のスカラー場なので、NFreq2 面に分けた時点で物理が合わない。
    //  - ラプラシアンが一様格子 (平均 Dx/Dy/Dz) 前提だった。OpenFDTD の
    //    メッシュは不等間隔を許すので、そのままでは使えない。
    //
    // 意味のある温度分布を出すには、熱拡散用の別の時間刻み (fs ではなく
    // us〜s のオーダー)、入射電力からの絶対値換算 (P_loss は相対値)、材料ごとの
    // 熱拡散係数、不等間隔格子のラプラシアンが要る。ここで出す発熱密度が
    // その入力になる。
    //
    // 発熱密度は最終の近傍界 DFT だけで決まるので、ループの後で 1 度だけ求める
    // (power_loss() : sol/setupDft.c。4 実装で共用)。

    // HDF5ファイルの作成
    hdf5_open(1);

    // time step iteration
    int itime;
    double t = 0;
    for (itime = 0; itime <= Solver.maxiter; itime++) {

        // update H
        t += 0.5 * Dt;
        updateHx(t);
        updateHy(t);
        updateHz(t);

        // ABC H
        if      (iABC == 0) {
            murH(numMurHx, fMurHx, Hx);
            murH(numMurHy, fMurHy, Hy);
            murH(numMurHz, fMurHz, Hz);
        }
        else if (iABC == 1) {
            pmlHx();
            pmlHy();
            pmlHz();
        }

        // PBC H
        if (PBCx) {
            pbcx();
        }
        if (PBCy) {
            pbcy();
        }
        if (PBCz) {
            pbcz();
        }

        // update E
        t += 0.5 * Dt;
        updateEx(t);
        updateEy(t);
        updateEz(t);

        // dispersion E
        if (numDispersionEx) {
            dispersionEx(t);
        }
        if (numDispersionEy) {
            dispersionEy(t);
        }
        if (numDispersionEz) {
            dispersionEz(t);
        }

        // ABC E
        if      (iABC == 1) {
            pmlEx();
            pmlEy();
            pmlEz();
        }

        // feed
        if (NFeed) {
            efeed(itime);
        }

        // inductor
        if (NInductor) {
            eload();
        }

        // TPA (二光子吸収) 非線形減衰 (sol/updateTpa.c)
        if (NTpa) {
            updateTpa(t);
        }

        // point
        if (NPoint) {
            vpoint(itime);
        }

        // TPA 検証用 : 最終 1 周期の全電界振幅を測定
        if (tpaMon && (itime >= tpaStart)) {
            const int pi = Point[0].i;
            const int pj = Point[0].j;
            const int pk = Point[0].k;
            real_t fi = 0, dfi = 0;
            double e = 0;
            if      (Point[0].dir == 'X') {
                finc(Xc[pi], Yn[pj], Zn[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[0], Planewave.ai, Dt, &fi, &dfi);
                e = EX(pi, pj, pk) + fi;
            }
            else if (Point[0].dir == 'Y') {
                finc(Xn[pi], Yc[pj], Zn[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[1], Planewave.ai, Dt, &fi, &dfi);
                e = EY(pi, pj, pk) + fi;
            }
            else if (Point[0].dir == 'Z') {
                finc(Xn[pi], Yn[pj], Zc[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[2], Planewave.ai, Dt, &fi, &dfi);
                e = EZ(pi, pj, pk) + fi;
            }
            tpaEmax = MAX(tpaEmax, fabs(e));
        }

        // DFT
        const double t0 = cputime();
        dftNear3d(itime);
        *tdft += cputime() - t0;

        // average and convergence
        if ((itime % Solver.nout == 0) || (itime == Solver.maxiter)) {
            // average
            double fsum[2];
            average(fsum);

            // average (post)
            Eiter[Niter] = fsum[0];
            Hiter[Niter] = fsum[1];
            Niter++;

            // monitor
            if (io) {
                sprintf(str, "%7d %.6f %.6f", itime, fsum[0], fsum[1]);
                fprintf(fp,     "%s\n", str);
                fprintf(stdout, "%s\n", str);
                fflush(fp);
                fflush(stdout);

                // HDF5 : 瞬時値スナップショット (sol/outputHdf5.c)
                hdf5_write_snapshot(itime, t, Ex, Ey, Ez, Hx, Hy, Hz);
            }

            // check convergence
            fmax[0] = MAX(fmax[0], fsum[0]);
            fmax[1] = MAX(fmax[1], fsum[1]);
            if ((fsum[0] < fmax[0] * Solver.converg) &&
                (fsum[1] < fmax[1] * Solver.converg)) {
                converged = 1;
                break;
            }
        }
    }
    // result
    if (io) {
        sprintf(str, "    --- %s ---", (converged ? "converged" : "max steps"));
        fprintf(fp,     "%s\n", str);
        fprintf(stdout, "%s\n", str);
        fflush(fp);
        fflush(stdout);
    }

    // TPA 検証用 : 透過率を出力 (CI が ofd.log のこの行を判定に使う)
    // I0 = (1/2) ε0 c E0^2 : 入射平面波 (真空中) の強度
    if (io && tpaMon) {
        const double i0 = 0.5 * EPS0 * C * WaveAmp * WaveAmp;
        const double trans = (tpaEmax / WaveAmp) * (tpaEmax / WaveAmp);
        sprintf(str, "TPA: transmission = %.6f (I0=%.6e W/m^2)", trans, i0);
        fprintf(fp,     "%s\n", str);
        fprintf(stdout, "%s\n", str);
        fflush(fp);
        fflush(stdout);
    }

    // 発熱密度 : 総和をログに、分布を HDF5 の /loss に出す
    {
        double *ploss = power_loss(0, Nx, 0, Ny, 0, Nz);
        if (io) {
            power_loss_log(fp, ploss);
        }
        hdf5_write_loss(ploss);
        free(ploss);
    }

    // time steps
    Ntime = itime + converged;

    // HDF5 : 周波数領域の最終結果・収束履歴・メタデータ (sol/outputHdf5.c)
    hdf5_write_freqdomain(
        cEx_r, cEx_i, cEy_r, cEy_i, cEz_r, cEz_i,
        cHx_r, cHx_i, cHy_r, cHy_i, cHz_r, cHz_i);
    hdf5_write_convergence(Niter, Eiter, Hiter);
    hdf5_close();

    // free
    memfree2();
}
