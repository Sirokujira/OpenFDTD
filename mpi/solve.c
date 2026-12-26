/*
solve.c (MPI)
*/

#include "ofd.h"
#include "ofd_prototype.h"
#include "finc.h"      // TPA 検証用の透過率測定で入射波形 finc() を使う (ofd.h の後)
#include "hdf5.h"
#include "ofd_hdf5.h"
#include <mpi.h>
#define FILE_NAME "time_series_data.h5"

void solve(int io, double *tdft, FILE *fp)
{
    // HDF5 出力は sol/outputHdf5.c に集約している

    double fmax[] = {0, 0};
    char   str[BUFSIZ];
    int    converged = 0;

    // setup (MPI)
    setup_mpi();

    // initial field
    initfield();

    // TPA (二光子吸収) : material id -> β テーブル作成 (sol/updateTpa.c)
    if (NTpa) {
        setupTpa();
    }

    // TPA 検証用の透過率測定 : CW 波源 (waveamp) + 平面波 + point がある場合、
    // 最終 1 周期の point #1 位置の全電界振幅 |E_tot| から T = (|E_t|/E0)^2 を求める
    // (MPI では point を含むプロセスだけが測定し、最後に全プロセスで最大値を取る)
    const int tpaMon = (NTpa && IPlanewave && (WaveAmp > 0) && (NPoint > 0));
    double tpaEmax = 0;
    int tpaStart = INT_MAX;
    if (tpaMon) {
        const int nper = (int)(2 * PI / (WaveOmega * Dt)) + 1;  // 1 周期のステップ数
        tpaStart = Solver.maxiter - nper;
    }

    // HDF5 ファイルの作成 (rank 0 のみ / 直列アクセス)
    //
    // このファイルに書かれるのはすべて rank 0 が持つ値であり、グループ・
    // データセットの生成も書き込みも rank 0 だけが行っている (下記の
    // if (io) / if (commRank == 0) ブロック)。
    // ところが以前は H5Pset_fapl_mpio で MPI-IO ドライバを使って開いていた。
    // 並列 HDF5 では H5Gcreate / H5Dcreate / H5Dclose / H5Gclose / H5Fclose は
    // 全ランクが同じ順序で呼ぶ必要がある集団操作なので、rank 0 だけが呼ぶと
    // 他のランクと足並みが揃わずデッドロックする (2 プロセス以上で必ず発生。
    // TPA を使わない dipole.ofd でも再現した)。
    // 書き手が rank 0 だけである以上、並列ドライバを使う理由が無いので
    // 直列ドライバに戻す。出力されるファイルの内容・構造は従来と同一。
    if (commRank == 0) {
        hdf5_open(1);
    }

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
            if (Npx > 1) {
                comm_X(1);
            }
            else {
                pbcx();
            }
        }
        if (PBCy) {
            if (Npy > 1) {
                comm_Y(1);
            }
            else {
                pbcy();
            }
        }
        if (PBCz) {
            if (Npz > 1) {
                comm_Z(1);
            }
            else {
                pbcz();
            }
        }

        // share boundary H (MPI)
        if (Npx > 1) {
            comm_X(0);
        }
        if (Npy > 1) {
            comm_Y(0);
        }
        if (Npz > 1) {
            comm_Z(0);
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
        // updateTpa は |E|^2 の colocated 近似のため隣接セルの E 成分を読む
        // (CPU 版の E 更新は H しか読まないので、既存の comm_X/Y/Z(0) は H しか
        // 交換していない)。成分は Ex → Ey → Ez の順に減衰し、後の成分は減衰後の
        // 前の成分を読むので、1 プロセスと同じ値にするには成分の間で交換する:
        //   Ex : 減衰前の Ey (j-1, jMax) / Ez (k-1, kMax) を読む
        //   Ey : 減衰後の Ex (i-1, iMax) と減衰前の Ez を読む
        //   Ez : 減衰後の Ex と Ey (j-1, jMax) を読む
        // 以前は 3 成分を先にまとめて交換していて、境界の隣接値だけ減衰前になり
        // 結果が領域分割に依存していた (x 方向に一様でない場で表に出る。
        // data/sample/decomp_check.sh の tpa_half)。
        if (NTpa) {
            if (Npy > 1) comm_E_Y();
            if (Npz > 1) comm_E_Z();
            updateTpaComp(0, t);
            if (Npx > 1) comm_E_X();
            updateTpaComp(1, t);
            if (Npy > 1) comm_E_Y();
            updateTpaComp(2, t);
        }

        // point
        if (NPoint) {
            vpoint(itime);
        }

        // TPA 検証用 : 最終 1 周期の全電界振幅を測定 (point を含むプロセスのみ)
        if (tpaMon && (itime >= tpaStart)) {
            const int pi = Point[0].i;
            const int pj = Point[0].j;
            const int pk = Point[0].k;
            if (comm_inproc(pi, pj, pk)) {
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
        }

        // DFT
        const double t0 = comm_cputime();
        dftNear3d(itime);
        *tdft += comm_cputime() - t0;

        // average and convergence
        if ((itime % Solver.nout == 0) || (itime == Solver.maxiter)) {
            // average
            double fsum[2];
            average(fsum);

            // allreduce average (MPI)
            if (commSize > 1) {
                comm_average(fsum);
            }

            // average (post)
            if (commRank == 0) {
                Eiter[Niter] = fsum[0];
                Hiter[Niter] = fsum[1];
                Niter++;
            }

            // monitor
            if (io) {
                sprintf(str, "%7d %.6f %.6f", itime, fsum[0], fsum[1]);
                fprintf(fp,     "%s\n", str);
                fprintf(stdout, "%s\n", str);
                fflush(fp);
                fflush(stdout);
            }

            // HDF5 : 瞬時値スナップショット
            // comm_snapshot() は全ランクが参加する集団操作なので、
            // io (= rank 0 か) の条件の外で呼ぶこと。中に入れると送受信の
            // 相手が食い違ってデッドロックする。
            // hdf5_snapshot_enabled() は全ランクが同じ答を返すので、
            // これで括れば間引き時に無駄な転送が起きない。
            if (hdf5_snapshot_enabled(itime)) {
                comm_snapshot(itime, t);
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
    // point を含むプロセスだけが測定しているので、全プロセスで最大値を取って集約する
    // (非所有プロセスの tpaEmax は 0 なので MAX で正しい値が得られる)
    if (tpaMon) {
        double gmax = 0;
        MPI_Allreduce(&tpaEmax, &gmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        tpaEmax = gmax;
    }
    if (io && tpaMon) {
        // I0 = (1/2) ε0 c E0^2 : 入射平面波 (真空中) の強度
        const double i0 = 0.5 * EPS0 * C * WaveAmp * WaveAmp;
        const double trans = (tpaEmax / WaveAmp) * (tpaEmax / WaveAmp);
        sprintf(str, "TPA: transmission = %.6f (I0=%.6e W/m^2)", trans, i0);
        fprintf(fp,     "%s\n", str);
        fprintf(stdout, "%s\n", str);
        fflush(fp);
        fflush(stdout);
    }

    // 発熱密度 : 総和をログに、分布を HDF5 の /loss に出す。
    // 集約は全ランクが参加するので rank 条件の外で呼ぶこと。
    // 材料 ID を解放する memfree2() と、索引を全域に張り替える comm_near3d() より前。
    {
        double *ploss = comm_loss();
        if (io) {
            power_loss_log(fp, ploss);
        }
        if (commRank == 0) {
            hdf5_write_loss(ploss);
        }
        free(ploss);
    }

    // time steps
    Ntime = itime + converged;

    // グループの作成前に同期
    MPI_Barrier(MPI_COMM_WORLD);

    // HDF5 : 周波数領域の結果は comm_near3d() の集約後に書く
    // (この関数の末尾を参照)

    // free
    memfree2();

    // グループ作成後の同期
    MPI_Barrier(MPI_COMM_WORLD);

    // MPI : send to root
    if (commSize > 1) {
        // feed waveform
        if (NFeed) {
            comm_feed();
        }

        // point waveform
        if (NPoint) {
            comm_point();
        }

        // near3d (index is changed)
        if (NFreq2) {
            comm_near3d();
        }
    }

    // HDF5 : 周波数領域の最終結果・収束履歴・メタデータ
    //
    // 1 プロセスのときは上の集約ブロックごとスキップされるので、この書き出しを
    // 中に置くと 1 プロセスだけ /freqdomain が出ない。ブロックの外に置き、
    // 集約の有無で参照する配列を切り替える:
    //   commSize > 1 : comm_near3d() が全域に集めた g_c*
    //                  (索引も setupSize(1,1,1,0) で全域に張り替え済み)
    //   commSize = 1 : 集約が不要なので c* がそのまま全域
    if (commRank == 0) {
        const int gathered = (commSize > 1) && NFreq2;
        hdf5_write_freqdomain(
            gathered ? g_cEx_r : cEx_r, gathered ? g_cEx_i : cEx_i,
            gathered ? g_cEy_r : cEy_r, gathered ? g_cEy_i : cEy_i,
            gathered ? g_cEz_r : cEz_r, gathered ? g_cEz_i : cEz_i,
            gathered ? g_cHx_r : cHx_r, gathered ? g_cHx_i : cHx_i,
            gathered ? g_cHy_r : cHy_r, gathered ? g_cHy_i : cHy_i,
            gathered ? g_cHz_r : cHz_r, gathered ? g_cHz_i : cHz_i);
        hdf5_write_convergence(Niter, Eiter, Hiter);
        hdf5_close();
    }
}
