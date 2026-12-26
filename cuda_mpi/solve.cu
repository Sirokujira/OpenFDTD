/*
solve.cu (CUDA + MPI)
*/

#include "ofd.h"
#include "ofd_cuda.h"
#include "ofd_prototype.h"
#include "finc.h"      // TPA 検証用の透過率測定で入射波形 finc() を使う (ofd.h の後)

#include "hdf5.h"
#include "ofd_hdf5.h"
#include <mpi.h>
#include <limits.h>
#define FILE_NAME "time_series_data.h5"

static void setup_cuda_mpi();
static void copy_to_host();

// ── HDM (GPU かつ UM でない) 実行での HDF5 スナップショット ──────────────
// Ex..Hz は cudaMalloc した device メモリなので host から直接読めない
// (読むと 0xC0000005 で落ちる — RTX 3060 実機で確認。UM / -cpu では出ない)。
// スナップショットを書くステップだけ host の作業バッファへコピーし、
// そちらを出力側に渡す。UM / CPU 実行では場の配列をそのまま返す。
static real_t *h_snap[6] = { NULL, NULL, NULL, NULL, NULL, NULL };
static int     h_snap_failed = 0;

// 戻り値: 1 = f[0..5] に host から読める Ex,Ey,Ez,Hx,Hy,Hz を入れた /
//         0 = 作業バッファを確保できない (出力を諦める)
static int snapshot_host_fields(const real_t *f[6])
{
	real_t *dev[6];
	dev[0] = Ex; dev[1] = Ey; dev[2] = Ez;
	dev[3] = Hx; dev[4] = Hy; dev[5] = Hz;
	if (!GPU || UM) {
		for (int n = 0; n < 6; n++) f[n] = dev[n];
		return 1;
	}
	if (h_snap_failed) return 0;
	const size_t size = (size_t)NN * sizeof(real_t);
	for (int n = 0; n < 6; n++) {
		if (h_snap[n] == NULL) h_snap[n] = (real_t *)malloc(size);
		if (h_snap[n] == NULL) {
			fprintf(stderr, "*** snapshot host buffer malloc error (%zu bytes) : HDF5 /timeseries is skipped\n", size);
			fflush(stderr);
			h_snap_failed = 1;
			return 0;
		}
		cudaMemcpy(h_snap[n], dev[n], size, cudaMemcpyDeviceToHost);
		f[n] = h_snap[n];
	}
	return 1;
}

static void snapshot_host_free(void)
{
	for (int n = 0; n < 6; n++) {
		free(h_snap[n]);
		h_snap[n] = NULL;
	}
}

// ── HDM (GPU かつ UM でない) 実行で場の 1 点を host から読む ───────────────
// Ex..Hz は cudaMalloc した device メモリなので host から直接読めない
// (HDF5 スナップショットで実際に踏んだ。UM / -cpu では出ない)。TPA の透過率
// 測定は観測点 1 点だけ読むので、その 1 要素を device からコピーする。
static double field_at(const real_t *f, int64_t n)
{
	if (GPU && !UM) {
		real_t v = 0;
		cudaMemcpy(&v, f + n, sizeof(real_t), cudaMemcpyDeviceToHost);
		return v;
	}
	return f[n];
}


void solve(int io, double *tdft, FILE *fp)
{
    // HDF5ファイルの作成
    // 関数から?(fp の入替え?)
    // local

    double fmax[] = {0, 0};
    char   str[BUFSIZ];
    int    converged = 0;

    // setup boundary index (MPI)
    setup_mpi();

    // setup host memory
    setup_host();

    // setup (GPU)
    if (GPU) {
        setup_gpu();
        setup_cuda_mpi();
    }

    // initial field
    initfield();

    // TPA (二光子吸収) : material id -> β テーブル作成 (cuda/updateTpa.cu)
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
    // 他のランクと足並みが揃わずデッドロックする。
    // CPU+MPI 版 (mpi/solve.c) と同じ修正で、出力されるファイルの内容・構造は
    // 従来と同一。→ CUDA+MPI ビルドにも並列 HDF5 は不要。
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
            murH(numMurHx, (GPU ? d_fMurHx : fMurHx), Hx);
            murH(numMurHy, (GPU ? d_fMurHy : fMurHy), Hy);
            murH(numMurHz, (GPU ? d_fMurHz : fMurHz), Hz);
        }
        else if (iABC == 1) {
            pmlHx();
            pmlHy();
            pmlHz();
        }

        // PBC H
        if (PBCx) {
            if (Npx > 1) {
                comm_cuda_X(1);
            }
            else {
                pbcx();
            }
        }
        if (PBCy) {
            if (Npy > 1) {
                comm_cuda_Y(1);
            }
            else {
                pbcy();
            }
        }
        if (PBCz) {
            if (Npz > 1) {
                comm_cuda_Z(1);
            }
            else {
                pbcz();
            }
        }

        // share boundary H (MPI)
        if (Npx > 1) {
            comm_cuda_X(0);
        }
        if (Npy > 1) {
            comm_cuda_Y(0);
        }
        if (Npz > 1) {
            comm_cuda_Z(0);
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

        // TPA (二光子吸収) 非線形減衰 (cuda/updateTpa.cu)
        // updateTpa は |E|^2 の colocated 近似のため隣接セルの E 成分を読む
        // (E 更新自体は H しか読まないので、既存の comm_cuda_X/Y/Z(0) は H しか
        // 交換していない)。成分は Ex → Ey → Ez の順に減衰し、後の成分は減衰後の
        // 前の成分を読むので、成分の間で交換する (順序と理由は mpi/solve.c)
        if (NTpa) {
            if (Npy > 1) comm_cuda_E_Y();
            if (Npz > 1) comm_cuda_E_Z();
            updateTpaComp(0, t);
            if (Npx > 1) comm_cuda_E_X();
            updateTpaComp(1, t);
            if (Npy > 1) comm_cuda_E_Y();
            updateTpaComp(2, t);
        }

        // TPA 検証用 : 最終 1 周期の全電界振幅を測定 (point を含むプロセスのみ)
        // (HDM では E が device 側にあるので field_at() で 1 要素をコピーして読む)
        if (tpaMon && (itime >= tpaStart)) {
            if (GPU) cudaDeviceSynchronize();
            const int pi = Point[0].i;
            const int pj = Point[0].j;
            const int pk = Point[0].k;
            if (comm_inproc(pi, pj, pk)) {
                real_t fi = 0, dfi = 0;
                double e = 0;
                if      (Point[0].dir == 'X') {
                    finc(h_Xc[pi], h_Yn[pj], h_Zn[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[0], Planewave.ai, Dt, &fi, &dfi);
                    e = field_at(Ex, NA(pi, pj, pk)) + fi;
                }
                else if (Point[0].dir == 'Y') {
                    finc(h_Xn[pi], h_Yc[pj], h_Zn[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[1], Planewave.ai, Dt, &fi, &dfi);
                    e = field_at(Ey, NA(pi, pj, pk)) + fi;
                }
                else if (Point[0].dir == 'Z') {
                    finc(h_Xn[pi], h_Yn[pj], h_Zc[pk], t, Planewave.r0, Planewave.ri, Planewave.ei[2], Planewave.ai, Dt, &fi, &dfi);
                    e = field_at(Ez, NA(pi, pj, pk)) + fi;
                }
                tpaEmax = MAX(tpaEmax, fabs(e));
            }
        }

        // point
        if (NPoint) {
            vpoint(itime);
        }

        // DFT
        if (GPU) cudaDeviceSynchronize();
        const double t0 = comm_cputime();
        dftNear3d(itime);
        if (GPU) cudaDeviceSynchronize();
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
            // io (= rank 0 か) の条件の外で呼ぶこと (mpi/solve.c と同じ)。
            // HDM では device → host コピーを挟む (snapshot_host_fields)。
            // 確保に失敗したランクだけが抜けると他ランクが受信で待ち続ける
            // ので、その場合は中断する (mpi/comm.c の送受信バッファと同じ扱い)。
            if (hdf5_snapshot_enabled(itime)) {
                if (GPU) cudaDeviceSynchronize();
                const real_t *f[6];
                if (!snapshot_host_fields(f)) {
                    MPI_Abort(MPI_COMM_WORLD, 1);
                }
                comm_snapshot_fields(itime, t, f[0], f[1], f[2], f[3], f[4], f[5]);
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

    // time steps
    Ntime = itime + converged;

    // copy point from device to host
    if (GPU) {
        copy_to_host();
    }

    // copy near3d from device to host (ここから後でしか使わないので 1 度だけ)
    if (GPU) cudaDeviceSynchronize();
    memcopy3_gpu();

    // 発熱密度 : 総和をログに、分布を HDF5 の /loss に出す。
    // 集約は全ランクが参加するので rank 条件の外で呼ぶこと。
    // cEx_r 等を host に写した後、索引を全域に張り替える comm_near3d() より前。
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

    // グループの作成前に同期
    //MPI_Barrier(MPI_COMM_WORLD);

    // HDF5 : 周波数領域の結果は comm_near3d() の集約後に書く
    // (この関数の末尾を参照)

    // free
    snapshot_host_free();
    memfree2_gpu();

    // free
    memfree3_gpu();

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

        // near3d
        if (NFreq2) {
            comm_near3d();
        }
    }

    // HDF5 : 周波数領域の最終結果・収束履歴・メタデータ
    //
    // 1 プロセスのときは上の集約ブロックごとスキップされるので、この書き出しを
    // 中に置くと 1 プロセスだけ /freqdomain が出ない。ブロックの外に置き、
    // 集約の有無で参照する配列を切り替える (mpi/solve.c と同じ)。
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


// setup
static void setup_cuda_mpi()
{
    size_t size;
    //printf("%d %d %d %d %d %d %d %d\n", commSize, commRank, bid.numhy_x, bid.numhz_x, bid.numhz_y, bid.numhx_y, bid.numhx_z, bid.numhy_z); fflush(stdout);

    // X boundary
    size = Bid.numhy_x * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hy_x, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hy_x, size);

    size = Bid.numhz_x * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hz_x, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hz_x, size);

    // Y boundary
    size = Bid.numhz_y * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hz_y, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hz_y, size);

    size = Bid.numhx_y * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hx_y, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hx_y, size);

    // Z boundary
    size = Bid.numhx_z * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hx_z, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hx_z, size);

    size = Bid.numhy_z * sizeof(real_t);
    cuda_malloc(GPU, UM, (void **)&d_Sendbuf_hy_z, size);
    cuda_malloc(GPU, UM, (void **)&d_Recvbuf_hy_z, size);

    // block
    bufBlock = dim3(16, 16);

    // parameter
    //cudaMemcpyToSymbol(d_bid, &bid, sizeof(bid_t));
}


// copy from device to host
static void copy_to_host()
{
    if (NFeed) {
        cuda_memcpy(GPU, VFeed, d_VFeed, Feed_size, cudaMemcpyDeviceToHost);
        cuda_memcpy(GPU, IFeed, d_IFeed, Feed_size, cudaMemcpyDeviceToHost);
    }

    if (NPoint) {
        cuda_memcpy(GPU, VPoint, d_VPoint, Point_size, cudaMemcpyDeviceToHost);
    }
}
