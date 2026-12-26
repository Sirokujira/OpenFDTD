/*
cuda_emu.h — GPU の無い環境で .cu のカーネルを走らせるための CUDA の代用層 (テスト専用)

`ofd_cuda -cpu` はカーネルではなく *_cpu() を通るので、GPU 側のコードは CI で
一度も実行されていなかった。このヘッダを .cu に強制 include し、
    kernel<<<grid, block>>>(args)   →   emu_launch("kernel", kernel, grid, block)(args)
と書き換えて (build.sh の sed) 普通の C++ としてコンパイルすると、GPU モードの
制御の流れとカーネル本体がそのまま CPU 上で動く。

実機でしか出ない誤りを次のように検出する:
  - HDM の device メモリを host から読み書きする
      cudaMalloc は PROT_NONE の番地を返す。カーネルへの引数だけ実体の番地に
      読み替えるので、host が触れば SIGSEGV になる
  - 確保した範囲の外を読み書きする : 実体の前後を PROT_NONE のページで挟む
  - host のポインタをカーネルに渡す / cudaMemcpy の向きを取り違える : 呼び出し時に検査
  - d_Param の転送漏れ : __constant__ は .cu ごとに別の実体 (nvcc と同じ)
  - カーネル内の実行順への依存 : EMU_ORDER=reverse で逆順に走らせて比べる
  - grid の不足 : EMU_BLOCK1=1 で全ブロックを 1 にする。CEIL の切り上げの余りが消えるので、
      範囲の計算が 1 足りないだけで結果が変わる (実機では寸法がブロックの倍数を
      ちょうど 1 超えたときだけ壊れる)

検出できないもの: 実行時間、同時実行でだけ起きる競合、デバイスの浮動小数の丸め、
ドライバや実機のメモリ量に関わる問題。実機での確認 (README) の代わりにはならない。
*/
#ifndef _CUDA_EMU_H_
#define _CUDA_EMU_H_

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <functional>
#include <tuple>
#include <type_traits>

#define __global__
#define __device__
#define __host__
#define __shared__
#define __forceinline__ inline
#define __constant__ static
#define __CUDACC__ 1            // ofd_prototype.h の GPU 用の宣言を有効にする

struct dim3 {
	unsigned int x, y, z;
	dim3(unsigned int vx = 1, unsigned int vy = 1, unsigned int vz = 1) : x(vx), y(vy), z(vz) {}
};
extern dim3 threadIdx, blockIdx, blockDim, gridDim;
void __syncthreads(void);

typedef int cudaError_t;
enum { cudaSuccess = 0, cudaErrorMemoryAllocation = 2 };
enum cudaMemcpyKind { cudaMemcpyHostToHost, cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost, cudaMemcpyDeviceToDevice };
struct cudaDeviceProp {
	char   name[256];
	size_t totalGlobalMem;
	int    major, minor, clockRate, multiProcessorCount;
};

cudaError_t cudaMalloc(void **ptr, size_t size);
cudaError_t cudaMallocManaged(void **ptr, size_t size);
cudaError_t cudaFree(void *ptr);
cudaError_t cudaMemset(void *ptr, int c, size_t size);
cudaError_t cudaMemcpy(void *dst, const void *src, size_t size, cudaMemcpyKind kind);
cudaError_t cudaGetDeviceCount(int *n);
cudaError_t cudaGetDeviceProperties(cudaDeviceProp *prop, int device);
cudaError_t cudaSetDevice(int device);
cudaError_t cudaDeviceSynchronize(void);
const char *cudaGetErrorString(cudaError_t err);

void emu_die(const char *fmt, ...);
bool emu_block1(void);
inline dim3 emu_block(dim3 b) { return emu_block1() ? dim3(1, 1, 1) : b; }
inline int  emu_block(int b)  { return emu_block1() ? 1 : b; }
void *emu_kernel_ptr(const char *kernel, int iarg, const void *p);   // device の番地 → 実体
void emu_run(const char *kernel, dim3 grid, dim3 block, size_t shared, const std::function<void()> &body);

template <class T> cudaError_t cudaMemcpyToSymbol(T &sym, const void *src, size_t size)
{
	if (size > sizeof(T)) emu_die("cudaMemcpyToSymbol : size %zu > %zu", size, sizeof(T));
	memcpy((void *)&sym, src, size);
	return cudaSuccess;
}

// 引数の読み替え (ポインタだけ。値はそのまま)
template <class T> T *emu_arg(const char *k, int n, T *p) { return (T *)emu_kernel_ptr(k, n, (const void *)p); }
template <class T> typename std::enable_if<!std::is_pointer<T>::value, T>::type emu_arg(const char *, int, T v) { return v; }

template <class... P> struct emu_launcher {
	const char *name;
	void (*f)(P...);
	dim3 grid, block;
	size_t shared;
	void operator()(P... a) const
	{
		int n = 0;
		// {} の中は左から順に評価される
		std::tuple<P...> t{ emu_arg(name, n++, a)... };
		void (*g)(P...) = f;
		emu_run(name, grid, block, shared, [&t, g]() { std::apply(g, t); });
	}
};
template <class... P> emu_launcher<P...> emu_launch(const char *name, void (*f)(P...), dim3 grid, dim3 block, size_t shared = 0)
{
	return emu_launcher<P...>{ name, f, grid, block, shared };
}

#endif
