/*
cuda_emu.cpp — CUDA の代用層の実体 (説明は cuda_emu.h)

環境変数:
  EMU_ORDER=reverse … ブロックとスレッドを逆順に実行する
  EMU_BLOCK1=1      … 全カーネルのブロックを 1 にする (cuda_emu.h)
  EMU_TRACE=<file>  … 終了時にカーネルごとの起動回数を file に追記する
*/
#include "cuda_emu.h"
#include "ofd.h"

#include <map>
#include <string>
#include <vector>
#include <stdarg.h>
#include <signal.h>
#include <sys/mman.h>
#include <ucontext.h>
#include <unistd.h>

dim3 threadIdx, blockIdx, blockDim, gridDim;

// average.cu の extern __shared__ real_t sm[] の実体
real_t sm[1 << 16];

struct alloc_t { char *dev, *real, *map; size_t size, maplen; bool managed; };
static std::map<const char *, alloc_t> allocs;   // 先頭番地 (host から見える方) → 確保
static std::map<std::string, long> launches;

void emu_die(const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	fprintf(stderr, "*** cuda_emu : ");
	vfprintf(stderr, fmt, ap);
	fprintf(stderr, "\n");
	va_end(ap);
	fflush(NULL);
	abort();
}

bool emu_block1(void) { return getenv("EMU_BLOCK1") != NULL; }

// SIGSEGV の番地がどの確保のものかを示してから落ちる
static void on_segv(int, siginfo_t *si, void *)
{
	const char *p = (const char *)si->si_addr;
	const char *what = "device メモリではない番地";
	for (auto &m : allocs) {
		const alloc_t &a = m.second;
		if (p >= a.dev && p < a.dev + a.size && !a.managed) what = "HDM の device メモリを host から読み書きした";
		else if (p >= a.map && p < a.map + a.maplen)        what = "カーネルが確保した範囲の外を読み書きした";
	}
	fprintf(stderr, "*** cuda_emu : SIGSEGV : %s\n", what);
	_exit(139);
}

static void at_exit(void)
{
	const char *fn = getenv("EMU_TRACE");
	FILE *fp = fn ? fopen(fn, "a") : NULL;
	if (fp == NULL) return;
	for (auto &m : launches) fprintf(fp, "%s %ld\n", m.first.c_str(), m.second);
	fclose(fp);
}

static struct init_t {
	init_t()
	{
		struct sigaction sa;
		memset(&sa, 0, sizeof(sa));
		sa.sa_sigaction = on_segv;
		sa.sa_flags = SA_SIGINFO;
		sigaction(SIGSEGV, &sa, NULL);
		sigaction(SIGBUS, &sa, NULL);
		atexit(at_exit);
	}
} init_;

static cudaError_t alloc(void **ptr, size_t size, bool managed)
{
	const size_t page = (size_t)sysconf(_SC_PAGESIZE);
	*ptr = NULL;
	if (size == 0) return cudaSuccess;      // CUDA も NULL を返す
	const size_t body = (size + page - 1) / page * page;
	alloc_t a;
	a.size = size;
	a.maplen = body + 2 * page;
	a.managed = managed;
	a.map = (char *)mmap(NULL, a.maplen, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
	if (a.map == MAP_FAILED) return cudaErrorMemoryAllocation;
	mprotect(a.map + page, body, PROT_READ | PROT_WRITE);
	// 末尾をガードページに寄せる (8 バイト境界は保つ)
	const size_t off = (body - size) / 8 * 8;
	a.real = a.map + page + off;
	memset(a.map + page, 0xff, body);       // cudaMalloc は初期化しない : NaN で埋める
	if (managed) {
		a.dev = a.real;
	}
	else {
		char *d = (char *)mmap(NULL, body, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
		if (d == MAP_FAILED) return cudaErrorMemoryAllocation;
		a.dev = d + off;
	}
	allocs[a.dev] = a;
	*ptr = a.dev;
	return cudaSuccess;
}

// p を含む確保 (無ければ NULL)
static const alloc_t *find(const void *vp)
{
	const char *p = (const char *)vp;
	auto it = allocs.upper_bound(p);
	if (it == allocs.begin()) return NULL;
	--it;
	return (p < it->second.dev + it->second.size) ? &it->second : NULL;
}

static char *device_range(const char *what, const void *p, size_t size)
{
	const alloc_t *a = find(p);
	if (a == NULL) emu_die("%s : device メモリでないポインタ", what);
	const size_t o = (size_t)((const char *)p - a->dev);
	if (o + size > a->size) emu_die("%s : 範囲外 (%zu + %zu > %zu)", what, o, size, a->size);
	return a->real + o;
}

static void host_range(const char *what, const void *p)
{
	const alloc_t *a = find(p);
	if (a && !a->managed) emu_die("%s : host 側に device メモリを渡した", what);
}

cudaError_t cudaMalloc(void **ptr, size_t size)        { return alloc(ptr, size, false); }
cudaError_t cudaMallocManaged(void **ptr, size_t size) { return alloc(ptr, size, true); }

cudaError_t cudaFree(void *ptr)
{
	if (ptr == NULL) return cudaSuccess;
	auto it = allocs.find((const char *)ptr);
	if (it == allocs.end()) emu_die("cudaFree : 確保していないポインタ (二重解放か host メモリ)");
	// 番地は返さない : 解放後の使用を検出できるように PROT_NONE のまま残す
	mprotect(it->second.map, it->second.maplen, PROT_NONE);
	madvise(it->second.map, it->second.maplen, MADV_DONTNEED);
	allocs.erase(it);
	return cudaSuccess;
}

cudaError_t cudaMemset(void *ptr, int c, size_t size)
{
	if (size) memset(device_range("cudaMemset", ptr, size), c, size);
	return cudaSuccess;
}

cudaError_t cudaMemcpy(void *dst, const void *src, size_t size, cudaMemcpyKind kind)
{
	if (size == 0) return cudaSuccess;
	const void *s = src;
	void *d = dst;
	if (kind == cudaMemcpyDeviceToHost || kind == cudaMemcpyDeviceToDevice) s = device_range("cudaMemcpy (src)", src, size);
	else host_range("cudaMemcpy (src)", src);
	if (kind == cudaMemcpyHostToDevice || kind == cudaMemcpyDeviceToDevice) d = device_range("cudaMemcpy (dst)", dst, size);
	else host_range("cudaMemcpy (dst)", dst);
	memcpy(d, s, size);
	return cudaSuccess;
}

cudaError_t cudaGetDeviceCount(int *n) { *n = 1; return cudaSuccess; }
cudaError_t cudaSetDevice(int)         { return cudaSuccess; }
cudaError_t cudaDeviceSynchronize(void) { return cudaSuccess; }
const char *cudaGetErrorString(cudaError_t err) { return err ? "error" : "no error"; }
cudaError_t cudaGetDeviceProperties(cudaDeviceProp *prop, int)
{
	memset(prop, 0, sizeof(*prop));
	strcpy(prop->name, "CUDA emulator (tests/gpu_emu)");
	prop->totalGlobalMem = (size_t)8 << 30;
	prop->major = 8;                        // check_gpu() は 3.0 以上を要求する
	return cudaSuccess;
}

void *emu_kernel_ptr(const char *kernel, int iarg, const void *p)
{
	if (p == NULL) return NULL;             // 使わない引数は NULL でよい。使えば落ちる
	const alloc_t *a = find(p);
	if (a == NULL) emu_die("%s : 引数 %d が device メモリでないポインタ", kernel, iarg);
	return a->real + ((const char *)p - a->dev);
}

// __syncthreads() を使うカーネル (共有メモリ付き) は、スレッドごとの文脈を順に回す
static ucontext_t ctx_main;
static std::vector<ucontext_t> ctx;
static std::vector<std::vector<char>> stacks;
static std::vector<char> done;
static int cur = -1;
static const std::function<void()> *cur_body;

void __syncthreads(void)
{
	if (cur < 0) emu_die("__syncthreads : 共有メモリを指定しない起動から呼ばれた");
	const int me = cur;
	const dim3 t = threadIdx;
	swapcontext(&ctx[me], &ctx_main);
	threadIdx = t;
}

static void fiber(void)
{
	(*cur_body)();
	done[cur] = 1;
}

static void run_block_sync(const dim3 &b, const std::function<void()> &body, bool rev)
{
	const int nt = (int)(b.x * b.y * b.z);
	if ((int)ctx.size() < nt) {
		ctx.resize(nt);
		stacks.resize(nt);
		for (auto &s : stacks) s.resize(1 << 16);
	}
	done.assign(nt, 0);
	cur_body = &body;
	for (int n = 0; n < nt; n++) {
		getcontext(&ctx[n]);
		ctx[n].uc_stack.ss_sp = stacks[n].data();
		ctx[n].uc_stack.ss_size = stacks[n].size();
		ctx[n].uc_link = &ctx_main;
		makecontext(&ctx[n], fiber, 0);
	}
	for (int left = nt; left > 0; ) {
		int ndone = 0;
		for (int m = 0; m < nt; m++) {
			const int n = rev ? nt - 1 - m : m;
			if (!done[n]) {
				cur = n;
				threadIdx = dim3(n % b.x, (n / b.x) % b.y, n / (b.x * b.y));
				swapcontext(&ctx_main, &ctx[n]);
			}
			ndone += done[n];
		}
		// 一部のスレッドだけが __syncthreads に達しないのは CUDA では未定義
		if (ndone != 0 && ndone != nt) emu_die("__syncthreads の回数がスレッドで違う");
		left = nt - ndone;
	}
	cur = -1;
}

void emu_run(const char *kernel, dim3 g, dim3 b, size_t shared, const std::function<void()> &body)
{
	launches[kernel]++;
	static const char *order = getenv("EMU_ORDER");
	const bool rev = order && !strcmp(order, "reverse");
	if (g.x * g.y * g.z == 0 || b.x * b.y * b.z == 0) emu_die("%s : grid / block の大きさが 0", kernel);
	if (b.x * b.y * b.z > 1024) emu_die("%s : block %u x %u x %u がスレッド数の上限 1024 を超える", kernel, b.x, b.y, b.z);
	if (shared > sizeof(sm)) emu_die("共有メモリ %zu が大きすぎる", shared);
	gridDim = g;
	blockDim = b;
	const long ng = (long)g.x * g.y * g.z;
	const int  nt = (int)(b.x * b.y * b.z);
	for (long m = 0; m < ng; m++) {
		const long n = rev ? ng - 1 - m : m;
		blockIdx = dim3((unsigned)(n % g.x), (unsigned)((n / g.x) % g.y), (unsigned)(n / ((long)g.x * g.y)));
		if (shared) {
			memset(sm, 0xff, shared);
			run_block_sync(b, body, rev);
			continue;
		}
		for (int q = 0; q < nt; q++) {
			const int t = rev ? nt - 1 - q : q;
			threadIdx = dim3(t % b.x, (t / b.x) % b.y, t / (b.x * b.y));
			body();
		}
	}
}
