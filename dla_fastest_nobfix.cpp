// =========================================================================
//  dla_fastest.cpp —— DLA（扩散限制聚集）最终冠军版
// =========================================================================
//
//  【成绩】N=1e7 实测 10.16 s，相对最初的 dla_mp.cpp（383.6 s）快 37.8 倍。
//           N=1e8 实测 152.32 s，R_max 25922，n5 4.54，D_B 1.805。
//
//  【六项真正起作用的优化】
//   1. 线程 16→24（+20%，零成本）
//   2. 换 Clang 编译（墙钟 +21%；GCC 15.2 在此循环上明显更差）
//   3. 边界表 1 比特/格（一条 cache line 覆盖 512 格，8 倍空间局部性）
//   4. 去掉每步出界检查（可证明是死代码：粒子判死半径 ≤ pR0+40，远够不到边界。
//      ⚠ 前提是 L 足够大，故启动时有 L 预检，见下）
//   5. 粗粒度占据金字塔（2.19x，最大单项）：若粒子所在块及 8 邻块在某层全空，
//      则到最近占据格 Chebyshev 距离 ≥ 2^m ⇒ 半径 2^m 的球内必无团簇
//      ⇒ 跳 2^m 是**精确 WOS**。探针实测 73% 的爬行原本发生在离团簇 32 格开外，
//      根因是扇区表 rho 为极松的下界，金字塔补上了这个真实净空距离。
//   6. mode 3 + jthr=6（1.34x，步数 −10.5x，R_max 复现到 0.07%）
//
//  【occ 与 bnd 各自 1 比特、不合并】
//   合成 2 比特/格会让 gather 字索引上限变成 L²/16 ⇒ L<185,363，撑不住 1e9；
//   各自 1 比特是 L²/32 ⇒ L<262,144。两者总内存一样（都是 L²/4），故这是严格更优解。
//
//  【编译】必须用 Clang（GCC 15.2 在同一个循环上会亏 21%）。
//          llvm-mingw 免安装，解压即用，本机装在 F:\llvm-mingw\llvm-mingw-20261006-ucrt-x86_64\
//
//    ★ PowerShell（VS Code 的默认终端）——注意：带引号的路径前必须加调用运算符 &，
//      不加的话 PowerShell 会把开头的 - 当减号、把 -march=native 解析成赋值表达式，
//      直接报 ParserError「表达式或语句中包含意外的标记"-march"」：
//
//        & "F:/llvm-mingw/llvm-mingw-20261006-ucrt-x86_64/bin/clang++.exe" -O3 -march=native -mavx512f -mavx512vl -mavx512bw -std=c++17 -static -o dla_fastest.exe dla_fastest.cpp
//
//    ★ cmd —— 不需要 &，直接写：
//
//        "F:/llvm-mingw/llvm-mingw-20261006-ucrt-x86_64/bin/clang++.exe" -O3 -march=native -mavx512f -mavx512vl -mavx512bw -std=c++17 -static -o dla_fastest.exe dla_fastest.cpp
//
//    ★ Git Bash —— 路径换成 MSYS 风格：
//
//        /f/llvm-mingw/llvm-mingw-20261006-ucrt-x86_64/bin/clang++.exe -O3 -march=native -mavx512f -mavx512vl -mavx512bw -std=c++17 -static -o dla_fastest.exe dla_fastest.cpp
//
//    编译完直接运行（三种终端都能用 ./；cmd/PowerShell 里写 .\ 等价）：
//
//        ./dla_fastest.exe 10000000 26016 20261012 3 0 out 2 128 24 1024 6
//
//    关键在 -static：它把 UCRT / libc++ 那些 DLL 全静态链进 exe，
//    **编译和运行都不需要设 PATH**。实测静态版与动态版性能无差
//    （1e7 分别 10.10s / 10.61s，步数一致），所以没有理由不加。
//    不加 -static 也能编，但运行前必须把 llvm-mingw 的 bin 加进 PATH，
//    否则会"什么都不打印就退出"、退出码 127 —— 那是 UCRT DLL 加载失败，
//    exe 依赖 api-ms-win-crt-environment-l1-1-0.dll 等，错误信息被 Windows 吞了。
//
//    若你的 llvm-mingw 装在别处，把上面命令里 F:/llvm-mingw/... 那段换成你自己的路径即可。
//
//    完整参数表：
//      dla_fastest.exe [N] [L] [seed] [mode] [force] [base] [cap] [shell] [threads] [K] [jthr] [rreb]
//        N       粒子数
//        L       网格边长，**必须是 32 的倍数**（否则 32 位 gather 索引溢出）
//        seed    随机种子
//        mode    0=基准；1/2=余量0（会让 R_max 漂 -8%~-11%，物理作弊，别用）；
//                3=余量2且允许重复跳 ← 推荐
//        force   占位，传 0
//        base    输出文件名前缀（生成 <base>.csv 和 <base>.svg）
//        cap     链式跳跃次数，推荐 2（≥8 会让 R_max 漂 +9% 以上）
//        shell   每轮爬行步数上限，128
//        threads 线程数，推荐 24（8 核 16 线程；32 会让 R_max 漂约 -4%）
//        K       扇区数，1024（改它会改变角分辨率，需重新校准 jthr）
//        jthr    跳跃门槛，推荐 6（见下）
//        rreb    扇区表重建阈值，默认 0.5。**别调大**：实测调到 2/4 虽快 13%/34%，
//                但 R_max 掉 8.5%/18.7%、拒绝数涨 4.7x/17x，物理崩。
//
//    ★ 推荐配置（1e7 × 3 种子验证）：mode=3 且 jthr=6
//        13.60s → 10.16s（1.34x），步数 −10.5x，
//        R_max 7332.5 vs 基准 7337.6（差 0.07%），n5 均 4.54，D_B 1.7755 vs 1.7700。
//      jthr 的物理含义：门槛越高 → 近场跳得越少 → 尖端筛选越强 → 簇越稀疏（R_max 越大）。
//        实测 R_max 随门槛单调：4→7292、6→7333、8→7399、16→7518、32→7659，
//        而 mode 0 基准是 7338，正好落在 6 附近 —— 故 6 为复现点。
//        注意 jthr=32 会退化到 17.3s（比基准还慢），别取太大。
//
//    ⚠ N 与 L 必须匹配！L 需满足 L/2 > R_max + 50，否则粒子会摸到网格边界导致段错误
//      （因为优化 4 去掉了每步出界检查）。启动时会按实测标度
//      R_max ≈ 1.29·N^0.542 预检，不够会直接告诉你该用多大的 L。
//      实测 R_max 四点：1e6→2300、1e7→7330、1e8→25922、1e9→97255。
//
//  【直接可用的示例】复制即可跑（若编译时加了 -static，第一行 export 可省略）：
//      export PATH="/f/llvm-mingw/llvm-mingw-20261006-ucrt-x86_64/bin:$PATH"
//      ./dla_fastest.exe 10000000 26016 20261012 3 0 out 2 128 24 1024 6      # 1000 万，约 10 秒
//      ./dla_fastest.exe 100000000 89024 20261012 3 0 dla1e8 2 128 24 1024 6   # 1 亿，约 2.5 分钟
//      ./dla_fastest.exe 1000000000 209984 20261012 3 0 dla1e9 2 128 24 1024 6 # 10 亿，约 56 分钟
//
//  更省事的用法（自动设 PATH、自动归档、自动判读健康度）：
//      ./run_and_save.sh                                  # 1000 万
//      ./run_and_save.sh 100000000 89024 20261012 1e8      # 1 亿
//      ./run_and_save.sh 1000000000 209984 20261012 1e9    # 10 亿
// =========================================================================
//
//  本版唯一的改动：把边界表 bnd 从「1 字节 1 格」改成「1 比特 1 格」。
//
//  为什么这能打在瓶颈上
//  --------------------
//  已测得瓶颈是**内存延迟受限**（1e7 时 4→8 线程是 2.09x 完美线性，8 核机器！），
//  每步只有一次 gather 在飞。而 gather 每次只取 1 个字节 = 1 个格子：
//      - 一条 cache line 64 字节 → 只覆盖 64 个格子
//      - 随机游走每步移动 ±1 格，横向还好，**纵向一步就跨到下一行（stride = L）**
//      - 结果：cache line 里拿到的数据几乎全浪费，miss 率高
//  改成 1 比特 1 格后：
//      - 一条 cache line 覆盖 **512 个格子**（8 倍）
//      - 同样的内存流量拿到 8 倍的可用信息
//      - 顺带把边界表体积砍到 1/8：N=1e8 时内存从 13.5GB 降到约 7.5GB
//
//  配套的免费简化：强制 L 是 32 的倍数
//  -----------------------------------
//  令 L = 32k，则任意格子的线性下标 i0 = cy'*L + cx' 中 cy'*L 恒为 32 的倍数，
//  于是可以在**纯 32 位**内算 word 下标和 bit 偏移，不必走昂贵的 64 位索引：
//      wordIdx = cym * (L/32) + (cxm >> 5)
//      bitIdx  = cxm & 31
//  即便是 N=1e8（L≈82000 → 6.7e9 个格子）也不需要 64 位 gather 路径。
//
//  代价
//  ----
//  每次粘附要写 5 个边界位，位 packed 后不同 bit 可能落在同一个 uint32 里，
//  必须用原子 RMW（fetch_or / fetch_and）而不是普通 store，否则相邻位更新会互相覆盖。
//  粘附只占全部操作的 ~0.4%，可以忽略。
//  每步多了约 3 条向量指令（srli/and/srlv），但换来的是大幅减少的 cache miss。
//
//  编译：
//    g++ -O3 -march=native -mavx512f -mavx512vl -mavx512bw -std=c++17 \
//        -o dla_bmp.exe dla_bmp.cpp
//  运行：dla_pyr2b.exe [N] [L] [seed] [mode] [force] [base] [cap] [shell] [threads] [K] [jthr]
//        推荐线程数 24（32 虽然账面略快，但会让 R_max 漂移约 -4%，见说明）
//
//  ★ 推荐配置（1e7 × 3 种子验证）：mode=3 且 jthr=6
//      13.60s → 10.16s（1.34x），步数 −10.5x，
//      R_max 7332.5 vs 基准 7337.6（差 0.07%），n5 均 4.54，D_B 1.7755 vs 1.7700。
//    第 11 参 jthr = 跳跃门槛（rbest 大于它才允许跳，默认 4.0 = 原版）。
//    物理含义：门槛越高 → 近场跳得越少 → 尖端筛选越强 → 簇越稀疏（R_max 越大）。
//      实测 R_max 随门槛单调：4→7292、6→7333、8→7399、16→7518、32→7659，
//      而 mode 0 基准是 7338，正好落在 6 附近 —— 故 6 为复现点。
//    注意 jthr=32 会退化到 17.3s（比基准还慢），别取太大。
//
//  使用示例：
//    ./dla_fastest.exe 100000000 89024 20261012 3 0 dla1e8 2 128 24 1024 6 0.5   # 1 亿粒子，约 2.5 分钟
//    ./dla_fastest.exe 1000000000 209984 20261012 3 0 dla1e9 2 128 24 1024 6 0.5  # 10 亿粒子，约 56 分钟
// =========================================================================

#include <cstdio>
#include <x86intrin.h>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <random>
#include <chrono>
#include <functional>
#include <thread>
#include <mutex>
#include <atomic>

#ifdef _WIN32
#include <windows.h>
#endif
#include <immintrin.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double TWO_PI = 2.0 * M_PI;
static const double INV_2POW53 = 1.0 / 9007199254740992.0;

static inline uint64_t sm64(uint64_t& s) {
  s += 0x9E3779B97F4A7C15ULL;
  uint64_t z = s;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline double bits2d(uint64_t b) { double d; std::memcpy(&d, &b, 8); return d; }
static inline uint64_t d2bits(double d) { uint64_t b; std::memcpy(&b, &d, 8); return b; }

static inline void casmax(std::atomic<uint64_t>& a, double v) {
  uint64_t vb = d2bits(v);
  uint64_t old = a.load(std::memory_order_relaxed);
  while (vb > old && !a.compare_exchange_weak(old, vb,
              std::memory_order_relaxed, std::memory_order_relaxed)) {}
}

// ---- 位图边界表：1 比特 1 格（uint32 为一个 word，每 word 32 个格子）----
static inline void bndSet(std::vector<std::atomic<uint32_t>>& w, size_t i) {
  w[i >> 5].fetch_or((uint32_t)1u << (i & 31), std::memory_order_relaxed);
}
static inline void bndClr(std::vector<std::atomic<uint32_t>>& w, size_t i) {
  w[i >> 5].fetch_and(~((uint32_t)1u << (i & 31)), std::memory_order_relaxed);
}
static inline bool bndGet(const std::vector<std::atomic<uint32_t>>& w, size_t i) {
  return (w[i >> 5].load(std::memory_order_relaxed) >> (i & 31)) & 1u;
}
// ---- 占据表：与边界表同样的 1 比特 1 格布局，但**保持独立数组** ----
//   为什么不合并成 2 比特/格：合并后每个 word 只装 16 格，gather 的字索引上限
//   变成 L²/16，必须 < 2^31 ⇒ L < 185,363，而 N=1e9 需要 L≈2.6×88000≈229,000，
//   **会溢出**。各自 1 比特是 L²/32 ⇒ L < 262,144，且热路径密度不损失（512 格/cache line）。
//   两者总内存完全一样（L²/4），所以这是严格更优的打包方式。
static inline void occSet(std::vector<std::atomic<uint32_t>>& w, size_t i) {
  w[i >> 5].fetch_or((uint32_t)1u << (i & 31), std::memory_order_relaxed);
}
static inline bool occGet(const std::vector<std::atomic<uint32_t>>& w, size_t i) {
  return (w[i >> 5].load(std::memory_order_relaxed) >> (i & 31)) & 1u;
}

static inline __m512i xs128p512(__m512i& S0, __m512i& S1, __m512i& S2, __m512i& S3) {
  __m512i r = _mm512_add_epi32(S0, S3);
  __m512i t = _mm512_slli_epi32(S1, 9);
  S2 = _mm512_xor_si512(S2, S0);
  S3 = _mm512_xor_si512(S3, S1);
  S1 = _mm512_xor_si512(S1, S2);
  S0 = _mm512_xor_si512(S0, S3);
  S2 = _mm512_xor_si512(S2, t);
  S3 = _mm512_rol_epi32(S3, 11);
  return r;
}

static long long STREAM_THRESHOLD = 30000000;   // N 超过此值 → 流式 CSV（省 8GB 输出数组）
static const int NPLEV = 8;
// 块边长 8/16/32/64/128/256/512/1024 —— 向上加粗 4 级（Loh 层级到 256）。
// 粗块让空旷区的 WOS 跳跃从 64 格放大到 1024 格，峡湾穿越代价从 (深度/64)^2
// 降到 (深度/1024)^2，是方案B大 N 可行性的关键。内存每级 (L/2^m)^2 位，可忽略。
static const int PYR_M[NPLEV] = {3, 4, 5, 6, 7, 8, 9, 10};

struct Shared {
  int L = 0, Lm1 = 0, N = 0, mode = 0;
  double center = 0;
  int cap = 2, shell_b = 128;
  int K = 1024;
  double jthr = 4.0;      // 跳跃门槛：rbest 大于它才允许跳（默认与原版一致）
  double rhos = 1.0;      // 扇区表缩放：0 = 完全关闭扇区表，只用金字塔跳（严格 WOS，判定实验用）
  double kill = 1.0;      // 淘汰倍率：>1 放宽两条淘汰判据（关扇区表时必须放大，否则粒子没找到团簇就被杀）
  int    wtl  = 0;        // 方案B(Loh思想)：1 = 模糊环2R~4R发射 + walk-to-line拉回 + 永不淘汰
  int    nob  = 0;        // 1 = 删除 bnd 表（网格减半），爬行直接查 occ 四邻居。爬行仅占 0.2~0.3%，代价可忽略
  static constexpr double WTL_MARGIN = 512.0;  // 盒边距：越大粒子越难跳出盒 => WtL 调用越少
  std::atomic<long long> n_wtl{0}, n_wtl_it{0}, n_wtl_max{0};
  double rreb = 0.5;      // S 表重建阈值：Rmax 增长超过它就重建（默认 0.5 = 原版）

  std::vector<std::atomic<uint32_t>> occ;        // 占据表：1 比特 1 格（32 格/word）
  std::vector<std::atomic<uint32_t>> bw;         // 边界表：1 比特 1 格（热路径，每步 gather）
  std::vector<std::atomic<uint32_t>> pyr;        // 粗粒度占据金字塔
  int    pyrRow[NPLEV]  = {0};
  size_t pyrBase[NPLEV] = {0};
  std::vector<std::atomic<double>>  S;
  std::atomic<uint64_t> sver{0};
  std::vector<double> surf;
  double R_S_last = -1e9;
  std::mutex mtx;

  std::atomic<uint64_t> Rmax_bits{0};
  std::atomic<int> count{1};
  std::atomic<int> next_pid{1};

  std::chrono::steady_clock::time_point t0;
  double last_prog = 0.0;

  std::vector<int> px_out, py_out;
  FILE* csvF = nullptr;              // 流式模式（N>阈值）下非空：粘附即写 CSV，px_out/py_out 不分配

  unsigned long long seed = 0;
};

// ---- 粗粒度占据金字塔：每层 1 位/块，块边长 2^m ----
//   用途：廉价地算出「到最近占据格的真实净空距离」下界。
//   关键性质：若粒子所在块及其 8 邻块在某层全空，则该点到最近占据格的
//   Chebyshev 距离 ≥ 2^m（Euclid ≥ Chebyshev），于是半径 2^m 的球内必无团簇
//   → 直接跳 2^m 就是**精确 WOS**，不改变任何统计。只需 9 次位测试。
static inline void pyrSet(Shared& g, int x, int y) {
  for (int l = 0; l < NPLEV; l++) {
    int bx = x >> PYR_M[l], by = y >> PYR_M[l];
    size_t idx = (size_t)by * g.pyrRow[l] + bx;
    g.pyr[g.pyrBase[l] + (idx >> 5)].fetch_or(1u << (idx & 31),
        std::memory_order_relaxed);
  }
}
static inline bool pyrBit(const Shared& g, int l, int bx, int by) {
  if (bx < 0 || by < 0 || bx >= g.pyrRow[l] || by >= g.pyrRow[l]) return true; // 越界按非空（保守）
  size_t idx = (size_t)by * g.pyrRow[l] + bx;
  return (g.pyr[g.pyrBase[l] + (idx >> 5)].load(std::memory_order_relaxed)
          >> (idx & 31)) & 1u;
}
static inline bool pyrClear(const Shared& g, int l, int x, int y) {
  // 3×3 块邻域空判定（快速版）。⚠ 语义与逐位版完全等价：任何越界块按"非空"
  // 处理 → 直接 false（保守）。曾因把越界 x 块当空块导致死锁（2026-10-14 教训），
  // 本版通过先判边界、边界处走逐位慢路径来保证等价；内部 3×3 才走 3 次读快路径。
  int m = PYR_M[l];
  int bx = x >> m, by = y >> m;
  int row = g.pyrRow[l];
  if (bx <= 0 || bx >= row - 1 || by <= 0 || by >= row - 1) {
    for (int dy = -1; dy <= 1; dy++)
      for (int dx = -1; dx <= 1; dx++)
        if (pyrBit(g, l, bx + dx, by + dy)) return false;
    return true;
  }
  // ⚠ pyrBase[l] 是【32 位字】偏移（每层按字分配，见主函数分配循环），
  // 不是位偏移！块位 idx = by*row+bx 的字地址 = pyrBase[l] + (idx>>5)。
  // 曾因把字偏移当位偏移（多除一次 32）读到界外垃圾导致死锁（2026-10-14 教训）。
  size_t wbase = g.pyrBase[l];
  for (int a = -1; a <= 1; a++) {
    size_t idx0 = (size_t)(by + a) * row + (bx - 1);
    size_t idx1 = idx0 + 2;
    size_t w0 = wbase + (idx0 >> 5), b0 = idx0 & 31;
    size_t w1 = wbase + (idx1 >> 5), b1 = idx1 & 31;
    if (w0 == w1) {
      unsigned nbits = (unsigned)(b1 - b0 + 1);
      uint32_t mask = (nbits >= 32) ? 0xFFFFFFFFu : ((1u << nbits) - 1u);
      if (g.pyr[w0].load(std::memory_order_relaxed) & (mask << b0)) return false;
    } else {
      uint32_t lo = (b0 == 0) ? 0xFFFFFFFFu : (0xFFFFFFFFu << b0);
      uint32_t hi = (b1 == 31) ? 0xFFFFFFFFu : ((1u << (b1 + 1)) - 1u);
      if (g.pyr[w0].load(std::memory_order_relaxed) & lo) return false;
      if (g.pyr[w1].load(std::memory_order_relaxed) & hi) return false;
    }
  }
  return true;
}
static void rebuild_S(Shared& g, int K, int nJ) {
  g.sver.fetch_add(1, std::memory_order_acq_rel);
  for (int k = 0; k < K; k++) g.S[k].store(g.surf[k], std::memory_order_relaxed);
  for (int j = 1; j < nJ; j++) {
    int sh = 1 << (j - 1);
    size_t prev = (size_t)(j - 1) * K, cur = (size_t)j * K;
    for (int k = 0; k < K; k++) {
      int k1 = k - sh; if (k1 < 0) k1 += K;
      int k2 = k + sh; if (k2 >= K) k2 -= K;
      double v = g.S[prev + k].load(std::memory_order_relaxed);
      double a = g.S[prev + k1].load(std::memory_order_relaxed);
      double b = g.S[prev + k2].load(std::memory_order_relaxed);
      if (a > v) v = a;
      if (b > v) v = b;
      g.S[cur + k].store(v, std::memory_order_relaxed);
    }
  }
  g.sver.fetch_add(1, std::memory_order_acq_rel);
  g.R_S_last = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
}

struct TStat {
  long long it = 0, njump = 0, nstep = 0, nrej = 0;
  long long n5s = 0, n5c = 0;
  unsigned long long cy_jump = 0, cy_crawl = 0, cy_wtl = 0, cy_spawn = 0;
  long long n_wtl = 0, n_wtl_it = 0, n_wtl_max = 0;
};

static const int DX4[4] = {0, 0, 1, -1};
static const int DY4[4] = {1, -1, 0, 0};

static void worker(Shared& g, int tid, int nth, TStat& st) {
  const int L = g.L, Lm1 = g.Lm1, N = g.N;
  const int K = g.K, nJ = 7;
  const double center = g.center;
  const double gap = 20.0, Ps = 1.0, stale_tol = 1.0;
  const double jump_thresh = g.jthr;
  // mode 0: 余量2, 不可重复跳  —— 基准，物理已验证
  // mode 1: 余量0, 不可重复跳  —— R_max -8.3%，偏密
  // mode 2: 余量0, 可重复跳    —— R_max -10.9%，偏密（不推荐）
  // mode 3: 余量2, 可重复跳    —— 只放开"重复跳"、保留安全余量，物理应无变化
  const double jump_residue = (g.mode == 1 || g.mode == 2) ? 0.0 : 2.0;
  const bool rejump = (g.mode >= 2);
  const int cap = (g.cap > 0) ? g.cap : (1 << 30);
  const int shell_b = g.shell_b;
  const int WARP = 16;

  double arc[nJ];
  for (int j = 0; j < nJ; j++)
    arc[j] = std::sin(std::max((double)((1 << j) - 1), 0.5) * TWO_PI / K);

  const int PMAX = 6000 / nth + 256;
  std::vector<int> px(PMAX), py(PMAX), dead(PMAX);
  std::vector<double> pR0(PMAX);
  std::vector<uint8_t> pfresh(PMAX);
  std::vector<uint64_t> prng(PMAX);
  std::vector<uint32_t> xr0(PMAX), xr1(PMAX), xr2(PMAX), xr3(PMAX);
  int n = 0;

  uint64_t sr = g.seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(tid + 1));
  const uint32_t* bw32 = (const uint32_t*)g.bw.data();
  const uint32_t* occ32 = (const uint32_t*)g.occ.data();

  auto touch_adhere = [&](uint64_t& rs, int x, int y) -> bool {
    size_t i0 = (size_t)(y - 1) * L + (x - 1);
    bool ok = occGet(g.occ, i0 - 1) || occGet(g.occ, i0 + 1) ||
              occGet(g.occ, i0 - L) || occGet(g.occ, i0 + L);
    if (ok) {
      double u = (double)(sm64(rs) >> 11) * INV_2POW53;
      if (u < Ps) {
        int slot = g.count.fetch_add(1, std::memory_order_relaxed);
        if (slot < N) {
          if (x >= 3 && x <= L - 2 && y >= 3 && y <= L - 2) {
            int nb = 0;
            for (int a = -2; a <= 2; a++)
              for (int b = -2; b <= 2; b++)
                nb += (int)occGet(g.occ, i0 + (size_t)b * L + a);
            st.n5s += nb; st.n5c++;
          }
          occSet(g.occ, i0);
          pyrSet(g, x, y);
          if (!g.nob) {
            bndClr(g.bw, i0);
            bndSet(g.bw, i0 - 1);
            bndSet(g.bw, i0 + 1);
            bndSet(g.bw, i0 - L);
            bndSet(g.bw, i0 + L);
          }
          if (g.csvF) std::fprintf(g.csvF, "%d,%d\n", x, y);
          else { g.px_out[slot] = x; g.py_out[slot] = y; }
          double rnew = std::sqrt((double)(x - center) * (x - center) +
                                 (double)(y - center) * (y - center));
          casmax(g.Rmax_bits, rnew);
          {
            std::lock_guard<std::mutex> lk(g.mtx);
            int kb = (int)std::floor((std::atan2(y - center, x - center) + M_PI) * K / TWO_PI) % K;
            if (kb < 0) kb += K;
            for (int jj = -2; jj <= 2; jj++) {
              int k2 = kb + jj; if (k2 < 0) k2 += K; if (k2 >= K) k2 -= K;
              if (rnew > g.surf[k2]) g.surf[k2] = rnew;
            }
            double Rcur = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
            if (Rcur - g.R_S_last >= g.rreb) rebuild_S(g, K, nJ);
          }
        }
        return true;
      }
    }
    return false;
  };

  // ---- 方案B：walk-to-line（Loh 2014 思想的连续版）----
  // 粒子在团簇包围盒 [c±(Rm+128)]² 之外时，用连续布朗运动对半平面边界的精确
  // 首达分布（柯西）把它快进到盒边。连续情形解析可解：从 (0,h) 到直线 y=0，
  // 落点 x = h*tan(pi*(u-1/2))。无需 rejection、无需格林函数表。
  // 盒半宽取 Rm+128：保证线外半平面绝无团簇（团簇所有格点 |x-c| <= Rm）。
  auto wtl_return = [&](int i) {
    // Rm 在一次拉回期间变化极慢，读一次提到循环外——热循环内每次迭代都做
    // 争用原子读曾被剖析定位为最大热点（24 线程打同一个 cache line）。
    double RmW = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
    int guard = 0; long long it0 = 0;
    while (guard++ < 5000) {
      it0++;
      double bxw = RmW + Shared::WTL_MARGIN;
      double dxw = (double)px[i] - g.center, dyw = (double)py[i] - g.center;
      // 杀伤圈：对数游走必须有界才能保证收敛（Loh 用 RK=1e14 + 淘汰，同思路）。
      // 超出 6R 的粒子放弃拉回，交由 stale_check 判死重发（约 1.7%，偏差可忽略）。
      double kr = 6.0 * RmW + 512.0;
      if (dxw*dxw + dyw*dyw > kr * kr) return;
      if (dxw <= bxw && dxw >= -bxw && dyw <= bxw && dyw >= -bxw) {
        st.n_wtl++; st.n_wtl_it += it0; if (it0 > st.n_wtl_max) st.n_wtl_max = it0;
        return;
      }
      double h; int fix_x;
      if (dxw > bxw)       { fix_x = 1; h = dxw - bxw; }
      else if (dxw < -bxw) { fix_x = 1; h = -bxw - dxw; }
      else if (dyw > bxw)  { fix_x = 0; h = dyw - bxw; }
      else                 { fix_x = 0; h = -bxw - dyw; }
      double d = 0.0;
      for (int t = 0; t < 64; t++) {
        double u = (double)(sm64(prng[i]) >> 11) * INV_2POW53;
        d = h * std::tan(M_PI * (u - 0.5));
        if (std::fabs(d) < 1.5e9) break;          // 截断重试：防 int32 溢出（概率 ~1e-5）
      }
      if (std::fabs(d) >= 1.5e9) d = 0.0;         // 64 次都撞截断：贴回投影点（概率 ~0）
      if (fix_x) {
        double nxv = (dxw > 0) ? (g.center + bxw) : (g.center - bxw);
        px[i] = (int)std::llround(nxv);
        double nyv = (double)py[i] + d;
        if (nyv > 2.0e9) nyv = 2.0e9; if (nyv < -2.0e9) nyv = -2.0e9;
        py[i] = (int)std::llround(nyv);
      } else {
        double nyv = (dyw > 0) ? (g.center + bxw) : (g.center - bxw);
        py[i] = (int)std::llround(nyv);
        double nxv = (double)px[i] + d;
        if (nxv > 2.0e9) nxv = 2.0e9; if (nxv < -2.0e9) nxv = -2.0e9;
        px[i] = (int)std::llround(nxv);
      }
    }
  };

  auto jump_one = [&](int i) -> bool {
    if (g.wtl) {
      // 原子读是读共享（写者极少），不会在核间乒乓，代价可忽略
      double RmW = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
      double bxw = RmW + Shared::WTL_MARGIN;
      double dxw = (double)px[i] - g.center, dyw = (double)py[i] - g.center;
      if (dxw > bxw || dxw < -bxw || dyw > bxw || dyw < -bxw) {
        unsigned long long c0 = __rdtsc();
        wtl_return(i);
        st.cy_wtl += __rdtsc() - c0;
      }
    }
    uint64_t rs = prng[i];
    bool last_jump = false;
    int guard = 0;
    for (;;) {
      double d, rho; int kk; uint64_t v1, v2;
      {   // d 与 kk 只取决于当前位置，在同一次 jump_one 的多次 seqlock 重试间不会变。
          // 提到重试循环外：每次重试只需重做那 7 次查表，不必重算 atan2/sqrt。
          // 注意不能提到更外层的链式跳跃循环外 —— 每次成功跳跃后 px/py 会变。
          // 计算结果与原版逐位等价。
        double dx = px[i] - center, dy = py[i] - center;
        d = std::sqrt(dx * dx + dy * dy);
        kk = (int)std::floor((std::atan2(dy, dx) + M_PI) * K / TWO_PI) % K;
        if (kk < 0) kk += K;
      }
      for (;;) {
        v1 = g.sver.load(std::memory_order_acquire);
        rho = 0.0;
        for (int j = 0; j < nJ; j++) {
          double v = d - g.S[(size_t)j * K + kk].load(std::memory_order_relaxed) - 1.0;
          double a = arc[j] * d;
          if (a < v) v = a;
          if (v > rho) rho = v;
        }
        v2 = g.sver.load(std::memory_order_acquire);
        if (v1 == v2 && !(v1 & 1)) break;
      }
      rho *= g.rhos;   // 判定实验开关：0 = 关扇区表，rbest 退化为纯金字塔净空（<=64，严格 WOS）
      // 扇区表 rho 是极松的下界（用的是 ±22° 扇区里的最大半径，那根最高的枝杈
      // 可能在 22° 开外），于是粒子明明还在几十格开外、rho 就 ≤4 了，白白去爬行。
      // 用粗粒度金字塔补一个"真实净空距离"下界：3x3 块全空 ⇒ 半径 2^m 的球内无团簇。
      // 两者都是合法下界，取 max 仍合法。
      double rpyr = 0.0;
      for (int l = NPLEV - 1; l >= 0; l--) {
        if (pyrClear(g, l, px[i], py[i])) { rpyr = (double)(1 << PYR_M[l]); break; }
      }
      double rbest = std::max(rho, rpyr);
      if (rbest > jump_thresh && (pfresh[i] || rejump)) {
        double phi = (double)(sm64(rs) >> 11) * INV_2POW53 * TWO_PI;
        double stp = rbest - jump_residue; if (stp < 0.0) stp = 0.0;
        int qx = (int)std::llround(px[i] + stp * std::cos(phi));
        int qy = (int)std::llround(py[i] + stp * std::sin(phi));
        if (qx >= 2 && qx <= Lm1 && qy >= 2 && qy <= Lm1 &&
            !occGet(g.occ, (size_t)(qy - 1) * L + (qx - 1))) {
          px[i] = qx; py[i] = qy; st.njump++;
          last_jump = true;
          if (++guard >= cap) break;
          continue;
        }
        st.nrej++; pfresh[i] = 0;
      } else {
        pfresh[i] = 0;
      }
      last_jump = false;
      break;
    }
    prng[i] = rs;
    return last_jump;
  };

  // 判死：出界检测从「每步 7 条向量指令」降级到「每轮 1 次标量判断」。
  // 可证明安全：粒子每轮带的 pR0 是出生时的 R_max，判死阈值是 nd > pR0 + 40，
  // 而网格边界在 L/2 ≈ 1.65×R_max 处 —— 粒子往外飘 40 格就死了，
  // 根本走不到需要飘 0.65×R_max 才到的边界。前提 L ≥ 2.2×R_max（本程序取 3.3×）。
  auto stale_check = [&](int i) -> bool {
    if (px[i] < 2 || px[i] > Lm1 || py[i] < 2 || py[i] > Lm1) return true;
    if (g.wtl) {
      // 方案B：无落伍淘汰，但保留 6R 杀伤圈（WtL 对数游走收敛所必需，见 wtl_return 注释）
      double ndx = px[i] - center, ndy = py[i] - center;
      double r6 = 6.0 * bits2d(g.Rmax_bits.load(std::memory_order_relaxed)) + 512.0;
      return (ndx * ndx + ndy * ndy > r6 * r6);
    }
    double ndx = px[i] - center, ndy = py[i] - center;
    double nd = std::sqrt(ndx * ndx + ndy * ndy);
    return nd > pR0[i] + 2.0 * gap * g.kill ||
           bits2d(g.Rmax_bits.load(std::memory_order_relaxed)) > pR0[i] + stale_tol * g.kill;
  };

  auto crawl_scalar = [&](int i) -> bool {
    for (int s = 0; s < shell_b; s++) {
      int dir = (int)(sm64(prng[i]) & 3);
      px[i] += DX4[dir]; py[i] += DY4[dir];
      st.nstep++;
      if (px[i] < 2 || px[i] > Lm1 || py[i] < 2 || py[i] > Lm1) return true;
      bool _hit;
      if (g.nob) {
        size_t _i0 = (size_t)(py[i] - 1) * L + (px[i] - 1);
        _hit = occGet(g.occ, _i0 - 1) || occGet(g.occ, _i0 + 1) ||
               occGet(g.occ, _i0 - L) || occGet(g.occ, _i0 + L);
      } else {
        _hit = bndGet(g.bw, (size_t)(py[i] - 1) * L + (px[i] - 1));
      }
      if (_hit) {
        if (touch_adhere(prng[i], px[i], py[i])) return true;
        return false;
      }
    }
    return false;
  };

  const __m512i ZERO  = _mm512_setzero_si512();
  const __m512i vNeg1 = _mm512_set1_epi32(-1);
  const __m512i vPos1 = _mm512_set1_epi32(1);
  const __m512i v1c   = _mm512_set1_epi32(1);
  const __m512i v2c   = _mm512_set1_epi32(2);
  const __m512i v3c   = _mm512_set1_epi32(3);
  const __m512i v31c  = _mm512_set1_epi32(31);
  const __m512i vLm1  = _mm512_set1_epi32(Lm1);
  const __m512i vLd32 = _mm512_set1_epi32(L / 32);   // L 恒为 32 的倍数
  alignas(64) int tx[16], ty[16];

  while (g.count.load(std::memory_order_relaxed) < N) {
    st.it++;

    if (tid == 0) {
      double el = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - g.t0).count();
      if (el - g.last_prog > 5.0) {
        g.last_prog = el;
        double Rp = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
        int cp = g.count.load(std::memory_order_relaxed);
        if (g.wtl)
          std::printf(" [进度] %d/%d (%.1f%%)  R=%.0f  %.0fs  WtL调用=%lld 平均迭代=%.1f 最大=%lld\n",
                      cp, N, 100.0 * cp / N, Rp, el,
                      g.n_wtl.load(),
                      g.n_wtl.load() ? (double)g.n_wtl_it.load() / g.n_wtl.load() : 0.0,
                      g.n_wtl_max.load());
        else
          std::printf(" [进度] %d/%d (%.1f%%)  R=%.0f  %.0fs\n",
                      cp, N, 100.0 * cp / N, Rp, el);
        std::fflush(stdout);
      }
    }

    double Rm = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
    int cnt = g.count.load(std::memory_order_relaxed);
    int T = (int)std::round(stale_tol * cnt / std::max(Rm, 1.0));
    T = std::min(6000, std::max(50, T));
    T = std::min(T, std::max(50, N - cnt + 50));
    int myT = std::max(WARP, T / nth);
    myT = (myT / WARP) * WARP;
    if (myT < WARP) myT = WARP;

    int m = std::min(myT - n, PMAX - n);
    unsigned long long c0 = __rdtsc();
    for (int q = 0; q < m; q++) {
      double th = (double)(sm64(sr) >> 11) * INV_2POW53 * TWO_PI;
      int nx, ny;
      if (g.wtl) {
        // 方案B：模糊环 2R~4R（消除薄环 snap 的 4 极偏差），允许出格，WtL 会拉回
        double rr = Rm * (2.0 + 2.0 * (double)(sm64(sr) >> 11) * INV_2POW53);
        nx = (int)std::llround(center + rr * std::cos(th));
        ny = (int)std::llround(center + rr * std::sin(th));
      } else {
        nx = (int)std::llround(center + (Rm + gap) * std::cos(th));
        ny = (int)std::llround(center + (Rm + gap) * std::sin(th));
        if (nx < 2) nx = 2; if (nx > Lm1) nx = Lm1;
        if (ny < 2) ny = 2; if (ny > Lm1) ny = Lm1;
      }
      int pid = g.next_pid.fetch_add(1, std::memory_order_relaxed);
      px[n] = nx; py[n] = ny; pR0[n] = Rm; pfresh[n] = 1;
      prng[n] = g.seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)pid)
                ^ 0xA5A5A5A5A5A5A5A5ULL;
      if (g.wtl) wtl_return(n);   // 计入 cy_spawn（发射块整体已计时，避免重复计入 cy_wtl）
      xr0[n] = (uint32_t)(sm64(sr) >> 32) ^ (uint32_t)pid;
      xr1[n] = (uint32_t)sm64(sr);
      xr2[n] = (uint32_t)(sm64(sr) >> 32);
      xr3[n] = (uint32_t)sm64(sr);
      n++;
    }
    st.cy_spawn += __rdtsc() - c0;
    if (n == 0) continue;

    for (int b = 0; b < n; ) {
      if (b + WARP <= n) {
        unsigned crawlmask = 0;
        unsigned long long c0 = __rdtsc();
        for (int k = 0; k < WARP; k++)
          if (!jump_one(b + k)) crawlmask |= 1u << k;
        st.cy_jump += __rdtsc() - c0;
        __mmask16 act = (__mmask16)crawlmask;
        c0 = __rdtsc();

        __m512i VX = _mm512_loadu_si512((const void*)(px.data() + b));
        __m512i VY = _mm512_loadu_si512((const void*)(py.data() + b));
        __m512i S0 = _mm512_loadu_si512((const void*)(xr0.data() + b));
        __m512i S1 = _mm512_loadu_si512((const void*)(xr1.data() + b));
        __m512i S2 = _mm512_loadu_si512((const void*)(xr2.data() + b));
        __m512i S3 = _mm512_loadu_si512((const void*)(xr3.data() + b));
        unsigned deadw = 0;

        for (int s = 0; s < shell_b && act; s++) {
          st.nstep += __builtin_popcount((unsigned)act);

          __m512i r   = xs128p512(S0, S1, S2, S3);
          __m512i dir = _mm512_and_si512(_mm512_srli_epi32(r, 30), v3c);
          __mmask16 m3 = _mm512_cmpeq_epi32_mask(dir, v3c);
          __mmask16 m2 = _mm512_cmpeq_epi32_mask(dir, v2c);
          __mmask16 m1 = _mm512_cmpeq_epi32_mask(dir, v1c);
          __mmask16 m0 = _mm512_cmpeq_epi32_mask(dir, ZERO);
          __m512i dx = _mm512_mask_blend_epi32(m3, ZERO, vNeg1);
          dx = _mm512_mask_blend_epi32(m2, dx, vPos1);
          __m512i dy = _mm512_mask_blend_epi32(m1, ZERO, vNeg1);
          dy = _mm512_mask_blend_epi32(m0, dy, vPos1);
          VX = _mm512_mask_add_epi32(VX, act, VX, dx);
          VY = _mm512_mask_add_epi32(VY, act, VY, dy);

          // ---- 位图 gather：word 下标 + word 内 bit 偏移，全 32 位 ----
          //   L ≡ 0 (mod 32)  ⇒  wordIdx = cym*(L/32) + (cxm>>5), bit = cxm&31
          //   这里的 clamp 只用来保证索引不越界（粒子理论上最多冲出边界 shell_b 格，
          //   但出界判死已挪到每轮末的标量 stale_check，见下）——不是物理判断。
          __m512i cxm = _mm512_sub_epi32(
              _mm512_min_epi32(_mm512_max_epi32(VX, v2c), vLm1), v1c);
          __m512i cym = _mm512_sub_epi32(
              _mm512_min_epi32(_mm512_max_epi32(VY, v2c), vLm1), v1c);
          __m512i wIdx = _mm512_add_epi32(
              _mm512_mullo_epi32(cym, vLd32), _mm512_srli_epi32(cxm, 5));
          __m512i bitp = _mm512_and_si512(cxm, v31c);
          __m512i bt;
          if (g.nob) {
            // 无 bnd：直接查 occ 四邻居。同行左右邻居与中心几乎总在同一字，
            // 上下邻居在相邻行同列 → 共 3 次字 gather（wL/wR 可能同字，wU/wD 可能同字）。
            __m512i cxL = _mm512_sub_epi32(cxm, v1c), cxR = _mm512_add_epi32(cxm, v1c);
            __m512i cyU = _mm512_sub_epi32(cym, v1c), cyD = _mm512_add_epi32(cym, v1c);
            __m512i wL = _mm512_i32gather_epi32(
                _mm512_add_epi32(_mm512_mullo_epi32(cym, vLd32), _mm512_srli_epi32(cxL, 5)),
                (const void*)occ32, 4);
            __m512i wR = _mm512_i32gather_epi32(
                _mm512_add_epi32(_mm512_mullo_epi32(cym, vLd32), _mm512_srli_epi32(cxR, 5)),
                (const void*)occ32, 4);
            __m512i wU = _mm512_i32gather_epi32(
                _mm512_add_epi32(_mm512_mullo_epi32(cyU, vLd32), _mm512_srli_epi32(cxm, 5)),
                (const void*)occ32, 4);
            __m512i wD = _mm512_i32gather_epi32(
                _mm512_add_epi32(_mm512_mullo_epi32(cyD, vLd32), _mm512_srli_epi32(cxm, 5)),
                (const void*)occ32, 4);
            __m512i any = _mm512_or_si512(_mm512_or_si512(
                _mm512_and_si512(_mm512_srlv_epi32(wL, _mm512_and_si512(cxL, v31c)), vPos1),
                _mm512_and_si512(_mm512_srlv_epi32(wR, _mm512_and_si512(cxR, v31c)), vPos1)),
                _mm512_or_si512(
                _mm512_and_si512(_mm512_srlv_epi32(wU, bitp), vPos1),
                _mm512_and_si512(_mm512_srlv_epi32(wD, bitp), vPos1)));
            bt = any;
          } else {
            __m512i w = _mm512_i32gather_epi32(wIdx, (const void*)bw32, 4);
            bt = _mm512_and_si512(_mm512_srlv_epi32(w, bitp), vPos1);
          }

          __mmask16 hit = _kand_mask16(
              _knot_mask16(_mm512_cmpeq_epi32_mask(bt, ZERO)), act);
          if (hit) {
            _mm512_store_si512((void*)tx, VX);
            _mm512_store_si512((void*)ty, VY);
            unsigned hm = (unsigned)hit;
            while (hm) {
              int k = __builtin_ctz(hm);
              hm &= hm - 1;
              if (touch_adhere(prng[b + k], tx[k], ty[k])) deadw |= (1u << k);
            }
            act = _kandn_mask16(hit, act);
          }
        }

        st.cy_crawl += __rdtsc() - c0;
        _mm512_storeu_si512((void*)(px.data() + b), VX);
        _mm512_storeu_si512((void*)(py.data() + b), VY);
        _mm512_storeu_si512((void*)(xr0.data() + b), S0);
        _mm512_storeu_si512((void*)(xr1.data() + b), S1);
        _mm512_storeu_si512((void*)(xr2.data() + b), S2);
        _mm512_storeu_si512((void*)(xr3.data() + b), S3);
        for (int k = 0; k < WARP; k++) {
          int i = b + k;
          bool dp = (deadw >> k) & 1u;
          if (!dp && stale_check(i)) dp = true;
          dead[i] = dp ? 1 : 0;
        }
        b += WARP;
      } else {
        int i = b;
        bool last_jump = jump_one(i);
        bool deadp = false;
        if (!last_jump) deadp = crawl_scalar(i);
        if (!deadp) deadp = stale_check(i);
        dead[i] = deadp ? 1 : 0;
        b++;
      }
    }

    {
      int w = 0;
      for (int i = 0; i < n; i++) {
        if (!dead[i]) {
          px[w] = px[i]; py[w] = py[i]; pR0[w] = pR0[i];
          pfresh[w] = pfresh[i]; prng[w] = prng[i];
          xr0[w] = xr0[i]; xr1[w] = xr1[i]; xr2[w] = xr2[i]; xr3[w] = xr3[i];
          w++;
        }
      }
      n = w;
    }
  }
}

static void linfit(const std::vector<double>& X, const std::vector<double>& Y,
                   double& slope) {
  size_t m = X.size(); double sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (size_t i = 0; i < m; i++) { sx += X[i]; sy += Y[i]; sxx += X[i]*X[i]; sxy += X[i]*Y[i]; }
  double den = m * sxx - sx * sx;
  slope = (std::fabs(den) < 1e-30) ? 0.0 : (m * sxy - sx * sy) / den;
}

static void fracdim_csv(const char* csvPath, double& D_A, double& D_B) {
  // 流式版 D 估计：与 fracdim 完全相同的两个估计器，数据从 CSV 读回。
  // pass1 求质心，pass2 同步做 D_A 抽样半径与 D_B 运行时累加器。
  FILE* f = std::fopen(csvPath, "rb");
  if (!f) { D_A = 0; D_B = 0; return; }
  char line[64];
  std::fgets(line, sizeof line, f);                       // header
  long long cnt = 0; double sx = 0, sy = 0;
  while (std::fgets(line, sizeof line, f)) {
    char* p = std::strchr(line, ',');
    if (!p) continue;
    *p = 0;
    sx += std::atoi(line); sy += std::atoi(p + 1); cnt++;
  }
  if (cnt < 100) { std::fclose(f); D_A = 0; D_B = 0; return; }
  double cx = sx / cnt, cy = sy / cnt;
  std::rewind(f);
  std::fgets(line, sizeof line, f);
  const long long CAP = 20000000;
  long long step = (cnt + CAP - 1) / CAP; if (step < 1) step = 1;
  std::vector<double> r; r.reserve((size_t)(cnt / step + 1));
  std::vector<int> Ns;
  for (int q = 0; q < 40; q++) {
    double t = (q == 0) ? 0.0 : (double)q / 39.0;
    double v = std::pow(10.0, std::log10(50.0) + t * (std::log10((double)cnt) - std::log10(50.0)));
    int iv = (int)std::llround(v);
    if (iv >= 50 && (Ns.empty() || iv != Ns.back())) Ns.push_back(iv);
  }
  std::vector<double> X, Y;
  double sx2 = 0, sy2 = 0, sxx = 0, syy = 0;
  size_t qi = 0; long long i = 0;
  while (std::fgets(line, sizeof line, f)) {
    char* p = std::strchr(line, ',');
    if (!p) { i++; continue; }
    *p = 0;
    double x = std::atoi(line), y = std::atoi(p + 1);
    if (i % step == 0) r.push_back(std::sqrt((x-cx)*(x-cx) + (y-cy)*(y-cy)));
    sx2 += x; sy2 += y; sxx += x*x; syy += y*y;
    long long mm = i + 1;
    if (qi < Ns.size() && mm == (long long)Ns[qi]) {
      double mx = sx2/mm, my = sy2/mm;
      double vg = sxx/mm - mx*mx + syy/mm - my*my;
      if (vg > 0) { X.push_back(std::log((double)mm)); Y.push_back(std::log(std::sqrt(vg))); }
      qi++;
    }
    i++;
  }
  std::fclose(f);
  std::sort(r.begin(), r.end());
  long long m = (long long)r.size();
  long long i1 = std::max(2LL, (long long)std::llround(0.05*m));
  long long i2 = std::min(m-1, (long long)std::llround(0.90*m));
  std::vector<double> LX, LY;
  for (long long k = i1; k <= i2; k++) { LX.push_back(std::log10(r[k])); LY.push_back(std::log10((double)(k+1))); }
  double sl = 0; linfit(LX, LY, sl);
  D_A = (std::fabs(sl) < 1e-12) ? 0.0 : sl;
  double sl2 = 0; linfit(X, Y, sl2);
  D_B = (std::fabs(sl2) < 1e-12) ? 0.0 : 1.0 / sl2;
}

static void fracdim(const std::vector<int>& px, const std::vector<int>& py,
                    double& D_A, double& D_B) {
  const long long cnt = (long long)px.size();
  if (cnt < 100) { D_A = 0; D_B = 0; return; }

  // ⚠ 内存说明：早期版本对 1e9 点要开 8GB 的 radii 数组 + 4×8GB 的前缀和数组（共 40GB），
  // 会在跑完 1e9 后的收尾阶段 bad_alloc 崩溃（55 分钟算力全废）。故两个估计器都改成 O(1) 内存：
  //   D_A：抽样到 ~2e7 点后排序（估计量与全量排序几乎一致，只是噪声略大）
  //   D_B：单遍遍历 + 运行时累加器，在采样点记录 Rg，不再存前缀和数组
  double cx = 0, cy = 0;
  for (long long i = 0; i < cnt; i++) { cx += px[i]; cy += py[i]; }
  cx /= cnt; cy /= cnt;

  // ---- D_A (mass-radius) ----
  {
    const long long CAP = 20000000;                  // 抽样上限，160 MB
    long long step = (cnt + CAP - 1) / CAP;
    if (step < 1) step = 1;
    std::vector<double> r;
    r.reserve((size_t)(cnt / step + 1));
    for (long long i = 0; i < cnt; i += step) {
      double dx = px[i] - cx, dy = py[i] - cy;
      r.push_back(std::sqrt(dx * dx + dy * dy));
    }
    std::sort(r.begin(), r.end());
    long long m = (long long)r.size();
    long long i1 = std::max(2LL, (long long)std::llround(0.05 * m));
    long long i2 = std::min(m - 1, (long long)std::llround(0.90 * m));
    std::vector<double> X, Y;
    for (long long i = i1; i <= i2; i++) {
      X.push_back(std::log10(r[i]));
      Y.push_back(std::log10((double)(i + 1)));
    }
    double sl = 0; linfit(X, Y, sl);
    D_A = (std::fabs(sl) < 1e-12) ? 0.0 : sl;
  }

  // ---- D_B (radius of gyration) ----
  {
    std::vector<int> Ns;
    for (int q = 0; q < 40; q++) {
      double t = (q == 0) ? 0.0 : (double)q / 39.0;
      double v = std::pow(10.0, std::log10(50.0) + t * (std::log10((double)cnt) - std::log10(50.0)));
      int iv = (int)std::llround(v);
      if (iv >= 50 && (Ns.empty() || iv != Ns.back())) Ns.push_back(iv);
    }
    std::vector<double> X, Y;
    double sx = 0, sy = 0, sxx = 0, syy = 0;
    size_t qi = 0;
    for (long long i = 0; i < cnt && qi < Ns.size(); i++) {
      double x = px[i], y = py[i];
      sx += x; sy += y; sxx += x * x; syy += y * y;
      long long mm = i + 1;
      if (mm == (long long)Ns[qi]) {
        double mx = sx / mm, my = sy / mm;
        double vg = sxx / mm - mx * mx + syy / mm - my * my;
        if (vg > 0) {
          X.push_back(std::log((double)mm));
          Y.push_back(std::log(std::sqrt(vg)));
        }
        qi++;
      }
    }
    double sl = 0; linfit(X, Y, sl);
    D_B = (std::fabs(sl) < 1e-12) ? 0.0 : 1.0 / sl;
  }
}

static void write_svg(const std::string& fn, const std::vector<int>& px,
                      const std::vector<int>& py, int L, double Rmax, double D) {
  FILE* f = std::fopen(fn.c_str(), "w");
  if (!f) return;
  int cnt = (int)px.size();
  int step = std::max(1, cnt / 250000);   // 采样点数：1e8 -> 40 万点，矢量图才有足够密度
  // ⚠ 关键：viewBox 必须裁到团簇外接框，且点径要按比例放大。
  // 早期版本 viewBox 跨整个 L、点径固定 1.6 视图单位 —— 当 L=80000 映射到 900px 时
  // 每点只有 0.018 像素，几乎所有查看器都会忽略 → 图看起来是空白的。
  double c = L / 2.0;
  double span = 2.0 * Rmax * 1.05;
  if (!(span > 0.0)) span = (double)L;
  double x0 = c - span * 0.5, y0 = c - span * 0.5;
  const double PXW = 1500.0;                  // 输出像素宽
  double dot = span / PXW * 1.30;             // 让每点约 1.3 像素
  std::fprintf(f, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
  std::fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"%.1f %.1f %.1f %.1f\" width=\"%d\" height=\"%d\">\n",
               x0, y0, span, span, (int)PXW, (int)PXW);
  std::fprintf(f, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"#ffffff\"/>\n",
               x0, y0, span, span);
  std::fprintf(f, "<g>\n");
  for (int i = 0; i < cnt; i += step) {
    double t = (cnt > 1) ? (double)i / (double)cnt : 0.0;   // 按到达顺序着色
    int r, g, b;
    if (t < 0.5) { double u = t / 0.5; r=(int)(25+15*u); g=(int)(60+90*u); b=(int)(140+30*u); }
    else         { double u = (t-0.5)/0.5; r=(int)(40+210*u); g=(int)(150+60*u); b=(int)(170-80*u); }
    std::fprintf(f, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"rgb(%d,%d,%d)\"/>\n",
                 (double)px[i], (double)py[i], dot, dot, r, g, b);
  }
  std::fprintf(f, "</g>\n");
  std::fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-family=\"sans-serif\" font-size=\"%.0f\" fill=\"#333\">DLA  N=%d  D=%.3f  R=%.0f</text>\n",
               x0 + span * 0.01, y0 + span * 0.03, span * 0.022, cnt, D, Rmax);
  std::fprintf(f, "</svg>\n");
  std::fclose(f);
}

// 当前可用物理内存（GB）。Windows 用 GlobalMemoryStatusEx；其他平台返回保守值。
static double avail_gib() {
#ifdef _WIN32
  MEMORYSTATUSEX ms;
  ms.dwLength = sizeof(ms);
  if (GlobalMemoryStatusEx(&ms))
    return (double)ms.ullAvailPhys / 1073741824.0;
#endif
  return 20.0;
}

int main(int argc, char** argv) {
#ifdef _WIN32
  SetConsoleOutputCP(CP_UTF8);
#endif
  if (!__builtin_cpu_supports("avx512f")) {
    std::printf(" !! 本机 CPUID 未暴露 AVX-512F，请用 dla_avx.exe（AVX2 版）。\n");
    return 1;
  }
  int N = 100000, L = 3600, mode = 0;
  unsigned long long seed = 20261012;
  if (argc > 1) N    = std::atoi(argv[1]);
  if (argc > 2) L    = std::atoi(argv[2]);
  if (argc > 3) seed = std::strtoull(argv[3], nullptr, 10);
  if (argc > 4) mode = std::atoi(argv[4]);
  std::string base = "dla_bmp";
  if (argc > 6 && argv[6][0] != '\0') base = argv[6];
  Shared g;
  g.cap     = (argc > 7) ? std::atoi(argv[7]) : 2;
  g.shell_b = (argc > 8) ? std::atoi(argv[8]) : 128;
  if (g.shell_b < 1) g.shell_b = 1;
  int nth = (int)std::thread::hardware_concurrency();
  if (nth < 1) nth = 1;
  if (argc > 9) nth = std::atoi(argv[9]);
  if (nth < 1) nth = 1;
  if (nth > 64) nth = 64;

  if (L <= 0) {
    double Rpred = 1.29 * std::pow((double)N, 0.542);   // 实测四点拟合
    L = ((int)(3.2 * Rpred) / 32 + 1) * 32;
    std::printf(" L 未给定，按 N 自动取 L=%d (预估 R_max≈%.0f)\n", L, Rpred);
  }
  // 强制 L 为 32 的倍数：使 wordIdx 可以纯 32 位计算（见文件头说明）
  if (L % 32) L = (L / 32 + 1) * 32;

  // ★ FIX(2026-12-07)：参数解析必须在【分配】和【内存预检】之前完成。
  //   原版把 argv[10..17] 放在 occ/bnd 分配之后解析，于是 g.nob 一直是默认 0：
  //   occ 与 bnd 都按全尺寸分配、内存预检恒按 L*L/4 估算 ⇒ 1e9 方案B（L=456736）
  //   被误判成 48.57 GB 直接退出（实测复现：退出码 1，什么都没跑）。
  if (argc > 10) g.K = std::atoi(argv[10]);
  if (g.K < 256) g.K = 256;
  if (g.K > 65536) g.K = 65536;
  if (argc > 11 && std::atof(argv[11]) > 0.0) g.jthr = std::atof(argv[11]);
  if (argc > 12 && std::atof(argv[12]) > 0.0) g.rreb = std::atof(argv[12]);
  if (argc > 13 && std::atof(argv[13]) >= 0.0) g.rhos = std::atof(argv[13]);
  if (argc > 14 && std::atof(argv[14]) > 0.0) g.kill = std::atof(argv[14]);
  if (argc > 15) g.wtl = (std::atoi(argv[15]) != 0);
  if (argc > 16) g.nob = (std::atoi(argv[16]) != 0);
  if (argc > 17 && std::atoll(argv[17]) > 0) STREAM_THRESHOLD = std::atoll(argv[17]);
  const bool STREAM = (N > STREAM_THRESHOLD);
  const int nJ = 7;

  // ---- L 是否够大：必须容纳 R_max + 判死余量 ----
  // "去掉每步出界检查"这个优化的前提是粒子永远够不到边界（判死半径 <= pR0+40），
  // 该前提只在 L 足够大时成立。L 取小了粒子会真的摸到边界，而 gather 索引已不做
  // 边界检查，会直接读出界 -> 段错误（原来就是这样，崩得毫无信息量）。
  // 这里在启动时就按实测标度 R_max ~= 1.29*N^0.542 预检，把人话错误提前。
  {
    double rpred = 1.29 * std::pow((double)N, 0.542);
    // 判据：L/2 必须 > R_max + 判死余量(50)。rpred 在 1e9 上只高估 0.16%（实测 97407 vs 97255），
    // 故取 5% 预测误差 + 50 格判死余量即可。别取 1.25 —— 那会把本来能跑的 L=209984 也误拦。
    double need  = rpred * 1.05 + 50.0;
    if ((double)L * 0.5 < need) {
      std::printf("\n [错误] L=%d 太小，装不下 N=%d 的团簇。\n", L, N);
      std::printf("   按实测标度 R_max ~= 1.29*N^0.542，预计 R_max ~= %.0f，\n", rpred);
      std::printf("   需要 L/2 >= %.0f，即 L >= %.0f（建议取 32 的倍数）。\n", need, need * 2.0);
      int sug = (int)(need * 2.0);
      sug = (sug / 32 + 1) * 32;
      std::printf("   最小可用 L=%d；想更宽裕可取 L=%d\n", sug, (int)(rpred * 3.2 / 32 + 1) * 32);
      std::printf("   （L 太小不只结果错——粒子会摸到网格边界导致段错误。）\n");
      return 2;
    }
  }

  {
    // ★ FIX(2026-12-07)：按 nob 真实占用估算（nob = 只有 occ，L*L/8），
    //   并把硬编码 20 GB 上限换成「本机当前可用物理内存 − 1.5 GB」。
    double bytes  = (double)L * (double)L / 8.0 * (g.nob ? 1.0 : 2.0);
    double out_gb = STREAM ? 0.0 : (double)N * 8.0;      // 非流式才有 px_out/py_out（2*N*4 B）
    double need_gb = (bytes + out_gb) / 1073741824.0;
    double avail   = avail_gib();
    std::printf(" 网格内存需求 %.2f GB  (%s) + 输出 %.2f GB | 当前可用物理内存 %.1f GB\n",
                bytes / 1073741824.0,
                g.nob ? "occ 1 比特/格 = L*L/8，已删 bnd"
                      : "occ + bnd 各 1 比特/格 = L*L/4",
                out_gb / 1073741824.0, avail);
    if (need_gb > avail - 1.5) {
      std::printf("\n !! 内存不够：本配置需 %.2f GB，可用 %.2f GB（已留 1.5 GB 安全余量）。\n",
                  need_gb, avail);
      std::printf("    建议：重启后不启动任何其他程序再跑；或减小 N / L。\n");
      return 1;
    }
  }

  g.L = L; g.Lm1 = L - 1; g.N = N; g.mode = mode;
  g.center = L / 2.0; g.seed = seed;
  // ★ occ 两种模式都必须分配（nob 时 occ 就是唯一的占据表，爬行直接查它）；
  //   bnd 只在非 nob 模式才分配 —— 这才是「删 bnd 省一半网格内存」的本意。
  {
    size_t cells = (size_t)L * L;
    size_t words = (cells + 31) / 32;
    g.occ = std::vector<std::atomic<uint32_t>>(words);   // 1 比特/格
    if (!g.nob) g.bw = std::vector<std::atomic<uint32_t>>(words);
  }
  g.S  = std::vector<std::atomic<double>>((size_t)g.K * nJ);
  g.surf.assign(g.K, 0.0);
  int ci = (int)g.center;
  size_t seed_i = (size_t)(ci - 1) * L + (ci - 1);
  occSet(g.occ, seed_i);
  {
    size_t tot = 0;
    for (int l = 0; l < NPLEV; l++) {
      int rowb = L >> PYR_M[l];                  // 每行块数（L 是 32 的倍数，整除）
      g.pyrRow[l] = rowb;
      g.pyrBase[l] = tot;
      tot += ((size_t)rowb * rowb + 31) / 32;
    }
    g.pyr = std::vector<std::atomic<uint32_t>>(tot);
    pyrSet(g, ci, ci);
  }
  if (!g.nob) {
  bndSet(g.bw, seed_i - L);
  bndSet(g.bw, seed_i + L);
  bndSet(g.bw, seed_i - 1);
  bndSet(g.bw, seed_i + 1);
  }
  if (STREAM) {
    std::string csv0 = base + ".csv";
    g.csvF = std::fopen(csv0.c_str(), "w");
    if (!g.csvF) { std::printf("[错误] 无法打开 %s\n", csv0.c_str()); return 1; }
    std::setvbuf(g.csvF, nullptr, _IOFBF, 1 << 24);
    std::fprintf(g.csvF, "x,y\n");
    std::fprintf(g.csvF, "%d,%d\n", ci, ci);          // 种子
    std::printf(" [流式] 坐标实时写入 %s（不占输出数组内存）\n", csv0.c_str());
  } else {
    g.px_out.assign(N, 0); g.py_out.assign(N, 0);
    g.px_out[0] = ci; g.py_out[0] = ci;
  }

  std::printf("==================================================\n");
  std::printf(" DLA AVX-512 + 位图边界表 | N=%d  L=%d  seed=%llu  mode=%d  线程=%d\n",
              N, L, seed, mode, nth);
  std::printf(" cap=%d shell=%d K=%d | warp=16 道 | bnd 1 比特/格（cache line 覆盖 512 格）\n",
              g.cap, g.shell_b, g.K);
  std::printf("==================================================\n");
  std::fflush(stdout);

  std::vector<TStat> tstats(nth);
  g.t0 = std::chrono::steady_clock::now();
  auto t0 = g.t0;
  {
    std::vector<std::thread> ths;
    ths.reserve(nth);
    for (int t = 0; t < nth; t++)
      ths.emplace_back(worker, std::ref(g), t, nth, std::ref(tstats[t]));
    for (auto& th : ths) th.join();
  }
  double el = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - t0).count();

  TStat s;
  for (auto& t : tstats) {
    s.it += t.it; s.njump += t.njump; s.nstep += t.nstep;
    s.nrej += t.nrej; s.n5s += t.n5s; s.n5c += t.n5c;
    s.n_wtl += t.n_wtl; s.n_wtl_it += t.n_wtl_it;
    if (t.n_wtl_max > s.n_wtl_max) s.n_wtl_max = t.n_wtl_max;
    s.cy_jump += t.cy_jump; s.cy_crawl += t.cy_crawl;
    s.cy_wtl += t.cy_wtl; s.cy_spawn += t.cy_spawn;
  }
  double Rmax = bits2d(g.Rmax_bits.load(std::memory_order_relaxed));
  double D_A = 0, D_B = 0;
  if (g.csvF) { std::fclose(g.csvF); g.csvF = nullptr; }
  if (STREAM) fracdim_csv((base + ".csv").c_str(), D_A, D_B);
  else        fracdim(g.px_out, g.py_out, D_A, D_B);

  std::printf(" 完成: %d 粒子 | %.2f s | %.0f 粒子/s\n",
              g.count.load(), el, g.count.load() / (el > 0 ? el : 1e-9));
  std::printf(" 轮 %lld | R_max %.1f | 跳跃 %lld (拒 %lld) | 单步 %lld\n",
              s.it, Rmax, s.njump, s.nrej, s.nstep);
  std::printf(" 粘附点 5x5 邻域平均占据数 %.2f  [分形应<5, 实心化会到 12+]\n",
              s.n5c > 0 ? (double)s.n5s / (double)s.n5c : 0.0);
  std::printf("--------------------------------------------------\n");
  std::printf(" 分形维数 D (mass-radius) = %.4f\n", D_A);
  std::printf(" 分形维数 D (回旋半径法)  = %.4f   [DLA 理论值 ~1.71]\n", D_B);
  if (g.wtl) {
    long long nw = g.n_wtl.load(), ni = g.n_wtl_it.load();
    long long nm = g.n_wtl_max.load();
    std::printf(" [WtL] 调用 %lld 次 | 总迭代 %lld | 平均 %.1f 次/调用 | 最大 %lld\n",
                nw, ni, nw ? (double)ni / nw : 0.0, nm);
  }
  std::printf("--------------------------------------------------\n");

  {
    unsigned long long tot = s.cy_jump + s.cy_crawl + s.cy_wtl + s.cy_spawn;
    if (tot)
      std::printf(" [耗时剖析] 跳跃 %.1f%% | 爬行 %.1f%% | WtL %.1f%% | 发射 %.1f%%  (核心秒合计 %.0f)\n",
                  100.0 * s.cy_jump / tot, 100.0 * s.cy_crawl / tot,
                  100.0 * s.cy_wtl / tot, 100.0 * s.cy_spawn / tot,
                  (double)tot / 3.0e9);
  }
  if (STREAM) {
    std::printf(" 坐标已保存(流式): %s.csv\n", base.c_str());
    std::printf(" 矢量图跳过（流式模式，用 render_ultra.py 出 PNG）\n");
  } else {
    std::string csv = base + ".csv";
    FILE* f = std::fopen(csv.c_str(), "w");
    if (f) {
      std::fprintf(f, "x,y\n");
      for (size_t i = 0; i < g.px_out.size(); i++)
        std::fprintf(f, "%d,%d\n", g.px_out[i], g.py_out[i]);
      std::fclose(f);
      std::printf(" 坐标已保存: %s\n", csv.c_str());
    }
    std::string svg = base + ".svg";
    write_svg(svg, g.px_out, g.py_out, L, Rmax, D_B);
    std::printf(" 矢量图已保存: %s\n", svg.c_str());
  }
  return 0;
}
