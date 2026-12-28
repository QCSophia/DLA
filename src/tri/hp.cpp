#include "index.hpp"
#include <cpuid.h>
#include <immintrin.h>
bool available() {
  unsigned a, b, c, d;
  if (!__get_cpuid(1, &a, &b, &c, &d) || !(c & bit_OSXSAVE) || !(c & bit_AVX))
    return false;
  unsigned lo, hi;
  asm volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
  return (lo & 0xe6) == 0xe6 && __get_cpuid_count(7, 0, &a, &b, &c, &d) &&
         (b & bit_AVX512F);
}
#include <psapi.h>
U peak() {
  PROCESS_MEMORY_COUNTERS c{};
  need(GetProcessMemoryInfo(GetCurrentProcess(), &c, sizeof(c)),
       "memory query");
  return c.PeakWorkingSetSize;
}
#include <omp.h>
#include "stream.hpp"
struct Stats { U jumps=0,local=0,returns=0,batches=0,steps=0,reject=0,attempts=0; };
struct alignas(64) Trial {
  Stats stats;
  U draws=0;
  P end;
  vector<int> cells; vector<U> emptyBits;
  exception_ptr error;
};
constexpr int side = 8192;
int cell(P p) {
  unsigned x=p.a+Index::R, y=p.b+Index::R;
  return x>=2*Index::R || y>=2*Index::R ? -1 : int((((x>>3)*262144ULL+(y>>3))*11400714819323198485ULL)>>38);
}
int main(int argc, char **argv) try {
  if (argc < 2 || string(argv[1]) == "--help") {
    cout << "TRI-HP-SCALE grow --seed U64 --n 1..4000000000 --wos 1 --wtl 1 "
            "--threads 14 --avx512 1 --out DIR\n";
    return 0;
  }
  need(string(argv[1]) == "grow");
  auto opt = args(argc, argv, " --seed --n --out --wos --wtl --threads --avx512 ");
  auto flag = [&](string k) {
    need(opt[k] == "0" || opt[k] == "1", k);
    return opt[k] == "1";
  };
  bool wos = flag("--wos"), wtl = flag("--wtl"), simd = flag("--avx512"),
       hw = available();
  if (!hw && simd)
    cerr << "AVX512_UNAVAILABLE; scalar fallback\n";
  U seed = num(opt.at("--seed")), n = num(opt.at("--n"));
  need(n && n <= 4000000000ULL, "target range");
  U threads=num(opt.at("--threads"));
  need(threads>=1 && threads<=14,"threads 1..14");
  omp_set_dynamic(0);
  omp_set_num_threads(int(threads));
  int actual=0;
  #pragma omp parallel
  {
    #pragma omp single
    actual=omp_get_num_threads();
  }
  need(actual==int(threads),"thread count mismatch");
  fs::path d = opt.at("--out");
  safe(d);
  need(!fs::exists(d) || fs::is_empty(d), "nonempty output");
  fs::create_directories(d);
  auto start = Clock::now();
  Index grid;
  U maxDraws=0, maxDrawId=0;
  U retries=0, discarded=0;
  vector<unsigned char> dirty(side*side);
  vector<int> touched;
  U jumps = 0, local = 0, returns = 0, batches = 0, steps = 0, reject = 0,
    attempts = 0;
  // Local WOS: uniform angle bins. Q >= 0.75 * max(a^2,b^2).
  constexpr int angles = 16384;
  vector<P> jump(Index::levels * angles);
  double radius[Index::levels];
  for (int i = 0; i < Index::levels; i++) {
    radius[i] = rt * .5 * (8 << i) - 2;
    for (int k = 0; k < angles; k++) {
      double phi = tau * (k + .5) / angles;
      jump[i * angles + k] =
          project(radius[i] * cos(phi), radius[i] * sin(phi));
    }
  }
  auto tmp = d / "points.part", path = d / "points.csv";
  safe(tmp);
  safe(path);
  ofstream out(tmp, ios::binary);
  out.exceptions(ios::badbit | ios::failbit);
  out << header << "0,0,0,0,0,0,0,0,0\n";
  grid.put({});
  I h = 0;
  auto progress = [&](U count) {
    out.flush();
    double t = chrono::duration<double>(Clock::now() - start).count();
    ostringstream o;
    o << setprecision(12)
      << "{\"model\":\"TRI-HP-EXPERIMENTAL-MT14-R36-4B\",\"seed\":\"" << seed
      << "\",\"completed\":" << count
      << ",\"rng_id_bits\":" << Stream::idBits << ",\"rng_draw_bits\":" << Stream::drawBits
      << ",\"max_committed_draws\":" << maxDraws << ",\"max_draw_id\":" << maxDrawId
      << ",\"threads\":" << actual << ",\"retries\":" << retries << ",\"discarded\":" << discarded << ",\"target\":" << n
      << ",\"seconds\":" << t << ",\"peak_bytes\":" << peak()
      << ",\"tiles\":" << grid.allocated << ",\"csv_bytes\":" << out.tellp()
      << ",\"Rmax\":" << sqrt(h) << ",\"wos_jumps\":" << jumps
      << ",\"local_jumps\":" << local << ",\"wtl_returns\":" << returns
      << ",\"avx512_batches\":" << batches << ",\"updates\":" << steps
      << ",\"attempts\":" << attempts << ",\"rejected\":" << reject
      << ",\"avx512_supported\":" << hw << ",\"wos\":" << wos
      << ",\"wtl\":" << wtl << ",\"avx512_requested\":" << simd << "}\n";
    cout << o.str() << flush;
    return o.str();
  };
  auto walk = [&](Trial &t, U id, int L, bool trace) {
    t.cells.clear(); t.emptyBits.clear(); t.stats={};
    auto &[jumps,local,returns,batches,steps,reject,attempts]=t.stats;
    Stream m{seed,id};
    int K=8*L, last=-1;
    I limit=I(K)*K;
    P p;
    bool hit = false;
    do {
      double dist=(2+2*unit(m()))*L, theta=tau*unit(m());
      p=project(dist*cos(theta),dist*sin(theta));
      ++attempts;
      int crawl = 0;
      while (q(p) <= limit) {
        if(trace) {
          int block=cell(p);
          if(block>=0 && block!=last) t.cells.push_back(last=block);
        }
        int state = grid.state(p);
        need(state != 2, "occupied walker");
        if (state == 1) {
          hit = true;
          break;
        }
        ++steps;
        if (crawl) {
          --crawl;
          p = p + D[direction(m, reject)];
          continue;
        }
        double r = sqrt(q(p)), x = X(p), y = Y(p);
        if (wtl && r > 2.6 * L) {
          double line = L + 2., s = (r - line) * tan((unit(m()) - .5) * tau);
          if (isfinite(s) && line * line + s * s < (K - 1.) * (K - 1.)) {
            P t = project((line * x - s * y) / r, (line * y + s * x) / r);
            if (q(t) > I(L + 1) * (L + 1) && q(t) < q(p)) {
              p = t;
              returns++;
              continue;
            }
          }
        }
        if (wos) {
          double rad = min(r - L - 2, K - r - 1);
          if (r < 1.5 * L + 8) {
            int i;
            if (simd && hw) {
              i = grid.vectorLevel(p);
              ++batches;
            } else
              i = grid.scalar(p);
            // Occupied bits never clear. Only the highest empty level can
            // change the answer (nested 3x3 dilation).
            if(trace && i>=0) {
              int a=clamp(p.a+Index::R,0,2*Index::R-1)>>grid.shift[i];
              int b=clamp(p.b+Index::R,0,2*Index::R-1)>>grid.shift[i];
              t.emptyBits.push_back(grid.token(i,a,b));
            }
            if (i >= 0 && radius[i] > rad && radius[i] + 1 <= K - r) {
              p = p + jump[i * angles + (m() >> 50)];
              ++jumps;
              ++local;
              continue;
            }
          }
          if (rad >= 2) {
            double phi = tau * unit(m());
            p = project(x + rad * cos(phi), y + rad * sin(phi));
            ++jumps;
            continue;
          }
        }
        crawl = 7;
        p = p + D[direction(m, reject)];
      }
    } while (!hit);
    t.draws=m.used;
    t.end=p;
  };
  constexpr int capacity=168;
  vector<Trial> pool(capacity);
  for(U base=1;base<n;) {
    int L=scale(h);
    int len=int(min<U>(n-base,threads==1 ? 1 : min<U>(capacity,14+base/300)));
    for(int k:touched) dirty[k]=0;
    touched.clear();
    // Read-only snapshot. Barrier precedes any grid mutation.
    #pragma omp parallel for schedule(dynamic,1) if(len>1)
    for(int j=0;j<len;j++) {
      try { walk(pool[j],base+j,L,len>1); }
      catch(...) { pool[j].error=current_exception(); }
    }
    for(int j=0;j<len;j++) {
      if(scale(h)!=L) { discarded+=len-j; break; }
      U id=base++;
      auto &t=pool[j];
      if(t.error) rethrow_exception(t.error);
      if(j && (any_of(t.cells.begin(),t.cells.end(),[&](int k){return dirty[k];}) ||
               any_of(t.emptyBits.begin(),t.emptyBits.end(),[&](U k){return grid.hit(k);}))) {
        ++retries;
        walk(t,id,L,false);
      }
      if(t.draws>maxDraws){maxDraws=t.draws; maxDrawId=id;}
      P p=t.end;
      auto mark=[&](P v){int k=cell(v); if(k>=0 && !dirty[k]) {dirty[k]=1; touched.push_back(k);} };
      mark(p); for(P v:D) mark(p+v);
      U a0=attempts,s0=steps,r0=reject;
      jumps+=t.stats.jumps; local+=t.stats.local; returns+=t.stats.returns;
      batches+=t.stats.batches; steps+=t.stats.steps; reject+=t.stats.reject;
      attempts+=t.stats.attempts;
    int c = countN(grid, p);
    need(c > 0 && !grid.has(p), "bad contact");
    grid.put(p);
    h = max(h, q(p));
    out << id << ',' << p.a << ',' << p.b << ',' << h << ',' << c << ','
        << attempts - a0 << ',' << attempts - a0 - 1 << ',' << steps - s0 << ','
        << reject - r0 << '\n';
    U count = id + 1;
    if (count < n && (count == 10000 || count == 50000 || count % 1000000 == 0))
      progress(count);
  }
  }
  auto summary = progress(n);
  out.close();
  need(MoveFileExW(tmp.c_str(), path.c_str(), MOVEFILE_WRITE_THROUGH),
       "rename output");
  save(d / "manifest.json", summary);
} catch (exception &e) {
  cerr << e.what() << endl;
  return 2;
}
