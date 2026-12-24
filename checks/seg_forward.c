// Segmented numbers (OEIS A002048) -- forward-marking sieve, doubling windows.
// a_1 = 1; a_{i+1} = least integer > a_i not equal to a sum of >=2 consecutive earlier terms.
//
// Invariant before processing window [lo, hi]: all terms < lo are known, and every sum of
// >=2 consecutive terms whose largest term is < lo has been marked in the bitset (if <= N).
// Let P = largest term < lo. Any sum involving an unknown term a_m >= lo has >= 2 terms, so
// it is >= a_m + a_{m-1} >= lo + P.  Hence with hi = lo + P - 1, x in [lo,hi] is a term iff
// x is unmarked.  After the scan, all sums whose largest term lies in the window are marked
// (in parallel; the target range [Tmin,N] is split into value chunks, each chunk owned by one
// thread at a time, so plain non-atomic bit ORs are safe).
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <sys/mman.h>
#include <time.h>
#include <sys/resource.h>

typedef uint16_t gap_t;
#define GAP_MAX 65535u

static uint64_t N;
static uint64_t *bits;
static gap_t *g;          // g[i] = a_i - a_{i-1}, a_0 = 0, 1-based
static uint64_t K;        // number of terms known
static uint64_t gcap;

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void *bigalloc(size_t bytes){
  void *p = mmap(NULL, bytes, PROT_READ|PROT_WRITE, MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE, -1, 0);
  if (p == MAP_FAILED){ perror("mmap"); exit(1); }
  madvise(p, bytes, MADV_HUGEPAGE);
  return p;
}

// ---- marking phase shared state
static uint64_t mk0, mk1, mv0;   // window term indices [mk0, mk1], mv0 = a_{mk0}
static uint64_t Tmin;            // min target
static int C;                    // number of chunks
static volatile int next_chunk;
static uint64_t total_marks;

static inline uint64_t chunk_lo(int c){
  unsigned __int128 span = (unsigned __int128)(N + 1 - Tmin);
  if (c <= 0) return Tmin;
  if (c >= C) return N + 1;
  // align interior boundaries to 64 so no two chunks share a bitset word (no data race)
  uint64_t b = (Tmin + (uint64_t)(span * (unsigned)c / (unsigned)C)) & ~63ull;
  return b < Tmin ? Tmin : b;
}

static void *worker(void *arg){
  (void)arg;
  uint64_t marks = 0;
  for(;;){
    int c = __atomic_fetch_add(&next_chunk, 1, __ATOMIC_RELAXED);
    if (c >= C) break;
    uint64_t Tc = chunk_lo(c), Tn = chunk_lo(c+1);   // targets in [Tc, Tn)
    if (Tc >= Tn) continue;
    uint64_t k = mk0, vk = mv0;
    // init: largest j <= k-1 with sum_{j..k} >= Tc, or j = 1 if none.
    uint64_t j = k, vj = vk, W = vk;
    do { vj -= g[j]; j--; W += vj; } while (j > 1 && W < Tc);
    for(;;){
      if (W >= Tc){
        uint64_t cur = W, idx = j, vi = vj;
        while (cur < Tn){
          bits[cur >> 6] |= 1ull << (cur & 63);
          marks++;
          if (idx == 1) break;
          vi -= g[idx]; idx--; cur += vi;
        }
      }
      if (k == mk1) break;
      k++; vk += g[k]; W += vk;
      while (j < k - 1 && W - vj >= Tc){ W -= vj; j++; vj += g[j]; }
    }
  }
  __atomic_fetch_add(&total_marks, marks, __ATOMIC_RELAXED);
  return NULL;
}

int main(int argc, char **argv){
  if (argc < 2){ fprintf(stderr, "usage: %s N [threads] [dumpfile]\n", argv[0]); return 1; }
  N = strtoull(argv[1], NULL, 10);
  int T = argc > 2 ? atoi(argv[2]) : 4;
  FILE *dump = argc > 3 ? fopen(argv[3], "w") : NULL;
  double t0 = now();

  size_t words = N / 64 + 2;
  bits = bigalloc(words * 8);
  gcap = N / 2 + 1000000;              // generous bound (verified below)
  g = bigalloc((gcap + 2) * sizeof(gap_t));

  // statistics
  uint64_t nextx = 10, nextk = 10;
  const uint64_t HASHLIM = 100000000ull;
  uint64_t h = 1469598103934665603ull;
  uint64_t maxgap = 0, maxgap_at = 0;
  printf("N = %llu\n", (unsigned long long)N);

  // term 1
  K = 1; g[1] = 1; uint64_t last = 1;
  h ^= 1; h *= 1099511628211ull;
  if (dump) fprintf(dump, "1\n");
  uint64_t lo = 2, P = 1;
  double tscan = 0, tmark = 0;
  while (lo <= N){
    uint64_t hi = lo + P - 1; if (hi > N) hi = N;
    double ts = now();
    uint64_t k0 = K + 1;
    // scan [lo, hi] for unmarked integers
    for (uint64_t x = lo; x <= hi; ){
      uint64_t w = ~bits[x >> 6] >> (x & 63);
      if (w == 0){ x = (x | 63) + 1; continue; }
      x += __builtin_ctzll(w);
      if (x > hi) break;
      // new term x
      // report A(10^e) for powers passed
      while (nextx < x && nextx <= N){ printf("A(%llu) = %llu\n", (unsigned long long)nextx, (unsigned long long)K); nextx *= 10; }
      uint64_t d = x - last;
      if (d > GAP_MAX){ fprintf(stderr, "ABORT: gap %llu exceeds gap_t\n", (unsigned long long)d); return 2; }
      if (d > maxgap){ maxgap = d; maxgap_at = last; }
      K++;
      if (K > gcap){ fprintf(stderr, "ABORT: term capacity exceeded\n"); return 2; }
      g[K] = (gap_t)d; last = x;
      if (x <= HASHLIM){ h ^= x; h *= 1099511628211ull; }
      if (K == nextk){ printf("a(%llu) = %llu\n", (unsigned long long)K, (unsigned long long)x); fflush(stdout); nextk *= 10; }
      if (dump) fprintf(dump, "%llu\n", (unsigned long long)x);
      x++;
    }
    tscan += now() - ts;
    uint64_t k1 = K;
    if (k1 >= k0){
      uint64_t v0 = last; // compute a_{k0}
      for (uint64_t i = k1; i > k0; i--) v0 -= g[i];
      uint64_t tmin = v0 + (v0 - g[k0]);
      if (tmin <= N){
        double tm = now();
        mk0 = k0; mk1 = k1; mv0 = v0; Tmin = tmin;
        uint64_t span = N + 1 - Tmin;
        C = 16 * T;
        uint64_t nwin = k1 - k0 + 1;
        // keep chunks big enough when few terms; at least T chunks
        if ((uint64_t)C > span) C = (int)span;
        if (C < 1) C = 1;
        (void)nwin;
        next_chunk = 0;
        pthread_t th[64];
        for (int i = 0; i < T; i++) pthread_create(&th[i], NULL, worker, NULL);
        for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
        tmark += now() - tm;
        fprintf(stderr, "window [%llu,%llu] terms %llu..%llu  marks so far %llu  t=%.1fs\n",
          (unsigned long long)lo, (unsigned long long)hi, (unsigned long long)k0, (unsigned long long)k1,
          (unsigned long long)total_marks, now() - t0);
      }
    }
    P = last; lo = hi + 1;
  }
  while (nextx <= N){ printf("A(%llu) = %llu\n", (unsigned long long)nextx, (unsigned long long)K); nextx *= 10; }
  printf("total terms <= N: %llu, last term %llu\n", (unsigned long long)K, (unsigned long long)last);
  printf("max gap = %llu, first at a_i = %llu (a_{i+1} = %llu)\n", (unsigned long long)maxgap,
         (unsigned long long)maxgap_at, (unsigned long long)(maxgap_at + maxgap));
  printf("FNV1a64(terms <= 1e8) = %016llx (%llu)\n", (unsigned long long)h, (unsigned long long)h);
  struct rusage ru; getrusage(RUSAGE_SELF, &ru);
  printf("time %.1fs (scan %.1fs, mark %.1fs), marks %llu, maxRSS %.2f GB\n", now()-t0, tscan, tmark,
         (unsigned long long)total_marks, ru.ru_maxrss/1048576.0);
  if (dump) fclose(dump);
  return 0;
}
