// Erdős #359 / OEIS A002048 (segmented numbers): a_1 = 1, a_{i+1} = least integer > a_i
// that is not a sum of two or more consecutive earlier terms.
// Windowed "length-cursor" sieve: for each block length L >= 2 a cursor walks the sums
// S_L(h) = a_{h-L+1} + ... + a_h in increasing order (they increase with h).
// Window [W, W+B) with B <= (largest term < W): any block of >= 2 terms containing a term >= W
// has sum >= W + (largest term < W) >= W + B, so only terms < W matter for the window.
// Terms are stored as uint8 gaps (abort if a gap exceeds 255).
// Usage: ./seg X [threads] [hashlimit]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

typedef uint64_t u64;
static u64 X; static int T = 1;
static uint8_t *gap; static u64 K = 0, cap;   // terms a_1..a_K, gap[k] = a_k - a_{k-1}, a_0 = 0
static u64 lastv = 0;
typedef struct { u64 h, t, vh, vt, S; } cur_t;   // block a_{t+1..h}, vh=a_h, vt=a_t, S=sum
static cur_t *cur; static u64 ncur = 0, curcap = 0; // cursor i is length L = i+2
static u64 P = 0, PL = 0;  // P = prefix sum of first (ncur+2) terms candidate tracking
#define BMAX (1u<<20)
static uint64_t *wb[64];   // per-thread window bitsets
static u64 W, B;

static void addterm(u64 v){
  if (K + 1 >= cap){ fprintf(stderr,"cap\n"); exit(1); }
  u64 g = v - lastv; if (g > 255){ fprintf(stderr,"gap %llu > 255 at %llu\n",(unsigned long long)g,(unsigned long long)v); exit(2);}
  K++; gap[K] = (uint8_t)g; lastv = v;
}

typedef struct { int id; } targ;
static pthread_barrier_t bar1, bar2; static volatile int done = 0;
static void work(int id){
  uint64_t *b = wb[id]; u64 nw = (B + 63) / 64; memset(b, 0, nw * 8);
  u64 end = W + B;
  for (u64 i = id; i < ncur; i += T){
    cur_t c = cur[i];
    while (c.S < end){
      if (c.S >= W){ u64 o = c.S - W; b[o >> 6] |= 1ull << (o & 63); }
      if (c.h + 1 > K) break;
      c.h++; c.vh += gap[c.h]; c.S += c.vh;
      c.t++; c.vt += gap[c.t]; c.S -= c.vt;
    }
    cur[i] = c;
  }
}
static void *thr(void *a){ int id = ((targ*)a)->id;
  for(;;){ pthread_barrier_wait(&bar1); if (done) return 0; work(id); pthread_barrier_wait(&bar2);} }

int main(int argc, char **argv){
  X = strtoull(argv[1],0,10); if (argc > 2) T = atoi(argv[2]);
  u64 hashlim = argc > 3 ? strtoull(argv[3],0,10) : 1000000;
  cap = (u64)(X * (X >= 100000000ull ? 0.19 : 0.40)) + 1000000; gap = malloc(cap); if(!gap){fprintf(stderr,"oom\n");return 1;}
  for (int i = 0; i < T; i++) wb[i] = aligned_alloc(64, BMAX/8);
  // checkpoints
  u64 nextx = 10, nextk = 10; double recip = 0; u64 maxg = 0, maxgat = 0;
  uint64_t fnv = 1469598103934665603ull; u64 fnvcnt=0;
  addterm(1); recip += 1.0; fnv ^= 1; fnv *= 1099511628211ull; fnvcnt=1;
  u64 prefix_next_L_sum; // sum of first (ncur+2) terms, used to open new cursors
  pthread_t th[64]; targ ta[64];
  pthread_barrier_init(&bar1,0,T); pthread_barrier_init(&bar2,0,T);
  for (int i = 1; i < T; i++){ ta[i].id = i; pthread_create(&th[i],0,thr,&ta[i]); }
  W = 2;
  // prefix sums of first m terms for opening cursors: track via a running pointer
  u64 pm = 0, pmS = 0, pmV = 0; // first pm terms, sum pmS, a_pm = pmV
  printf("# X=%llu threads=%d\n",(unsigned long long)X,T);
  while (W <= X){
    B = lastv < BMAX ? lastv : BMAX; if (W + B > X + 1) B = X + 1 - W; if (B == 0) B = 1;
    // open cursors for lengths L = ncur+2 whose minimal sum (first L terms) < W+B
    for(;;){
      u64 L = ncur + 2; if (L > K) break;
      while (pm < L){ pm++; pmV += gap[pm]; pmS += pmV; }
      if (pmS >= W + B) break;
      if (ncur == curcap){ curcap = curcap ? 2*curcap : 1024; cur = realloc(cur, curcap*sizeof(cur_t)); }
      cur[ncur].h = L; cur[ncur].vh = pmV; cur[ncur].t = 0; cur[ncur].vt = 0; cur[ncur].S = pmS; ncur++;
    }
    pthread_barrier_wait(&bar1); work(0); pthread_barrier_wait(&bar2);
    for (int i = 1; i < T; i++){ u64 nw=(B+63)/64; for (u64 j=0;j<nw;j++) wb[0][j] |= wb[i][j]; }
    for (u64 o = 0; o < B; o++){
      if (!((wb[0][o>>6] >> (o&63)) & 1)){
        u64 v = W + o; u64 g = v - lastv;
        if (g > maxg){ maxg = g; maxgat = v; }
        addterm(v); recip += 1.0/(double)v;
        if (v <= hashlim){ fnv ^= v; fnv *= 1099511628211ull; fnvcnt++; }
        if (K == nextk){ double k=(double)K; printf("K %llu a_K %llu a_K/K %.6f andrews %.6f\n",(unsigned long long)K,(unsigned long long)v, v/k, k*log(k)/(v*log(log(k)))); nextk *= 10; }
      }
      u64 x = W + o;
      while (x == nextx){ printf("X %llu A(X) %llu A/X %.8f recip %.9f maxgap %llu at %llu\n",(unsigned long long)x,(unsigned long long)K,(double)K/x,recip,(unsigned long long)maxg,(unsigned long long)maxgat); fflush(stdout); nextx *= 10; }
    }
    W += B;
  }
  done = 1; pthread_barrier_wait(&bar1);
  printf("END X %llu K %llu last %llu cursors %llu fnv(terms<=%llu, n=%llu) %016llx\n",(unsigned long long)X,(unsigned long long)K,(unsigned long long)lastv,(unsigned long long)ncur,(unsigned long long)hashlim,(unsigned long long)fnvcnt,(unsigned long long)fnv);
  if (argc > 4){ FILE *f = fopen(argv[4],"w"); u64 v=0; for (u64 k=1;k<=K;k++){ v+=gap[k]; fprintf(f,"%llu %llu\n",(unsigned long long)k,(unsigned long long)v);} fclose(f); }
  return 0;
}
