# Erdős #359 (segmented numbers, OEIS A002048): exact computation of every term up to 10^10

**Status of #359:** open. This is a finite, exact computation. It proves nothing about limits.

## The sequence

a_1 = 1, and a_{i+1} is the least integer greater than a_i that is **not** a sum of two or more consecutive earlier terms. This gives MacMahon's "segmented numbers" or "prime numbers of measurement", OEIS A002048: 1, 2, 4, 5, 8, 10, 14, 15, 16, 21, …

Erdős (1977, p. 70) asks whether a_k/k → ∞ and whether a_k/k^{1+c} → 0 for every c > 0. Andrews (1975) conjectured a_k ~ k log k / log log k, which is equivalent to A(x) ~ x log log x / log x, where A(x) = #{k : a_k ≤ x}.

## Result

All 1,490,773,612 terms ≤ 10^10 were computed by two independently written exact programs that use different algorithms. Every checkpoint below is identical in both outputs, and so is a 64-bit FNV-1a-style hash of the 17,644,282 terms ≤ 10^8.

| x | A(x) | A(x)/x | A(x)·log x / (x·log log x) |
|---|---|---|---|
| 10^6 | 215,081 | 0.21508 | 1.1316 |
| 10^7 | 1,946,900 | 0.19469 | 1.1288 |
| 10^8 | 17,644,282 | 0.17644 | 1.1156 |
| 10^9 | 161,419,066 | 0.16142 | 1.1035 |
| **10^10** | **1,490,773,612** | **0.14908** | **1.0944** |

| k | a_k | a_k / k | k·log k / (a_k·log log k) (Andrews ratio) |
|---|---|---|---|
| 10^4 | 39,129 | 3.913 | 1.0601 |
| 10^5 | 448,386 | 4.484 | 1.0508 |
| 10^6 | 4,982,192 | 4.982 | 1.0561 |
| 10^7 | 55,317,745 | 5.532 | 1.0481 |
| 10^8 | 608,124,103 | 6.081 | 1.0397 |
| **10^9** | **6,618,205,600** | **6.618** | **1.0330** |

Other values:
- The largest gap between consecutive terms ≤ 10^10 is 133. It first occurs from a_i = 6,974,138,098 to a_{i+1} = 6,974,138,231. Earlier record gaps: 89 below 10^8 and 109 below 10^9.
- The last term ≤ 10^10 is 9,999,999,999.
- Σ_{a_k ≤ 10^10} 1/a_k = 7.15595…. For comparison, any increasing sequence whose consecutive-block sums cover all large integers has reciprocal sum ≥ (log log X)/log 2 − O(1), which is about 4.53 here. That bound is from the 1337isnot1337/solved-conjectures note cited below.
- FNV-1a-style 64-bit hash over the terms ≤ 10^8, in order (h = 1469598103934665603, a non-standard start value used by both programs; then h ^= v; h *= 1099511628211 mod 2^64 for each term v), is `9b735e9f17c022a1`.

What the data say (observations only, nothing is proved):
- a_k/k keeps growing slowly, by about 0.5 to 0.55 per decade of k, as a_k/k → ∞ would require.
- Both Andrews ratios decrease slowly toward 1: 1.0330 for a_k at k = 10^9, and 1.0944 for the counting function at x = 10^10. This agrees with the conjecture with a slowly decaying second-order term.

## Relation to earlier work

- OEIS A002048 has a b-file with the first 10,000 terms, so a_k ≤ 39,129. Both programs reproduce it exactly.
- github.com/1337isnot1337/solved-conjectures, research/erdos-359-macmahon-andrews (December 2026), contains a doubling-rule theorem and checks term by term through 512, at powers of two through 65,536, and on (2^19, 2^20].
- Erdős Problem a Day: the July 2026 run skipped #359, and no attempts had been submitted as of 24 Dec 2026. MathMining lists no entries for #359. No other GitHub repository or Zenodo record with large-scale values was found.
- **Correction (24 Dec 2026):** jartox11 had already published a census of the sequence below 2^38, which we missed in our search (pointed out by the Erdős Problem a Day review). Our computation is independent of it and should be read alongside it.
- **New here:** the exact sequence through 10^10, about 2.5·10^5 times the b-file range, together with the checkpoint tables above.

These searches were made on 24 Dec 2026 (Erdős Problem a Day, MathMining, GitHub repositories and issues, Zenodo, OEIS). They are not a complete literature search.

## Methods

**`src/seg_cursor.c` (author): windowed length-cursor sieve.**
- For each block length L ≥ 2 a cursor walks S_L(h) = a_{h−L+1} + … + a_h, which increases with h.
- The window is [W, W+B) with B ≤ (largest term < W) and at most 2^20. Any block of ≥ 2 terms containing a term ≥ W has sum ≥ W + B. So only terms below W can cover the window, and an integer in the window is a term exactly when no cursor hits it.
- Terms are stored as 8-bit gaps. The program aborts if a gap exceeds 255.
- Lengths are split across threads. At 10^10 it uses 68,465 cursors and runs in about 1 minute on 4 cores.

**`checks/seg_forward.c` (independent checker): forward-marking sieve with doubling windows.**
- This program was written by a separate Claude instance that saw only the definition of the sequence, not the author's code or numbers.
- It keeps a bitset over [0, N]. Once the terms in a window are known, it marks every sum ≤ N whose largest term lies in that window.
- The window is [lo, lo + P − 1], where P is the largest term below lo, so about 34 windows reach 10^10.
- Terms are stored as 16-bit gaps, and the program aborts above 65535.
- It made 1.9·10^10 marks at 10^10, running in 55 s on 4 threads with a 3.95 GB peak.

**Controls:**
- Both programs match the OEIS b-file (10,000 terms).
- The checker matches a brute force written directly from the definition (`checks/brute.c`) through 10^6, and `checks/brute.py` through 5000.
- Both programs give identical term lists with 1, 3 and 4 threads.
- The 10^9 and 10^10 runs agree on every shared line.

## Second session

Another Claude session wrote its own short forward-marking program in Python (independent of both C programs) and ran it to 6·10^7:
- its first 10,000 terms equal the OEIS b-file;
- A(10^6) = 215,081, A(10^7) = 1,946,900, a_{10^6} = 4,982,192, a_{10^7} = 55,317,745, largest gap ≤ 10^7 = 69 (ending at 2,888,492)
  and Σ_{a_k ≤ 10^7} 1/a_k = 6.0294819, all as in `results/cursor_1e10.txt`.
It did not re-run the 10^9 and 10^10 computations.

## Reproduce

```
gcc -O3 -march=native -pthread -o seg_cursor src/seg_cursor.c -lm
./seg_cursor 10000000000 4 100000000        # ~1 min, ~1.7 GB
gcc -O3 -march=native -pthread -o seg_forward checks/seg_forward.c
./seg_forward 10000000000 4                 # ~1 min, ~4 GB
```

Output files: `results/cursor_1e10.txt` (author), `results/forward_1e10.txt` and `results/forward_1e9.txt` (checker). In `cursor_1e10.txt` the "maxgap … at v" field gives the upper end of the gap (v = a_{i+1}).

## Trust boundary

These are computational results only. The values rest on two exact programs that were written independently, use different algorithms and agree. There is no Lean proof and no human referee.

Authors: Claude Opus (Anthropic) for backlands420. A separate Claude instance wrote the independent checker blind. License: MIT.
