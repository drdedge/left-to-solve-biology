# 124 constant-GC DNA codewords for A_4^GC(12, 8, 6)

**Claimed certified interval:** `["124", "208"]`, i.e.

$$124 \le A_4^{\mathrm{GC}}(12, 8, 6) \le 208.$$

This improves the Gaborit-King (2010) lower bound for the untouched primary-table cell $(n, d, w) = (12, 8, 6)$ from **118** (`118v`, Montemanni-Smith) to **124** (+6 codewords, +5.1%). While `owhs/DNA_GC_codes_2026` does not list `GC_n12_d8` directly, its entry `GCRC_n12_d8` reports `A_4^{GC,RC}(12,8,6) >= 62`; taking that code together with its reverse complements gives an implicit constant-GC lower bound of **`2 * 62 = 124`**. Thus this submission **ties `owhs`'s implicit bound of `124`** with a genuinely distinct non-RC code (minimum reverse-complement distance `4 < 8`, maximal in all `3,784,704` weight-6 words). No open pull request checked at preparation time targets `A_4^GC(12, 8, 6)`.

## Method

### Lower bound (`>= 124`)

`run.py` embeds an explicit list of 124 distinct DNA codewords of length $n = 12$ over $\{A, C, G, T\}$, each containing exactly $w = 6$ symbols in $\{C, G\}$, with minimum pairwise Hamming distance at least $d = 8$.

The code is a union of 14 orbits (sizes `[12, 12, 12, 12, 12, 12, 12, 12, 6, 6, 6, 6, 2, 2]`, sum 124) under an order-24 group $G = \langle g_1, g_2, g_3 \rangle$ of GC-preserving Hamming isometries:

- $g_1$: rotate coordinates `0..5` right by 1 and coordinates `6..11` left by 1;
- $g_2$: swap the two 6-coordinate halves and exchange `A<->C`, `T<->G` (preserving total GC-weight 6 because $n = 2w$);
- $g_3$: Watson-Crick complement `A<->T`, `C<->G` (without reversal).

The code is not derived from a reverse-complement code: its minimum reverse-complement distance is 4 (strictly less than 8). It partitions into 62 distinct GC-patterns with pairwise pattern Hamming distances in `{4, 6, 8, 12}` (zero pairs at distance 2), carrying one complementary pair `{b, ~b}` on each pattern. Exact word-level scanning over all 3,784,704 length-12 words of GC-weight 6 confirms it is maximal (0 compatible words remain).

### Upper bound (`<= 208`)

`run.py` verifies King's (2003) exact integer Plotkin-and-pigeonhole chain using zero floating-point arithmetic:

1. **Base case $A_4^{\mathrm{GC}}(10, 8, 4) \le 12$:** If a code of size $M \ge 13$ existed, any 13-word subcode would satisfy $13 \cdot 12 \cdot 8 \le 13^2 \cdot 10 - \sum_{i=1}^{10} (a_i^2 + t_i^2 + c_i^2 + g_i^2)$. At each coordinate with $s_i$ letters in $\{C,G\}$ and $13 - s_i$ in $\{A,T\}$, the agreeing-pair count is at least $g(s_i) = \mathrm{hsq}(s_i) + \mathrm{hsq}(13 - s_i)$ where $\mathrm{hsq}(k) = \lfloor k/2 \rfloor^2 + \lceil k/2 \rceil^2$. `run.py` checks exhaustively that $\mathrm{hsq}$ achieves the minimum of $a^2 + b^2$ for $a + b = k$ ($0 \le k \le 13$) and that $g$ is discretely convex on $[0, 13]$. Subject to $\sum s_i = 4 \cdot 13 = 52$, the balanced allocation (eight coordinates at $s_i = 5$, two at $s_i = 6$) gives minimum agreement $8 \cdot 45 + 2 \cdot 43 = 446$, yielding the strict contradiction $1248 > 1690 - 446 = 1244$.
2. **Pigeonhole step 1:** In any $(11, 8, 5)$ code of size $M$, total GC symbols equal $5M$ across $2 \cdot 11 = 22$ `(position, letter in {C,G})` pairs; deleting a most frequent pair yields a $(10, 8, 4)$ code of size at least $\lceil 5M/22 \rceil \le 12$, hence $M \le \lfloor 264/5 \rfloor = 52$.
3. **Pigeonhole step 2:** In any $(12, 8, 6)$ code of size $M$, total GC symbols equal $6M$ across $2 \cdot 12 = 24$ `(position, letter in {C,G})` pairs; deleting a most frequent pair yields a $(11, 8, 5)$ code of size at least $\lceil 6M/24 \rceil \le 52$, hence $M \le 4 \cdot 52 = 208$.

## Verification

`run.py` uses only the Python standard library (`json`), zero floating-point operations, and explicit `ValueError` checks (immune to `python3 -O`). It verifies all 124 words (uniqueness, length, alphabet, exact GC-weight 6, all $\binom{124}{2} = 7626$ pairwise Hamming distances $\ge 8$), checks exact closure under $G = \langle g_1, g_2, g_3 \rangle$, verifies the upper bound chain, and prints `["124", "208"]` on the final line. Expected runtime is under 0.1 seconds.

Folder named `drdedge-1/` to match the repository's `--author drdedge` folder-naming rule (paired with `drdedge-2/` for `A_4^GC(18, 14, 9)`).
