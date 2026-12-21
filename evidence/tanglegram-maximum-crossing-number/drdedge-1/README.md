# Crossing bounds for tanglegrams with 22–25 leaves

This submission builds directly on [RiverMint78's PR #135](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/135)
(`RiverMint78-1`, head commit `5c0bac12e01682fae7efbbbd6bafeed69dac3a27`). All four
witnesses, the exact crossing-number computation, the universal upper-bound
derivation, and the claimed interval `{"interval": ["93", "93"]}` are preserved
verbatim from `RiverMint78-1`. The only change in `run.py` fixes the output
contract gap noted in desk review `17171`: stdout now explicitly prints both
trees `L` and `R` (in both Newick and parent-array forms) and the leaf matching
for every witness before the final interval line.

The last line certifies the exact minimum over all layouts of the 22-leaf
witness in `WITNESSES[22]`, giving crt(T) = 93. This establishes γ(22) ≥ 93,
where γ(n) is the largest tanglegram crossing number on n leaves. The maximum
remains open. The preceding lines give the four witness minima, their trees
and matchings, and the bounds on γ(n) derived here.

| Leaves | Exact crossing number of the witness | Upper bound on γ(n) |
| ---: | ---: | ---: |
| 22 | 93 | 102 |
| 23 | 100 | 112 |
| 24 | 111 | 124 |
| 25 | 119 | 134 |

Later submissions reported stronger bounds. [PR #307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307)
gives upper bounds of 99, 109, 121 and 132, respectively.
[PR #335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) reports
a 23-leaf witness with 102 crossings, and [PR #256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256)
reports witnesses with 118 and 126 crossings at 24 and 25 leaves. The table
above records only what this program verifies.

The witnesses were found by `RiverMint78` in PR #135, extending the 21-leaf
example in [t-choudhury's PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130),
which in turn builds on [jaykobdetar's 20-leaf example in PR #52](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/52).
In PR #135, `RiverMint78` grafted the new matched leaf at every pair of
vertices, then tested rooted interchanges and label swaps, evaluating remaining
pairs exactly.

## Output format

Before the final line `{"interval": ["93", "93"]}`, `run.py` prints one JSON
record per witness (`n` = 22, 23, 24, 25) containing:

- `leaves`, `witness_crossing_number`, `maximum`, and `elimination_width`
  (unchanged from `RiverMint78-1`);
- `L_newick` and `R_newick`: rooted binary Newick strings ending with `;`,
  using leaf labels `0` through `n - 1`;
- `L_parent` and `R_parent`: parent arrays of length `2n - 1`, where indices
  `0..n-1` are the leaves labeled `0..n-1`, indices `n..2n-2` are internal
  nodes in post-order, and `-1` marks the root (`2n - 2`);
- `matching`: the list of pairs `[[0, 0], [1, 1], ..., [n - 1, n - 1]]`,
  matching leaf index `i` of `L` to leaf index `i` of `R`.

## Exact witness verification

Each tree is given by nested binary pairs with integer leaf labels. Match equal
labels across the trees. For a pair of matching edges, the two leaf orders can
change only through the flips at the two respective lowest common ancestors.
Give each internal node a sign for its flip. Group the pairs by the two lowest
common ancestors and let M have one signed entry per pair of ancestors. A pair
contributes +1 if its two orders agree in the reference layouts, and −1
otherwise. If the flip signs on the two trees are s and t, the number of
noncrossing pairs minus crossing pairs is sᵀMt. The minimum crossing count is
therefore half the difference between the total number of pairs and the
maximum signed sum.

The program begins with a two-variable integer table for each nonzero matrix
entry. When it removes a flip variable, it sums every table that depends on
that variable and takes the maximum of its two values for each assignment
of the other variables in the sum. Replacing the summed tables by that one
table preserves the maximum over all uneliminated variables. The final
constant gives the exact maximum. Both orientations of each witness are
checked. The largest table has at most nine binary variables.

## Upper bound for every pair of tree shapes

This uses the determinant-sum and independent-sign argument in [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), relaxing the columns independently and minimizing the resulting bound over all right-tree shapes.

Fix an internal vertex of the right tree. Color the leaves of its two child
subtrees red and blue, with totals a and b. Each internal vertex of the left
tree combines two count vectors (r₁,b₁) and (r₂,b₂). Its matrix entry in
this column is their determinant, up to an overall sign. Write g₁ and g₂
for their coordinate gcds and g for the gcd after adding them. If the
determinant vanishes, the nonzero vectors share a primitive direction
and g = g₁ + g₂. If it is nonzero, both gcds are positive and the absolute
determinant is at least g₁g₂ ≥ g₁ + g₂ − 1 ≥ g₁ + g₂ − g.
Summing these inequalities over the left tree telescopes. Each colored
leaf contributes one, giving absolute column mass at least a + b − gcd(a,b).

Choose independent fair flip signs on the left and then optimize every
right flip to obtain the sum of absolute column sums. For an integer
coefficient of magnitude k, replacing k times a fair sign by a sum of k
independent fair signs can only reduce the expected absolute value. The
replacement is centered and supported in [−k,k], so this follows from
the chord bound for the convex absolute-value function. The expected
absolute value W(m) of an m-step simple symmetric walk is nondecreasing
by convexity. Thus the expected contribution of the column is at least
W(a+b−gcd(a,b)). Some sign assignment attains at least the total
expectation. The program uses the exact binomial expression for W and
minimizes the sum over right-tree shapes recursively by their two child
sizes. This yields the upper endpoints in the table.

All arithmetic uses Python integers or rational fractions. The verifier
uses the standard library and no external data.
