# A 65,536-leaf tanglegram with minimum 1,073,634,992

This proves γ(65536) ≥ 1,073,634,992. The point interval in claim.json is
the exact minimum for the emitted witness. The maximum over all witnesses
remains open. The power-of-two formula in the problem gives 1,073,463,296,
so the gain over that formula is 171,696 crossings.

Both trees share Newick L_and_R. Left leaf x matches matching[x] (zero-based).

This construction at height 16 builds on the digital matching of
NickPlaysCrypto, woud420's complementary levels, the Walsh shift method
of #260, the character construction of #414 and the paired spectra idea
of #513 in lefttosolve-bio/left-to-solve-biology. See also #294 and
Czabarka, Liu and Székely, https://arxiv.org/abs/2307.04309, equation (5).
The tables and the verifier here are generated from scratch.

## Why separate levels suffice

Number bits from the most significant starting at zero. At step t set
d=15-t. Given the d-bit prefix u of x and t-bit prefix v of y, define
y[t] as x[d] XOR the table bit at (u,v), transposing when d>t.
For any fixed prefixes with lengths adding to 16, there is exactly one
matched leaf. Indeed the known right bits recover the remaining left bits
in increasing left index order, since every required left prefix is
already known. With shorter combined lengths every cell has equal
population by extending one prefix. With longer lengths it has at most one.

At a pair of internal nodes, count pairs of matching edges separated by
both splits. In natural order their agreements minus disagreements equal
the determinant of the two-by-two child counts. Flipping either node
negates this number. These classes partition all pairs by their two
lowest common ancestors. When d+t<15 all four counts are equal, and when
d+t>15 at most one edge is present. At equality the counts form the
identity or exchange matrix by the XOR rule. Its determinant is the table
sign. Each level therefore interacts with exactly one opposite level.
All block maxima can be attained simultaneously, exchanging row and column
roles for transposes. The minimum is half the total number of pairs minus
half the maximum signed sum. Each block occurs twice.

## Exact block bounds

For fixed row signs the best column signs give the sum of absolute
column dot products. The code checks that each proposed layout attains
the corresponding bound.

* For 1 to 8 rows all sign columns occur equally often modulo global
  negation. Flipping rows permutes these classes.
* For 16 rows translating the 11-bit column index by XOR flips the rows
  according to their character labels. Global negation fixes row zero
  positive, and the 11 unit labels let us fix the next 11 independently.
  All 16 assignments to the remaining four signs are tested.
* For 32 rows split the signs into two 16-vectors. Pair Walsh columns
  from the two halves and include both relative signs. Each pair contributes
  |a+b|+|a-b|=2 max(|a|,|b|). If the first half wins j times, its terms
  sum to at most top[j], the largest sum of j absolute coefficients across
  every sign vector up to negation. The other terms contribute at most
  top[16-j]. Enumeration gives maximum combined sum 84. Pairing the two
  maximizing lists in opposite order attains this, checked by direct
  dot products. The 32 columns repeat 32 times.
* For 64 and 128 rows repeat the Walsh matrix of order 64. Its columns
  are orthogonal by cancellation in a differing bit. Thus the transform
  of any 64 signs has squared norm 4096 and absolute sum at most 512 by
  Cauchy-Schwarz. Partition the rectangle into 64 by 64 tiles and add
  these bounds. Repeating the signs given by the three disjoint bit
  products attains equality in each tile.

The eight scores are 32768, 16384, 12288, 8960, 6480, 5376, 4096, 4096.
As a separate check the program constructs both leaf ranks from actual
node flips and counts inversions with a Fenwick tree. All counts use
unbounded Python integers.
