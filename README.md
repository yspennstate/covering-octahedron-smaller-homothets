# Covering the octahedron by smaller homothets: the least total ratio is four

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24756486

For a convex body S in R^d let g_d(S, n) be the infimum of the sum of |t_i| over all coverings of S by n homothets
t_i S + x_i with 0 < |t_i| < 1. A conjecture of Soltan asserts that the sum of the t_i is at least d for coverings by
positive homothets, and determining g_3(S, n) for the octahedron is Problem 4 of a published list of problems on
homothetic coverings. For the regular octahedron O we show that g_3(O, n) = 4 for every n >= 6, and that no covering
exists with fewer than six copies. The bound "sum of |t_i| >= 4" holds for finite or countable families that cover
only the boundary of O. A finite family of total ratio exactly four covering the boundary consists of six copies, one
at each vertex, of ratios 1 - a_1, 1 - a_1, 1 - a_2, 1 - a_2, 1 - a_3, 1 - a_3 with a_1 + a_2 + a_3 = 1, placed on the
axes; so the infimum is attained only for n = 6.

Contents

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `code/check_octahedron.py` (output `code/octahedron_checks.txt`): tests the estimates of Section 2 and the covers of
  Theorem 1.1(b) in exact rational arithmetic, for balls whose centres and radii lie on finite grids. It also tests
  constructions for powers of the ratios that the paper does not use. No proof in the paper depends on it. It uses only
  the Python 3 standard library and runs in under a second: `python code/check_octahedron.py`.
