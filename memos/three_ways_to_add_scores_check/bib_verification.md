# Citation check, 2026-12-14

One citation, in `memos/summary_degrees_that_are_not_whole_numbers.qmd`.
An AI assistant introduced it.

key: besicovitch1940
claim: Besicovitch, A. S. (1940). On the linear independence of fractional
  powers of integers. Journal of the London Mathematical Society, s1-15(1),
  3-6.
sources: crossref (DOI 10.1112/jlms/s1-15.1.3), openalex (W2050306584)
level: L4 for the metadata. Title, author, year, journal, volume, issue, and
  pages agree in both sources.
L5: reached on 2026-12-14 from the article itself. Jake downloaded it through
  the University of Illinois. A copy is in
  ~/repos/combined_stephenson_tests/Literature/besicovitch1940_linear_independence.pdf,
  which git in that repository ignores. Theorem 2 (p. 4): let a_i = b_i p_i,
  where p_1, ..., p_s are different primes and b_1, ..., b_s are positive
  integers not divisible by any of these primes. Let x_i be a positive real
  root of x^{n_i} - a_i = 0. If P is a polynomial with rational coefficients
  of degree at most n_i - 1 in each x_i, then P(x_1, ..., x_s) vanishes only
  if all its coefficients vanish. Corollary 1 (p. 6) states the case a_i =
  p_i: a polynomial P(p_1^{1/n_1}, ..., p_s^{1/n_s}) with rational
  coefficients, not all zero, cannot vanish, with the same limit on degrees
  (footnote on p. 4). Mordell (1953), Pacific Journal of Mathematics 3:
  625-630, DOI 10.2140/pjm.1953.3.625, restates Theorem 2 in the same form on
  p. 625.
use in the memo: Corollary 1 with n_i = q. Then the products of
  p_i^{k_i/q} with 0 <= k_i < q are linearly independent over the rationals.
  The q-th root of a whole number with no q-th power as a factor is one such product.
  Different such numbers give different products. So sums of
  whole-number multiples of those roots are equal exactly when the multiples
  of each root add to the same total.
action: accepted. The memo cites Corollary 1 on p. 6 of the original.
