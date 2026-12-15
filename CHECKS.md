# Exact checks for the sawtooth model

Run **python verify.py** from this directory with Python 3.9 or later.
The ten tests use only the standard library, integer arithmetic and rational
numbers. A failure gives a nonzero exit status. No sample is random.

## Why the first coordinate uses doubled denominators

The first unjustified step in a shortcut to the joint limit would be to
remove the factor two from $Y_{2d}$ while keeping the second coordinate
at the same $k$. Dividing a uniform real point on a common period of length
$2M$ by two gives a uniform point on a period of length $M$. This proves
the marginal equality for finite sums with $d\mid M$. The change also
affects the other coordinate and the fractional part of the point.

There is a quantitative obstruction. Write $X_c=\sum_d c(d)Y_d$,
$h(e)=1/e$ and $b_*(2d)=b(d)$ with $b_*$ zero on odd indices. The
covariance on a full common period with independent uniform $U$ is

$$
\mathbb E(Y_dY_e)=\frac{\gcd(d,e)^2}{12de}.
$$

For odd $d,m$, set $e=2^a m$. Weighting by $h(e)$ gives a geometric
sequence in $a$ of ratio $1/4$. Its terms with $a\ge1$ sum to one
third of the term with $a=0$. Replacing $d$ by $2d$ halves the first
term and doubles all later terms. Summing, using the $L^2$ convergence
in the paper, gives

$$
\operatorname{Cov}(X_{b_*},X_h)
=\frac{1/2+2/3}{1+1/3}\operatorname{Cov}(X_b,X_h)
=\frac78\operatorname{Cov}(X_b,X_h).
$$

The last covariance is strictly positive by the displayed kernel and
the nonnegative weights. The two couplings therefore differ. The
manuscript retains $b_*$ as $w_1$.

## What the tests compare

### Transfer and normalization

* **crt** compares inversion modulo $q$ with inversion modulo $d$ and
  the affine formula in $F_d$. It uses every $1\le k<q$ and
  $1\le d<2q$ coprime to $q$ for seven primes up to 43.
* **covariances** enumerates one period for $1\le d,e\le16$. It checks
  the discrete covariance $(\gcd(d,e)^2-1)/(3de)$ and integrates the
  quadratic product of the two affine ramps exactly by Simpson's rule.
  At cell endpoints it uses the one-sided limits within that cell.
* **dilation** checks factorization at odd primes, the $7/8$ ratio by
  geometric summation, and the normalization $A\sum_d b(d)/(2d)=1$
  with both sides of the Euler product restricted to primes $3$ through
  $13$. Omitting the two gives a normalized slope of magnitude two.
* **totient_identity** computes $\varphi(n)$ by counting coprime
  residues. It compares $\sum_{n\le x}\varphi(n)/x$ with the finite
  Möbius expansion for $x=j/3$, $1\le j<130$, $3\nmid j$. The common
  infinite term $3x/\pi^2$ cancels algebraically.

### Conditioning and Fourier coefficients

* **conditional_fourier** fixes $a=[H]_d$ and enumerates $h=a+dj$,
  $0\le j<Q$, for $Q=p,p^2$, $p=3,5,7,11$, $1\le d\le13$ prime
  to $p$, and every $a$. The zero mode is $F_d(a)/Q$. For every
  $1\le z<p$, setting $X=\exp(-2\pi i/p)$, it checks

$$
(1-X^{zd})\sum_{j=0}^{Q-1}F_{Qd}(a+dj)X^{z(a+dj)}=2X^{za}.
$$

  After clearing denominators and reducing powers modulo $p$, the
  difference vanishes at $X$ exactly when all $p$ coefficients agree,
  by $\Phi_p(X)=1+X+\cdots+X^{p-1}$. Dividing the sum by $Q$ gives
  the normalized coefficient.
* **frequency_matrix** computes the sums $\sum_{j\mid d}w_i(d)/d$
  divided by their respective $j=1$ values. Only the local factors
  at 2 and 3 survive for $j=1,2,3,4$. The geometric tails are summed
  exactly. Rows $1,2,4$ in manuscript column order have determinant
  $1/12$. Adjoining the undilated weight $b$ and row 3 also gives
  an invertible matrix.
* **private_primes** averages four-factor products over all lifts
  after fixing each possible common outside residue. It checks $F$
  and $Y$ at $U=2/5$, including a private square, two private primes
  in one factor and a prime shared by two factors.
* **marked_local_factor** enumerates local exponent tuples in
  $\{0,1,2\}^{2r}$ at $p=7,11$ for $r=1,2,3$. It compares the direct
  marked sum with the binomial expansion by occupied indices. An
  exponent $e$ in a single occupied index earns the factor $p^{-e}$.

### Moving moduli and progression averages

* **aligned_drift** checks each retained difference $\Delta/d$ and
  both signed weighted sums for $(q_1,q_2,B)=(13,73,5),(61,181,6)$
  and $(29,449,7)$. The bias sum uses a common normalization with $A$
  factored out. Replacing $A_q$ by $A$ is a separate estimate.
* **progression_average** compares the average of
  $-\psi(k\overline d/q)$ over $k=L,2L,\ldots,NL$ with its exact
  decomposition. Write $N=\lfloor(q-1)/L\rfloor$, $g=(d,L)$,
  $m=d/g$, $s=N\bmod m$ and $t=-(L/g)q^{-1}\bmod m$.
  Complete cycles give the model mean $(g-1)/(2d)$. The correction is

$$
\frac{s(m-1)-2\sum_{j=1}^s[tj]_m}{2mN}
+\frac{q-L(N+1)}{2dq}.
$$

  The first term comes from the incomplete cycle and the second from
  averaging $k/q$. The tests use $q=101,257,1009$, $L=2,6,12,60$
  and $1\le d\le39$.

These are finite checks of the inputs to the proofs. Uniform estimates,
passage to infinite series, characteristic function decay and tail bounds
require the analytic arguments in the paper.
