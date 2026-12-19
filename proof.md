# How many travelling waves or short relative periodic orbits can cover a pipe-flow ensemble?

## Scope

I give necessary conditions for a finite library to pass two tests at a specified Reynolds number. One concerns approach frequency after arbitrary rotations and axial translations. The other concerns recovery of the joint fluctuations of amplitudes in Fourier bands. Both conditions account for an entire relative periodic orbit as a single library member. The second also has a nonnegative factorization obstruction that can be quadratically stronger in dimension than the ordinary rank bound, even with error and nonzero orbit lengths.

The bounds apply to an empirical distribution, including held-out direct simulation snapshots. They do not assume that the unknown orbits have already been found. They do require a length budget for relative periodic orbits. They establish no universal scaling in Reynolds number and certify no new Navier–Stokes solution.

## Measurable quantities

Take the fixed-mass-flux velocity field in a periodic circular pipe, subtract a common rotation- and translation-invariant reference such as the laminar flow and use the kinetic-energy norm. Write $H$ for this real Hilbert space of perturbations. Let $G$ be the two-torus of azimuthal rotations and axial shifts acting isometrically. In cylindrical components, fields can be decomposed into orthogonal real Fourier blocks, combining opposite frequency pairs. No discrete symmetry is imposed.

Choose mutually orthogonal $G$-invariant blocks with projections $P_j$, $1\le j\le d$. For example one block can collect all radial functions and vector components of one frequency pair. Define

$$
a(u)=(\|P_1u\|,\ldots,\|P_du\|),\qquad
C=\mathbb E[a(u)a(u)^\top].
$$

This *uncentered* statistic includes the band energies on the diagonal and joint amplitudes off the diagonal. It differs from the ordinary velocity second moment. One can work with velocities themselves or normalize each nonzero perturbation to unit norm **before** defining both distances and statistics, in which case one studies shapes. In either convention

$$
\|a(u)-a(v)\|_2\le d_G(u,v):=\min_{g\in G}\|u-gv\|.
$$

This follows by invariance, the reverse triangle inequality in each block and orthogonality. Write $T_r(C)$ for the sum of eigenvalues in decreasing order after the first $r$, taking it to be zero when $r\ge d$. Write $\|\cdot\|_*$ for the trace norm.

A library member has a closed feature curve $a(u_i(t))$ of length $\ell_i$. A relative periodic solution closes in these features because its endpoint is a group transform of its start. A travelling or rotating wave has length zero. One may use an upper bound on length in the group quotient, since the feature map is contractive. In particular an integrated speed bound is valid, including one obtained by subtracting instantaneous group tangents before taking the norm. Indeed the first-order displacement by any infinitesimal group transform gives an upper bound on the feature derivative. For normalized states use the derivative of the normalized perturbation. A chord sum on a sparse time grid generally gives a lower bound on length and cannot simply replace a certified upper bound.

## Two necessary inequalities

Let there be $K$ members, take any positive integers $m_i$ and put $R=\sum_i m_i$. Each integer sets a sampling resolution for the test. Each orbit counts once in $K$.

**Statistics.** Let a library distribution assign mass $w_i$ to member $i$ with arbitrary conditional time or phase weights, all nonnegative. Suppose its amplitude second moment $\widetilde C$ satisfies $\|C-\widetilde C\|_*\le\epsilon$. Then

$$
T_R(C)\le\epsilon+\sum_i\frac{w_i\ell_i^2}{12m_i^2}. \tag{1}
$$

More strongly, $C$ lies within that same trace distance of a sum of $R$ matrices $z_jz_j^\top$ with $z_j$ entrywise nonnegative. The nonnegative restriction is essential for the example below.

**Visits.** Suppose a fraction $p$ of the target distribution lies within distance $\delta$ in $d_G$ of the library and $\|a(u)\|\le B$ almost surely. Write $p_i$ for the total probability assigned to member $i$ among these visits, counting a state near multiple members only once. Then

$$
T_R(C)\le (1-p)B^2+\sum_i p_i
\left(\delta+\frac{\ell_i}{\sqrt{12}m_i}\right)^2. \tag{2}
$$

No relation between $p_i$ and $w_i$ is required. A distribution-free replacement for $(1-p)B^2$ on a finite record is the integral of the largest $1-p$ fraction of the squared feature norms with their original weights.

In particular, if all $\ell_i\le L$, choose all $m_i=m$. Define the data-dependent effective rank $r(\eta)=\min\{r\ge0:T_r(C)\le\eta\}$. Then

$$
K\ \ge\ \max_{m\ge1}
\left\lceil \frac{r(\epsilon+L^2/(12m^2))}{m}\right\rceil. \tag{3}
$$

For the visit test, whenever $D_m=\delta+L/(\sqrt{12}m)<B$,

$$
p\le\min\left(1,\frac{B^2-T_{mK}(C)}{B^2-D_m^2}\right). \tag{4}
$$

For example, in a family of pipe simulations at increasing Reynolds number, suppose $r(2\epsilon)\ge R_0(\mathrm{Re})$ and the candidate orbits have lengths bounded by $L(\mathrm{Re})$. Then (3) gives at least $R_0(\mathrm{Re})/\max(1,\lceil L(\mathrm{Re})/\sqrt{12\epsilon}\rceil)$ members for accuracy $\epsilon>0$. This is a conditional scaling test with both inputs measurable. Long orbits can evade a wave-only count.

## Proof

On each nonconstant closed feature curve take $m_i$ equally spaced centers in arclength with a uniform random starting offset. For each fixed phase, its squared distance to the nearest center in arclength has expectation $\ell_i^2/(12m_i^2)$ by integrating the square over a centered interval of width $\ell_i/m_i$. The Euclidean distance is no larger. Repeated points or pauses can use their own arclength parameters. Constant curves use a single center.

For (1), integrate this estimate over the prescribed library distribution and select offsets with total squared cost at most the expectation. In each cell replace the feature vectors by their conditional mean. This cannot raise the squared cost. The difference between the original second moment and the compressed one is the weighted sum of within-cell covariance matrices, positive semidefinite with trace equal to the squared cost. Its trace norm is therefore bounded by that cost. The compressed moment has the asserted nonnegative factors, the cell means multiplied by square roots of the cell masses. The trace-norm triangle inequality gives the stronger assertion. Any rank at most $R$ approximation with that error implies (1) by projecting off its range. The lost trace is at least $T_R(C)$ by the variational characterization of the top eigenvalue sum.

For (2), fix a nearest library point for each visit with measurable tie breaking, or work with successively closer finite nets and take limits. The distance between its features and those of the target is at most $\delta$. Use the random centers above. The root expected squared distance from the target features to the assigned center is at most $\delta+\ell_i/(\sqrt{12}m_i)$ by the triangle inequality in mean square. Approximate unvisited features by zero. For any realization of the centers the span has dimension at most $R$, so the squared error averaged over targets is at least $T_R(C)$. Taking expectations proves the claim. The visit inequality concerns proximity at individual times. Dynamical shadowing over an interval imposes additional conditions.

## A robust obstruction beyond ordinary rank

The classical completely positive rank literature gives a lower bound of $\lfloor d^2/4\rfloor$ via bipartite structure. For background see [Bomze, Schachinger and Ullrich](https://optimization-online.org/wp-content/uploads/2014/06/4392.pdf). Here is a quantitative version that survives nonzero error and admits the short-orbit substitution in (1).

Let $d=2q$ with $q\ge2$. Take the uniform ensemble of $q^2$ unit amplitude vectors $(e_i+e_{q+j})/\sqrt{2}$, $1\le i,j\le q$. Its matrix is

$$
C_*=\frac{1}{2q}
\begin{pmatrix} I&J/q\\J/q&I\end{pmatrix},
$$

where $J$ is the $q$-by-$q$ all-ones matrix. This has ordinary rank $2q-1$. The features are kinematically realizable by smooth pipe perturbations with zero flux and no slip. For example, normalize axial velocity profiles $(1-r^2)r^j\cos(j\theta)$ on a unit-radius pipe, with distinct positive integers $j$. They are divergence-free and orthogonal. Superpose pairs as above. This construction does not assert stationarity or that these profiles solve a particular recurrent-flow search.

Suppose $M=\sum_{k=1}^R z_kz_k^\top$, $z_k\ge0$ entrywise, and $\|M-C_*\|_*\le\eta$. Then

$$
\frac{R}{q^2}\ge
1-q\eta-2\sqrt{q\eta(1+q\eta)}. \tag{5}
$$

To see this, write $z_k=(a_k,b_k)$ and let $A_k,B_k$ be the respective coordinate sums. Define
$E_{ak}=A_k^2-\|a_k\|^2$ and similarly $E_{bk}$. These nonnegative quantities measure leakage within each side. The test matrix $\mathrm{diag}(J-I,J-I)$ annihilates $C_*$ under the trace pairing and has operator norm $q-1$. Consequently

$$
\sum_k(E_{ak}+E_{bk})\le(q-1)\eta,\qquad
\sum_k(A_k^2+B_k^2)\le1+q\eta.
$$

Mark one cross edge for each factor, linking its largest left and right coordinates. If $a_{\max}$ is the largest coordinate of $a_k$, then $E_{ak}\ge A_k(A_k-a_{\max})\ge(A_k-a_{\max})^2$. Thus the total mass of the upper-right block of $M$ on *unmarked* edges is at most

$$
\sum_k[B_k\sqrt{E_{ak}}+A_k\sqrt{E_{bk}}]
\le\sqrt{q\eta(1+q\eta)}.
$$

The indicator $D$ of the unmarked edges has operator norm at most $q$ by its Frobenius norm. Test the moment error against the symmetric off-diagonal matrix with blocks $D/2,D^\top/2$. The corresponding mass changes by at most $q\eta/2$. In $C_*$ the unmarked mass is at least $(q^2-R)/(2q^2)$. Combining proves (5).

In (5) one can take $R=mK$ and $\eta=\epsilon+L^2/(12m^2)$ for the orbit library. If $\eta\le1/(100q)$ then $mK>0.78q^2$. An additional discrepancy $\|C-C_*\|_*$ for a nearby target can be added to $\eta$. The same obstruction therefore applies to nearby matrices with strictly positive entries.

## Finite diagnostic and its limits

The attached table is a reproducible test of (3) on amplitudes from a small pipe Galerkin model. Each ensemble contains 128 best-return snapshots. They are selected snapshots from independent initial conditions within a parameter cell. The archive does not establish stationarity. The two radial truncations have one or two orders per potential type. The target statistic uses the archived amplitudes normalized by perturbation norm and rounded down to a grid of $10^{-7}$. The projection and approximation tests are on this finite table in the coefficient norm. The script certifies all 144 eigenvalue intervals by integer elimination.

At absolute trace-norm error $0.01$, the necessary lower bounds on the number of members are

| Re | Radial orders | Waves only | Feature length at most 0.1 | Feature length at most 0.5 |
|---:|---:|---:|---:|---:|
| 4000 | 1 | 13 | 12 | 6 |
| 8000 | 1 | 14 | 14 | 8 |
| 16000 | 1 | 14 | 13 | 8 |
| 32000 | 1 | 13 | 13 | 7 |
| 4000 | 2 | 2 | 1 | 1 |
| 8000 | 2 | 6 | 5 | 2 |
| 16000 | 2 | 11 | 10 | 4 |
| 32000 | 2 | 11 | 11 | 5 |

The truncation dependence is substantial. This demonstrates why the apparent growth in the second set cannot be used as evidence for a Reynolds-number law. Applying the tests to the open problem would require symmetry-unrestricted, spatially converged pipe data, actual invariant states and length estimates. The tests do not replace a Newton solver or a direct measurement of the visits.
