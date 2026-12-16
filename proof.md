# A boundary-response test for remote spin memory

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / Partial result for [Physics Commons PC-90022](https://github.com/OpenRSI-Foundation/physics-commons/issues/506)

We give a sufficient condition involving only local linear solves
in the **unseeded** chain, plus application of the specified
boundary perturbation. It yields a quantitative lower bound in
exactly the order of limits of [Liu's problem #506](https://github.com/OpenRSI-Foundation/physics-commons/issues/506).
It also gives a necessary response threshold for erasure.
No convergence of the infinite perturbation series, uniform
many-body gap, or positive finite-volume memory is assumed.
Separately we prove an unconditional upper bound from spin currents.

The response condition is additional. We have **not** proved it
at arbitrary $W$ from the positive-memory premise alone, or found
a counterexample. At the matched field $W=J/2$ we obtain equality
without an extra hypothesis.

## 1. Inputs and statement

Rescale time by $J$ and write $w=W/J$ and $d=1/2-w$.
Renumber the half-line by $i=j+b$, so site $r$ of the strong
region has index $k=b+r$. Use $\psi=\phi-2\pi\alpha b$,
$\alpha=(\sqrt5-1)/2$, and $f_i=\cos(2\pi\alpha i+\psi)$.
The unperturbed fields are $w f_i$ all the way to the left end.
Add $d V$ to that Hamiltonian, with
$$
                         V=\tfrac12\sum_{i=1}^b f_i Z_i,
$$
where indices are now in the renumbered chain. This is the
same phase on both regions; $\psi$ is uniform when $\phi$ is.

Use the real Hilbert space of Hermitian observables completed in
the tracial norm, $(X,Y)=2^{-n}\operatorname{Tr}(XY)$ on $n$
spins. Identify an observable with its extension by identities.
Let $\mathcal O_N$ be the imaginary Hermitian matrices on the
first $N$ spins (odd under entrywise conjugation). Outputs below
are real symmetric, i.e. even. For $N\ge\max(b,k)$ use
$$
 A_N X=i[H^0_{N+1},X],\qquad K_N X=i[V,X],\qquad X\in\mathcal O_N.
$$
The dimensionless unseeded Hamiltonian $H^0_{N+1}$ includes
the exchange bond from $N$ to $N+1$. In particular the outputs
are on $N+1$ sites. Adjoints use the normalized inner products;
no energy-window selection is made.

Form the projection residual and the unseeded response operator
$$
 p_N=Z_k-A_N(A_N^*A_N)^{-1}A_N^*Z_k,\qquad
 T_N=A_N(A_N^*A_N)^{-1}K_N^* .
$$
All inverses exist as shown below. The only matrix inverted is
the same for every perturbation amplitude and every response order.
Quantities depend on $b,w,r,\phi$ as appropriate.

Start $u_0=p_N$ and iterate $u_{j+1}=p_N-d T_Nu_j$. Define
$$
 D_{N,M}^2=\frac1M\sum_{j=0}^{M-1}\|u_j-p_N\|^2,
 \qquad D_*=\liminf_{\min(N,M)\to\infty} D_{N,M}.
$$
The joint lower limit means $\sup_n\inf_{N,M\ge n}D_{N,M}$
with the support restriction on $N$. It suffices to control a
subsequence; the choice can depend on the site and phase.
Denote the remote window average including the phase integral by
$\langle\cdot\rangle_R$, and put
$$
                 s_b=\limsup_{R\to\infty}
                          \langle\min(1,D_*)\rangle_R .
$$

**Theorem 1.** With $q_0=q_0(W)>0$,
$$
             q_b(W)\ \ge\ \frac{(q_0-s_b)_+^2}{q_0}.
                                                        \tag{1}
$$
In particular $s_b<q_0$ suffices for stability against this
inclusion. Full erasure would require $s_b\ge q_0$. If the
response vanishes in remote-window probability, $q_b\ge q_0$.
Large responses on exceptional site-phase sets cost at most
the averaging mass of the sets. Section 4 gives a criterion
in separate orders and fractional moments.

The sitewise result used for (1) is a little stronger. In the
unseeded chain at $\psi$ let $a=m_0(k;W,\psi)$. Then
$$
 a \ \le\ \sqrt{a\,m_b(r;W,\phi)}+\min(a,D_*).
                                                        \tag{2}
$$
All limit functions here are measurable: the finite matrices
depend continuously on phase and the limits or extrema use
countable sequences.

## 2. Why the crossing bond is essential

Write $B_N=A_N+dK_N$ for the actual commutator on $\mathcal O_N$.
All facts in this section apply equally to either field profile.

**Injectivity.** The part of $B_N X$ traceless on site $N+1$
comes only from the last exchange. Its squared norm is
$$
 \frac1{16}\sum_{\nu=x,y,z}\|[\sigma_N^\nu,X]\|^2
    =\tfrac12\|X-\mathbb E_{N-1}X\|^2,                  \tag{3}
$$
using the complex Hilbert–Schmidt norm for commutators and
normalized partial trace $\mathbb E_{N-1}$ onto the first $N-1$
sites. Indeed each nonidentity Pauli factor at $N$ anticommutes
with exactly two of the three Pauli matrices. Thus any kernel
element is identity on that spin. Removing it and iterating
leaves only scalars, absent in the odd subspace. This also
proves injectivity without energy nondegeneracy. Dropping the
crossing bond changes the argument: on a single zero-field
site $\sigma^y$ would have zero commutator rather than squared
norm $1/2$.

**Projection in infinite volume.** Let $P$ and $P'$ be the
orthogonal projections onto invariant observables for unseeded
and seeded half-line dynamics. In the even subspace,
$$
 \operatorname{ran}(1-P)=\overline{\bigcup_N\operatorname{ran} A_N},
 \qquad
 \operatorname{ran}(1-P')=\overline{\bigcup_N\operatorname{ran} B_N}.
                                                        \tag{4}
$$
Here the ranges on the left are taken on even inputs. To see
this, conjugation in the spin basis reverses time since the
Hamiltonian is real, so both projections preserve parity. The
derivation $\mathcal L=i[H,\cdot]$ interchanges parities. All
local derivatives are orthogonal to invariants. Conversely an
even vector orthogonal to all odd-input derivatives is orthogonal
to all local derivatives. For any local Hermitian $Y$ its pairing
with the time evolution of $Y$ is then constant near zero: every
positive Taylor coefficient contains a derivative of a local
observable. The expansion is justified directly. If the support
is in the first $n$ sites, $\mathcal L$ extends it by at most one
and the operator norm of the commutator is bounded by
$C n\|Y\|_{\rm op}$ with $C=3/2+\max(w,1/2)$. Thus the $j$th
derivative is bounded by $C^j n(n+1)\cdots(n+j-1)\|Y\|_{\rm op}$.
One may first expand in finite volume, using the same bound and
eventual agreement of each coefficient. The pairing is real
analytic about every real time by the group property. It is
therefore constant everywhere. Local density proves invariance.

The ranges on the right are nested: the operation is the actual
local derivative, unchanged upon increasing $N$. Consequently
$p_N\to p=PZ_k$ in norm and $\|p\|^2=(Z_k,p)=a$. Likewise
$\operatorname{dist}(Z_k,\operatorname{ran}B_N)^2$ decreases to
$\|P'Z_k\|^2=m_b(r;W,\phi)$. These are the infinite-chain
time averages by the mean ergodic theorem as in #506.
In particular the finite computations here concern local test
operators, **not** long-time diagonal ensembles of isolated
finite chains.

## 3. Proof of the response estimate

Fix the site and phase. It suffices to consider $D_*<\infty$.
Choose $N,M$ tending to infinity with $D_{N,M}\to D_*$.
Since $A_N^*T_N=K_N^*$, $A_N^*p_N=0$ and
$u_j-p_N\in\operatorname{ran}A_N$, we have
$$
 A_N^* u_{j+1}=-d K_N^* u_j,\qquad
 \|u_j\|^2=\|p_N\|^2+\|u_j-p_N\|^2 .
$$
For $Y_{N,M}=M^{-1}\sum_{j=0}^{M-1}u_j$ it follows that
$$
 \begin{aligned}
 \|Y_{N,M}-p_N\|&\le D_{N,M},\\
 B_N^*Y_{N,M}&=\frac{d}{M} K_N^* u_{M-1},\\
 \|B_N^*Y_{N,M}\|&\le\frac{|d|b}{M}
                         \sqrt{1+M D_{N,M}^2}.
 \end{aligned}                                          \tag{5}
$$
We used $\|K_N\|\le2\|V\|_{\rm op}\le b$.
It matters that the right side only involves the **last**
iterate, not the sum of the perturbation errors.

Pass to a weakly convergent subsequence of these bounded
averages. For each fixed local odd $X$, $B_N X$ is eventually
the same vector and the pairing in (5) tends to zero.
Thus the weak limit $Y$ belongs to $\operatorname{ran}P'$ by (4).
Strong convergence of $p_N$ and weak lower semicontinuity give
$\|p-Y\|\le D_*$. In fact $P Y=p$ since every correction is
orthogonal to $\operatorname{ran}P$. This constructs an invariant
lift of the original spin projection without solving a seeded
commutator equation or passing to a seeded spectral gap.

In particular $\|(1-P')p\|\le D_*$. Splitting
$a=(Z_k,p)$ at $P'$ and using $\|Z_k\|=1$ proves (2) (the
replacement by $a$ in the minimum is trivial). Let
$A_R=\langle a\rangle_R$, $B_R=\langle m_b\rangle_R$ and
$S_R=\langle\min(1,D_*)\rangle_R$. Cauchy yields
$A_R\le\sqrt{A_R B_R}+S_R$. Phase rotation preserves the phase
integral, and shifting the window by fixed $b$ changes the
unseeded average by at most $2b/R$. Thus $\liminf A_R=q_0$.
The function $(A-S)_+^2/A$ is nondecreasing in $A>0$ and
nonincreasing in $S\ge0$, proving (1) without selecting common
minimizing windows. For $w=1/2$ the relabeling is exact with
$d=0$, hence $q_b=q_0$ directly, including when $q_0=0$.

## 4. A perturbation-radius version

For each fixed order $j\ge1$ use only the unseeded solves and
the unit profile $V$:
$$
 c_j(r,\phi)=\limsup_{N\to\infty}\|T_N^j p_N\|,
 \qquad
 H_j(\beta)=\sup_{R\ge1}\langle c_j^\beta\rangle_R,
 \qquad 0<\beta\le1 .
$$
For $d\ne0$ we obtain
$$
                 s_b\le\sum_{j\ge1}|d|^{\beta j}H_j(\beta).
                                                        \tag{6}
$$
Indeed for fixed $M$, the triangle inequality for
$u_i-p_N=\sum_{j=1}^i(-d)^j T_N^j p_N$ bounds $D_{N,M}$
by the sum of the corresponding norms through $M-1$.
Choose $N\ge M$ large enough for the finitely many upper limits
at each $M$ (if a term is infinite the bound is trivial).
This gives $D_*\le\sum_{j\ge1}|d|^j c_j$ pointwise.
Use $\min(1,x)\le x^\beta$, subadditivity of that power,
and nonnegative summation. No uniform passage from finite
$N$ over infinitely many orders is required.

In particular, if $H_j(\beta)\le C \rho^j$ for $j\ge1$
with $C,\rho>0$, the explicit sufficient condition
$$
                 \rho |w-1/2|^\beta < \frac{q_0}{C+q_0}
$$
allows the whole field change at the specified $w$.
If moreover $\langle c_j^\beta\rangle_R\to0$ separately
for every fixed $j$, then $q_b\ge q_0$ whenever the series
in (6) converges, by dominated convergence in the order index.
These are conditional tests at the given $w$: both $q_0$
and the unperturbed response data can depend on $w$.
They are not an assertion of localization on a field interval.
The principal test (1) can also use cancellations that (6)
discards. None of these costs requires computing the memory
of the chain with the seed.

## 5. An unconditional spin-current bound

For any fixed $b\ge0$, regardless of the response conditions, put
$$
 U=w^2\sin^2(\pi\alpha),\quad a=1+U,\quad c=3/4,\quad
 F(a)=\frac{1-\sqrt{(a-c)/(a+c)}}{2c}.
$$
Then
$$
            q_b(W)\le 1-F(a)-
               \frac{U^2[-F'(a)]}{2(a+U+c)} .            \tag{7}
$$
The last term improves the phase-independent trial estimate
strictly for $w>0$.

Write $X_i,Y_i,Z_i$ for Pauli matrices. On bonds strictly inside
the strong region consider the local currents and their time
derivatives
$$
          J_i=(X_i Y_{i+1}-Y_i X_{i+1})/2,
            \qquad B_i=\mathcal L' J_i ,
$$
where $\mathcal L'$ is the seeded derivation. Take both neighboring
bonds present. For dimensionless fields $h_i=w f_i$ write
$D_i=X_iX_{i+1}+Y_iY_{i+1}$. The Pauli relations give
$$
\begin{aligned}
 B_i={}&(Z_i-Z_{i+1})/2+(h_{i+1}-h_i)D_i/2\\
       &+\tfrac14\sum_{\nu=X,Y}
       \big(\nu_{i-1}Z_i\nu_{i+1}-Z_{i-1}\nu_i\nu_{i+1}
              +\nu_i\nu_{i+1}Z_{i+2}-\nu_i Z_{i+1}\nu_{i+2}\big).
\end{aligned}
$$
Thus on a fixed finite block of consecutive bonds centered at
site $k$, $l_i=(B_i,Z_k)=(\delta_{ik}-\delta_{i+1,k})/2$,
and the Gram matrix $G$ has diagonal $1+(h_{i+1}-h_i)^2/2$
and neighboring entries $-3/8$, with the rest zero. In particular
the adjacent overlap has contributions $-1/4$ from single spins
and $-2/16$ from triples. Since these derivatives are orthogonal
to all invariants, $1-m_b(r;W,\phi)\ge l^t G^{-1} l$.

Let $G_0$ be the phase mean, with diagonal $a$. The diagonal
perturbation $D=G-G_0$ has entries $-U\cos(4\pi\alpha(i+1/2)+2\psi)$.
They have mean zero and mean square $U^2/2$; they need not be
independent. Since $(1-c)I\le G\le(a+U+c)I$, the identity
$$
 G^{-1}=G_0^{-1}-G_0^{-1}D G_0^{-1}
                   +G_0^{-1}D G^{-1}D G_0^{-1}
$$
yields the phase-averaged lower bound
$l^tG_0^{-1}l+U^2\|G_0^{-1}l\|^2/(2(a+U+c))$
on the loss. This bound applies for every sufficiently remote
window at fixed block size. Now let the block exhaust both
directions relative to the marked site. The constant tridiagonal
inverse has a Neumann series with norm ratio at most $c/a<1$
uniformly, and each fixed power stabilizes on the finitely
supported $l$. Thus the two forms tend to their full-line
values. Fourier transformation gives
$$
 \int_0^{2\pi}\frac{1-\cos t}{2(a-c\cos t)}\,\frac{dt}{2\pi}
     =F(a),\qquad
 -F'(a)=\frac1{2(a+c)^{3/2}\sqrt{a-c}}
$$
for the first and second forms respectively, using the elementary
integral of $(a-c\cos t)^{-1}$ (tangent half-angle substitution).
This proves (7) for the stated liminf, even with limsup in its
place.

## Context and limitations

[De Roeck and Huveneers](https://arxiv.org/pdf/1608.01815)
describe an avalanche mechanism using ETH assumptions.
[Ha, Morningstar and Huse](https://arxiv.org/pdf/2301.04658)
study resonances with an external bath, and
[Padhan et al.](https://arxiv.org/pdf/2510.24704) report
long-distance correlations in quasiperiodic chains. In
[Molignini and Štrkalj, Sections II and V–VI](https://arxiv.org/pdf/2607.21708)
the weak region and quasiperiodic sample have separate phase offsets;
the paper distinguishes correlation-based and particle-number
entropy signatures. Here the inclusion is finite and shares the
phase, the state is the full normalized trace, and only spin
memory in the specified order of limits is addressed.

The finite checks accompanying this note test the matrix identities
and numerical constants, not the infinite response hypothesis.
In particular even bounded costs for a collection of finite prefixes
cannot by themselves imply (1) with a small $s_b$.
