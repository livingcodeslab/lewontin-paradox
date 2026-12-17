# The extra passenger rate $C_M$: stationary results and finite-size tests

Research note for `analysis/passenger/passenger_reference.py`. Here $M$ counts
**gene copies**, not individuals or census population size. The passenger
stays in one GC class; its label never enters tract choice. This is **not**
a proof about total nucleotide diversity, direct W/S bias at the focal site,
or a remapping from census size to $M$.

**Main results.** In the two-locus and three-site rules, with fixed parameters,
all background mutation entries positive and nonzero biased carry,
$C_M=\Theta(1/M)$, eventually positive. The same conclusion holds for fixed
finite whole-tract backgrounds under the persistent-carry condition in §3.
Both components are $O(1/M)$ separately, even as
passenger mutation tends to zero. The limiting coefficients, including the
low-mutation coalescence-time ratio, can be calculated when the deterministic
background has a single attracting equilibrium. For the two fixtures the
limits of $E[T]/M$ are **0.790075** and **0.723998**, respectively. Positivity
is *not* a finite-$M$ law: at fixed $M\ge3$ sufficiently weak carry can
increase diversity (§5).

The asymptotic constants alone would not settle the biological range. Two
finite bounds (§6) give, at the specified illustrative rates, $H_*>0.0038$
for **every** $M\ge1.2\times10^6$ with at most two flanks, or for **every**
$M\ge2.2\times10^7$ with *any* number of flanks under the single-coverage
shift envelope. These are sufficient thresholds, not estimates of where a
transition occurs. The matched-rate diagnostics (§7) give much smaller
losses than the upper bounds. A transient flat region at other scales in a
dense, evolving background is a separate question.

The proofs below are mathematical derivations. §8 identifies the parts also
checked in Lean and the reproducible numerical checks. No simulation is a
premise of the bounds or limits.

## 1. Normalization, signs and the target

Write $h(p)=2p(1-p)$, $p$ for population frequency of passenger A, $p+a$ for
its gamete probability **before** independent symmetric flip mutation $\nu$,
$\lambda=(1-2\nu)^2$, $e=2\nu(1-\nu)=(1-\lambda)/2$, and
$H_*=M E[h(p)]/(M-1)$. We use $M\ge2$, $0<\nu\le1/2$ and stationarity.
$h(p)$ is the mismatch probability for independent draws with replacement;
$H_*$ is the stationary mismatch probability for **distinct** copies. With
independent Wright–Fisher draws the existing `passenger_equilibrium` says

$$
[1-\lambda(1-1/M)]H_*=e-\lambda\{2E[(2p-1)a]+2E[a^2]\}.
$$

Define the signed systematic term $L_M=2E[(2p-1)a]/H_*$, nonnegative
quadratic term $B_M=2E[a^2]/H_*$ and $C_M=L_M+B_M$. Then

$$
\boxed{H_* = \frac{2\nu(1-\nu)}{4\nu(1-\nu)+\lambda(1/M+C_M)}}.
$$

Indeed $1-\lambda=4\nu(1-\nu)$ and the entire bracket on the right of
the first equation is $C_M H_*$. Positive mutation gives $H_*>0$; the
new denominator is $e/H_*>0$. At $\nu=1/2$ the identity fixes $H_*=1/2$
without identifying $C_M$ from $H_*$. At zero mutation use a limit, not
$0/0$. The neutral solution is $e/(1-\lambda+\lambda/M)$. A shift toward
the majority gives a **positive** linear loss; `tract()` returns the opposite
sign for `linear`. Label exchange can give $E[a]=0$ with $L_M\ne0$.

At $\nu=2\times10^{-9}$ and $H_*=0.0038$ the required value is

$$
 C_M=\frac{e/H_*-(1-\lambda)}{\lambda}-\frac1M
     =1.0446315852\times10^{-6}-1/M.
$$

Thus $MC_M$ would have to be 1.08926 at two million copies and 9.44632
at ten million. Do not use the infinite-$M$ target at the neutral crossover.

### Shift envelopes

* Merely $|a|\le d$ gives $B_M\le2d^2/H_*$. With $d=u\delta=1.40\times10^{-6}$
  this is **$1.032\times10^{-9}$**, not $1.96\times10^{-12}$.
* The two-locus rule has $a=bD$, $D=x_{AS}-pq$, $q$ the S frequency,
  $b=sk$, $s=2u\delta$. Since $D=p(1-p)(P(S\mid A)-P(S\mid a))$,
  $|a|\le(b/2)h(p)$, also at fixation by continuity. Here the envelope
  coefficient is $d=u\delta k$.
* For the shared-interval sign rule the shift is
  $\delta E[1_{\{\mathrm{centre}\in I\}}(z_2-z_1)\operatorname{sgn}(G_2-G_1)\mid x]$.
  Here $z$ is the passenger indicator, $G$ counts GC in the interval, and
  the two parents are drawn independently with replacement. For an
  independent mask, $E|z_2-z_1|=h(p)$, so $|a|\le d h(p)$ with $d=u\delta$
  and $u=P(\mathrm{centre}\in I)$. One can discard masks with no informative
  sites, or sum the mask-specific bounds for varying excesses. This is
  **not** a sum of full excesses over mismatches. The three-site fixture has
  centre coverage .75, flank coverage .625 and full coverage .5, unlike the
  two-locus fixture. Product recombination preserves the marginal.

The stronger envelope implies

$$
 0\le B_M\le d^2(1-1/M),\qquad |C_M|\le 2d(1-1/M),
$$

since $h^2\le h/2$ and $|2p-1+a|\le1$. Thus the $1.96\times10^{-12}$ scale
*is* available, but for a different reason. Write $a=d h(p)R$, $|R|\le1$
(set $R=0$ at fixation). Exactly

$$
 L_M=2d(1-1/M)\frac{E[h(p)(2p-1)R]}{E[h(p)]}.
$$

At large $M$ the proposed target would require a heterozygosity-weighted
signed alignment of about **0.373** for $d=1.40\times10^{-6}$; equivalently
$E[(2p-1)a]\simeq1.985\times10^{-9}$. For a single neighbour this alignment
requirement scales as $1/k$. Conditional centring given $p$ would kill it.
A large fraction of pairs having a reachable W/S difference is not a
measurement of this signed alignment.

## 2. The exact coalescence interpretation and binary one-step inequalities

Let $T\ge1$ be the actual time to common ancestry of a distinct pair at the
passenger. The genealogy is independent of the passenger flips. On two
branches of length $T$ the mismatch probability is $(1-\lambda^T)/2$.
Writing $S_j=P(T>j)$ gives

$$
 H_*=e\sum_{j\ge0}\lambda^j S_j,\qquad
 1/M+C_M=\frac{\sum_{j\ge0}\lambda^j(S_j-S_{j+1})}
                   {\sum_{j\ge0}\lambda^j S_j}.
$$

The second formula follows by summing the difference and using §1 for
$\lambda>0$ (or by continuity at zero for the finite model). It is a
**discounted average of conditional collision hazards**, not generally
$1/E[T]$. As $\nu\downarrow0$ at fixed $M$, $H_*/(2\nu)\to E[T]$ and
$C_M\to1/E[T]-1/M$ when $E[T]<\infty$. In particular, a fixed-$\nu$ decline
in fractional heterozygosity loss need not mean that genealogies are neutral.

For the ordered-pair two-locus solver let $v=q(1-q)$, $y=q+sv$, $c=q+bv$,
$m=1-\alpha-\beta$, $h=\beta+my$, with S→W probability $\alpha$, W→S
probability $\beta$, and product-mixture fraction $r$. Here $h$ denotes a
marker probability, not the function $h(p)$ above. Let $u_1=1-\alpha$,
$u_0=\beta$ and $0<\epsilon\le\min(\alpha,\beta,1-\alpha,1-\beta)$.
For $s,k,r,q\in[0,1]$ the two conditional parental-S probabilities are

$$
 A=\frac{c[(1-r)u_1+rh]}h,\qquad
 B=\frac{c[(1-r)(1-u_1)+r(1-h)]}{1-h}.
$$

These are the solver's two columns, **not** the passenger shift. Here and
below $q\le c\le y\le q(2-q)$. No clipping or limiting argument is needed
at either endpoint. Two symbolic proofs replace the grid assumptions:

1. $A-B=(1-r)c(1-y)(u_1-u_0)/[h(1-h)]$. Set $d_0=|u_1-u_0|$. In the expansion
   of $h(1-h)$ the coefficients of $y^2,(1-y)^2$ are each at least
   $\epsilon(1-\epsilon)$ and that of $y(1-y)$ is at least $d_0+2\epsilon^2$.
   Thus $h(1-h)\ge(d_0+2\epsilon)y(1-y)$. Since $d_0\le1-2\epsilon$,
   $|A-B|\le1-2\epsilon$.
2. For either posterior $P=A,B$, the likelihoods of the observed marker
   given the two parental classes are in $[\epsilon,1-\epsilon]$ (mixtures
   of the mutation entries). Put $R=(1-\epsilon)/\epsilon$. Then
   $1-P\le R(1-c)$ and $P(1-c)\le R(1-P)c$. If $P\le q$,
   $(P-q)^2\le q(1-P)\le Rq(1-q)$. Otherwise
   $P(1-q)^2\le2R(1-P)q$. Also $P-q\le P(1-q)$ and
   $4(P-q)(1-P)\le(1-q)^2$. Multiplying gives
   $2(P-q)^2(1-P)\le P(1-q)^3$; combining yields the same claimed bound
   after cancelling $P(1-q)^2$ (zero cases immediate).

For a pair of posteriors $a_0,a_1\in\{A,B\}$ the collision probability is
$[1+(a_0-q)(a_1-q)/v]/M$ in the interior, $1/M$ at fixation. The two
inequalities and `pairCoal_lower`/`pairCoal_upper` give bounds
$[\epsilon^2/M,1/(\epsilon M)]$. Reversing the marker count process averages
these blocks with probability weights; impossibly small parental classes
contribute zero distinct pairs. Consequently

$$
 (\epsilon^2-1)/M\le C_M\le(1/\epsilon-1)/M,\qquad
 \epsilon M\le E[T]\le M/\epsilon^2.
$$

This sharpens the earlier conditional upper hazard by removing $1+b$.
It already excludes a positive limiting extra rate for fixed mutation,
but the constants can be huge. It does not use a diffusion approximation.

## 3. A finite-background theorem for both fluxes

**Hypotheses.** Fix a finite alphabet of autonomous background classes.
Conditional on the class frequencies $x$ (row vector), offspring are iid.
For each offspring draw its passenger parent and output background jointly;
the mechanism is independent of passenger labels, and parents within a class
are exchangeable. Conditionally on the parental background population the
unconditional passenger-parent class distribution is $c(x)=x+d(x)$ with
$c_i\le B_0 x_i$ for fixed $B_0$ (two uniform candidates suffice with
$B_0=2$). Independently mutate the output background by a matrix all of
whose entries are at least $\epsilon>0$. Independent positive per-site flips
on a fixed finite sequence suffice, with a possibly exponentially small
$\epsilon$. The conditional laws are continuous in $x$. Use a stationary
history. These hypotheses include both solvers and their product mixtures;
they do not allow a background transition that depends on the passenger.

Write $h(x)$ for the post-mutation child class probabilities and $A(x)$
for the **row-stochastic backward matrix**, row = observed child class,
column = passenger-parent class. Thus $h A=c$ and Bayes gives

$$
 \epsilon c_i\le A_{ji}\le c_i/\epsilon\le B_0 x_i/\epsilon.
$$

For each child marker pair the parent draws are conditionally independent:
given a labelled sequence of child backgrounds the iid joint probabilities
factor, and within each output class the conditional law is the same.
Future background sampling does not depend on passenger ancestry given the
current backgrounds. Conditioning on the whole background path is therefore
legitimate. The individual-copy collision probability lies in
$[a_0/M,b_0/M]$, $a_0=\epsilon^2$, $b_0=B_0/\epsilon$: for the lower bound
sum $\epsilon^2$ times squared unconditional individual probabilities; for
the upper bound use the largest entry. This proves $C_M=O(1/M)$ and
$E[T]=\Theta(M)$ immediately. We next separate the terms and compute the
coefficient. Here $B_0$, the alphabet and the lower mutation margin are
independent of $M$; the passenger rate may vary.

### Conditional mismatch recursion

Let $x_t$ be the realized class frequencies, $n_{ti}=M x_{ti}$, and
$A_t=A(x_t)$. Given the background history, let $K_t(i,j)$ be the mismatch
probability of two **distinct** outputs of classes $i,j$ at time $t$.
Use two hypothetical outputs of those classes for nonexistent pairs; rows
are defined since every child class has positive probability. Define

$$
 D_t=\operatorname{diag}(K_t(i,i)/n_{ti}),\qquad Z_t=K_t-D_t,
 \qquad K_{t+1}=e\mathbf1\mathbf1^T+\lambda A_t Z_t A_t^T. \tag{1}
$$

Set the diagonal correction to zero for an empty class, which receives zero
parental mass. The subtraction excludes identical individuals for two draws
with replacement; at a singleton the corrected diagonal is zero. This gives
(1) by conditioning on the two parent draws and independent flips. The
backward expansion is unique by the uniform collision lower bound. At
$\nu\downarrow0$ the same recursion divided by $e$ uses input 1 and
$\lambda=1$, giving mean times. For brevity suppress $t$ in expectations.
For a zero-sum row $d=c-x$, the mismatch bilinear form gives

$$
 (1-1/M)H_*=E[x Z x^T],\qquad
 L_M H_*=-2E[x Z d^T],\qquad B_M H_*=-E[d Z d^T]. \tag{2}
$$

Indeed if $z_i$ is the realized frequency of the passenger within class $i$,
independent draws in classes $i,j$ mismatch with probability
$z_i+z_j-2z_i z_j$. Now $xz^T=p$ and $dz^T=a$. This also proves (2) for
product recombination since it preserves the incoming passenger mass.

Every entry of $K$ and its distinct-pair average $H_*$ lies between
$e/(1-\lambda+\lambda b_0/M)$ and $e/(1-\lambda+\lambda a_0/M)$ by the
hazard bounds (if $b_0/M>1$ use $K\ge e$). Thus $K/H_*$ lies between
$a_0/b_0$ and $b_0/a_0$, uniformly even for vanishing $\nu$. Also the range
of the entries of $K_t/H_*$ is $O(1/M)$ uniformly in the history: in (1)
the product rows share mass at least $\epsilon^2$ on $c\otimes c$, contracting
range by at least this fraction, and $A_t D_t A_t^T/H_*$ is bounded by
$(b_0/a_0)b_0/M$. Iterate from the past. Hence one may replace each
$K_t(i,i)/H_*$ by the same bounded positive random scalar $\kappa_t$ (say
the first diagonal ratio) up to $O(1/M)$; $E\kappa_t=1+O(1/M)$ by averaging
over actual distinct pairs. No independence of $\kappa_t$ and $x_t$ is assumed.

### Convergent expansion and sign at large M

Reindex (2) by stationarity to put the ancestral generation at 0. Write
$P_j=A_{j-1}\cdots A_0$, $P_0=I$, $v_j=x_j P_j$, $u_j=d(x_j)P_j$, and
$\langle v,w\rangle_x=\sum_{i:x_i>0} v_i w_i/x_i$, $x=x_0$. Iterating
(1) in the two signed forms of (2) annihilates the constant input. The
correction at depth $j$ is the diagonal $D_0$ after reindexing. Thus

$$
\begin{aligned}
 M B_M &= \sum_{j\ge0}\lambda^j E[\kappa_0\|u_j\|_x^2]+O(M^{-1}),\\
 M L_M &= 2\sum_{j\ge0}\lambda^j E[\kappa_0\langle v_j,u_j\rangle_x]+O(M^{-1}). \tag{3}
\end{aligned}
$$

To check the remainder: $\|u_j\|_1\le2(1-\epsilon)^j$ by the common row
mass. Both $v_j$ and $|u_j|$ have componentwise bounds by a fixed multiple
of $x$ (use the final $A_0$ for $j\ge1$). Therefore the signed summands,
including errors from the diagonal substitution, have a summable geometric
majorant independent of $M,\nu$; the unexpanded tail of (1) vanishes for
fixed $M$. This proves **separate** $O(1/M)$ bounds, not a cancellation.

In fact $\liminf MC_M\ge0$, and it is strictly positive if
$\liminf E\|d(x)\|_1>0$. To see this, set
$G_j=E[\kappa_0(\|v_j\|_x^2-1)]\ge0$, $G_0=0$. For fixed $j$,
$v_j+u_j=c(x_j)P_j$ differs from $v_{j+1}$ in expected 1-norm by at most
$E\|x_{j+1}-h(x_j)\|_1=O(M^{-1/2})$ by multinomial sampling. The squared
weighted norms have the same error order by the density bounds. For fixed
$N$, summation by parts in (3) yields

$$
 MC_M=(1-\lambda)\sum_{j=1}^{N-1}\lambda^{j-1}G_j
       +\lambda^{N-1}G_N+O((1-\epsilon)^N)+O_N(M^{-1/2}). \tag{4}
$$

First take $M$ large, then $N$ large. For strictness, $G_1$ stays bounded
away from zero by $\|v-x\|_x^2\ge\|v-x\|_1^2$ and the sampling estimate.
So do all sufficiently late $G_N$: put $w=x_{N+1} A_N\cdots A_1$, then
$v_{N+1}=wA_0$, $\|v_{N+1}-v_N\|_1\le2(1-\epsilon)^N$, and

$$
 E\|d(x)\|_1\le E\|h(x)-x_1\|_1+E\|x_1-w\|_1+
 E\|v_{N+1}-x\|_1\le O(M^{-1/2})+2 E\|v_N-x\|_1+2(1-\epsilon)^N.
$$

In (4), if $\lambda$ tends to 1 use the last term; for a subsequential
limit below 1 use the first weight. This proves the assertion for arbitrary
$\nu_M$ by subsequences. The strict condition holds for fixed positive
carry: all classes have frequency at least $\epsilon/2$ with probability
tending to one. The all-S class never loses to another class and wins
strictly against all-W on a mask with joint coverage and positive bias.
With no carry $d=0$ and both terms vanish exactly.

## 4. The coefficient when the background concentrates

Suppose $x$ converges in probability to a deterministic $x_*$ under the
stationary laws. Then $h(x_*)=x_*$, with every entry positive. In (3), for
any $\lambda_M\to\ell\in[0,1]$, substitute $A=A(x_*)$, $x=x_*$,
$d=c(x)-x=xA-x$, $v_j=xA^j$, $u_j=d A^j$, $\kappa=1$ and $\lambda=\ell$
to obtain the **limits** of $M B_M$ and $M L_M$ without error terms.
Indeed every fixed finite window concentrates by stationarity, the scalar
is uniformly bounded with mean tending to one, and the geometric majorant
controls the tail. Now $v_{j+1}-v_j=u_j$, and $v_j$ converges geometrically
to the stationary row $\pi$ of $A$. Hence, with $\chi^2(v,x)=\|v-x\|_x^2$,

$$
 \lim MC_M=\begin{cases}
 (1-\ell)\sum_{j\ge1}\ell^{j-1}\chi^2(xA^j,x),&\ell<1,\\
 \chi^2(\pi,x),&\ell=1,
 \end{cases}\qquad
 \lim E[T]/M=\frac{1}{1+\chi^2(\pi,x)}. \tag{5}
$$

The last equality uses §2 and the zero-input-slope version of (1)–(3),
equivalently choose $\nu_M\downarrow0$ sufficiently fast to approximate
that fixed-$M$ derivative. This is a limit for the mean, not an assumed
exponential distribution of $T$. A constant fractional shortening of the
genealogy does not give a finite limit for $E[T]$.

### Two loci

For $m=1-\alpha-\beta\ge0$, $q\mapsto\beta+m(q+sq(1-q))$ is increasing
(nonstrictly), has a unique fixed point in $(0,1)$ by concavity and the
endpoint signs, and its iterates squeeze between those from 0 and 1. Thus
the only invariant probability is a point mass there. Every weak subsequential
limit of stationary count frequencies is invariant under this deterministic
map: the simplex is compact and the one-step multinomial error tends to zero
uniformly, so test against any continuous function. This proves the needed
concentration. We do **not** assume the same argument for a decreasing map
when $m<0$; §3 still applies.

At that fixed $q$ put $v=q(1-q)$ and
$g=(1-r)m[1+b(1-q)](1-sq)$. By §2 this is the difference of the conditional
parental-S probabilities, so $d=(bv,-bv)$ and $dA^j=g^j d$. Summing (3),

$$
 \lim M B_M=\frac{b^2v}{1-\ell g^2},\qquad
 \lim M L_M=\frac{2\ell g}{1-\ell g}\lim M B_M,\qquad
 \lim E[T]/M=\frac1{1+b^2v/(1-g)^2}. \tag{6}
$$

This exhibits the persistence factor in the systematic term, including
its disappearance under fresh product assortment ($r=1$).

### The three-site fixture and the symmetric central-rate examples

Here is a concentration check for the actual mask law, not a product-equilibrium
assumption. Write $u_f$ for **flank** coverage, $f$ for the fraction of flank
coverage also covering the other flank, $s_f=2\delta u_f$, $a_f=u_f(1-f)$.
Suppose the two flank coverages are equal. Denote flank S frequencies by
$P,Q$ and the frequencies of the two discordant flank haplotypes by $x_{01},x_{10}$.
The pre-mutation left marginal is

$$
 P_g=P+s_f[P(1-P)-f x_{01}x_{10}],
$$

and symmetrically for $Q$. The subtracted pair ties under full coverage.
Product recombination preserves these marginals. Thus
$P'-Q'=m[1+s_f(1-P-Q)](P-Q)$ after mutation. On the compact support of
any invariant law, each marginal is between the scalar fixed points for
drives $s_f(1-f)$ and $s_f$: use $0\le x_{01}x_{10}\le P(1-P)$ and the
monotone maps at the extreme support values. A continuous deterministic
map sends the support of its invariant probability **onto** that support.
For both parameter sets below the difference multiplier is uniformly below
one and nonnegative there, so $P=Q=z$ on the support. Put
$t=x_{01}=x_{10}$, $v=z(1-z)$; the four frequencies in order $00,01,10,11$
are $(1-z-t,t,t,z-t)$. Directly from `choose`:

$$
\begin{aligned}
 z_g&=z+s_f(v-ft^2),& t_g&=a_f v+[1-a_f+s_f(1-2z)]t,\\
 z'&=\beta+m z_g,&t'&=\beta(1-\beta)+m(\alpha-\beta)z_g+
 m^2[(1-r)t_g+r z_g(1-z_g)].
\end{aligned}
$$

For example the joint $11$ frequency $z-t$ gains
$-a_f(v-t)+s_f[v-(1-2z)t-ft^2]$: a one-flank fair copy breaks half the
association, and full-interval drive favours $11$ over all other classes.
Subtracting from $z_g$ gives $t_g$. Mutation and the product mixture give
the last line.

* Fixture: $u_f=.625,f=.8,\delta=.25,\alpha=.125,\beta=.0625,r=0$.
  The scalar bounds give $.39\le z\le.65$. The maximum $t$ is at most .31:
  use $t'\le\beta(1-\beta)+m(\alpha-\beta)(.65+s_f\cdot.65\cdot.35)+
  m^2[a_f/4+(1-a_f+.22s_f)t]$ and take the maximum. On this rectangle
  the absolute Jacobian entries are bounded row-wise by $(.869,.126)$ and
  $(.207,.631)$ (differentiate the display). In the norm
  $\max(|\Delta z|,|\Delta t|/.8)$ both row sums are below .971.
* Fixed central examples: $u_f=7.87\times10^{-6}$, $\delta=.178$,
  $\alpha=\beta=r=10^{-8}$, $f=K(2d)\le.91$ at $d=1,20$ bp. The lower
  scalar map exceeds .96 at .96 even with $1-f=.09$, so $z\ge.96$,
  $t\le.04$. On this region the first absolute row sum is at most
  $1-.92s_f+.08s_f<1$. For the second row the $t_g$ derivatives have
  absolute sum at most $a_f+.08s_f+1-a_f-.92s_f$; the product term adds
  at most $2r$ since $|1-2z_g|\le1$ on the feasible segment. The result is
  again below one. These are **unscaled** parameters, not the varying-rate
  family in §7.

The contraction estimate between any two points of the convex region
containing the support forces its diameter to vanish by invariance. A fixed
point exists by continuity on the simplex (or via the stationary subsequence
above); the same bounds
apply to all fixed points, so it is unique. This completes the concentration
proof for these cases. It does not establish unique equilibria for arbitrary
mask kernels. `tract_limit` solves the two scalar fixed-point equations,
checks against the full marker map and evaluates (3) by a discrete Lyapunov
solve on zero-sum rows ($A-\mathbf1 x$ acts there as $A$).

## 5. Why the systematic term can have either sign

Here is a finite-$M$ two-locus identity. Assume $M\ge3$, $s>0$, $r<1$,
$0<\alpha,\beta$, $m=1-\alpha-\beta>0$ and $0<\nu<1/2$. Vary $b=sk$ at
fixed marker drive. Use interior marker counts $i,j=1,\ldots,M-1$ and let
$q_i=i/M$, $v_i=q_i(1-q_i)$. Define **unnormalized** stationary moments

$$
 U_i=E[1_{\{Mq=i\}}(2p-1)D],\qquad V_i=E[1_{\{Mq=i\}}D^2].
$$

Let $h_i,y_i,c_i$ be as in §2, $P_{ij}=P(\mathrm{Bin}(M,h_i)=j)$,
$g_i=A_i-B_i$, $\gamma_i=g_i h_i(1-h_i)/v_i=(1-r)m[1+b(1-q_i)](1-sq_i)$,
and $\bar q_i=[1+(M-2)h_i]/M$. For row vectors $U,V$,

$$
\begin{aligned}
 K_{ij}&=\lambda(1-2/M)\,(g_i/v_i)P_{ij}v_j,\\
 F_j&=2\lambda\sum_i V_i(g_i/v_i)^2P_{ij}v_j(q_j-\bar q_i),\\
 U&=(U+2bV)K+F. \tag{7}
\end{aligned}
$$

To derive it, condition on the parent state and on $j$. Child passenger
frequencies $X,Y$ within the two marker classes are independent binomial
fractions with means $u,w$, where $h_i u+(1-h_i)w=\nu+(1-2\nu)(p+bD)$ and
$u-w=(1-2\nu)g_i D/v_i$. Now $D'=v_j(X-Y)$ and $p'=q_j X+(1-q_j)Y$.
The covariance contribution to $E[(2p'-1)(X-Y)]$ is
$2[u(1-u)-w(1-w)]/M$. Substitution gives (7); monomorphic parents make no
contribution. This calculation is the reason one cannot just iterate the
mean LD multiplier. In particular $P_{ij}v_j$ is proportional to the law
of $1+\mathrm{Bin}(M-2,h_i)$, with sum $(1-1/M)h_i(1-h_i)$ and mean
frequency $\bar q_i$. Thus $F\mathbf1=0$, **not** generally $F=0$.

Put $f=(I-K)^{-1}\mathbf1$. This positive resolvent exists because for
$z_i=1/v_i$, $Kz\le\lambda(1-2/M)z$. The rows of $K$ are tilted binomial
laws times the strictly decreasing positive multipliers
$\lambda(1-2/M)(1-1/M)\gamma_i$. The tilted laws are stochastically
increasing in $i$ (couple their Bernoulli trials by common uniforms).
Consequently $K$ maps nonnegative decreasing columns to decreasing columns,
and $f=\sum_{n\ge0}K^n\mathbf1$ is **strictly** decreasing. Hence $F f<0$:
each term is a positive multiple of a strictly negative covariance between
$q_j$ and $f_j$ under the tilt, with positive $V_i$ by positive mutation.
Equation (7) yields

$$
 \sum_i U_i=2b V(f-\mathbf1)+Ff.
$$

At $b=0$ this is strictly negative. The finite chain with positive independent
mutation has positive transition probabilities and a stationary law continuous
in $b$ (e.g. by uniqueness and compactness). Therefore
$\partial_{b+} C_M(0)=2\sum_i U_i(0)/H_*(0)<0$. For sufficiently small
positive carry, $L_M<0$ and **$C_M<0$**. Example: $M=4,s=.9,k=.001,r=0$,
$\alpha=.2,\beta=.1,\nu=.01$ gives $ML_M=-8.549\times10^{-7}$,
$MB_M=1.252\times10^{-7}$ numerically. This is consistent with (6): the
neighbourhood of negative sign need not be uniform in $M$. At $M=2$ the
systematic term vanishes because every polymorphic passenger is at one half.

A second consequence is $C_M\le 2s k^2(1-1/M)$. Indeed, for $w_i=1/q_i$,

$$
 (Kw)_i=\lambda(1-2/M)\gamma_i[1-(1-h_i)^{M-1}]/h_i
       \le(1-s q_i)/q_i,
$$

using the binomial tilt, $b\le s$ and $h_i\ge m y_i$. Thus $(I-K)w\ge s\mathbf1$
and $f_i\le1/(s q_i)$. In the expression for $C_M$ discard $2b Ff\le0$,
leaving at most $2b^2V(2f-\mathbf1)/H_*$. Use the covariance bound
$D^2\le p(1-p)q(1-q)$ to conclude. This improves the simple envelope for
small $k$, without assuming that the systematic term is favourable.

## 6. Finite population obstructions, without a mixing-time assumption

Here the inputs are **per generation**, not simulation-scaled: $\nu=2\times10^{-9}$,
$u=7.87\times10^{-6}$, $\delta=.178$ ($s=2.80172\times10^{-6}$). For the
first bound only, take $\alpha=\beta=10^{-8}$ per W/S marker. All numerical
inequalities in this section can be certified by the short integer iteration
in `passenger_cm_bounds.py`; they do not rest on extrapolating §4.

### A. A shadow genealogy charged to stationary GC gain

Let $D_{\rm TV}$ be the stationary mean total variation distance of the
passenger-parent **individual** law from uniform, conditional on the parental
population *before seeing the offspring*. Couple each actual parent to a
uniform shadow parent with this statewise disagreement probability (maximal
coupling). This is possible without changing the actual experiment: given
the actual parent and state draw the shadow using the coupling's conditional
law. Use independent couplings for every offspring, with fresh randomness.
The full array of shadow choices in a generation is iid uniform conditional
on all the past. Consequently the later shadow arrays are independent of
the present joint array, although a shadow choice need not be independent of
the corresponding child marker.

Start with a uniform distinct pair, trace both shadows back, and put
$r_0=1-1/M$. After $j$ shadow steps the probability of being distinct is
$r_0^j$. Their locations and survival to this depth depend only on the
sample and **later** shadow arrays, so the probability of a disagreement on
one of these two shadow edges while distinct is at most $2D_{\rm TV} r_0^j$.
A union bound, without conditioning on previous agreement, gives

$$
 S_t\ge\left[r_0^t-2 D_{\rm TV}\sum_{j=0}^{t-1}r_0^j\right]_+ . \tag{8}
$$

This distinction between a shadow path and a retrospectively selected
lineage matters: a selected lineage need not see a typical marker state.

In the two-locus solver $D_{\rm TV}=b E[q(1-q)]$, at most
$k\alpha/(1-\alpha-\beta)$ by marker stationarity for $m>0$. In the tract
model couple the fair and biased decisions using the same uniform draw.
A passenger switch requires centre coverage and a nonzero GC contrast,
and occurs with probability at most $\delta$ on such an opportunity. For
integer GC count, $1_{G\ne0}\le|G|$, and **the excess total GC gain on the
covered tract is $\delta|G|$**. Fair copying with an independent mask gives
uniform passenger parents and zero mean marginal change. Therefore the TV
distance is at most the expected total GC gain. A product mixture preserves
the passenger-parent marginal and all marker marginals. If $\Delta_i$ is
the pre-mutation change of marker $i$, stationarity gives

$$
 D_{\rm TV}\le\sum_i E\Delta_i
 =\sum_i\frac{(\alpha_i+\beta_i)E q_i-\beta_i}{1-\alpha_i-\beta_i}
 \le\sum_i\frac{\alpha_i}{1-\alpha_i-\beta_i}
$$

for positive mutation slopes. This uses the **sum**, not a presumption that
every individual marker gains. It needs a closed set of markers accounting
for the GC gains of the choices; it would not charge a long tract to two
observed flanks while silently ignoring the other sites.

With up to two flanks, $D_{\rm TV}\le2\times10^{-8}/(1-2\times10^{-8})$.
Before clipping at zero, (8) starts at 1 and iterates
$z\mapsto r_0 z-2D_{\rm TV}$. The clipped lower sequence is increasing in
$M$ and decreasing in the budget. Summing $e\lambda^t$ times this sequence
with downward rounding gives:

| sufficient minimum $M$ | maximum flanks | certified $H_*$ greater than |
|---:|---:|---:|
| 1,100,000 | 1 | .0039992 |
| 1,200,000 | 2 | .0040608 |
| 2,000,000 | 2 | .0062676 |
| 10,000,000 | 2 | .0193637 |

A useful necessary condition for a dense model follows even from the
weaker union bound $\lambda^t S_t\ge[1-t(1/M+2D_{\rm TV}+1-\lambda)]_+$.
Sum and bound the decreasing triangle below by its integral. Then

$$
 D_{\rm TV}\ge \frac{e}{4H_*}-\frac{1/M+1-\lambda}{2}.
$$

At ten million copies the target requires at least $2.09\times10^{-7}$,
more than the entire reverse-mutation budget of 20 such markers, even
before accounting for incomplete coverage, sign cancellations, or loss of
associations. This is a necessary condition, not a sufficiency argument.

### B. A fourth-moment bound independent of background size

Even if the marker alphabet or its mutation rates change with $M$, bounded
parental mass and iid sampling alone rule out a positive limiting $C_M$ at
fixed $0<\nu<1/2$. Label the $M$ founders at one passenger position and
let $F_i$ be their descendant frequencies after $t$ generations, $w_i$ the
conditional probability of founder $i$ in the next copy. If $w_i\le B F_i$
for fixed $B$, then the expected sum of squared frequencies starts at $1/M$
and grows to at most $1/M+B^2 E\sum F_i^2$ in one step (see also
`LineageConcentration.lean`). For each fixed $t$ it tends to zero. Hence
$S_t\to1$; by §2, $H_*\to1/2$ and $C_M\to0$. In fact for any sequence
$\nu_M\to0$, $\sum\lambda_M^t S_t\to\infty$ by taking arbitrarily many
fixed terms, also giving $C_M\to0$. This argument requires independent
passenger flips and a representative stationary genealogy; it supplies no
uniform $1/M$ rate. The second-moment geometric estimate alone is loose.

A stronger finite inequality uses the extra structure

$$
 w_i\le F_i[1+s(1-F_i)],\qquad B=1+s.
$$

This holds by the §1 envelope applied to *any* binary founder tag, for a
single independent mask and total biased coverage $s/2$, or for the
ordered-pair rule with $b\le s$. It must be rechecked if many overlapping
choices affect the same passenger in one generation. Write $S^{(j)}=\sum_i F_i^j$
and $z_t=(E S^{(4)})^{1/3}$. By drawing a founder size-biased by $F_i$ and
using the power-mean inequality,
$E S^{(2)}\le z_t$, $E S^{(3)}\le z_t^2$, $E S^{(5)}\ge z_t^4$. Convexity
on $[0,1]$ gives $(1+s(1-F_i))^4\le1+(B^4-1)(1-F_i)$. Expanding the
binomial fourth moment using falling factorials and bounding $(M)_j\le M^j$,

$$
\begin{aligned}
 z_{t+1}^3 &\le E\sum_i[w_i^4+6w_i^3/M+7w_i^2/M^2]+1/M^3\\
 &\le z_t^3+(B^4-1)z_t^3(1-z_t)+6 B^3 z_t^2/M+7B^2 z_t/M^2+1/M^3\\
 &\le [z_t+A z_t(1-z_t)+2B^3/M]^3,\quad A=(B^4-1)/3.
\end{aligned}
$$

The last step is just expansion with nonnegative terms. Start at $z_0=1/M$;
the upper map is increasing on $[0,1]$ for $A\le1$, and can be capped at 1.
For the distinct pair, $S_t=M(1-E S^{(2)})/(M-1)\ge1-z_t$. At the stated
rates $A\le3.736\times10^{-6}$ and $2B^3\le2.00002$. Use these upper
coefficients and $M=22,000,000$ for all larger $M$. This gives
**$H_*>0.0038287$** without any restriction on the number or mutation rates
of the markers. As in A, the script rounds every upper-envelope update up
to units of $10^{-15}$, discards later nonnegative terms once the loss bound
reaches one, and uses $\lambda^t\ge1-t/125000000$ until this lower bound
vanishes. The final comparisons to .0038 use exact fractions. These
certificates address this particular target, not every possible apparent
plateau level.

## 7. Stationary computations and diagnostics

### Method

`passenger_cm.py` uses the given two-locus pair kernel. For three sites it
builds the joint output-background/parent-class law by tagging the baseline
centre 1 and the alternative 0 in the actual `choose` rule. It enumerates
four **flank** counts, not eight haplotype counts, and uses up to ten
unordered class pairs per count state. The reversed marker kernel is
$P_{ij}\pi_i/\pi_j$, with $\pi$ computed by the reference positive-sum
elimination. Within each block form the product of the two backward rows
and remove the same-individual diagonal. For transient matrix $Q$ solve
$(I-\lambda Q)y=\mathbf1/M$ (so $y$ is mismatch divided by $Me$), and
separately $(I-Q)t=\mathbf1/M$ for the mean time ratio. With distinct-pair
weights $\rho$ and scores $g_i=d_i/x_i$, the two normalized moments are
the averages of $-(g_i+g_j)$ and $-g_i g_j$ under weights proportional to
$\rho y$, times $1-1/M$. This is (2) with the replacement factor restored.
It avoids extracting a tiny flux by subtracting nearly equal rates. These
calculations are exact in state space, **floating point** in arithmetic.

For larger three-site populations `paths` simulates **only** background
multinomial draws, propagating (1) exactly conditional on that history. It
averages the numerators and denominator of (2) before division; it does not
condition on segregating passengers or flanks. It uses 512 independent paths,
half started all-W and half all-S, initializes the conditional matrix at the
neutral value, and reports delta-method SEs across independent path averages,
not across generations. The table includes the difference between the first
and last halves of the collection window and between starts. Burn-in and
collection, in units of $M$ generations, are in `PATH_CASES`. No finite
burn-in proves stationarity. This procedure removes rare passenger mutation
noise, **not** rare sweeps or slow background mixing. There is no inference
of $E[T]$ from $H_*/(2\nu)$ at nonzero $\nu$.

### Fixed synthetic fixtures

Two loci: $s=.25,k=1,r=0$; three sites: `INTERVALS`, $\delta=.25,r=0$;
both: $\alpha=.125,\beta=.0625,\nu=.01$. Rates in the table are multiplied
by $M$; divide by $M$ to get $C_M$. Rows with SE are path estimates,
other finite rows are reduced solves. Infinity rows are evaluations of the
proved limits, not regressions. The H limit .5 is mutation saturation.

| loci | $M$ | $H_*$ | $M L_M$ | $M B_M$ | $M C_M$ (SE) | $E[T]/M$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | .069638 | .00794 | .01134 | .01928 | .98025 |
| 2 | 32 | .266978 | .12117 | .03047 | .15163 | .84950 |
| 2 | 128 | .407297 | .16798 | .03328 | .20125 | .80556 |
| 2 | 256 | .448563 | .17675 | .03368 | .21042 | .79782 |
| 2 | 512 | .472788 | .18120 | .03387 | .21507 | .79394 |
| 2 | ∞ | .5 | .18570 | .03405 | .21975 | .79007 |
| 3 | 4 | .068488 | .01499 | .02418 | .03916 | .96103 |
| 3 | 8 | .116031 | .05437 | .03721 | .09158 | .91094 |
| 3 | 12 | .152166 | .08746 | .04359 | .13104 | .87532 |
| 3 | 16 | .181229 | .11294 | .04734 | .16028 (.00018) | — |
| 3 | 64 | .337480 | .21326 | .05763 | .27089 (.00008) | — |
| 3 | 256 | .444698 | .25211 | .06054 | .31265 (.00002) | — |
| 3 | 512 | .470573 | .25918 | .06103 | .32022 (.00001) | — |
| 3 | ∞ | .5 | .26641 | .06152 | .32792 | .72400 |

For example at $M=4$ the three-site path check gives $MC_M=.0392926\pm.0001257$
versus .0391645 from enumeration. The exact comparison to the eight-haplotype
chain checks both signed terms separately, including unequal spacing.

### Matched scaled-rate families

Let $M_b$ denote a **target copy count**, not the solver count $M$. Start
from $u=7.87\times10^{-6},\delta=.178,\alpha=\beta=r=10^{-8},\nu=2\times10^{-9}$
(the requested passenger rate, **not** the $10^{-8}$ centre in `tract_matched.py`).
Multiply $u,\alpha,\beta,r,\nu$ by $M_b/M$, leaving $\delta$ fixed. This
matches all five scaled rates, not the discrete generations. Use $k=K(20)$
from the human length mixture or full carry for two loci. For three sites
use `tract_matched.mask_law` at the indicated fixed distances, preserving
partial tracts and product recombination. No empirical polymorphism
conditioning enters these runs. Invalid coverage probabilities are not used.

The diagnostic to compare is **$MC_M$**. If a scaled-rate approximation
were accurate its equivalent per-target-generation rate would be
$MC_M/M_b$, **not** the solver's $C_M$. Neither equality of those scaled
quantities across $M$ nor exact rescaling of a Wright–Fisher chain is a
theorem here. In particular the quadratic component can be inflated at the
small solver sizes.

Two-locus solves, $M=512$; $k=K(20)=.420295$ except the final column:

| $M_b$ | $H_*$ | $M L_M$ | $M B_M$ | $M C_M$ | $M C_M$, full carry |
|---:|---:|---:|---:|---:|---:|
| 200,000 | .00079872 | 9.731e-6 | 8.597e-8 | 9.817e-6 | .00011797 |
| 1,000,000 | .00396750 | .00020051 | 1.685e-6 | .00020219 | .00232997 |
| 2,000,000 | .00787145 | .00035161 | 3.495e-6 | .00035510 | .00307750 |
| 4,000,000 | .01549747 | .00046674 | 7.015e-6 | .00047375 | .00332787 |
| 10,000,000 | .03702187 | .00054192 | 1.769e-5 | .00055961 | .00345062 |

For $M_b=2,000,000$ at 20 bp the $M=64,128,256,512$ results for $MC_M$ are
.00037750, .00036453, .00035822, .00035510. The final row of this sequence
corresponds to $1.78\times10^{-10}$ per target generation under the matching
heuristic, far below the required $5.45\times10^{-7}$. The fixed-rate
large-$M$ coefficients from (6) at unscaled 20 bp and 1 bp are .00061636
and .00317081 respectively, not interchangeable with these matched rows.

Three-site paths. The last **six** columns are in units of $10^{-6}$ for
the **dimensionless** $M$-multiplied quantities. Split = first half minus
last half for $MC_M$, start = all-W minus all-S.

| $M_b$ | bp each | $M$ | $H_*$ | $M L_M$ | $M B_M$ | $M C_M$ | SE | split | start |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 200,000 | 20 | 64 | .00079876 | 11.6 | .81 | 12.4 | 1.99 | 5.87 | 8.07 |
| 1,000,000 | 20 | 128 | .00396798 | 114.1 | 5.77 | 119.8 | 2.58 | −1.40 | 2.82 |
| 2,000,000 | 20 | 64 | .00787414 | 152.5 | 25.89 | 178.4 | 1.46 | 1.18 | −4.51 |
| 2,000,000 | 20 | 128 | .00787341 | 158.0 | 12.14 | 170.1 | 1.75 | −.73 | −.03 |
| 2,000,000 | 20 | 256 | .00787309 | 161.8 | 5.84 | 167.7 | 1.84 | −7.95 | 1.74 |
| 2,000,000 | 1 | 128 | .00784117 | 4219.5 | 151.23 | 4370.7 | 35.70 | 45.25 | 48.97 |
| 4,000,000 | 20 | 256 | .01550233 | 182.3 | 12.30 | 194.6 | 1.43 | 1.21 | 3.18 |
| 10,000,000 | 20 | 256 | .03703766 | 185.1 | 33.51 | 218.6 | .48 | .35 | .20 |
| 10,000,000 | 20 | 512 | .03703359 | 199.4 | 15.49 | 214.9 | .61 | 1.96 | .86 |

For the 200,000 target the mask law is also feasible at $M=4,8,12$. Reduced
stationary solves give $10^6 MC_M=23.11,17.60,15.53$, respectively, of
which the quadratic terms are $14.69,6.88,4.47$. This is a substantial
finite-step effect, not a clean size trend. The 200,000 path row is
particularly sensitive to rare events even with $2000M$ burn and $1600M$
collection; several splits exceed the SE of the overall
estimate (not the SE of the difference). Do not interpret small differences
as established slopes. At 20 bp the matched loss is of order $10^{-4}$ in
$MC_M$ around two million, compared to **1.089** required. Even the 1 bp
case is only .00437. For comparison the fixed-rate large-$M$ coefficients
(5) at 20 bp and 1 bp are .00022700 and .00515130, with limiting $E[T]/M$
.999773 and .994855. In these sparse models it is an effective fractional
loss and not a comparable plateau in the diversity itself.

## 8. Proof status, reproduction and what remains open

* `lean/src/LewontinParadox/PassengerCM.lean` proves `passengerCM_balance`,
  `passengerCM_fixed_point`, `quadraticCM_le`, `quadraticCM_le_of_het`,
  `abs_passengerCM_le_of_het`, `carry_shift_le_het`, `signed_pair_le_het`,
  `intervalShift_le_het`, `passengerCM_bounds_of_pair_system` (Bellman
  min/max implication), `passengerCM_two_locus_bounds` (the §2 rate bounds
  given the probabilistic row decomposition and matching forward/backward
  moments), `tilted_cross_moment` (conditional algebra in §5)
  and `parent_collision_bounds` (the individual probability argument in §3).
* `ParentalBounds.lean` proves `parentalS_columns`, `parentalS_gap`,
  `parentalS_bounds`, `two_locus_structural_bounds` and
  `parentalS_pairCoal_bounds`, including endpoints and both signs of the
  marker mutation slope. They cover the real formulas, not floating point
  clipping. The construction of the reversed stochastic kernel from the
  forward chain, conditional-history argument, operator and limit proofs,
  coupling, and fourth-moment argument above are **paper proofs**, not
  formalized end-to-end. The grid checks are regression tests, not universal
  proofs. The integer certificates verify the numerical implications of §6.
* From the repository root (Python 3, NumPy and SciPy):

  ```sh
  (cd lean && lake build)
  export OPENBLAS_NUM_THREADS=1
  python3 analysis/passenger/verify_bounds.py
  python3 analysis/passenger/passenger_cm_bounds.py
  python3 analysis/passenger/passenger_cm.py
  python3 analysis/passenger/passenger_cm.py --paths --jobs 6
  ```

  The last command repeats the deterministic tests and adds the seeded
  path tables. The forward-tilt check reconstructs $U,V$ from the backward
  pair solution and tests (7) at multiple $M,k$, including $k=0$. With pytest
  installed, `python3 -m pytest -q analysis/passenger/passenger_cm.py analysis/passenger/passenger_reference.py`
  also runs both modules' embedded test functions.

**Remaining question.** For a permanently GC-conserving, independently
mutating passenger, a strictly positive large-$M$ extra rate would require
escaping even the bounded-parent, independent-offspring argument in §6B
(or abandoning the independent genealogical readout). Growing the number
of ordinary flanks alone does not suffice. To sustain the *finite-range*
target where the bounds still leave room requires a large, consistently
signed alignment (§1), enough stationary GC gains to support transmission
changes (§6A), and persistence sufficient to concentrate ancestry. No such
dense-background law is exhibited here. For a specified larger tract model,
the missing quantitative work is to bound or compute its stationary
background histories and the signed forms (2) over the relevant sizes;
for an explicit limiting coefficient via (5), prove concentration or
analyze the nonconstant invariant dynamics instead. The fixed-alphabet
constants are not uniform as the mutation margin shrinks. Mapping scaled
experiments to true generations would require a controlled approximation
with an error bound. Shared reproductive shocks, size-dependent family
skew, a focal nucleotide that itself changes GC class, or passenger effects
on repair require separate models. These calculations do not establish
that any of those mechanisms occurs in nature.
