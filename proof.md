# Order in the inverse-square Ising chain at $K=34/25$

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / [Physics Commons PC-90018](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90018) / Partial result

**Theorem.** For the ferromagnetic Ising chain with exponent
$K\sum_{i<j}\sigma_i\sigma_j/(j-i)^2+h\sum_i\sigma_i$ in the Gibbs
weight, the spontaneous magnetization in the problem is at least
$41/50$ at $K=34/25$ and in a neighborhood of that coupling.
Consequently
$$
                  t_c>25/34,\qquad K_c<34/25.
$$

Here $t=1/K$. This improves the **lower** temperature endpoint
$7225/11544$ of Douglas and Mghirbi [DM, Theorem B.1].
The community solutions [#524](https://github.com/OpenRSI-Foundation/physics-commons/issues/524)
and [#1067](https://github.com/OpenRSI-Foundation/physics-commons/issues/1067)
address the other endpoint; no estimate from them is required.
We do not obtain the requested width $0.006$.

We use the overlapping blocks and initial estimate of [DM, Appendix B.3].
Their recursion charges every pair of disjoint bad children as a possible
parent failure. We let several defects occur. We pay for missing bridges
according to the lengths of the adjacent good runs. Summability makes
the pair term linear in the scale factor rather than quadratic. We
give all details, including the inherited initial estimate.

## 1. Finite random clusters

Use the free random-cluster measure on an interval: each unordered pair
at distance $r$ has Bernoulli parameter $1-\exp(-2K/r^2)$, and the
product law is reweighted by $2^{\#\text{components}}$, counting
isolates. Coloring components with independent fair signs gives
the zero-field Ising law: summing edges with equal colors allowed
leaves a factor $\exp(-2K/r^2)$ per unlike pair.

Conditioned on all edges other than one with parameter $a$, its open
probability is $a$ for already connected ends and $a/(2-a)$ otherwise.
Thus fixing exterior edges can only increase the internal law relative
to a free block, in stochastic order. Indeed couple single-edge
resampling with common uniforms from ordered states and pass to
stationarity on the finite graph. For disjoint blocks the probability
of specified decreasing internal events is at most the product of
their free probabilities, by successive conditioning.

\newpage

## 2. A recursion allowing several defects

Let $p(n,g)$ be the free probability of no cluster of size at least
$2ng$ on $2n$ sites. Assume $n\ge34000$, $0.82\le g\le0.91$,
$s=2Kg^2>1$, and take integers $D\ge6$, $C>D+6$.
Set
$$
 H=5-4g+0.001,\qquad F(r)=\left(\frac{2H}{H+r}\right)^s,
$$
$$
 E=\frac{2(H+D-1)F(D-1)}{s-1},\quad
 L=2+4\sum_{a=1}^{12}\min(1,2F(2a))
       +\frac{4(H+24)F(24)}{s-1}.
$$
**Recursion.** For $p\ge p(n,g)$,
$$
\begin{aligned}
 p\left(Cn,g\left(1-\frac{D+10}{2C}\right)\right)
 &\le p\,Q(g,p,D,C),\\
 Q(g,p,D,C)&=E+LCp+D(D+1)p+(2C)^6p^5/720 .
\end{aligned}                                                     \tag{1}
$$
The dependence on $K$ is implicit. We prove (1) in Sections 2–4.

Partition the parent into $2C$ successive cells of $n$ sites, numbered
from zero. Child $i$ consists of cells $i,i+1$, $0\le i\le2C-2$.
Expose precisely the union of the children's internal edge sets.
Call a child good if it has a cluster of size $\ge2ng$ using its own
edges. The cluster is unique. Consecutive good children have their
large clusters intersecting: both omit at most $2n(1-g)$ sites in
the shared cell, and $4(1-g)<1$.

Scan from left to right. On finding a bad child $i$, mark $i$ and
skip $i+1$ if present. Otherwise move by one. The marked children
are disjoint. If six or more are marked, charge at most
$(2C)^6p^6/6!$ by Section 1 and a union bound. No marks means
success, using alternate disjoint children.

For one to five marks, delete the marks and skipped indices, leaving
runs of good children. Between successive marks $i<j$ there are
$r=j-i-2$ good children in the intervening run. If such a run has
length zero, charge one unit of conditional failure to that marked
pair; it is included in $L$ below.

\newpage

The outside run lengths are $i$ and $\max(0,2C-3-j)$, for first
mark $i$ and last mark $j$. If both are below $D$, charge
$D(D+1)p^2$: there are $D$ possible first and $D+1$ possible last
indices, necessarily distinct here. Otherwise discard the one end
run shorter than $D$, if any. Keep every other run, including short
nonempty internal ones. The sum of lengths kept is at least
$2C-1-10-(D-1)=2C-D-10$.

A kept run of $r$ children gives a connected union of their large
clusters with at least $2ng\lceil r/2\rceil\ge ngr$ sites, by
selecting alternate children. Different runs have disjoint sites.
If adjacent kept unions are joined by open edges across each
intervening mark, we reach the required parent size.

## 3. Bridges over a single skipped cell

For a required bridge across mark $i$, the run on the left ends with
child $i-1$ and that on the right starts with child $i+2$. Their
unions extend at most to cell $i$ and start no earlier than cell
$i+2$, respectively. Thus **no joining edge has been exposed**:
no child contains both its endpoints. The two unions are already
internally connected. Conditional also on the other edges outside
this joining set, the probability of no bridge is at most
$$
 2\exp(-W),\qquad W=\sum_{x,y}2K/(y-x)^2
$$
over all cross pairs. Indeed it is $e^{-W}$ if already connected
and $2e^{-W}/(1+e^{-W})$ otherwise. This bound holds given just
the original exposure as well. No independence between bridges is needed.

For run lengths $r,t$, put $X=2\lceil r/2\rceil$, $Y=2\lceil t/2\rceil$.
In each run take alternate children starting nearest the gap.
In each of these disjoint children select $M=\lceil2ng\rceil$ sites
of its large cluster. Rank the selected sites outwards on each side.
A rank $a$ site is at offset at most
$$
  \lceil a/M\rceil(2n-M)+a-1
   \ \le\ a/g+2n(1-g)-1
$$
from its run's nearest possible endpoint. Indeed, in each full or
partial child one may miss at most $2n-M$ sites. The endpoints
themselves are separated by $n+1$. Thus for left and right ranks
$a,b$,
$$
       g(y_b-x_a)\le a+b+ng(5-4g)-g.
$$

\newpage

Integrate over $[a-1,a]\times[b-1,b]$ for each rank pair.
Since $0.001ng>2$, the denominator $u+v+ngH$ there dominates
$g(y_b-x_a)$. The rank counts are at least $ngX,ngY$.
Scaling both integration coordinates by $ng$ gives
$$
 W\ge s\int_0^X\int_0^Y\frac{du\,dv}{(u+v+H)^2}
     =s\log\frac{(H+X)(H+Y)}{H(H+X+Y)} .
$$
The failed-bridge probability is therefore at most
$$
  2\left(\frac{H}{H+X}+\frac{H}{H+Y}\right)^s
          \le F(X)+F(Y),                                      \tag{2}
$$
using convexity. This splits a bridge cost between runs, so a
second defect far away need not cause a large loss.

## 4. Summing the charges

Given the exposure, sum (2) over required bridges. The conditional
failure probability is also at most one, so we may cap each run's
combined charge at one. The empty internal run case needs no
bridge argument: a charge of one already covers it.

* Each end run used for a bridge has $r\ge D$ and charge at most
  $F(r)$. On each side, for each such $r$ there is only one possible
  adjacent mark, whose badness has probability at most $p$. The
  contribution is at most $2p\sum_{r\ge D}F(r)\le pE$ by integration
  from $D-1$.
* An internal run can abut two bridges. Given $r$, there are fewer
  than $2C$ possible pairs of successive marks, each bad with joint
  probability at most $p^2$. The charge at $r=0$ is one. For each
  $a\ge1$, the two lengths $2a-1,2a$ have individual charge at most
  $\min(1,2F(2a))$. Thus the expected contribution is at most
  $Cp^2 L$, using
  $\sum_{a>12}2F(2a)\le\int_{24}^\infty F(u)\,du$.

Together with the two-short-ends and six-mark bounds, these estimates
prove (1). They only use free probabilities as upper bounds for
decreasing events in disjoint children. In particular we never
multiply the probabilities of failures in overlapping children.

\newpage

## 5. The seed on 68,000 sites

Use $N=68000$, $n=N/2$, $g=0.91$, $\nu=(1-g)N/2=3060$,
$d=80$, and $B=2K=68/25$. We verify
$$
             p(n,g)<0.0000311.                              \tag{3}
$$
Here are the details of the seed method [DM, Lemma B.10].

Condition on a bad FK graph. Under fair coloring the absolute
mean spin is at most $g$ with probability at least $1/2$. Indeed
if two components of fractions at least $u=(1-g)/2$ receive
opposite signs this suffices. If there are two such components
use that event. Otherwise, if the largest fraction $c$ is at
least $1/2$, the remaining signed sum opposes the largest sign
(or vanishes) with probability at least $1/2$, leaving absolute
mean at most $c<g$. In the remaining case the second moment is
at most $c^2+u(1-c)\le 1/4+u/2<g^2/2$ (maximize on $[0,1/2]$).
Thus we need at most twice the Ising probability that each sign
occurs at least $\nu$ times.

For a kernel $J$ let $U_J$ sum $J_r$ over unlike pairs at distance
$r$, so relative spin weights are $e^{-B U_J}$ for $J_r=r^{-2}$.
Split $J=\varphi+\ell$, $\varphi_r=\min(J_r,(d+1)^{-2})$.
At a fixed minority count $j$ the smallest $U_\varphi$ occurs
for an end segment: for each sign its internal sum is at most that
of a contiguous segment, since ordered distances dominate rank
differences. There are then $\min(r,N-r,j)$ crossing pairs at
distance $r$. On our event use $j=\nu$ for a lower bound, giving
$$
 U_\varphi\ge
 C_*=\log\frac{\nu+1}{d+1}+\frac d{2(d+1)}
                 +\frac{\nu}{\nu+1}-\frac{\nu}{N-\nu+1}.
$$
The first $d$ distances give the second term. For distances from
$d+1$ through $\nu$ integrate $1/x$ from $d+1$ to $\nu+1$;
from $\nu+1$ through $N-\nu$ integrate $\nu/x^2$ likewise.

\newpage

**Residual numerator.** Keep only unlike pairs between adjacent
spin runs for $\ell$; this increases weights. Write $P_a=\sum_{r=1}^a\ell_r$.
The state $(a,b)$ consists of current and previous run lengths capped
at $d$ ($1\le a\le d$, $0\le b\le d$). With either first sign,
start at $(1,0)$. The matrix $M$ has outgoing transitions
$$
\begin{array}{ll}
 (\min(d,a+1),b)&\exp[-B(P_{\min(d,a+b)}-P_a)],\\
 (1,a)&\exp[-BP_a].
\end{array}
$$
The first adds a site of the same sign interacting with the preceding
run at distances $a+1,\ldots,a+b$; the second changes sign and
interacts with the entire current run. Capping is exact since
$\ell_r=0$ beyond $d$. Thus for $v\ge M^{160}\mathbf1$,
$Mv\le\lambda_+v$, the weight of the event is at most
$2e^{-BC_*}\lambda_+^{N-161}v_{1,0}$.

**Denominator.** Count words tiled by $+$ and $-^j+$ for
$1\le j\le16$. Their parsing is unique. Each minus run has
unlike-pair cost at most its cost alone in an infinite plus sea,
$$
 c_j=2\left(\sum_{r=1}^j r^{-1}+j\sum_{r>j}r^{-2}\right).
$$
Take $0<w_j\le e^{-Bc_j}$, $H'=1+\sum w_j$, and
$1<\lambda_-\le1+\sum w_j(H')^{-j}\le H'$.
With tile weights $1,w_j$ the total $W_n$ on length $n$ is
at least one through 16. Then
$W_n=W_{n-1}+\sum_j w_j W_{n-j-1}\ge\lambda_-^{n-16}$
by induction. Spin reversal doubles this lower bound since
the last sign distinguishes the families. We conclude that
$$
       p(n,g)\le
       2e^{-BC_*}v_{1,0}
       (\lambda_+/\lambda_-)^{N-161}\lambda_-^{-145}.          \tag{4}
$$

The integer certificate below bounds (4) above by
$31028902/10^{12}<0.0000311$. The two transfer bounds have
$\lambda_+<1.000174131$, $\lambda_->1.000134411$.

\newpage

## 6. Iteration and thermodynamic limit

Start with (3). At each row multiply $n$ by $C$. Round the
output density in (1) down and the new upper probability $pQ$ up:
the printed integers represent the indicated scalings.

\begin{center}
\begin{tabular}{rrrr}
\hline
$D$ & $C$ & $10^8g_{\rm new}$ & $10^{12}p_{\rm new}$\\
\hline
28 & 990   & 89253535 & 18255126\\
36 & 1463  & 87850369 & 10817534\\
46 & 2162  & 86712621 & 6346288\\
56 & 3455  & 85884396 & 3807840\\
66 & 5106  & 85245225 & 2228563\\
76 & 8160  & 84796016 & 1290855\\
84 & 13041 & 84490409 & 732127\\
90 & 20841 & 84287706 & 400818\\
\hline
\end{tabular}
\end{center}

Call the last values $g_*,p_*$. From there use $D=260$,
$C_j=\lceil26000(3/2)^j\rceil$, $j\ge0$, with no further
density rounding. The density never falls below
$$
       g_*\left(1-135\sum_{j\ge0}C_j^{-1}\right)
        \ge g_*(1-405/26000)>0.82.
$$
If the input failure bound is $p_j=p_*(3/5)^j$, then
$$
 Q(g_j,p_j,260,C_j)
 \le Q(0.82,p_*,260,26001)\le0.453772<3/5.
$$
Indeed $H$ increases and $s$ decreases when $g$ decreases, so the
bounds for the charges only increase (all bases used in $F$ are
below one, for $r\ge2$). Also $C_j\le26001(3/2)^j$ and both
$(3/2)(3/5)$ and $(3/2)^6(3/5)^5$ are less than one. Induction
gives good blocks of unbounded lengths with probability tending to
one.

For any fixed $h>0$, on a free interval of length $l$ with total
spin $X$, the mean per site at field $h$ is at least
$(hl)^{-1}\log\mathbb E_0 e^{hX}$ by convexity. Along the good-block
sequence the expectation is at least
$(1-p_j)\cosh(0.82hl)$ by independent coloring. Thus the limiting
mean is at least $0.82$ before and after sending $h$ down to zero.

\newpage

For completeness, the free-segment mean limit at fixed $h>0$
exists. Add a vertex pinned plus with bonds to all sites having
parameter $1-e^{-2h}$. The same expansion as in Section 1 gives
each mean as its connection probability to the pinned vertex.
These probabilities increase under enlarging the interval by the
same conditional comparison. The centered limits bound all sites
above and centered finite windows bound all but a vanishing boundary
fraction below. This gives the mean limit by squeezing and also
monotonicity in $h$.

Strictness at the temperature endpoint follows by continuity.
The true seed probability on fixed $N$ is continuous in $K$ and
strictly below the input bound. With the first eight density
choices fixed, iterate the continuous probability expressions (1)
without rounding, starting at $0.0000311$. The final ratio test,
using that output instead of $p_*$, has strict slack at $34/25$.
It therefore still holds for nearby couplings, as does $s>1$.
This proves the theorem. $\square$

## 7. Finite verification

Run \texttt{python3 -ISB certify.py}. It uses only integers and
fractions, with grid $1/S$, $S=10^{20}$:

* Enclose $e^{-x}$ by Taylor sums at $-x/32$ through degrees 20
  (upper) or 21 (lower), then square five times, rounding in the
  indicated direction. The argument magnitude before squaring is
  at most one. For $c_j$ bound $\sum r^{-2}$ by its first 1000
  terms plus $1/1000$.
* Round matrix entries and each matrix action upward. Starting from
  ones, take 160 steps to get $v$, then bound the largest next-step
  ratio upward and check every row. Round the lower tile bound down.
  In (4) use $((d+1)/(\nu+1))^{68/25}$ for the logarithmic part
  of the exponential; compute the other powers by upward repeated
  squaring.
* For (1) replacing $s$ by $\lfloor1000s\rfloor/1000>1$ only
  increases the bounds. All fractional powers are rounded up by
  integer root comparisons after clearing denominators. The
  verifier checks all table entries by generation and tests the
  last ratio with $C=26001$.

**Source.** [DM] S. Douglas and N. Mghirbi,
[Which critical temperatures are computable?](https://zenodo.org/records/24665146),
version 2.0.0, Appendix B, especially Theorem B.1 and Lemmas B.8–B.10.
See also the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/174).

Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code,
verification and writing.
