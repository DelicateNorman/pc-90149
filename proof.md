# A sharp recovery threshold for a clock in joint syndromes

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Problem.** [PC-90149, Ruxuan Chen, #1636](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636).
We use natural logarithms and the frequency intervals and the
**strictly greater than** $1/T$ error event of that problem. Only
the observed four bits in each round are used.

**Answer.** Put
$$
 b=J_0(1)=\sum_{j\ge0}\frac{(-1)^j}{4^j(j!)^2},
 \qquad r=\frac{345888}{6900025},\qquad E=\frac{1-b^2}{2}.
$$
The critical constant is
$$
 \boxed{\displaystyle\kappa_*=\frac{\sqrt 2}{r\sqrt E}
 =\frac{2}{r\sqrt{1-b^2}}=61.9722557077485\ldots .}
$$
For every fixed $\kappa>0$ the minimax risk satisfies
$$
 \lim_{T\to\infty} R_T(\kappa)=
 \begin{cases}
 1 & \kappa<\kappa_*,\\
 1/2 & \kappa=\kappa_*,\\
 0 & \kappa>\kappa_*.
 \end{cases}
$$
The middle line is extra. In fact, if $\kappa_T\to\kappa_*$ and
$(\kappa_T-\kappa_*)\sqrt{\ln T}\to c\in\mathbb R$, the limit is
$\Phi(-c r\sqrt E)$, where $\Phi$ is the standard normal cdf. In
this extension $\kappa_T$ is known at experiment size $T$.

The dominant spectral line can locate the carrier first. The limiting
cost comes from distinguishing order $T$ possible modulation frequencies
**after removing the carrier**, even when the carrier is given. In the
upper bound, we keep the aliases of strong lines for a final joint fit.
This avoids requiring independent Fourier ordinates or a nonresonance
hypothesis on the true parameters.

## 1. The observed statistical experiment

Write $p=1/20$, $q=1/50$ and
$$
 g_t(\eta)=\cos(2\pi f t+\phi+\sin(2\pi\nu t+\theta)),
 \qquad \eta=(f,\phi,\nu,\theta).
$$
Here $0\le t<T$ is integral, $f\in[.16,.19]$, $\nu\in[.031,.043]$
and both phases are on the circle in radians. Put $L=\ln T$ and
$a=\min(1/2,\kappa\sqrt{L/T})$. The cap is inactive eventually,
including in the stated window.

Let $u_m(y)$ be the one-block probability of syndrome $y$ conditional
on middle bit $m$. In the order $00,01,10,11$, the rows are
$$
 u_0=((1-q)^2,q(1-q),q(1-q),q^2),\quad
 u_1=(q^2,q(1-q),q(1-q),(1-q)^2).
$$
Let $h=(1-p)u_0+p u_1$ and $d=u_1-u_0$. In the two middle bits'
joint law, increasing the $11$ probability by $\delta=p^2 a g_t$ from
independence adds $\delta$ at $00$ and subtracts $\delta$ at $01,10$.
Marginalizing the middle bits therefore gives the exact observed law
$$
 P_{a g_t}(y,z)=h(y)h(z)+a g_t p^2 d(y)d(z)
              =P_0(y,z)(1+a g_t S(y,z)),\quad
 S(y,z)=p^2\frac{d(y)d(z)}{h(y)h(z)}.
$$
In particular $h=(2281,49,49,121)/2500$ and $d=(-24,0,0,24)/25$.
The score has null mean zero and second moment $r^2$, since
$$
 r=p^2\sum_y d(y)^2/h(y)
   =\frac{1}{400}\left(\frac{24}{25}\right)^2
     \left(\frac{2500}{2281}+\frac{2500}{121}\right).
$$
At the two specified extrema, total variation is
$p^2\|d\|_1^2/2=0.004608$. This checks the one-round baseline.

For each round use $Y_t=S(y_t,z_t)/r$ and $\xi_t=Y_t-\mathbb E_\eta Y_t$.
The exact affine law gives
$$
 Y_t=m_t(\eta)+\xi_t,\qquad
 m_t(\eta)=r a g_t(\eta),\qquad
 \operatorname{Var}_\eta(\xi_t)=1+O(a).
$$
The $\xi_t$ are independent across rounds, centered and uniformly
bounded. They need not be identically distributed. Set $A=r\kappa$
(or $r\kappa_T$), so $m=A\sqrt{L/T}\,g$ for large $T$.

## 2. Uniform probability estimates

All Euclidean inner products and norms of real time series are unscaled
sums over the $T$ times. For a deterministic real unit vector $v$
with $\|v\|_\infty\le C/\sqrt T$, the expansion of the exponential
and independence give for $|\lambda|=O(\sqrt L)$
$$
 \log \mathbb E_\eta e^{\lambda\langle v,\xi\rangle}
 =\lambda^2/2+O(a\lambda^2+|\lambda|^3/\sqrt T)
 =\lambda^2/2+o(1).
$$
Indeed $\sum|v_t|^3\le C/\sqrt T$ and the arguments per round are
uniformly small. With $\lambda=x\ge0$ this bounds the right tail at
$x=O(\sqrt L)$ by $\exp(-x^2/2+o(1))$; use $-v$ for the other side.
In particular for
$$
 H=\sqrt{2L}+L^{-1/4}
$$
a union over $T$ times any fixed power of $L$ succeeds with probability
$1-o(1)$ at threshold $H-o(L^{-1/4})$. Here success means no noise
score exceeds the threshold. The extra term tends to zero but adds
order $L^{1/4}$ in the exponent.

We also use a normal approximation for independent centered summands
of total variance tending to one and sum of absolute third moments
tending to zero. For clarity, successively replace them by independent
centered normals of the same variances. For each fixed smooth test
with bounded third derivative, the first two Taylor terms after the
constant cancel, and the total error is bounded by a constant times
the third moment sum (the normal third absolute moments obey a constant times the
original absolute third moments by Jensen's inequality). Approximate a half-line from above
and below by smooth cutoffs separated by an arbitrarily small fixed
width. Normal continuity proves the cdf limit, also for moving thresholds
converging to a finite value. The argument is uniform whenever the
moment bounds and limiting threshold are uniform. In particular it
applies to $\langle v,\xi\rangle$ above.

## 3. Spectral geometry, including exceptional parameters

Write $C_t=\cos(2\pi f t+\phi)$ and $R=g-bC$. The Jacobi–Anger
expansion is
$$
 g_t=\sum_{n\in\mathbb Z} b_n
  \cos(2\pi(f+n\nu)t+\phi+n\theta),\quad
 b_n=\sum_{j\ge0}\frac{(-1)^j}{2^{2j+n}j!(j+n)!}\quad(n\ge0),
 \qquad b_{-n}=(-1)^n b_n.
$$
Indeed, expand $\exp(z/2)\exp(-z^{-1}/2)$ on the unit circle and
take real parts after multiplying by the carrier exponential.
Absolute convergence permits regrouping. Integrating its squared
modulus gives $\sum_n b_n^2=1$. The alternating series yields
$0<b_n\le 1/(2^n n!)$ for $n\ge0$,
$.765<b=b_0<.766$, $.440<b_1<.441$, and
$$
 \sum_{|n|\ge3}|b_n|\le 2(1/48)/(1-1/8)=1/21.
$$

Take $M=\lceil L\rceil$, $\Delta=L^2/T$. A signed line is a
label $(s,n)$ with $s=\pm1$, $|n|\le M$, at frequency
$s(f+n\nu)$ modulo one. Use circular distances throughout line
comparisons, including at zero and the Nyquist frequency.
The truncation error is $o(L^{-j})$ in sup norm for every fixed $j$.
The normalized exponential sum
$D_T(x)=T^{-1}\sum_{t=0}^{T-1} e^{2\pi ixt}$ satisfies
$$
 |D_T(x)|\le\min(1,1/(2T\|x\|_{\mathbb R/\mathbb Z}))
$$
by the geometric series and the chord bound on sine.
Call a pair $(f,\nu)$ regular if every two distinct signed labels
are farther apart than $\Delta$. For regular pairs
$$
 T^{-1}\|R\|^2=E+O(L^{-2}),\qquad
 T^{-1}\langle R,C\rangle=O(L^{-2}).
$$
Indeed each signed coefficient has magnitude $|b_n|/2$, and the
diagonal squared amplitudes for $n\ne0$ sum to $E$ up to the tail.
All off-diagonal terms together cost $O(L^{-2})$, since the sum
of absolute coefficients is bounded independently of $M$.

For fixed $f$, the irregular $\nu$ occupy a union of at most
$O(L^3)$ intervals of length at most $2\Delta$ each. For a label
pair the condition is
$$
 \|(s-s')f+(sn-s'n')\nu\|_{\mathbb R/\mathbb Z}\le\Delta .
$$
When the coefficient of $\nu$ vanishes, the only distinct-label
case has distance $\|2f\|\ge.32$. Otherwise the nonzero integer
slope has absolute value at most $2M$, giving $O(M+1)$ possible
integer centers on the prescribed interval. The same interval count
works when comparing any candidate **noncarrier** line to any fixed
template's signed lines, since the candidate slope is then nonzero.

Two bounds require **no regularity**.

1. The score of the true carrier satisfies
$$
 \frac{\langle C,g\rangle}{\sqrt{T}\|C\|}
 \ge b/\sqrt2-1/21-o(1)>\sqrt E+\epsilon_0
$$
for some absolute $\epsilon_0>0$. Indeed $\|C\|^2=T/2+O(1)$, the
$n=\pm1,\pm2$ terms are uniformly separated from the carrier and
its negative, and the tail has norm at most $\sqrt T/21$.
The strict inequality follows already from $.765<b<.766$.

2. For any two parameters with
$\max(|f-f'|,|\nu-\nu'|)>1/T$, uniformly for all sufficiently
large $T$,
$$
 T^{-1/2}\|g(\eta)-g(\eta')\|\ge 1/100.
$$
To see this, evaluate the complex Fourier average
$T^{-1}\sum_t(g_t-g'_t)e^{-2\pi i\omega t}$ at a single frequency.
If $|f-f'|>1/T$, take $\omega=f$. Of the lines $|n|\le2$ only
the two positive carriers need be kept: the nearest other bands
end at $.159$ or start at $.191$. Negative frequencies stay away
modulo one, since each template's five positive frequencies lie in
$[.074,.276]$. The first carrier has amplitude $b/2$, and the
second contributes at most $b/4$. Subtract $2/21$ for the two
tails and $O(1/T)$ for separated lines.
If $|f-f'|\le1/T$, choose $s=\pm1$ such that
$|(f-f')+s(\nu-\nu')|>1/T$. This is possible because the larger
absolute value equals $|f-f'|+|\nu-\nu'|$. Use $\omega=f+s\nu$.
Only the corresponding positive first sidebands need be kept:
even the same-side second harmonic is separated by at least
$2(.031)-.043-1/T$. This gives a lower bound
$b_1/4-2/21-O(1/T)>1/100$, independent of the phases. In both
cases the claimed norm bound follows by Cauchy–Schwarz.

## 4. Converse for arbitrary estimators

Fix, for instance, $f=.175$ and $\phi=\theta=0$. From the
modulation interval select a $3/T$-spaced grid and discard every
irregular pair as defined above. This removes at most $O(L^3(1+T\Delta))=O(L^5)$
points. The remaining $N$ hypotheses have
$\ln N=L+O(1)$ and disjoint closed $1/T$ tolerance boxes.

Use a common auxiliary product law $Q$ with per-round parameter
$u_t=a b C_t$, i.e. the carrier alone in the observed affine law.
This is a probability measure for all sufficiently large $T$ and
need not correspond to an admissible clock. For hypothesis $j$
write $v_t=a g_t(\eta_j)$ and $Z_j=\ln(dP_j/dQ)$. Under $P_j$,
$$
 \mathbb E_j Z_j=\tfrac12 A^2 E L+o(1),\qquad
 \operatorname{Var}_j Z_j=A^2 E L+o(1).
$$
Indeed the summand is
$(v_t-u_t)S-(v_t^2-u_t^2)S^2/2+O(a^3)$.
Its expectation is $r^2(v_t-u_t)^2/2+O(a^3)$ and its variance
$r^2(v_t-u_t)^2+O(a^3)$. Use $Ta^3=o(1)$ and Section 3. The errors
are uniform. The centered summands after division by the standard
deviation are $O(T^{-1/2})$, so Section 2 applies.

For any estimator let $B_j$ denote success under target $j$, as
an event in the observation and randomization space. Include the
same independent random seed under $Q$. Splitting at
$z=\ln N-L^{1/4}$ gives
$$
 \frac1N\sum_j P_j(B_j)
 \le \max_j P_j(Z_j>z)+\frac{e^z}{N}\sum_j Q(B_j)
 \le \max_j P_j(Z_j>z)+e^{-L^{1/4}}.
$$
If $A\sqrt E<\sqrt2$ is fixed, the mean is below $z$ by order
$L$, so the right side tends to zero by Chebyshev's inequality.
In the window, $A\sqrt E=\sqrt 2+(cr\sqrt E+o(1))/\sqrt L$,
so the mean is $L+cr\sqrt{2EL}+o(\sqrt L)$ and the standard
deviation is asymptotic to $\sqrt{2L}$. Hence
$$
 \frac{z-\mathbb E_jZ_j}{\sqrt{\operatorname{Var}_j Z_j}}
 \longrightarrow -cr\sqrt E.
$$
Thus the worst-case error has lower limit at least
$\Phi(-cr\sqrt E)$, uniformly over estimators. In particular this
gives $1/2$ at equality. This comparison uses the actual observable
law, including for the auxiliary carrier.

## 5. An estimator uniform over the continuous parameter set

Work above threshold or in the stated window, for sufficiently large
$T$ (use any fixed default at smaller sizes). Use equally spaced
grids on each frequency interval including its endpoints, dividing
an interval of length $d$ into $\lceil dTL\rceil$ parts. Use
$\lceil 2\pi L\rceil$ equally spaced values on each phase circle.
A nearest grid point $\eta^\circ$ satisfies, uniformly,
$$
 \|g^\circ-g\|_\infty=O(L^{-1}),\qquad
 \|m^\circ-m\|=O(L^{-1/2}).
$$
Indeed, the sine and cosine are 1-Lipschitz, and multiplication by
$2\pi t$ amplifies each frequency error by at most $2\pi T$.
The same sup bound holds for the carrier approximation. Primes
denote generic grid candidates. The following lists used for
**analysis** depend on the true parameter, but the tests do not.

**Carrier test.** Keep $(f',\phi')$ if
$\langle Y,C'/\|C'\|\rangle>H$. The nearest carrier passes with
probability $1-o(1)$: by Section 3 and the grid error its mean
exceeds $H$ by at least a fixed positive multiple of $\sqrt L$.

For analysis, list all carrier candidates with a signed carrier
line within $\Delta$ of any true signed line (using $|n|\le M$,
including zero). The list size is polynomial in $L$ since an
interval of length $2\Delta$ contains $O(1+TL\Delta)$ frequency
grid points, and the phase grid has size $O(L)$. Outside the list,
$|\langle C',g\rangle|/T=O(L^{-2})$ by the exponential sum bound,
absolute coefficient sum and tail estimate. Hence the mean of
each tested score there is $O(L^{-3/2})$. The unit vectors have
sup norm $O(T^{-1/2})$. By Section 2 over $O(TL^2)$ tests, with
probability $1-o(1)$ every kept carrier belongs to this list.

**Modulation test.** For each kept carrier, try all $(\nu',\theta')$.
Keep every irregular template automatically. For a regular template
require $\langle Y,R'/\|R'\|\rangle>H$, with $R'=g'-b C'$.
For a regular $\eta^\circ$, the mean of its score is
$$
 A\sqrt L\left(
 \frac{\|R^\circ\|}{\sqrt T}
 +b\frac{\langle C^\circ,R^\circ\rangle}{\sqrt T\|R^\circ\|}
 +O(L^{-1})\right)
 =A\sqrt{EL}+O(L^{-1/2}).
$$
Here we used the uniform grid error and Section 3. The normalized
residual has sup norm $O(T^{-1/2})$. Thus the failure probability
of this test at the nearest template is $o(1)$ above threshold and
$\Phi(-cr\sqrt E)+o(1)$ in the window by Section 2. Indeed $H-A\sqrt{EL}\to-cr\sqrt E$ in the window. For an
irregular nearest template this failure probability is zero.
These are unconditional bounds on the tests, to be combined with
the carrier guarantee by a union bound.

For each carrier on the deterministic analysis list, list the
irregular templates and also every template with a signed
**noncarrier** line within $\Delta$ of any true signed line.
By the interval counts of Section 3 and the grid spacings, this
joint list still has size polynomial in $L$, including both phases.
For example, the carrier list is $O(L^5)$, and per carrier pair
there are $O(L^3(1+TL\Delta)L)=O(L^7)$ listed continuations.
Every other template over these carriers is regular and has
$|\langle R',g\rangle|/T=O(L^{-2})$: the truncated residual contains
only noncarrier lines, all separated from the true truncated
spectrum. Consequently the means of these residual scores are
$O(L^{-3/2})$. Applying Section 2 over at most $T$ times a fixed
power of $L$ tests shows that, with probability $1-o(1)$, all
joint survivors are on the deterministic joint list. We never
condition noise estimates on which carriers passed.

**Final fit.** Among joint survivors minimize $\|Y-m'\|^2$, using a
fixed tie rule and a fixed default if none survive. For any candidate
outside the true closed tolerance box, Section 3 gives
$d'=\|m'-m\|\ge A\sqrt L/100$, whereas
$d^\circ=\|m^\circ-m\|=O(L^{-1/2})$. Beating or tying the nearest
grid point requires
$$
 \left\langle \xi,\frac{m'-m^\circ}{\|m'-m^\circ\|}\right\rangle
 \ge\frac{(d')^2-(d^\circ)^2}{2\|m'-m^\circ\|}
 \ge\frac{d'-d^\circ}{2}.
$$
The right side is at least a fixed positive multiple of $\sqrt L$.
The unit vector has sup norm $O(T^{-1/2})$ by the distance bound
and $|g_t|\le1$. Thus the probability of any such comparison
succeeding on the deterministic joint list is $o(1)$, by Section 2
and its polynomial-in-$L$ size.

The only remaining error cost is the possible loss of the nearest
template in the tests. All bounds hold uniformly, even if the true
parameters change with $T$, lie at endpoints, or have exact or
near line collisions. Together with Section 4 this proves all the
limits claimed above. The construction is statistical; it makes
no assertion of computational efficiency or of a finite-sample
transition at the displayed constant.
