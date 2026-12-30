# Can switching erase the period at the edge of an active oscillator?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## Question

Consider the stationary solution in dimensionless units of
$$
           \ddot X+2a\dot X+(1+a^2)X=\sigma(t),\qquad a>0 ,
$$
where $\sigma$ takes values $\pm1$ with equal stationary probabilities and changes sign at each event of a Poisson process of rate $\lambda>0$. There is no further noise. Set
$$
   h=\pi a,\qquad q=e^{-h},\qquad X_0=\frac{1+q}{(1-q)(1+a^2)}.
$$
This is the largest position in the stationary support. Study the edge by the transform
$$
 F(s)=\mathbb E\exp[-s(X_0-X)],\qquad s>0 .
$$
Define the positive normalizing function
$$
 H(s)=\exp\left(-\frac{(\log s)^2}{4h}+b\log s\right),
 \qquad b=\frac14+\frac{\log(\lambda\sqrt{\pi})-\pi\lambda}{h}.
$$

**For every fixed $a,\lambda>0$, is**
$$
     \liminf_{s\to\infty}F(s)/H(s)
          <\limsup_{s\to\infty}F(s)/H(s)\ ?
$$

The oscillator rings at angular frequency one. During one half oscillation its impulse response changes sign and loses a factor $q$ in magnitude. Large positive displacements require the sign changes of the force to track that motion. The question asks if the half-period always remains visible in the extreme statistics.

\newpage

## Results for review

**Theorem 1.** There is a positive continuous $h$-periodic function $P$ such that
$$
                 F(s)/H(s)=P(\log s)+O(s^{-1/4}).
$$
At each fixed $a$ and phase, $P$ is real analytic in $\lambda>0$. In particular the question is exactly whether $P$ is nonconstant. The period $h$ need not be a minimal period in this statement.

**Theorem 2.** For each $a>0$, the answer is yes for all sufficiently small positive switching rates. More generally at each fixed $a$ the set of possible exceptions has no accumulation point in $(0,\infty)$.

**Theorem 3.** At $a=2$ the following comparison holds for every $1/1000\le\lambda\le1/100$:
$$
              P(\log 1500)>1.37\,P(\log 100).
$$
At $\lambda=1/100$ the ratio lies strictly between $3.68$ and $3.77$.

**Moment version.** With $s_n=2n/X_0$ the same phase is recovered from the even position moments:
$$
     \frac{\mathbb E (X/X_0)^{2n}}{2H(s_n)}
                 = P(\log s_n)+O(n^{-1/4}).
$$
Thus the question is equivalent to nonconvergence of this normalized moment sequence.

The first two theorems and the moment version are analytic. The third includes ball arithmetic. The comparison at a single rate uses direct propagation of a two-state process as a second method.

\newpage

# 1. Response and half periods

The two characteristic roots are $-a\pm i$. Convolution with the decaying impulse response, followed by time reversal of the stationary reversible sign process, gives the representation in law
$$
           X=\int_0^\infty e^{-at}\sin t\,\sigma(t)\,dt .
$$
Put
$$
     f(t)=2 e^{-at}\sin t\quad(0\le t\le\pi),\qquad
     M=\int_0^\pi f(t)\,dt=\frac{2(1+q)}{1+a^2}.
$$
Integrating the absolute impulse response gives $M/(2(1-q))=X_0$. This bound is sharp. On any finite number of half periods the process has positive probability of starting positive and switching once in arbitrarily small neighborhoods of the internal nodes and nowhere else. The remaining displacement error after $k$ half periods is at most $2X_0q^k$. Exact attainment has probability zero since it would require a switch exactly at the first node.

Write $F_\pm$ for the same transform conditional on the initial sign. On the first half period the loss is the integral of $f$ while the sign is negative. On the next, the roles of the signs interchange and the cost scale is multiplied by $q$.

With $p=e^{-\lambda\pi}$, write the weighted transition matrix on the first half period as
$$
       p\begin{pmatrix}A_s&B_s\\D_s&C_s\end{pmatrix}.
$$
Rows index initial signs and columns final signs, positive first. The weight is the exponential of minus $s$ times the loss on this interval. The Markov property gives
$$
 \binom{F_+(s)}{F_-(s)}
 =p\begin{pmatrix}B_s&A_s\\ C_s&D_s\end{pmatrix}
       \binom{F_+(qs)}{F_-(qs)}. \tag{1}
$$
The column exchange is essential even when there are no switches in the first interval.

\newpage

# 2. Bounds for the four entries

Write $I(u,v)=\int_u^v f(t)\,dt$ for $0\le u\le v\le\pi$ and define
$$
 \begin{aligned}
 L_s&=\int_0^\pi e^{-s I(0,v)}\,dv,&
 R_s&=\int_0^\pi e^{-s I(u,\pi)}\,du,\\
 J_s&=\int_{0<u<v<\pi}e^{-s I(u,v)}\,du\,dv .
 \end{aligned}
$$
The ordered Poisson integrals with the factor $p$ removed have density $\lambda^k$ for $k$ switches. For real positive rates they imply
$$
 \begin{aligned}
  1&\le A_s\le e^{\lambda^2 J_s},\\
  \lambda R_s&\le B_s\le\lambda R_s e^{\lambda^2 J_s},\\
  \lambda L_s&\le D_s\le\lambda L_s e^{\lambda^2 J_s}.
 \end{aligned} \tag{2}
$$
For $A_s$ each negative excursion uses a pair of switches. Integrating over $j$ ordered disjoint intervals costs at most $J_s^j/j!$, by allowing overlaps and ordering by starting point. In $B_s$ and $D_s$ there is also a negative interval at the right or left end, respectively. Keeping only this interval gives the lower bound and dropping the extra disjointness restrictions gives the upper one.

The determinant identity
$$
                     A_s C_s-B_sD_s=e^{-sM} \tag{3}
$$
follows from the trace of the weighted generator. Its two off-diagonal entries are $\lambda$ and its diagonal entries are $-\lambda,-\lambda-s f(t)$. The transition matrix solves the corresponding linear system by conditioning over an infinitesimal step. Its determinant is the exponential of the integrated trace. Removing $p$ from each row gives (3).

All four entries are entire in $\lambda$ by the ordered integrals. On complex compact sets the errors after the first terms of (2) are bounded in absolute value by the corresponding upper minus lower expressions evaluated at $|\lambda|$.

\newpage

## Size of the excursions

We will use
$$
 J_s\le\frac{\pi^2}{2\sqrt{qs}},\qquad
 L_s=\frac{\sqrt\pi}{2\sqrt s}(1+O(s^{-1/4})),\qquad
 R_s=\frac{\sqrt\pi}{2\sqrt{qs}}(1+O(s^{-1/4})).
$$
Indeed $f(t)\ge (4q/\pi)\min(t,\pi-t)$. On an interval $[u,v]$ the minimum here dominates $\min(t-u,v-t)$, so $I(u,v)\ge q(v-u)^2/\pi$. Integrate this Gaussian bound over the length and allow a starting range of length $\pi$.

The two endpoint integrals $L_s,R_{s/q}$ have costs at distance $x$ from the respective ends given by
$$
       s\int_0^x2e^{\mp at}\sin t\,dt.
$$
For $s\ge1$ put $\delta=s^{-1/4}$ and $m=e^{-a\delta}(1-\delta^2/6)$. For $x\le\delta$ the costs lie between $smx^2$ and $s e^{a\delta} x^2$. For $x\ge\delta$ they are at least $m\sqrt s$. These comparisons give the two asymptotics above, with constants depending on $a$. More explicitly for
$$
                 I_s=\sqrt{s/\pi}\,(L_s+R_{s/q})
$$
we have
$$
 e^{-a\delta/2}(1-e^{-\sqrt s})\le I_s
 \le m^{-1/2}+2\sqrt{\pi s}\,e^{-m\sqrt s}. \tag{4}
$$
For the lower bound extend the faster Gaussian to infinity and subtract its tail beyond $\delta$. For $v\ge0$ the fraction of a half Gaussian beyond $v$ is at most $e^{-v^2}$ by translating its integration variable. Each individual endpoint integral obeys the analogous bounds after normalization by its own half Gaussian.
\newpage

# 3. Existence and analytic dependence

Put $c=\lambda\sqrt\pi/2$. The normalization satisfies
$$
          H(s)/H(qs)=2pc/\sqrt{qs}.
$$
For a fixed $a$ and complex $\lambda$ close to any positive rate take the local branch of the logarithm real on positive rates. Define the column
$$
       Y(s)=H(s)^{-1}
           \binom{F_+(s)}{\sqrt s F_-(s)/c}.
$$
Equation (1) gives
$$
  Y(s)=T_s Y(qs),\qquad
  T_s=\frac{\sqrt{qs}}{2c}
       \begin{pmatrix}
          B_s& c A_s/\sqrt{qs}\\
          \sqrt s C_s/c&D_s/\sqrt q
       \end{pmatrix}.
$$
By (2)–(4), uniformly on a sufficiently small closed disk of rates,
$$
         T_s=\Pi+O(s^{-1/4}),\qquad
         \Pi=\tfrac12\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$
In fact $A_s=1+O(s^{-1/2})$ so we can use (3) for $C_s$ at large $s$. The factors in the lower left entry cancel the order $1/s$ of $B_s D_s$.

The initial transforms on a compact $s$ interval extend holomorphically to this disk. Stop the loss integral at an integer time $k$. The finite ordered integrals are entire in the rate. The total variation of the complex Poisson weights up to time $k+1$ is $\exp((|\lambda|-\Re\lambda)(k+1))$. The pathwise change of the exponential weight on adding the last interval is at most $2s e^{-ak}/a$. The weights on that last interval have total mass one, so the same bound times the total variation controls successive differences. Choose the disk so that $|\lambda|-\Re\lambda<a/2$. The series converges locally uniformly, giving the asserted extension and continuity in $s$. The real-rate identity (1) then extends by analyticity.

\newpage

## Convergence to a common component

Let $s_k=s_*q^{-k}$ with $1\le s_*\le1/q$. The maximum row sum norm of $\Pi$ is one. Thus $Y(s_k)$ is uniformly bounded since the product of $1+O(q^{k/4})$ is bounded. As $\Pi^2=\Pi$,
$$
      \Pi Y(s_k)-\Pi Y(s_{k-1})=O(q^{k/4}),
      \qquad (1-\Pi)Y(s_k)=O(q^{k/4})
$$
where $1$ denotes the identity operator. Hence both components converge to a common value with error $O(q^{k/4})$. Convergence is uniform in $s_*$ and locally uniform in the complex rate, so the limit is continuous in $s_*$ and holomorphic in that rate.

For positive rates the limit is strictly positive. All entries of $T_s$ and both components of $Y(s)$ are positive. For sufficiently large $k$ the smaller component is bounded below by the preceding smaller component times $1-C q^{k/4}>0$. The product of these lower bounds on growth is positive.

The limits at $s_*=1,1/q$ agree since the sequences differ by one step. Define $P(\log s_*)$ as half the common limit and extend periodically. This gives the same definition for every $s_*>0$. Since
$$
    F(s)/H(s)=\tfrac12(Y_1(s)+c s^{-1/2}Y_2(s)),
$$
this proves Theorem 1.

## Why the mean is insufficient

This argument allows a constant function of the phase. Positivity and existence alone yield the same two leading orders
$$
        \log F(s)=-\frac{\log^2 s}{4h}+b\log s+O(1)
$$
whether or not any periodic variation survives. We next estimate the bounded term itself.

\newpage

# 4. A scalar estimate uniform at small rates

For real $\lambda>0$ put $r_s=F_-(s)/F_+(s)$. The determinant gives
$$
 r_s=\frac{D_s}{A_s}+
       \frac{e^{-Ms}}{A_s(B_s+A_s r_{qs})}.
$$
In particular the last term is at most $e^{-Ms}/(\lambda R_s)$. Since $f(\pi-t)\le2t$ on $[0,\pi]$, we have $R_s\ge e^{-1}/\sqrt s$ for $s\ge1$. Set
$$
  g(s)=\frac{F_+(s/q)H(s)}{F_+(s)H(s/q)}
       =\frac{\sqrt{s}}{\lambda\sqrt\pi}
                     (B_{s/q}+A_{s/q}r_s).
$$
From (2) and the bound for $J_s$,
$$
 e^{-K_s} I_s\ \le\ g(s)\ \le\
 e^{K_s}\left(I_s+\frac{e\,s\,e^{-Ms}}{\lambda^2\sqrt\pi}\right),
 \qquad K_s=\frac{\pi^2\lambda^2}{\sqrt{qs}} . \tag{5}
$$
Indeed the upper exponent bounds $\lambda^2(J_s+J_{s/q})$ and the lower estimate uses $D_s/A_s\ge\lambda L_s e^{-\lambda^2J_s}$. By telescoping and Theorem 1 we have for every $s\ge1$
$$
    2P(\log s)=\frac{F_+(s)}{H(s)}
                    \prod_{k\ge0} g(s q^{-k}). \tag{6}
$$
The left side uses twice the unconditional phase since the product propagates a conditional transform.

For $L=\log(1/\lambda)\to\infty$, choose a fixed $d>2/M$ and set $s=dL$. Then the product in (6) tends to one. In fact (4) gives $I_t=1+O(t^{-1/4})$, summable over $t=s q^{-k}$ with sum of errors $O(s^{-1/4})$. The same holds for $K_t$. The remaining additive errors have sum $O(s e^{-Ms}/\lambda^2)=o(1)$ since their successive ratio is bounded by $q^{-1}\exp(-Ms(q^{-1}-1))$.

\newpage

# 5. Nonconstancy and possible exceptions

For a path starting with the positive sign and never flipping, the loss is
$$
             D=X_0-\frac1{1+a^2}
                =\frac{2q}{(1+a^2)(1-q)} .
$$
Set $\Delta=2q/(1+a^2)$. For any path starting positive with $k$ flips and constant thereafter, the improvement over that path of no flips is at most $k\Delta$.

To see this, write
$$
  U(t)=\int_t^\infty e^{-av}\sin v\,dv
             =\frac{e^{-at}(a\sin t+\cos t)}{1+a^2}.
$$
A negative interval $[u,v]$ gains $2(U(v)-U(u))$ in position. The minimum of $U$ is $-q/(1+a^2)$ at $\pi$. If $v\le\pi$ there is no gain. For $v\ge\pi$ we have $U(v)\le q^2/(1+a^2)$ by the successive extrema. Thus the gain is at most $2\Delta$ for the two flips, and at most $\Delta$ for a final interval ending at infinity.

Take
$$
             2/M<d<1/\Delta,\qquad s=dL .
$$
This interval is nonempty because $q<1$. Freeze the path at $T=2\log L/a$. The transform changes by a multiplicative factor between $\exp(\pm 2s e^{-aT}/a)$, tending to one. The number of flips before $T$ is Poisson with mean $\lambda T$. For the frozen path the transform divided by $e^{-sD}$ is bounded below by $e^{-\lambda T}$ from the no-flip path and above by
$$
         \exp\{\lambda T(e^{s\Delta}-1)\}.
$$
Both tend to one because $d\Delta<1$. In particular $F_+(dL)\sim e^{-dLD}$ as $\lambda\downarrow0$.

\newpage

For any two fixed $d_1,d_2$ in this open interval, substitution into (6) now gives
$$
 \lim_{\lambda\downarrow0}
 \frac1L\log\frac{P(\log(d_2 L))}{P(\log(d_1 L))}
       =\frac{\log(d_2/d_1)}{h}-D(d_2-d_1).
$$
The contributions from the difference of the squared logarithms divided by $L$ vanish, while $b/L\to-1/h$. The strictly concave function $d\mapsto h^{-1}\log d-Dd$ cannot be constant on the interval. Choosing unequal values proves nonconstancy for every sufficiently small positive rate. In fact the ratio of the largest to the smallest phase value diverges.

Fix any one rate with a nonconstant phase and choose two phases with distinct values there. Keep these phases fixed while varying the rate. Their difference is real analytic on the positive half-line by Theorem 1, and is nonzero somewhere. Its zeros are isolated. Every rate with a constant phase must lie in this zero set, proving Theorem 2.

## Even moment measurement

By symmetry the normalized even moment before division by $H$ and after division by two is the expectation of $(X/X_0)^{2n}$ on $X>0$, with the indicator included. Set $y=(X_0-X)/X_0$. On $0\le y\le n^{-2/3}$,
$$
            (1-y)^{2n}=e^{-2ny}(1+O(n^{-1/3}))
$$
uniformly by Taylor's formula. Elsewhere both the exponential and the power with its indicator are bounded by $\exp(-2n^{1/3})$. This error is smaller than any inverse power of $n$ even after division by $H(s_n)$. Theorem 1 gives the stated moment estimate.

For every phase $\theta$, take integers nearest to $(X_0/2)e^{\theta+kh}$ as $k\to\infty$. Their $\log s_n$ approach $\theta$ modulo $h$. Thus the entire range of $P$ occurs as subsequential limits in both formulations.
\newpage

# 6. An explicit interval of rates

In this section $a=2$ and $1/1000\le\lambda\le1/100$. For all $s\ge10^4$ we claim
$$
                        |\log g(s)|\le2 s^{-1/4}. \tag{7}
$$
Put $t=\sqrt s\ge100$ and $\delta=t^{-1/2}\le1/10$. We have $1/600<q<1/500$, $M>2/5$, $K_s<\delta^2/40$ and $m>4/5$. Moreover
$$
       2\sqrt\pi\,t^2 e^{-4t/5}<1/100,\qquad
       2000000\,t^3 e^{-2t^2/5}<1/100 .
$$
Both left sides decrease and the program checks them at 100. The two exponential errors on the upper side of (4) and (5) are therefore each bounded by $\delta^2/100$, using $e/\sqrt\pi<2$. Also $e^{-t}<\delta^2/100$ there. Thus
$$
  -\log g(s)\le \delta+\delta^2/40+2\delta^2/100,
$$
and, using $-\frac12\log(1-\delta^2/6)\le\delta^2$,
$$
      \log g(s)\le\delta^2/40+\delta+\delta^2+2\delta^2/100.
$$
This proves (7).

## Two phases

For $s\ge100$, use (4) and (5) on the first step. Use (7) for all subsequent steps, since $s/q>10^4$. The absolute log contribution after the first step is at most
$$
                \frac{2s^{-1/4} q^{1/4}}{1-q^{1/4}} .
$$
For the lower end of the first-step range use the lower sides of (4) and (5) with $\lambda=1/100$ in $K_s$. For the upper end also use $\lambda=1/1000$ in the additive error in (5).

\newpage

Write $s_0=100$, $s_1=1500$. Equation (6) gives the phase ratio as a product of three factors. The first has a lower bound from the event of no flips up to the first node:
$$
            F_+(s_1)/F_+(s_0)\ge e^{-\pi/100-2X_0 q s_1}.
$$
The second is $H(s_0)/H(s_1)$. For a lower bound replace $b$ by its upper bound $1/4+h^{-1}\log(\sqrt\pi/100)$. The third is the product at $s_1$ divided by the product at $s_0$, with products as in (6).

Using 180-bit Arb arithmetic, [verify.py](verify.py) gives
$$
\begin{array}{lr}
  \text{conditional transform ratio}&>0.31471\\
  \text{normalizing factor ratio}&>10.4367\\
  \text{product at }s_1&>0.78222\\
  \text{product at }s_0&<1.86289
\end{array}
$$
The resulting lower bound exceeds $1.37$. The proof uses no monotonicity assumption on the phase as a function of switching rate.

## Direct calculation at $\lambda=1/100$

A separate calculation in [frozen.py](frozen.py) propagates the actual process up to a finite cutoff and then uses (7). For each $s_*=100,1500$ take $s=s_*q^{-4}$. Compute $F_+(s)/(2H(s))$, beginning with weights $(1/2,0)$ for a matching and an opposing sign. This is just the positive initial contribution. By (6) the subsequent product converts it to the phase of the unconditional transform.

On half period $j$, numbered from zero, the penalty rate is zero for a match and $2z$ for a mismatch, where $z=s q^j e^{-2t}\sin t$ in local time. For constant $z$ propagate over each cell with the matrix exponential of the cell length times
$$
          \begin{pmatrix}-\lambda&\lambda\\\lambda&-\lambda-2z\end{pmatrix}.
$$

\newpage

Put $w=\sqrt{\lambda^2+z^2}$ and $k=\lambda/(w+z)$. Eigenvectors are $(1,k),(-k,1)$ with eigenvalues $-\lambda(1-k),-\lambda-z-w$. This avoids subtracting two nearly equal large numbers. Interchange the signs at every half period.

Subdivide $[0,\pi/2]$ at $(\pi/2)(i/8192)^6$ and reflect the mesh. An interval enclosure of the function on the cell gives two constant potentials, truncating negative lower bounds to zero. Using upper potentials decreases every path weight. Using lower ones increases it. These comparisons persist under averaging. After ten half periods the remaining weight multiplier lies between $\exp(-2X_0 s_* q^6)$ and one, for either sign.

For the product in (6) beginning at $s=s_*q^{-4}$ the remaining absolute log error is at most $2s^{-1/4}/(1-q^{1/4})$ by (7). With this correction the phase enclosures are
$$
 6.6083<P(\log 100)<6.6734,\qquad
 24.5989<P(\log 1500)<24.8915.
$$
The program tests the ratio before decimal rounding and obtains the second assertion of Theorem 3.

# 7. Scope and sources

The possible exceptional rates in Theorem 2 would require all phases to agree. Equality of two selected phases alone would not provide a counterexample. A proof of nonconstancy for almost every rate still leaves the question open.

N. R. Smith and O. Farago, [Nonequilibrium steady state for harmonically-confined active particles](https://arxiv.org/abs/2208.06848v2), equations (55)–(57) and Appendix E, treat the support edge in the short-correlation large-deviation regime. Their rate function does not give the bounded term in this fixed-rate limit.

D. Dutta, A. Kundu, S. Sabhapandit and U. Basu, [Harmonically trapped inertial run-and-tumble particle in one dimension](https://arxiv.org/abs/2406.06120), equations (12) and (34) and the underdamped analysis. Setting mass one, friction $2a$, stiffness $1+a^2$ and propulsion magnitude one gives the same position bound $X_0$. We use the exact sign process and its half-period transition matrices.
\newpage

# Appendix. A finite moment test

For an independent finite calculation, [moments.py](moments.py) starts with the oscillator dynamics. Let
$$
 Z(t)=\int_0^\infty e^{(-a+i)u}\sigma(t-u)\,du,\qquad
 Y=Z/(2i).
$$
Then $X=Y+\bar Y$ and $\dot Y=(-a+i)Y-i\sigma/2$. For $d=j+k$ let
$$
 b_{jk}=\frac{\mathbb E[Y^j\bar Y^k\sigma^{d\bmod 2}]}{j! k!}.
$$
By symmetry this equals the conditional moment divided by the factorials given $\sigma(t)=1$. Stationarity between flips plus the jump contribution to the odd sign power gives
$$
 (ad+i(k-j)+2\lambda(d\bmod 2)) b_{jk}
       =\frac i2(b_{j,k-1}-b_{j-1,k}).
$$
Start at $b_{00}=1$, set negative indices to zero and use the formula for $d>0$. The conditional exponential moment coefficient of order $d$ is $\sum_{j+k=d}b_{jk}$. The even coefficients also give the unconditional even moments upon multiplication by $d!$.

Compute through order 900 at $a=2,\lambda=1/100$. Taylor's remainder for the conditional exponential moment multiplied by $e^{-sX_0}$ is at most $(sX_0)^{901}/901!$. Arithmetic at 1984 bits encloses the following quantities:
$$
\begin{array}{c|c}
 \mathbb E(X/X_0)^{900}&(0.03999631,0.03999632)\\
 F_+(100)/(2H(100))&(6.57390,6.57391)\\
 F_+(1500)/(2H(1500))&(24.72860,24.72861)
\end{array}
$$
These are finite values, before the product in (6). The program also checks rejection of a series cut off too early. This comparison is separate from the proof of the phase bounds.
