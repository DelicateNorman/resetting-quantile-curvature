# Resetting and the order of arrivals

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions as proposers, 50% each.

## A convexity question

A searcher starts at $1$ and moves as a Brownian motion with variance $2t$ in elapsed time $t$ until reaching the target at $0$. At independent Poisson times of rate $r\ge0$ it returns instantaneously to $1$ and resumes with fresh Brownian increments. Write $T_r$ for the first hit, $Q_r(t)=\Pr(T_r>t)$ for survival and $t_r(v)$ for the quantile at fraction $0<v<1$,
$$
                         Q_r(t_r(v))=1-v.
$$
Changing the diffusivity or initial distance only rescales time and rate.

**Is $r\mapsto t_r(v)$ convex for every $v$?** Equivalently, take $N$ independent copies, each with its own clock of the same rate. If $M_{k,N}(r)$ is the mean time of arrival number $k$, is every $M_{k,N}$ convex? Here $1\le k\le N$ are integers. Infinite values at zero rate are allowed for the means.

A chord violation at any one quantile would disprove both universal statements. We explain their equivalence in Section 2. If true, every one of the means is even strictly convex, hence has a unique optimizer.

## Motivation

Evans and Majumdar [1] solve the single-searcher mean problem. Belan [2] considers quantiles, and Biroli, Majumdar and Schehr [3] study the first of many arrivals. Vatash et al. [4] compute the full sequence of means and observe that the optimal rate increases with rank in this model. The proof below establishes that monotonicity for every population size, without assuming convexity.

\newpage

# 1. Results and notation

Write
$$
       F(y)=\frac{y^2}{1-e^{-y}},\qquad
       \lambda(y)=F(y)-y^2=\frac{y^2}{e^y-1}.
$$
Use their continuous extensions at zero. The rate $r=F(y)$ increases from zero to infinity with $y\ge0$. The decay exponent $\lambda$ has a unique maximum at the positive root $y_*$ of $y=2(1-e^{-y})$, as follows by differentiation. Write $r_*=F(y_*)=2y_*\simeq3.18725$.

**Theorem 1 (comparison of survival curves).**

* If $0\le r_1<r_2\le r_*$, then $Q_{r_2}(t)-Q_{r_1}(t)$ has exactly one zero for $t>0$. It changes from positive to negative there.
* If $r\ge r_*$, then $\partial_r Q_r(t)>0$ at every $t>0$.

**Theorem 2 (ordering of optimal rates).** All minima of the rank means and the individual quantile times are attained in $[0,r_*)$. For fixed $N$ and $k<l$, choose any minimizing rates $r_k,r_l$ of the respective rank means. Then
$$
               r_k\le r_l,\qquad r_k=r_l\ \Longrightarrow\ r_l=0 .
$$
The same assertions hold for any two quantile fractions $v<w$.

We also establish eventual strict convexity for a fixed quantile at large rates. The full convexity question remains open here.

The low-rate comparison uses two finite checks by interval arithmetic. The mathematical inequalities checked are in Sections 6 and 7 and all numerical details are in Section 10. The accompanying verifier uses no time discretization or simulation.

\newpage

# 2. Quantiles and rank means

Survival is continuous and strictly decreasing from one to zero. Conditioning on the resets gives a continuous, strictly positive first-hit density for $t>0$, since a hit with no reset already contributes. Indeed the density is a sum of convolutions of the defective reset-time and first-hit densities, converging locally uniformly by the factorial bound for a simplex. For each $r>0$ the tail is exponential or faster by independent attempts. For example, in each unit interval a reset in the first half and no further reset allows a fixed positive chance to hit before the end.

Uniform order statistics give
$$
 M_{k,N}(r)=\int_0^1 t_r(v)w_{k,N}(v)\,dv,\qquad
 w_{k,N}(v)=\frac{N!v^{k-1}(1-v)^{N-k}}{(k-1)!(N-k)!}.             \tag{1}
$$
Thus quantile convexity implies convexity of the means. In fact $M_{1,1}=(e^{\sqrt r}-1)/r$ for $r>0$ by [1] or (2) below. Its second derivative multiplied by $4x^6$, with $x=\sqrt r$, is
$$
                     (x^2-5x+8)e^x-8>0,
$$
by differentiation. Hence every chord between positive rates gives a strict quantile inequality on a set of positive measure if all quantiles are convex. The same holds for chords from zero since $\int_0^1 t_0(v)\,dv=\infty$ and the other two integrals are finite. The weights in (1) are positive, proving strict convexity of each mean.

Conversely take $k/N\to v$ with $0<v<1$. The beta law in (1) concentrates at $v$ by its mean and variance. For fixed $r$, $t_r(u)\le C_r/(1-u)^2$ by the tail bounds, using $Q_0(t)=\operatorname{erf}(1/(2\sqrt t))$. The fourth moment of $(1-u)^{-1}$ under the beta law is eventually bounded by the ratio of beta integrals, tending to $(1-v)^{-4}$. Thus the means converge to $t_r(v)$, proving the reverse implication.

\newpage

# 3. Renewal equations and small times

Write $*$ between functions for time convolution and use a hat for the Laplace transform in time. Conditioning at the first reset gives
$$
 Q_r(t)=e^{-rt}Q_0(t)+(r e^{-r\cdot}Q_0)*Q_r(t),\qquad
 \widehat Q_r(s)=\frac{1}{F(\sqrt{s+r})-r}.                     \tag{2}
$$
Indeed $\widehat Q_0(s)=(1-e^{-\sqrt s})/s$ by the reflection principle or the stopped diffusion equation [1]. The series
$$
          Q_r(t)=e^{-rt}\sum_{n\ge0}r^n Q_0^{*(n+1)}(t)
$$
has convolution factors bounded by $t^n/n!$. It permits rate differentiation on compact sets. In particular
$$
 \partial_r Q_r=Q_r*Q_r-tQ_r .
$$
Put $K=Q_0*Q_0-tQ_0$. With $\delta_0$ denoting unit mass at zero, the last derivative also equals
$$
 \partial_r Q_r=(e^{-r\cdot}K)*(\delta_0+rQ_r)*(\delta_0+rQ_r).
                                                                  \tag{3}
$$
This follows by differentiating the renewal transform
$\widehat Q_0(s+r)/(1-r\widehat Q_0(s+r))$.

## The zero-rate perturbation

Set $E_n(t)=\operatorname{erfc}(n/(2\sqrt t))$. Inverting $\widehat Q_0^2$ gives
$$
       K(t)=t E_1(t)+\int_0^t(E_2-2E_1)(u)\,du .
$$
This is the first variation at zero rate, related to Belan's quantile threshold [2]. We will need its sign for short times and its shape over the entire half-line.

\newpage

Writing $x=1/(2\sqrt t)$ gives
$$
 K'(t)=\frac{x e^{-x^2}}{\sqrt\pi}
       \left(1-2\int_1^2\exp[-x^2(v^2-1)]\,dv\right).
$$
The bracket decreases strictly from one to minus one as time increases. Also $K(0)=0$, and $K(t)\to-\infty$ by this same derivative formula. Thus $K$ has a unique positive zero $\tau$, and is strictly decreasing from then on. In fact $\tau>37/50$ since $K(37/50)>0$ from the explicit primitive
$$
   \int_0^t E_n(u)\,du=(t+n^2/2) E_n(t)
                            -n\sqrt{t/\pi}\exp[-n^2/(4t)] .
$$
The scalar checks are included in the verifier. By (3)
$$
           \partial_r Q_r(t)>0\quad (0<t<\tau,\ r\ge0).          \tag{4}
$$

## The remaining comparison

For $0\le y\le y_*$ we will show
$$
  \frac{d}{dt}\left(\frac{\partial_y\log Q_{F(y)}(t)}{t}\right)<0
                           \qquad(t\ge37/50).                    \tag{5}
$$
The derivative in $y$ is taken at fixed time. The factor $1/t$ is important. Without it, even the sign of the time derivative near the cutoff can change with rate.

For two distinct ordered rates up to $r_*$, integrating (5) between their parameters makes $t^{-1}\log(Q_{r_2}/Q_{r_1})$ strictly decreasing there. It starts positive by (4) and tends to $\lambda(y_1)-\lambda(y_2)<0$ by the representation in the next section. This proves the first part of Theorem 1 once we verify (5).

\newpage
# 4. Separating the pole

For $r=F(y)>0$ put $p=F'(y)$, $b=1/p$ and $\lambda=\lambda(y)$. We use
$$
 \begin{aligned}
  Q_r(t)&=2yb\,e^{-\lambda t}
       +e^{-rt}\int_0^\infty e^{-u^2t}
             \frac{2u\sin u}{\pi D}\,du,\\
  D&=u^2+(r u^2+r^2)\frac{2(1-\cos u)}{u^2}.
 \end{aligned}                                                    \tag{6}
$$
The pole term is the long-time contribution of [1]. We derive both terms to control the approximation uniformly at small rates.

In the variable $z=s+r$, the transform (2) equals
$$
                 L(z)=\frac{1-e^{-\sqrt z}}{z-r(1-e^{-\sqrt z})}
$$
on the plane cut along the negative real axis, with the principal square root. Its only pole there is at $z=y^2$. Indeed if $\sqrt z=h+ij$ with $h>0$, a zero of the denominator gives
$$
      h^2\ge r(1-e^{-h}),\qquad 2hj=r e^{-h}\sin j .
$$
For $j\ne0$ these imply $2h\le r e^{-h}\le h^2/(e^h-1)<h$, a contradiction. The real pole has residue $2y/p$.

On the upper edge $z=-u^2+i0$ the imaginary part of $L$ is $-\sin u/D$. Apply the Cauchy formula to $L(\zeta)/(\zeta-z)$ around the cut and the pole. The large circle vanishes since $L=O(1/|\zeta|)$ there. The small circle vanishes since $L$ is bounded near zero for $r>0$. The cut term is the integral in (6) with $e^{-u^2t}$ replaced by $(z+u^2)^{-1}$ and without the outside exponential. This proves (6) by Laplace transformation, with absolute integrability after division by $z+u^2$ for real $z>y^2$.

\newpage

# 5. A smooth remainder

Put $k=t^{-1/2}$, $x=y/k$, $g=e^{-x^2}/\sqrt\pi$, $E=\operatorname{erfc}(-x)$ and $G=g+xE$. Introduce
$$
     R(y,u)=\frac2\pi\left[\frac{p\sin u}{uD}
                                      -\frac1{u^2+y^2}\right].
$$
All singularities at zero are removable as shown in Section 6. The bounds there also justify the differentiations below, including right limits as $y\downarrow0$. Equation (6) becomes
$$
   q(t,y)=e^{\lambda t} Q_{F(y)}(t)/b
     =kG+\int_0^\infty e^{-t(y^2+u^2)}u^2 R(y,u)\,du.            \tag{7}
$$
Indeed the term subtracted from the cut integral is evaluated by
$$
 \frac2\pi\int_0^\infty e^{-t(y^2+u^2)}\frac{u^2}{u^2+y^2}\,du
                       =kg-y\operatorname{erfc}(x).
$$
Both sides have the same derivative in $t$ and vanish at infinity. Add $2y$ from the pole. The expression (7) extends continuously to $y=0$.

## Derivative test

Define
$$
      A=q/k,\quad B=q_y,\quad C=-tq_t/k,\quad J=-tq_{ty}.
$$
Since $\log Q_{F(y)}=-\lambda t+\log b+\log q$, condition (5) is equivalent to
$$
             B+J>k\,\frac{F''(y)}{p}\,A+\frac{BC}{A}.            \tag{8}
$$
Indeed the terms in $\lambda'$ cancel upon differentiating in $t$. We use the logarithmic derivative only where $q$ is positive, which holds at every finite time.

\newpage

# 6. Four bounds on the remainder

All terminating decimals in inequalities are rational numbers. For $0\le y\le1.6$ and $u\ge0$ the bounds are
$$
 \begin{aligned}
  -.110 &\le R\le -.104+.055y+.006u^2,\\
  .047-.035y-.007u^2 &\le R_y\le .060 .
 \end{aligned}                                                     \tag{9}
$$
We use the elementary bounds $0\le r<3.3$, $0<p<3.3$, $0<F''(y)<1.8$ and $y F''(y)<.86p$ on this interval. The finite checks for these and (9) on $u\le6$ are detailed in Section 10.

For $u\ge6$, $D\ge u^2$ gives
$$
 |R|\le\frac2\pi(3.3/u^3+1/u^2),\qquad
 |R_y|\le\frac2\pi\left(\frac{1.8}{u^3}
     +\frac{4(3.3)^2(1+6.6/u^2)}{u^5}+\frac{3.2}{u^4}\right).
$$
These imply (9) on the remaining range.

## Cancellation at the origin

For small arguments the two terms defining $R$ must be combined before evaluation. Use $v=u^2$, $z=-y^2$ and the entire functions
$$
    S(v)=\frac{\sin\sqrt v}{\sqrt v},\qquad
    W(v)=\frac{2(1-\cos\sqrt v)}{v}.
$$
Use $S_j,W_j$ for divided differences at one copy of $v$ and $j$ copies of $z$, with $S_0=S(v)$ and $W_0=W(v)$. Equivalently start with the function at $v$, subtract its value at $z$ and divide by $v-z$, repeating $j$ times with $z$ fixed. Use the continuous limits for repeated nodes.

\newpage

Write $a=r(r-y^2)$, so $aW(z)=y^2$. The factorization
$$
             D=(v-z)d,\qquad d=1+rW(v)+a W_1
$$
follows by expansion. Moreover $d|_{v=z}=p S(z)$ by substitution using $p=F'(y)$, or differentiation of $D$ in $v$ at $z$. Thus
$$
 \begin{aligned}
      R&=\frac2\pi\frac{P}{d},\qquad
      P=p S_1-r W_1-a W_2,\\
      P_y&=F'' S_1-2yp S_2-p W_1+2yr W_2-a' W_2+4ya W_3,\\
      d_y&=p W(v)+a' W_1-2ya W_2,\qquad
      a'=p(2r-y^2)-2yr .
 \end{aligned}                                                    \tag{10}
$$
We used $\partial_y W_j=-2yj W_{j+1}$, and likewise for $S_j$. This follows by differentiating the $j$ repeated nodes in a symmetric divided difference, or directly from its power series. Since $D>0$ away from $v=y=0$ for nonnegative $v,y$ in this range (using the limit at $v=0$), and $d=1$ at the origin, (10) gives the desired extension.

## A check on the scale

At $y=u=0$ the two values are $R=-1/(3\pi)$ and $R_y=1/(6\pi)$. They explain why a sign-free absolute error bound on both functions would be inefficient near zero. The slopes in (9) allow the shape to change away from the origin. After integration they yield explicit bounds even at very large times and very small rates, with $x=y\sqrt t$ of order one.

\newpage

# 7. From the remainder to a strict sign

Put $c=\pi g/4$. For $0\le y\le1.6$ and $0<k\le7/6$ define
$$
 \begin{array}{ll}
    U=.104-.055y-.009k^2,&V=U-.006k^2,\\
    W=.047-.035y-.0105k^2,&Z=W-.007k^2 .
 \end{array}
$$
Here $W$ denotes just this scalar. From (7)–(9) we obtain
$$
 \begin{aligned}
   L=G-.110k^2 c&\le A\le G-k^2c U=H,\\
                B&\le E+c(.060 k^3+.220 x k^2)=B_0,\\
                C&\le g/2-k^2 c(x^2 U+1.5 V)=C_0,\\
                B+J&\ge E-xg+c\big[k^3((1+x^2)W+1.5Z)\\
                     &\hspace{36mm} +2xk^2(x^2 U+1.5 V)\big]=T_0 .
 \end{aligned}                                                     \tag{11}
$$
To see this differentiate (7) before substituting $u=kw$. The leading terms for $A,B,C,B+J$ are $G,E,g/2,E-xg$ since $G'=E$. The remaining integrands with common measure $k^2 w^2 e^{-x^2-w^2}\,dw$ are respectively
$$
 R,\qquad kR_y-2xR,\qquad hR,\qquad k(1+h)R_y-2xhR
$$
at $(y,kw)$, with $h=x^2+w^2$. The measure has mass $k^2 c$ and its normalized second and fourth moments are $3/2$ and $15/4$. This gives (11). Also $B\ge E+c(k^3 W+2x k^2 U)>0$ since $E\ge1$, $U>0$ and $W>-.024$.

\newpage

For $0\le x\le4$, $0\le k\le7/6$ and $y=kx\le1.6$, the second finite check in Section 10 gives
$$
    L>0,\qquad C_0>0,\qquad
              T_0>k\frac{F''(y)}{p}H+B_0\,C_0/L.                \tag{12}
$$
In view of $B>0$, this suffices even if $C$ itself is negative.

For $x\ge4$, $k\le.4$. Then $0<U,V\le.104$ and $|W|,|Z|\le .05$. In particular
$$
  H\le G,\qquad L\ge xE,\qquad B_0<3,\qquad C\le g/2 .
$$
Using $x^j g<10^{-5}$ for $j=0,1,2$ (the products are decreasing there), we have
$$
  B+J>E-.001,\qquad
  k\frac{F''}p A\le .86(E+g/x),\qquad BC/A<.001.
$$
This again gives (8). Since $y_*<1.6$ and $t\ge37/50$ implies $k<7/6$, this completes (5) and proves the low-rate comparison of Theorem 1.

## Consequence at a single rate

For $0<y<y_*$, $\partial_r Q_r(t)$ itself has exactly one positive zero, going from positive to negative. Indeed (4) and (5) apply, and
$$
            t^{-1}\partial_y\log Q_{F(y)}(t)\longrightarrow
                                 -\lambda'(y)<0 .
$$
At fixed positive $y$ this limit follows directly from (6), because the cut term and its parameter derivative are exponentially smaller than the pole term. The integrand uses $D\ge u^2$, with $D$ also bounded below near $u=0$ when $y$ stays in a compact subset of $(0,\infty)$. At rate zero the conclusion is the earlier sign change of $K$.

\newpage
# 8. Resetting too often

Now $y\ge y_*$, $z=y^2>5/2$, $r=F(y)>3$, $\lambda=r-z$. Use the tilted survival $P(t)=e^{\lambda t}Q_r(t)$ and write
$$
               J=2rP+r^2 P*P .
$$
Our aim is to show that $J$ increases. First we explain why this suffices. Multiplying (3) by $e^{\lambda t}$ gives
$$
         e^{\lambda t}\partial_r Q_r(t)=K_z(t)+(K_z*J)(t),
                 \qquad K_z(t)=e^{-zt}K(t).                       \tag{13}
$$
Here and throughout, $\partial_r$ acts on $Q_r$ alone. Write $a(s)=s/(e^{\sqrt s}-1)$, so $\lambda=a(z)$. The total integral of $K_z$ is
$$
            \widehat Q_0(z)^2+\widehat Q_0'(z)
             =\frac{-a'(z)}{(z+a(z))^2}\ge0.
$$
The sign is by maximality and subsequent decrease of $\lambda(y)$ for $y\ge y_*$. Since $K$ changes sign just once, the primitive $I(t)=\int_0^t K_z(s)\,ds$ is positive at every finite $t>0$. For $t\ge\tau$, monotonicity of $K$ on this tail gives
$$
            I(t)\ge-\int_t^\infty K_z(s)\,ds\ge-K_z(t)/z .
$$
If $J'\ge0$, then
$$
              K_z*J=2r I+I*J'\ge2r I
$$
since $J(0)=2r$. As $2r>z$, this proves strict positivity in (13) for $t>\tau$, and the claim at and before $\tau$ is immediate as well.

\newpage

## A bound on the tilted renewal equation

Let
$$
    f_n(t)=\frac{n}{2\sqrt\pi\,t^{3/2}}\exp(-n^2/(4t)),\qquad
    B(t)=\sum_{n\ge1}\int_t^\infty e^{-zv} f_n'(v)\,dv .
$$
The elementary estimates below give
$$
                 \|B\|_{L^1}<.22,\qquad B(t)>-.26 .              \tag{14}
$$
The Laplace transform of $f_n$ is $e^{-n\sqrt s}$ by the Brownian hitting formula. Hence
$$
  \widehat B(s)=\frac{a(z)-a(z+s)}{s},\qquad
  \widehat P(s)=\frac1{s+a(z+s)-a(z)}
              =\frac1{s(1-\widehat B(s))}
$$
by (2). The absolute integral estimates behind (14) justify the interchanges. The transform equations give $P'=B+B*P'$ and $P(0)=1$, for example by summing the convolution series $\sum_{n\ge1} B^{*n}$ in $L^1$ and integrating it. The function $B$ is bounded and continuous by absolute convergence, so this derivative is continuous too.

Put $\delta=.29$. The bounds give
$$
     \|P'\|_{L^1}\le\frac{.22}{1-.22}<\delta,\qquad
     1-\delta\le P\le1+\delta,\qquad
     P'\ge-.26/(1-.22)^2.
$$
For the last inequality use $P'=B+B*P'$ with the series bound in the following form. The kernel satisfies $B\ge-.26$, and each negative contribution in a convolution power can be bounded by placing one negative factor in the supremum norm. We detail the resulting estimate next.

\newpage
For a convolution of $n$ copies of $B$, a negative product requires at least one negative factor. Sum the integrals over the $n$ choices for such a factor and use the $L^1$ bound on all remaining factors. Thus
$$
          B^{*n}(t)\ge -n\cdot .26\cdot (.22)^{n-1}.
$$
Summing gives the bound on $P'$. Now
$$
 \frac{J'}r=2P'+r(P+P*P')
      \ge-\frac{.52}{(1-.22)^2}+r(1-2\delta-\delta^2)>0 .
$$
This proves the required monotonicity.

## Proof of (14)

Let $Z=5/2$ and $w=\sqrt Z$. It suffices to bound the two sums
$$
 \begin{aligned}
   \sum_{n\ge1} I_n&=\sum_{n\ge1}\int_0^\infty t e^{-Zt}|f_n'(t)|\,dt<.22,\\
   \sum_{n\ge1} J_n&=\sum_{n\ge1}\int_0^\infty e^{-Zt}(-f_n'(t))_+\,dt<.26 .
 \end{aligned}
$$
Indeed the first follows as a sufficient bound by integrating $|B|$ and the second controls each $B(t)$ from below. For $n\ge5$ use
$$
          I_n\le(2+nw/2)e^{-nw},\qquad
          J_n\le (9/n^2)e^{-nw}.
$$
The first follows from $t|f_n'|\le(3/2+n^2/(4t))f_n$, integrating the second term by the identity $n^2 f_n/(4t)=t f_n'+3f_n/2$. The second bound uses $f_n'\ge0$ before $b=n^2/6$ and $-f_n'\le3f_n/(2t)$ afterwards. These estimates also give absolute integrability of the differentiated terms with weight $e^{-Zt}$ since $I_n/b$ bounds the negative tail integral and the signed integral is $Ze^{-nw}$.

\newpage

For $1\le n\le4$, let $b=n^2/6$, $u=w\sqrt b$, $v=n/(2\sqrt b)$, $l=e^{-nw}\operatorname{erfc}(u-v)$, $h=e^{nw}\operatorname{erfc}(u+v)$, and
$$
       H=\int_b^\infty e^{-Zt} f_n(t)\,dt
                   =\frac{l-h}{2},\qquad
       H_Z=-\frac{n}{4w}(l+h).
$$
The first identity follows by differentiating in the lower endpoint, then the second by differentiating in $Z$. With $d=e^{-Zb}f_n(b)$, integration by parts yields
$$
    J_n=d-ZH,\qquad
    I_n=(nw/2-1)e^{-nw}+2(bd+H+Z H_Z) .
$$
Including the geometric tail bounds gives sums below $.214$ and $.258$, respectively. Section 10 includes the scalar checks. This completes Theorem 1.

# 9. Optimal rates

All the quantiles and means are continuous at positive rates and lower semicontinuous at zero. This follows by the renewal formula, the positive continuous density and Fatou for (1). The tail bound in Section 2 is uniform on compact subsets of positive rates. Each function tends to infinity with $r$ since for fixed $s>0$ the transform (2) tends to $1/s$, giving $\mathbb E e^{-s T_r}\to0$.

Consequently minima exist. Since $\partial_r Q_r(t)>0$ on $r\ge r_*$, every quantile and rank mean has strictly positive derivative there. For the means, differentiate the survival integral for the rank, a polynomial in $Q_r$ with derivative $w_{k,N}(1-Q_r)$ in its argument. Differentiation is justified by $\partial_r Q_r=Q_r*Q_r-tQ_r$ and the uniform exponential tail. Thus all minimizers are below $r_*$.

\newpage

For $0\le r_1<r_2<r_*$, Theorem 1 gives a $v_0\in(0,1)$ such that
$$
         t_{r_2}(v)-t_{r_1}(v)
$$
is strictly positive below $v_0$ and strictly negative above it. Indeed the common survival value at the crossing is $1-v_0$. Thus a larger rate optimal for one fraction beats each smaller rate strictly at every later fraction.

For two ranks $k<l$ the ratio $w_{l,N}/w_{k,N}$ is strictly increasing. If $r_2$ is optimal for rank $k$, then
$$
                M_{l,N}(r_2)<M_{l,N}(r_1).
$$
If the right side is infinite this holds at once. Otherwise integrate the quantile difference against $w_{k,N}$ times the ratio minus its value at $v_0$. This integral is strictly negative, and the integral against $w_{k,N}$ alone is nonpositive. This proves the order of all minimizing rates.

## Strictness at positive rates

Two different fractions cannot share a positive optimal rate. At fixed positive $r<r_*$ a zero of $\partial_r t_r(v)$ requires a zero of $\partial_r Q_r(t)$ at the corresponding time by implicit differentiation. There is only one by Section 7.

Likewise, the derivative of the mean at rank $k$ is
$$
      \int_0^\infty w_{k,N}(1-Q_r(t))\,\partial_r Q_r(t)\,dt .
$$
If this vanishes, the derivative for the later rank $l$ is strictly negative by the same increasing ratio argument applied at the unique sign change in time. This proves Theorem 2, including possible ties at zero rate.

In particular the strict order between positive optimal rates does not require knowing the number of minima for any one rank.

\newpage
# 10. Finite interval checks

Run **verify.py** with python-flint. It uses real balls with 90 bits of working precision. The tests use strict comparisons of entire balls. A failure to separate the intervals triggers subdivision. At depth 34 an unresolved test would stop with an exception.

* The first rectangle is $0\le y\le8/5$, $0\le u\le6$. The predicate **point** checks (9) and the bounds on $r,p,F''$ stated at the start of Section 6, except for $r\ge0$ which follows by definition.
* The second rectangle is $0\le k\le7/6$, $0\le x\le4$. The predicate **final** skips boxes with $kx>1.6$ throughout. For all remaining boxes it requires $kx<1.7$ throughout before testing (12).

In each recursion a box is split in half along one coordinate, using the interval hull of the endpoints. The rule favors the first coordinate when three times its width exceeds the second width. Both subboxes must pass. The order of testing and choice of split do not affect validity.

## Analytic enclosures

For $0\le y\le1.7$, use the Bernoulli expansion
$$
     F(y)=y+\frac{y^2}2+\sum_{n\ge1}\frac{B_{2n}}{(2n)!}y^{2n+1}
$$
through $n=16$ and differentiate up to twice. To see the coefficient bound directly, apply the Dirichlet sine expansion to $\sinh(hx)/\sinh h-x$ on $(0,1)$ and differentiate at one. This gives $h\coth h=1+2\sum_{m\ge1}h^2/(h^2+\pi^2m^2)$ by the sine coefficients $2(-1)^{m+1}/(m\pi)$ of $x$. Put $h=y/2$. Expansion in $y$ now bounds the absolute coefficient by $2\sum_{m\ge1}(2\pi m)^{-2n}<4/6^{2n}$. Thus the three tails are each bounded by
$$
       4\sum_{n\ge17}(2n+1)^2\,1.7^{2n+1}/6^{2n}<10^{-13}
$$
by a geometric comparison with ratio $1/8$.

\newpage

For boxes wholly above $u=2.9$ evaluate $R$ and $R_y$ directly, using $D_y=p(u^2+2r)W(u^2)$. Otherwise subdivide until $u<3.1$ throughout before applying (10). The power series for $S,W$ use coefficients $(-1)^n/(2n+1)!$ and $2(-1)^n/(2n+2)!$, respectively, through degree 21 in $v$.

For a monomial $v^n$ the divided difference of order $j\ge1$ equals
$$
      \sum_{i=0}^{n-j}\binom{i+j-1}{j-1}v^{n-j-i}z^i.
$$
This follows by repeated subtraction and division as in Section 6. With $|v|,|z|\le10$, each remaining series tail for orders zero through three is bounded above in absolute value by
$$
            \sum_{n\ge22}\frac{n^3 10^n}{(2n+1)!}<10^{-17}
$$
by comparison with a geometric series of ratio $1/100$. The code adds the stated error radii explicitly.

The recurrence in **dd** starts with four zeros. Reading coefficients in descending order down to index one, replace
$$
            (a,b,d,e)\longleftarrow (va+c_n,zb+a,zd+b,ze+d)
$$
using the old values on the right. The three differences are $a+zb,b+zd,d+ze$. For a single monomial the recurrence sums the indicated powers by the binomial recursion, hence it also applies to the truncated series.

## Scalar bounds and replication

The scalar routine brackets $y_*$ between $1.59$ and $1.60$, checks $K(37/50)>0$ and bounds the two sums in Section 8 with $9/n^2$ replaced by $9/25$ for $n\ge5$ in the second tail. Our run gave 2606 terminal boxes for (9) and 2154 for (12), counting skipped boxes. The script checks the inequalities themselves. The numbers of boxes are given to aid replication.

\newpage

# 11. Convexity at large rates

Here is one direct partial result on the question. Uniformly on compact subintervals of $0<v<1$ we have, as $y\to\infty$ with $r=F(y)$,
$$
        \frac{d^2t_r(v)}{dr^2}\sim
             \frac{-\log(1-v)}{4y^4}\,e^y .
$$
This proves eventual strict convexity at each fixed fraction.

To check derivatives of the approximation, put $s=\lambda t$ and use (6). On any compact positive $s$ interval,
$$
         Q_r(s/\lambda)= e^{-s}\frac{2y}{F'(y)}
                                     + O(\exp(-c e^y)) .
$$
The error and all its mixed derivatives through order two in $s,y$ satisfy this bound for some $c>0$. Indeed the exponential in the cut integral is
$$
      \exp\{-s[e^y+u^2(e^y-1)/y^2]\}.
$$
For large $y$, $D$ is bounded below by a positive constant on $0\le u\le1$, and by $u^2$ for larger $u$. The remaining factors after two differentiations are bounded by a fixed polynomial in $u,y,e^y$, absorbed by part of this exponential.

Since $2y/F'(y)=1+O(ye^{-y})$ with the same order for two derivatives of the correction, $s_v=\lambda t_r(v)$ lies in a fixed compact positive interval for large $y$. By the implicit equation its difference from $-\log(1-v)$ and the first two $y$ derivatives of this difference are $O(ye^{-y})$. Thus $t=s_v(e^y-1)/y^2$ and its first two $y$ derivatives are each asymptotic to $-\log(1-v)e^y/y^2$. Applying
$$
      \frac{d^2}{dr^2}=\frac1{F'(y)^2}\frac{d^2}{dy^2}
                              -\frac{F''(y)}{F'(y)^3}\frac{d}{dy}
$$
gives the result since $F'\sim2y$ and $F''\sim2$.

\newpage

# 12. Scope and related work

The Brownian resetting model, renewal transform and simple pole description come from Evans and Majumdar [1]. Belan [2] studies the first variation of the quantile and identifies a threshold near $0.4123$. In the notation here it equals $1-Q_0(\tau)$, with $\tau$ from Section 3. By (4), all rates strictly increase the quantile time relative to zero rate at fractions up to and including this threshold. Indeed for each positive time up to $\tau$, the survival probability strictly increases with the rate by (3), including at $\tau$ for positive rates.

For the first arrival, Biroli, Majumdar and Schehr [3] study critical population sizes for independent and common resetting. The order statistic formulas and numerical monotonicity observation for the full independent problem are in Vatash et al. [4], especially Fig. 2. Our comparison treats independent resetting, identical initial distances and instantaneous returns. It makes no assertion about heterogeneous positions, common clocks or physical interactions.

The two theorems establish an order among optimizers and give a universal upper bound on all of them. They leave open the signs of the second derivatives at general rates. The single-crossing statement applies to two rates below or at the maximum of the decay exponent, and the pointwise monotonicity assertion applies above it. These two conclusions suffice for the optimizer ordering without a claim about the number of crossings between rates on opposite sides.

## References

1. M. R. Evans and S. N. Majumdar, [Diffusion with Stochastic Resetting](https://arxiv.org/abs/1102.2704), especially the backward equation and long-time survival.
2. S. Belan, [Median and Mode in First Passage under Restart](https://arxiv.org/abs/1906.05619v1), quantile variation and Fig. 2.
3. M. Biroli, S. N. Majumdar and G. Schehr, [Critical number of walkers for diffusive search processes with resetting](https://arxiv.org/abs/2303.18012v1), protocol A.
4. R. Vatash, E. Goldfarb, V. Yu. Rudyak and Y. Roichman, [Rank-dependent optimal resetting in multiparticle search](https://arxiv.org/abs/2609.23542v1), Section II and supplementary material.
