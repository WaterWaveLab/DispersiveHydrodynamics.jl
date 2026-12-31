// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= From a periodic wave to a spreading fan <models-integrable>

A step supplies two states. A periodic wave needs more information,
including a wavelength and an amplitude. The missing information comes
from matching the two ends of a modulated wave train. At a harmonic edge
the amplitude vanishes. At a solitary edge the wavelength diverges.
A conserved phase connects these limits. In @fig-hero_dsw_overview the
first ripples and the leading crest follow the two predicted rays.

== Reading the dispersion relation

Insert a perturbation proportional to $exp(i(k x-omega t))$. Each space
derivative contributes $i k$ and the time derivative contributes $-i omega$.
For a tail proportional to $exp(-kappa(x-s t))$, replace $k$ by $i kappa$.
The table gives both frequencies through one function $C$,
$ omega=k C(k^2), quad tilde(omega)=-i omega(i kappa)=kappa C(-kappa^2),
  quad c_g=C(q)+2q C'(q), quad q=k^2. $
Use only the real branch connected to zero, stopping at the first pole.
For water put $B=sigma/(rho g h^2)$ and define
$ W(q)=sqrt(g h(1+B h^2 q) T(h^2 q)), quad
  T(y)=cases((tanh sqrt(y))/sqrt(y) & quad "for" y>0,
             1 & quad "for" y=0,
             (tan sqrt(-y))/sqrt(-y) & quad "for" y<0). $
The sign $epsilon=plus.minus 1$ selects the wave family. The speed
$c_0$ adds uniform transport and $v_0$ is the frame speed. In the
scalar rows $u$ is the background, $alpha,lambda,e$ set the flux,
and $b,d$ set dispersion. For a conduit $A$ is area and $n,m$ are
the constitutive exponents. Water has depth $h$, gravity $g$ and
current $u$. The SGN correction is $b$. In optics $rho$ is intensity,
$u$ the phase gradient, $p$ the dispersion coefficient, $lambda$
the defocusing strength and $gamma$ the saturation coefficient.
The advective speed is $2p u$, with $p=1/2$ in the saturable row.

#block(breakable: false)[
  #set text(size: 9.8pt)
  #set par(justify: false)
  #table(columns: (31%, 69%), inset: (x: 5pt, y: 4pt),
    table.header([*Equation*], [*Phase law for either sign of the argument*]),
    [Korteweg–de Vries], [$C(q)=c_0+alpha u-d q$],
    [Gardner], [$C(q)=c_0+6u(1-alpha u)-q$],
    [Modified KdV], [$C(q)=6e u^2-d q$, with $e=plus.minus 1$],
    [Benjamin–Bona–Mahony], [$C(q)=(c_0+alpha u)/(1+d q)$],
    [Benjamin–Ono], [$C(k^2)=alpha u-d abs(k)$. The tail is algebraic.],
    [Kawahara], [$C(q)=alpha u-b q+d q^2$],
    [Whitham], [$C(q)=lambda u-v_0+W(q)$],
    [Conduit], [$C(q)=n A^(n-1)/(1+A^(n-m) q)$],
    [Serre–Green–Naghdi], [$C(q)=u+epsilon sqrt(g h(1+b h^2 q)/(1+(b+1/3)h^2 q))$],
    [Defocusing Schrödinger], [$C(q)=2p u+epsilon sqrt(2p lambda rho+p^2 q)$],
    [Saturable Schrödinger], [$C(q)=u+epsilon sqrt(rho/(1+gamma rho)^2+q/4)$],
    [Two-layer MCC], [Use the two roots of the pressure balance below.],
    [Free-surface Euler], [$C(q)=u+epsilon W(q)$],
  )
]

For the Miyata–Choi–Camassa (MCC) row put $h$ equal to the lower depth
fraction, $l=1-h$, $v=u_2-u_1$, $u_1=-h v$, $u_2=l v$.
Use density ratio $r=rho_1/rho_2$ in the inertia, or one in the
Boussinesq approximation. Pressure elimination gives
$ h r (1+l^2 q/3)(C-u_1)^2+l(1+h^2 q/3)(C-u_2)^2=h l(1+tau q). $
The derivation in @sec-mcc-bores specifies the tension and velocity units.

The long-wave balances of @Korteweg1895 and @Peregrine1966 motivate
the third derivative and the mixed derivative. The regularized equation
of @Benjamin1972a multiplies the time derivative by $1-d partial_x^2$,
giving the denominator above. The fifth derivative of @Kawahara1972
contributes $+d k^5$ for coefficient $+d$. The viscous conduit of
@Lowman2013 has $n=2$, $m=1$.

The column models of @Serre1953a and @Green1976 follow from the
shallow-water action of @Clamond2009. The correction of @Clamond2015c
changes both the inertia and the restoring force. In contrast, the
potential of @Luke1967 is harmonic throughout the water column. The
no-flow condition at the flat bed gives the vertical factor
$cosh(k(z+h))/cosh(k h)$. Its surface derivative is $k tanh(k h)$.
Combining the kinematic condition $eta_t=phi_z$ with
$phi_t=-(g+sigma k^2/rho)eta$ in the current frame gives $W$.
The one-way model of @Whitham1974 retains the rightward linear branch.

== How the unit step selects its crests <sec-kdv-gp>

The construction of @Gurevich1974[(14)–(28)] uses the field $6u$ in
our units. Work first with $u_t+6u u_x+u_(x x x)=0$.
For a wave of speed $V$ integrate once and then multiply by $2u'$ and
integrate again. With primes in the travelling coordinate this gives
$ u''=V u-3u^2+A, quad
  (u')^2=-2u^3+V u^2+2A u+B=-2 product_(j=1)^3 (u-w_j). $
Write $r_1 lt.eq.slant r_2 lt.eq.slant r_3$, $S=sum_j r_j$,
$w_j=S-2r_j$. Comparing coefficients gives $V=2S$,
$A=-sum_(i<j) w_i w_j$ and $B=2w_1 w_2 w_3$.
The allowed bounded interval is $[w_2,w_1]$.

*Determine a period.* Put $D=r_3-r_1>0$, $m=(r_2-r_1)/D$.
The substitution $u=w_1-2m D Z$ cancels the three factors to give
$Z_theta^2=4Z(1-Z)(1-m Z)$ with $theta=sqrt(D)(x-V t)+theta_0$.
Taking $Z=op("sn")^2(theta|m)$ gives
$ u=w_3+2D op("dn")^2(theta|m), quad
  L=2K/sqrt(D), quad k=2 pi/L, quad macron(u)=w_3+2D E/K. $
Indeed the half-period is the integral from zero to one in $Z$.
Setting $Z=sin^2 phi$ gives $K=integral_0^(pi/2)(1-m sin^2 phi)^(-1/2)dif phi$.
Multiplication by $1-m Z$ in that integral gives the corresponding
integral $E$ with exponent $1/2$. The complete third kind $Pi(n|m)$
adds the factor $1/(1-n sin^2 phi)$ to the integrand of $K$.
The functions `elliptic_K`, `elliptic_E`, `elliptic_Pi` and
`jacobi_elliptic` all take the parameter $m$.

*Transport the phase.* Equality of the two mixed derivatives of a
phase with gradients $k,-k V$ gives $k_t+(k V)_x=0$.
When only $r_i$ varies the characteristic speed is
$(partial_i (k V))/(partial_i k)=V-2L/(partial_i L)$.
Differentiation under the integrals gives $E'=(E-K)/(2m)$ and
$K'=(E-(1-m)K)/(2m(1-m))$. For the latter identity subtract the
integral of the derivative of
$sin phi cos phi/sqrt(1-m sin^2 phi)$, whose endpoint values vanish.
Using $partial_i m=((m-1),1,-m)_i/D$ yields
$ V_1 &= V-frac(4D m K,K-E), quad
  V_3 = V+frac(4D(1-m)K,E), \
  V_2 &= V-frac(4D m(1-m)K,E-(1-m)K). $ <eq-kdv-speeds>

*Check the other laws.* Averaging $u''$ gives
$M=overline(u^2)=(V macron(u)+A)/3$.
The flux of $u$ is $3u^2+u''=V u+A$. Multiplying KdV by $2u$
gives the second flux $4u^3+2u u''-(u')^2=V u^2-B$.
For a direct check let $l_i=partial_i ln L$, and take $j,k$ to be
the other two indices. Differentiating the period and its mean gives
$ (l_1,l_2,l_3)=frac(1,2D)lr((frac(K-E,m K),
  frac(E-(1-m)K,m(1-m)K),-frac(E,(1-m)K))), \
  macron(u)-w_i=-4(r_i-r_j)(r_i-r_k)l_i, quad
  partial_i macron(u)=(w_i-macron(u))l_i. $
The second line uses $partial_i w_j=1-2 delta_(i j)$ and the two
integral derivatives above. In particular $partial_i A=-2w_i$.
Expanding $B$ gives
$ 3(partial_i B)/2-A-V w_i=-8(r_i-r_j)(r_i-r_k). $
Consequently $3partial_i M=2(macron(u)-w_i)+V partial_i macron(u)
=3((partial_i B)/2-M)l_i$.
Thus both averaged flux derivatives equal $V_i$ times the corresponding
density derivatives. This verifies the simple waves of the three laws
without assuming that phase conservation alone determines them.

*Match the step.* For fixed $r_1,r_3$ the integral for $K$ has
$K'>0$ and $K''>0$ on $0<m<1$, since its differentiated integrands
are positive away from zero. Thus $partial_2 V_2=2L partial_2^2 L/
(partial_2 L)^2>0$. A unique middle invariant follows from $V_2=xi$.
At $m=0$ the field is $r_3$. At $m=1$ it is a solitary wave on $r_1$,
since $op("dn")(theta|1)=op("sech") theta$. For $Delta=u_L-u_R>0$
take $r_3=u_L$, $r_1=u_R$. The ratio $K'(0)/K(0)=1/4$ gives the
left speed. At the other end $E$ tends to one and $(1-m)K$ tends
to zero, since $K lt.eq.slant pi/(2sqrt(1-m))$. Hence
$ s^-=6u_R-6Delta, quad s^+=6u_R+4Delta, quad
  k^-=2sqrt(Delta), quad a^+=2Delta. $
For an increasing step the intervening rarefaction is $u=xi/6$.
Equal states remain constant. For general $c_0,alpha,d$ transform to
$X=op("sgn")(d)(x-c_0 t)/sqrt(abs(d))$, $T=t/sqrt(abs(d))$ and
$U=op("sgn")(d)alpha u/6$. A negative $d$ interchanges the states.

A modulated phase of period $2pi$ satisfies $Phi_x=k$, $Phi_t=-k V$.
In a self-similar fan $Phi=t k(xi)(xi-V(xi))+Phi_0$, since
$(k V)'=xi k'$ along the fan. Use $K Phi/pi$ as local elliptic
argument. The envelope is independent of the chosen phase. A frozen
profile such as `kdv_cnoidal_profile` fixes the origin of one oscillation.

#drawing("kdv_nls_integrable", width: 98%, caption: [The KdV fan grows from a harmonic edge to an elevation pulse. In defocusing optics the solitary edge is dark. Its lower intensity envelope can touch zero while the surrounding states remain positive.]) <fig-kdv_nls_integrable>

== When does light intensity vanish? <sec-nls-riemann>

Write $psi=sqrt(rho) exp(i phi)$ and $u=phi_x$ in the defocusing
nonlinear Schrödinger equation $i psi_t+psi_(x x)/2-abs(psi)^2 psi=0$.
The imaginary part gives mass conservation. Taking the space derivative
of the real part gives
$ rho_t+(rho u)_x=0, quad
  u_t+u u_x+rho_x=partial_x ((sqrt(rho))_(x x)/(2sqrt(rho))). $
The product rule gives the conservative momentum equation
$ (rho u)_t+partial_x (rho u^2+rho^2/2+(rho_x^2/rho-rho_(x x))/4)=0. $
The time derivative thus acts on momentum in @El2016[preprint v2,
(2.113)]. A phase gradient ceases to be defined at a zero of $rho$.
For dispersion $p$ and defocusing strength $lambda$, replace $t$ by
$2p t$ and density by $lambda rho/(2p)$ before using these formulas.

*Build the wave.* The travelling mass equation fixes $rho(u-V)=J$.
Integration of the second equation and multiplication by the derivative
of $sqrt(rho)$ give
$ rho_x^2=4(rho-n_1)(rho-n_2)(rho-n_3), quad J^2=n_1 n_2 n_3. $
In detail, with $y=sqrt(rho)$ one has $y''=J^2/y^3+2y^3-C y$,
hence $(y')^2=-J^2/y^2+y^4-C y^2+D$. Multiplication by $4y^2$
gives the cubic. For ordered $r_1,r_2,r_3,r_4$ set
$ 2V=sum_i r_i, quad 2d_1=r_4-r_3-r_2+r_1, \
  2d_2=r_4-r_3+r_2-r_1, quad 2d_3=r_4+r_3-r_2-r_1. $
Take $n_i=d_i^2$, $J=d_1 d_2 d_3$. This sign gives $u=r_3+r_4$
in the harmonic limit $r_1=r_2$. The two differences
$A=n_2-n_1=(r_4-r_3)(r_2-r_1)$ and
$D=n_3-n_1=(r_4-r_2)(r_3-r_1)$ yield
$ rho=n_1+A op("sn")^2(sqrt(D)(x-V t)|m), quad m=A/D, quad L=2K/sqrt(D). $
Using the diagonal invariants of @El2016[preprint v2, (2.110)–(2.129)]
in phase conservation now gives the four speeds
$ V_i=V-frac(L,2partial_i L), quad
  frac(partial_i L,L)=frac(K',K)frac(D partial_i A-A partial_i D,D^2)
                          -frac(partial_i D,2D). $
For instance $partial_3 A=-(r_2-r_1)$ and $partial_3 D=r_4-r_2$.
At $r_2=r_3$ the two middle speeds are $V$. For $m=0$ use
$K'/K=1/4$.

*Match the states.* The dispersionless eigenvalues are $u plus.minus sqrt(rho)$.
The half-invariants $u/2 plus.minus sqrt(rho)$ follow by integrating
$dif u=plus.minus (dif rho)/sqrt(rho)$. Call their ordered values $(a,b)$
on the left and $(c,d)$ on the right. Family one keeps $b$ and
family two keeps $c$, so a common shelf requires
$u_M=b+c$, $sqrt(rho_M)=(b-c)/2$. Family one has speed $(3a+b)/2$,
which increases from the left to the shelf if $a<c$. Family two has
speed $(c+3d)/2$ on the right and expands if $b<d$.
Inverting these affine speeds gives the two rarefactions.

#block(breakable: false)[
  #set par(justify: false)
  #table(columns: (27%, 24%, 25%, 24%),
    table.header([*Order*], [*Family one*], [*Middle*], [*Family two*]),
    [$a<b<c<d$], [Rarefaction], [Dry interval], [Rarefaction],
    [$a<c<b<d$], [Rarefaction], [Shelf], [Rarefaction],
    [$a<c<d<b$], [Rarefaction], [Shelf], [DSW],
    [$c<a<b<d$], [DSW], [Shelf], [Rarefaction],
    [$c<a<d<b$], [DSW], [Shelf], [DSW],
    [$c<d<a<b$], [DSW], [Periodic wave], [DSW],
  )
]

These are all six interleavings of the ordered pairs. For $b<c$ the
would-be square root is negative. The rarefactions end at $2b,2c$,
with vacuum between them. If $a>c$, vary $r_2$ in $(c,r_2,a,b)$
from $c$ to $min(a,d)$ at $V_2=xi$. If $b>d$, vary $r_3$ in
$(c,d,r_3,b)$ from $max(a,d)$ to $b$ at $V_3=xi$.
For $a>d$ these waves meet the same periodic state $(c,d,a,b)$ at
different speeds before reaching their solitary limits. This explains
the last row. Equalities collapse the corresponding interval or fan.
In velocity units the dry and periodic boundaries are respectively
$u_L-u_R=minus.plus 2(sqrt(rho_L)+sqrt(rho_R))$.
The six panels of @El2016[preprint v2, figure 15] instead restrict the
density ordering and distinguish a mixed wave with and without a zero.

*Locate a black soliton.* The lower envelope is $d_1^2$. Test
$r_2=b-a+c$ on the actual first interval or $r_3=b-d+c$ on the
second. In the periodic middle the test reduces to $b-a=d-c$, or
equal incoming densities. For a single second-family shock put
$P=sqrt(rho_L)>Q=sqrt(rho_R)$, $u_L-u_R=2(P-Q)$.
Then $a=c=u_R/2-Q$, $b=c+2P$, $d=c+2Q$.
At $r_3=d$ substitution gives $V=u_R+P$, $d_1=P-2Q$ and
$A=4Q(P-Q)$. At $r_3=b$ the formula for $partial_3 L$ gives
$ k=4sqrt(P(P-Q)), quad V_3=u_R+frac(8P^2-8P Q+Q^2,2P-Q). $
Thus the solitary minimum first vanishes at $rho_L=4rho_R$.
For $P>2Q$ the zero moves into the fan. The vacuum point in
@fig-kdv_nls_integrable occurs for a simple step with densities
$9,1$ and phase gradients $4,0$. A step from rest to unit right
density first produces a shelf with square root
$(sqrt(rho_L)+1)/2$, so the corresponding initial density is nine.
Reflection of position and velocity gives the first-family test.

== Flux reversal and algebraic tails <sec-gardner-bo>

Two different mechanisms defeat a direct use of the KdV step.
A nonmonotone characteristic speed has two inverses. A nonanalytic
dispersion relation can preclude an exponential tail altogether.

=== Choosing a branch of the Gardner flux

Remove any uniform transport speed. Write the Gardner equation as
$u_t+6w(u)u_x+u_(x x x)=0$, where
$ w(u)=u-alpha u^2=W-alpha(u-C)^2, quad
  C=1/(2alpha), quad W=1/(4alpha). $
For $alpha=0$ use KdV. Otherwise $X=x-6W t$ and
$v=sqrt(abs(alpha))(u-C)$ leave $v_t-6op("sgn")(alpha)v^2 v_X+v_(X X X)=0$.
The moving coordinate has a minus sign in @Kamchatnov2012[(3)].
For modified KdV put $C=W=0$, $alpha=-e$, $w=e u^2$ with $e=plus.minus 1$.
To compare with $U_T+(U^3)_Y=mu U_(Y Y Y)$ in @El2017[(1.4)], set
$Y=e x$, $T=2t$, $mu=-e/2$. Negative third-order dispersion calls for
space reflection and reversal of the flux sign before the positive
dispersion construction.

Call the two states $L,R$, put $l=w(L)$, $r=w(R)$, and denote
conjugation by $A^*=2C-A$. On one side of $C$, use an ordinary cnoidal
bore for $l>r$ and a rarefaction for $l<r$. The latter is the branch
of $w(u)=xi/6$ connecting the data. Equal states give a constant.
For $(L-C)(R-C)<0$ the following six sectors express the classification
of @Kamchatnov2012 and @El2017[table 5.1] in these coordinates.

#block(breakable: false)[
  #set par(justify: false)
  #table(columns: (16%, 40%, 44%), inset: 5pt,
    table.header([*Crossing*], [*Defocusing, $alpha>0$*], [*Focusing, $alpha<0$*]),
    [$l>r$], [Bore to $R^*$, then kink to $R$],
    [Partial trigonometric bore joined to a cnoidal bore],
    [$l=r$], [Single kink], [Single contact bore],
    [$l<r$], [Rarefaction to $R^*$, then kink to $R$],
    [Contact bore to $L^*$, then rarefaction to $R$],
  )
]

*Derive the joins.* The flux primitive is
$f(u)=6W(u-C)-2alpha(u-C)^3$ up to a constant. For conjugate states
$A,B$ its secant slope is $6W-2alpha(A-C)^2=4W+2w(A)$.
Integration of the travelling equation gives
$ (u')^2=alpha product_(j=1)^4 (u-u_j). $
For $alpha>0$ double roots at $A,B$ permit the connection
$ u=C+frac(B-A,2)tanh(frac(sqrt(alpha)abs(B-A),2)(x-s t-x_0)). $
The squared derivative equals $alpha(u-A)^2(u-B)^2$.
The speed $s=4W+2w(A)$ differs from the characteristic $6w(A)$
given for the step after (72) of @Kamchatnov2012. At $alpha=1$ a
step from zero to one has speed one although both characteristics vanish.
The kink follows the cnoidal edge $2r+4l$ because their difference is
$4(W-l) gt.eq.slant 0$. After a rarefaction the difference from $6r$
is $4(W-r) gt.eq.slant 0$. These inequalities explain the intermediate
state $R^*$ and the order of the pieces.

For $alpha<0$ the double-root product has the wrong sign for a kink.
Instead set $r_3=l$, $r_1=r_2=(xi+6l)/12$ in @eq-kdv-speeds.
The common harmonic speed is $12r_1-6l$. The trigonometric portion
starts at $r_1=W$ and reaches $l$ for a full contact bore. It ends at
$6l$, precisely the speed starting a rarefaction from $L^*$.
At the triple root the limiting pulse on $B=L^*$ has
$ u=B+frac(a,1+abs(alpha)a^2(x-6l t-x_0)^2/4), quad a=2(L-B). $
Differentiation gives $(u')^2=abs(alpha)(u-B)^3(B+a-u)$.
For $l>r$ stop instead at $r_1=r$. The range there is $4abs(R-C)$,
and the cnoidal portion begins at that same speed $12r-6l$.
The dotted line in @fig-gardner_mcc_nonconvex_flux marks this join.
Reflection about $C$ changes polarity and preserves every speed.
Use continuous limits on either axis and discard zero-length portions.

=== Reconstructing all three periodic bands

For the cnoidal part from $A$ to $B$ put $r_1=w(B)$, $r_3=w(A)$
and solve $V_2=xi$ as for KdV. In a double bore take $A=L,B=R$.
The Gardner modulation invariants of @Kamchatnov2012[(58)–(70)]
give $q_i=sqrt((W-r_i)/alpha)$.
Take the four combinations
$ C+p(q_1+q_2+q_3, q_1-q_2-q_3, -q_1+q_2-q_3, -q_1-q_2+q_3) $
componentwise and sort them as $a lt.eq.slant b lt.eq.slant c lt.eq.slant d$.
The sign $p$ is $op("sgn")(C-A)$ for defocusing waves,
$op("sgn")(C-B)$ for focusing cnoidal waves and $op("sgn")(L-C)$
for the trigonometric part. At a vanishing sign use its one-sided limit.

The sum of the offsets is zero and their squared sum is $4sum_i q_i^2$.
Thus the quadratic coefficient is
$alpha(6C^2-2sum_i q_i^2)=2sum_i r_i=V$, with a plus sign as required
by integration of (7) in @Kamchatnov2012[(8)]. The radicals in (84)
use $1-4alpha r_i$ since $4alpha^2 q_i^2=1-4alpha r_i$ for Gardner.
Sorting gives $q_1 gt.eq.slant q_2 gt.eq.slant q_3$ for positive
$alpha$ and the reverse order for negative $alpha$. Pairing sums
and differences of these roots gives
$ D=frac(abs(alpha),4)(c-a)(d-b)=abs(alpha)abs(q_1^2-q_3^2)=r_3-r_1, \
  m D=r_2-r_1=abs(alpha)abs(q_1^2-q_2^2)
      =frac(abs(alpha),4)cases((c-b)(d-a) & quad "if" alpha>0,
                                (d-c)(b-a) & quad "if" alpha<0). $

With $Z=op("sn")^2(sqrt(D)(x-V t)|m)$ at fixed invariants, all bands
have the form $u=B_0+H(1-Z)/(1+p_0 Z)$. Select the middle band for
positive $alpha$, the upper for negative $alpha$ and $L>C$, and the
lower for negative $alpha$ and $L<C$.

#table(columns: (24%, 18%, 20%, 38%),
  table.header([*Interval*], [$B_0$], [$H$], [$p_0$]),
  [Middle], [$b$], [$c-b$], [$-(c-b)/(d-b)$],
  [Upper], [$c$], [$d-c$], [$(d-c)/(c-a)$],
  [Lower], [$b$], [$a-b$], [$(b-a)/(d-b)$],
)

To check all three substitutions write $J=1+p_0 Z$.
The endpoint factors are $J(u-B_0)=H(1-Z)$ and
$J(u-B_0-H)=-H(1+p_0)Z$. For the other roots $e,f$ take respectively
$(d,a),(a,b),(d,c)$ in the three rows. Then
$ J(u-e)=B_0+H-e, quad J(u-f)=(B_0+H-f)(1-m Z). $
Indeed $p_0(B_0-e)=H$ and
$m=(H-p_0(B_0-f))/(B_0+H-f)$ by the two product identities.
In the same order $-alpha(B_0+H-e)(B_0+H-f)/(1+p_0)$ equals
$alpha(d-b)(c-a)$, $-alpha(c-a)(d-b)$ and
$-alpha(d-b)(c-a)$, each $4D$. Multiplication of the four factors
therefore gives $4D H^2(1+p_0)^2 Z(1-Z)(1-m Z)/J^4$, precisely
$(u')^2$ since $(dif u)/(dif Z)=-H(1+p_0)/J^2$.
Use limits at coincident roots. Evaluating the two endpoints at
$r_2=r_3$ gives background $B$ and signed excess $2(A-B)$.
The solitary speed is $2r+4l$ and the ordinary harmonic speed $12r-6l$.

In the small-range limit $Z=sin^2 theta$ to leading order. A cosine
therefore oscillates at twice the argument frequency about the midpoint
of the endpoints. This corrects the centres in (21), (30), (39) of
@Kamchatnov2012 and before (A.13) of @El2017, and removes the extra
half in (40) of the former. The nonnegative height after (96) uses
$2abs(A-B)$. For the data of their figure 20, $alpha=-1$, $L=1.5$,
$R=0.5$ give $l=3.75$, $r=0.75$. The speeds are $-13.5,16.5$.
Interchanging the states as in (118) gives $40.5,10.5$, reversing
the order. The first contact speed in (121) is $12W-6l$.

=== An algebraic solitary edge

Normalize the Benjamin–Ono dispersion to $omega=2u k-k abs(k)$.
Write the equation as $u_t+(u^2-cal(D)u)_x=0$, where the Fourier
multiplier of $cal(D)$ is $abs(k)$. The algebraic decay found by
@Ono1975 rules out the exponential continuation. We use the sign in
@Marchant2012[(13), (15)] and derive the edge without their approximate
relation (17).

Shift by the right state and move with $2u_R$. For $Delta=u_L-u_R>0$
write the shifted wave as $U=k P$, where
$ P=frac(sinh phi,cosh phi-cos theta), quad P_n=exp(-abs(n)phi), quad phi>0. $
The two geometric tails in the convolution add
$2/(exp(2phi)-1)$ to $abs(n)+1$. Thus
$(P^2)_n=(abs(n)+coth phi) P_n$. The nonconstant Fourier modes of
$U^2-cal(D)U$ equal $A U_n$ with $A=k coth phi$.
The mean is $k$ and the mean square is $k A$. Both mass and phase
conservation give $k_t+(k A)_x=0$.

To fix $A$, average the squared-field law. A slowly varying nonzero
mode has symbol $i k abs(k)$ for $partial_x cal(D)$ with derivative
$2i abs(k)$. Its first slow correction at local frequency $n k$ is
$2abs(n k)partial_x U_n+partial_x (abs(n k))U_n$.
Pairing opposite modes in $2U partial_x cal(D)U$ gives the derivative
of $2overline(U cal(D)U)$ at modulation order. The zero mode contributes
only at the next order. The geometric sum gives
$ overline(U cal(D)U)=2k^3 sum_(n=1)^infinity n exp(-2n phi)
     =k(A^2-k^2)/2. $
Since $U^2=A U+cal(D)U$, the averaged flux
$4overline(U^3)/3-2overline(U cal(D)U)$ is $k A^2+k^3/3$.
Subtracting $A$ times the first law from the second and dividing by
$k$ gives $A_t+A A_x+k k_x=0$. Hence $A plus.minus k$ each satisfy
the scalar equation $w_t+w w_x=0$. The harmonic limit $A=k=Delta$
fixes $A+k=2Delta$. The expanding branch has $A-k=xi-2u_R$,
so $k=u_L-xi/2$. At the solitary limit $A=2Delta$, $phi tilde.op k/A$
and $theta=k(x-s t)$ near a crest. Expanding the two cosines gives
$ U -> frac(2A,1+A^2(x-s t)^2), quad s=2u_R+A=2u_L. $
Restoring nonlinearity $alpha$ and dispersion $d>0$ scales $U$ by
$2d/alpha$ and time by $d$. The compressive step has
$ s^-=alpha u_R, quad s^+=alpha u_L, quad
  k^-=frac(alpha(u_L-u_R),2d), quad a^+=4(u_L-u_R). $
Reflection for negative $d$ preserves the ordered speeds, reverses
the signed height and replaces $d$ by $abs(d)$ in the wavenumber.
