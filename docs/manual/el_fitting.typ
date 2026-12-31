// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= What can the two edges tell us? <el-fitting>

One can often measure the first faint ripple and the highest isolated
crest long before resolving all the oscillations between them.
The method of @El2005 relates those two observations to the dispersion
of small waves. A useful prediction must also say where its assumptions
fail. The water bore below loses monotonicity while both predicted
speeds are still real.

== Two initial values at opposite ends <sec-el-odes>

Parametrize a dispersionless simple wave by $w$, with
$w_t+V(w)w_x=0$. Restrict the linear frequency to the *whole* curve
of states, writing it as $Omega(k,w)$. At zero amplitude the
conservation of waves reduces to
$ 0=k_t+Omega_x=((Omega_k-V)k'(w)+Omega_w)w_x. $
A solitary wave has infinite spacing, so $k$ vanishes at S. For an
exponential tail define $tilde(Omega)(kappa,w)=-i Omega(i kappa,w)$.
The conjugate period diverges at H. On a simple connection the
conjugate phase equation gives the second reduction of
@El2005[preprint v3, (80)–(85)] and @El2016[preprint v2, (4.8)–(4.20)].
Solving the two scalar equations gives
$ frac(dif k,dif w)&=frac(Omega_w,V-Omega_k), quad
   k(w_S)=0, quad s_H=Omega_k (k_H,w_H), \
  frac(dif kappa,dif w)&=frac(tilde(Omega)_w,V-tilde(Omega)_kappa), quad
   kappa(w_H)=0, quad s_S=C(kappa_S,w_S), quad C=tilde(Omega)/kappa. $ <eq-el-odes>
The tail transports a level set at the phase speed $C$. The amplitude
requires an independent solitary speed law, inverted on the chosen branch.
If $Omega=V k+B k^3+O(k^5)$, cancellation of $k^2$ gives
$(k^2)'=-2V'/(3B)$ at zero. The conjugate cubic has sign $-B$,
so $(kappa^2)'=2V'/(3B)$. For $B=0$ rederive the initial slope.
For $V'>0$ and $B<0$ a decreasing step places H on the left.
A positive cubic exchanges the ends.

*Scope of the reduction.* For KdV, $Omega=V k-k^3$ implies
$3k k'=V'$ and $3kappa kappa'=-V'$. In the general KdV solitary limit
write $kappa=2sqrt(r_3-r_1)$, $u=r_1$, and use the two speeds
$6r_1,2r_1+4r_3$ from @eq-kdv-speeds. Differentiating the square
root gives
$ kappa_t+partial_x (6r_1 kappa+kappa^3)=4kappa partial_x r_3. $
Thus the simple step with fixed $r_3$ is special. For a smooth background
$x=V(w)t+f(w)$ differentiate along an edge to obtain
$(s-V)(dif t)/(dif w)=t V'+f'$. These two derivatives supply respectively
the minus sign and the time factor needed in @Kamchatnov2019[preprint
v1, (87), (91)]. A general unsteady interior need not conserve a
conjugate phase.

=== Splitting a two-family step

For pressure $P(h)$ set $c=sqrt(P'(h))>0$. The dispersionless equations
for $h,u$ have matrix with diagonal $u$ and off-diagonal entries
$h,c^2/h$. Its eigenvalues are $V_e=u+e c$, $e=plus.minus 1$.
An eigenvector has slope $(dif u)/(dif h)=e c/h$. If $J'=c/h$, family
$e$ therefore keeps $R_(-e)=u-e J$ constant and every numerator in
@eq-el-odes uses $partial_h+e(c/h)partial_u$.
The first wave from L preserves $R_+$ and the second to R preserves
$R_-$. Addition and subtraction give the intermediate state
$ 2u_M=u_L+u_R+J_L-J_R, quad 2J_M=J_L+J_R+u_L-u_R. $
When $c+h c'>0$, an intermediate depth larger than the corresponding
outer depth gives compression on that side. A smaller value gives
a rarefaction obtained by inverting $xi=V_e$. A vanishing difference
removes a wave. For gravity $J=2sqrt(g h)$, so
$u_R-u_L gt.eq.slant 2(c_L+c_R)$ gives a dry gap or a single dry point
between $u_L+2c_L$ and $u_R-2c_R$. A proposed shelf also requires
nonoverlapping waves. The function `dispersive_riemann_split` returns
the individual waves and the intermediate state when it exists.

=== Three tests before accepting an edge

*Ordering.* Follow real branches without an interior pole. Check
$s^-<V_L$, $s^+>V_R$, $s^-<s^+$ on the two adjacent states of the
selected family. For family two require $V_(-,L)<s^-$ and for family
one require $s^+<V_(+,R)$. An algebraic wave uses its own construction.
A resonant linear wave calls for the radiation test in @nonconvex-dsw.

*Curvature.* Require nonvanishing $V'$ on the state interval and a
fixed nonzero sign of $Omega_(k k)$ for $0<k lt.eq.slant k_H$.
For the pressure law the first condition is
$(h^2P')'=2h c(c+h c')!=0$. The assumed simple modulation must remain
hyperbolic and genuinely nonlinear. Endpoint data cannot prove this
throughout the interior.

*Monotonicity.* Vary the adjacent state with the opposite one fixed.
The chain rule and @eq-el-odes give
$ (V-Omega_k)frac(dif s_H,dif w_H)
    &=(V-Omega_k)Omega_(k w)+Omega_(k k)Omega_w, \
  (V-tilde(Omega)_kappa)frac(dif s_S,dif w_S)
    &=(V-tilde(Omega)_kappa)C_w+C_kappa tilde(Omega)_w. $
Continue the weak-jump signs, negative at H and positive at S when
dividing the slopes by $V'$. In @El2016[preprint v2, (4.35)] the
state derivatives must include the velocity variation along the locus.
For example, differentiating $u k$ at constant $u$ would lose
$e c k/h$. The vector $(1,Omega_w/(V-Omega_k))$ is an eigenvector of
the triangular system for $w,k$ at eigenvalue $V$. Multiplying its
second row gives $Omega_w+Omega_k Omega_w/(V-Omega_k)=V Omega_w/(V-Omega_k)$.
The extremum in @El2006[(72)–(75)] tests the variation of the *other*
speed along this vector. As @Hoefer2014[preprint v2, (6.15)–(6.18)]
explains, this is an edge degeneracy of the full modulation. The
reduced harmonic characteristic instead has eigenvector $(0,1)$.
Its speed derivative is $Omega_(k k)$, whose zero permits an infinite
gradient $(dif k)/(dif xi)=1/Omega_(k k)$ at fixed mean.

The result of `el_admissibility_check` separates these three tests.
For a custom law supply both real branches to `el_custom_dsw_fit`.
A formal continuation can show which test failed even when the two
speeds remain ordered.

== Water bores and a limiting crest <sec-sgn-m3beta>

In constant depth write $b$ for the parameter `beta` of the modified
model $M_3 beta$ and $gamma=1/3+b$. The coefficient called $beta$
by @Clamond2015c[(29), (34)–(37)] is $2b$. With gravity $g$ and
tangential momentum $q$, the flat-bed equations are
$ h_t+(h u)_x=0, quad q=u-gamma(h^3 u_x)_x/h, \
  q_t+partial_x (u q+g h-u^2/2-3gamma h^2 u_x^2/2
     -b g(h^2 h_(x x)+h h_x^2))=0. $
For perturbations $eta,v$ of constant $h,u$ put $X=(h k)^2$ and
$c=sqrt(g h)$. Linearization gives
$(omega-u k)eta=k h v$ and
$(omega-u k)(1+gamma X)v=g k(1+b X)eta$.
Thus $Omega=k(u+e c f)$ and
$ f=sqrt((1+b X)/(1+gamma X)), quad G=f+2X f', quad
  f^2=1-X/3+gamma X^2/3+O(X^3). $
The coefficient $2/15$ of $X^2$ in $tanh(sqrt(X))/sqrt(X)$ fixes
$gamma=2/5$, $b=1/15$. This is `optimal_m3beta_model`.
As stated on page 251 of @Clamond2015c after (54), for $2b!=2/15$
the agreement extends only through order $(k h)^2$.

*Use one signed variable.* At fixed $k$ the total derivative along the
simple wave is $h Omega_h/k=e c(1+f/2+2X f')$. Also
$V-Omega_k=e c(1-G)$. Differentiation of $X=h^2 k^2$ therefore gives
$ frac(dif X,dif ln h)=2X(1+frac(1+f/2+2X f',1-G))
                      =frac(X(4-f),1-G). $ <eq-signed-sgn>
The same calculation with $X=-h^2 kappa^2$ uses the conjugate frequency.
Since $f=1-X/6+O(X^2)$ and $G=1-X/2+O(X^2)$, the initial slope is six.
Start at $h_S$ for $X_H>0$ and at $h_H$ for $X_S<0$, staying above
$-1/gamma$. Then $s_H=u_H+e c_H G(X_H)$ and $s_S=u_S+e c_S f(X_S)$.
For the full Euler law $f=f(X,B)$ the local Bond number varies as
$h^(-2)$. The term $-2 B f_B$ in the state derivative replaces $4-f$
by $4-f-4B f_B$ in @eq-signed-sgn. This combines full linear dispersion
with a shallow-water simple mean.

*Separate three limits.* Differentiating $f$ gives
$f'=-f/(6(1+b X)(1+gamma X))$. The factor in $G'=3f'+2X f''$
that changes sign is $3+2b X-b gamma X^2$. A speed extremum can occur
earlier, when $1+G/2+G' X(4-f)/(1-G)=0$. The solitary profile has
a different restriction. Put $F=(s_S-u_S)^2/(g h_S)$, the *square*
of the relative Froude number, and $Y=eta/h_S$. The travelling
first integral of @Clamond2015c[(47)] gives
$ eta_x^2=frac(Y^2(F-1-Y),gamma F-b(1+Y)^3). $
The nonzero crest is $Y=F-1$ and the denominator there is
$F(gamma-b F^2)$. Smooth elevation therefore requires $F>1$ and
$gamma>b F^2$. Equality gives $F=sqrt(gamma/b)$, or
$sqrt(6)=$ #number("m3betaPeakFroude") at the optimum.
The limiting value of $abs(eta_x)$ follows by cancelling $F-1-Y$,
giving $(1-1/F)/sqrt(3b)$. The interior angle is
$pi-2arctan((1-1/F)/sqrt(3b))$. For $2b=2/15$ and
$2b=2(12/pi^2-1)/3$ respectively this gives $74.16 degree$ and
$77.52 degree$. The values $28.4 degree$ and $37.3 degree$ printed
below (60) on page 252 do not follow from the slopes.
A fit reaching the peak withholds a smooth solitary amplitude.

=== An exact integral for classical Serre waves

Take $b=0$, $h_R=g=1$, $u_R=0$, $Delta=h_L>1$ and $e=1$.
The mean is $u=2(sqrt(h)-1)$. Write $t=f=(1+X/3)^(-1/2)$ locally,
so $G=t^3$ and $(dif X)/(dif t)=-6/t^3$.
Substitution into @eq-signed-sgn and cancellation of $1-t$ give
$ frac(dif ln h,dif t)=frac(2(1+t+t^2),t(1+t)(t-4))
   =-frac(1,2t)+frac(2,5(1+t))+frac(21,10(t-4)). $
Integrating from one gives the fitting integral of @El2006[(37)–(55)],
$ D(t)=lr((frac(4-t,3)))^(21/10)lr((frac(1+t,2)))^(2/5)/sqrt(t),
  quad D(x)=Delta, quad D(y)=1/Delta. $ <eq-serre-D>
The logarithmic derivative is negative on $(0,4)$, and $D$ decreases
from infinity to zero through $D(1)=1$. Thus the two roots are unique,
with $0<x<1<y<4$. The predictions are
$ s^- &= 2(sqrt(Delta)-1)+sqrt(Delta)x^3, quad s^+=y, quad a^+=y^2-1, \
  k^- &= sqrt(3(x^(-2)-1))/Delta, quad kappa^+=sqrt(3(1-y^(-2))). $
In dimensional coordinates multiply both speeds by $sqrt(g h_R)$ and
add $u_R$, multiply height by $h_R$ and divide wavenumbers by $h_R$.
The solitary speed uses the conjugate frequency in @El2016[preprint
v2, (4.50)].

#proposition[
  The harmonic speed has exactly one minimum for $Delta>1$. It occurs
  at $Delta=D(x_*) approx$ #number("sgnDeltaCrit").
] <prop-serre-turn>
#proof[
  Dividing $(dif s^-)/(dif ln Delta)$ by $sqrt(Delta)$ gives
  $ 1+x^3/2+frac(3x^2,(ln D)')=frac(P(x),2(1+x+x^2)), \
    P(x)=4x^5-8x^4-11x^3+2x^2+2x+2. $
  Put $x=z/(1+z)$ with $z>0$. Then
  $ (1+z)^5 P(x)=2+12z+30z^2+27z^3-6z^4-9z^5. $
  Division by $z^3$ gives a strictly decreasing function from positive
  to negative infinity. Hence there is one root. As $Delta$ increases,
  $x$ decreases from one to zero, so the speed derivative changes from
  negative to positive. Bisection gives $x_* approx 0.66077153110636$.
  An independent way to evaluate the ratio is to solve
  $(4-x)^21(1+x)^4=16 dot.op 3^21 Delta^10 x^5$, obtained by taking
  the tenth power of @eq-serre-D.
]

*Check the normalization of the periodic wave.* For roots
$eta_1<eta_2<eta_3$ let $m=(eta_3-eta_2)/(eta_3-eta_1)$ and
$P(eta)=(eta-eta_1)(eta-eta_2)(eta_3-eta)$.
The profile of @El2006[(7)–(16)] is
$eta=eta_3-(eta_3-eta_2)op("sn")^2(lambda theta|m)$, where
$lambda=sqrt(3(eta_3-eta_1)/(eta_1 eta_2 eta_3))/2$.
Taking $eta_2=eta_1$ in this argument supplies the missing second
factor $eta_1$ under the radical in (12). Substituting
$eta=eta_3-(eta_3-eta_2)sin^2 phi$ in the period integral gives
$integral_(eta_2)^(eta_3) (dif eta)/sqrt(P)=2K/sqrt(eta_3-eta_1)$.
Dividing the two integrals in (14)–(15) by this same normalization gives
$ macron(eta)=eta_1+(eta_3-eta_1)E/K, quad
  macron(u)=c-sqrt(eta_1 eta_2/eta_3)frac(Pi((eta_3-eta_2)/eta_3|m),K). $
Here mass conservation gives $u=c-sqrt(eta_1 eta_2 eta_3)/eta$.
Between $eta_1$ and $eta_2$ the polynomial is negative, so the real
conjugate integral in (41) uses $sqrt(-P)$. At the harmonic edge the
constant in (65) is $k^-$ by matching (64).

=== From the measured hydraulic jump to a simple wave

In the hydraulic front frame put $c_0=sqrt(g H_0)$,
$op("Fr")=(U_0-D_f)/c_0$ and $Delta_B=H_1/H_0$.
Continuity gives downstream relative speed $c_0 op("Fr")/Delta_B$.
The momentum flux divided by $g H_0^2$ gives
$op("Fr")^2+1/2=op("Fr")^2/Delta_B+Delta_B^2/2$.
Removing the equal-depth solution yields the Bélanger relation used by
@Gavrilyuk2016[(4.10)–(4.13)],
$ Delta_B=(sqrt(1+8op("Fr")^2)-1)/2, quad
  U=(U_0-U_1)/c_0=op("Fr")(1-1/Delta_B). $
Use `:belanger` to prescribe that depth. For a prescribed wall velocity
use `:piston` and the invariant $U=2(sqrt(Delta)-1)$, which gives
$Delta=(1+U/2)^2$. For $op("Fr")=1.28$ the two ratios are approximately
$1.37798$ and $1.38192$. The hydraulic front speed and the leading
solitary speed describe different measurements. The experimental
breaking range around $op("Fr")=1.3$ to $1.4$ calls for caution independently
of the mathematical turning point.

#numbers-table("sgnBenchmarks", compact: true)

The Froude rows use hydraulic depths. Beyond the minimum in
@fig-sgn_m3beta_favre the fit continues outside the monotone range.
In particular a rounded input of $1.4302$ lies above the exact minimum.

#drawing("sgn_m3beta_favre", width: 98%, caption: [The classical bore develops a minimum of its harmonic speed as the depth ratio increases. Changing the dispersion changes the fitted speeds. Hydraulic jump data must be converted to a depth ratio before comparison.]) <fig-sgn_m3beta_favre>

== Four tests of edge fitting <sec-bbm-conduit-whitham>

=== A regularized long wave

For the Benjamin–Bona–Mahony (BBM) equation let $U=c_0+alpha u$.
Then $U_t+U U_x-d U_(x x t)=0$. Take $U_L>U_R>0$, $d>0$.
Putting $Z=d k^2$ or $Z=-d kappa^2$ in $C=U/(1+Z)$ gives
$ V-Omega_k=U frac(Z(3+Z),(1+Z)^2), quad
  frac(dif ln U,dif Z)=frac(3+Z,2(1+Z))=1/2+frac(1,1+Z). $
The two integrations in @Congy2021[(94)–(117)] therefore give
$ (1+z)exp(z/2)=U_L/U_R, quad (1-y)exp(-y/2)=U_R/U_L, $
where $z=d(k^-)^2>0$ and $y=d(kappa^+)^2$ lies between zero and one.
The function $(1+Z)exp(Z/2)$ is strictly increasing for $Z>-1$.
Equivalently $Z=2W_0(sqrt(e)U/(2U_"start"))-1$ using the real
principal inverse of $w exp(w)$. The logarithmic equations avoid
cancellation for weak steps. The two predictions are
$ s^-=U_L frac(1-z,(1+z)^2), quad s^+=frac(U_R,1-y), quad
  a^+=frac(3(s^+-U_R),alpha). $
Indeed a solitary excess $v=U-U_R$ obeys
$d s v''=(s-U_R)v-v^2/2$. Multiplication by $2v'$ gives
$d s(v')^2=v^2(s-U_R-v/3)$, fixing the crest.
For $delta=(U_L-U_R)/U_L$ the logarithmic equation gives
$y=2delta/3+O(delta^2)$, hence the unscaled excess of $U$ in (117)
is $2U_L delta+O(U_L delta^2)$. The value $2delta$ uses a unit left state.

Backflow starts at $z=1$. Differentiating the group speed in $z$
gives $U_L (z-3)/(1+z)^3$. Its zero at $z=3$ corresponds to
$U_R/U_L=exp(-3/2)/4 approx$ #number("bbmCatastropheRatio").
Here the derivative with respect to the *opposite* state vanishes.
A step across $U=0$ has no such single logarithmic branch.

=== The cross-section of a viscous conduit

The normalized area obeys
$A_t+(A^2)_x-partial_x (A^2 partial_x (A_t/A))=0$.
For the general powers of @Lowman2013[(3.2), (4.10)–(4.27)] write
$V=n A^(n-1)$, $Z=A^(n-m)k^2$ and $Omega=k V/(1+Z)$.
Taking the state derivative at fixed wavenumber gives
$ frac(A Omega_A,k V)=frac(n-1+(m-1)Z,(1+Z)^2), quad
  frac(V-Omega_k,V)=frac((1+Z)^2-(1-Z),(1+Z)^2). $
Their ratio multiplies $k/A$ in $k'$. The same two fractions hold for
$-A^(n-m)kappa^2$. This corrects the expanded fractions in (4.10)
and (4.25) and yields their reduced equations,
$ frac(dif Z,dif ln A)=frac((1+Z)((n-m)Z+2(n-1)),3+Z). $
For $n=2,m=1$ integrate $2/(1+Z)-1/(2+Z)$ to find
$A/A_"start"=2(1+Z)^2/(2+Z)$. Solve this quadratic on $Z>-1$,
setting $A_R=1$, $A_L=d>1$. The resulting limits are
$ (k^-)^2&=frac(d-4+sqrt(d(d+8)),4d), quad s^-=8+3d-3sqrt(d(d+8)), \
  (kappa^+)^2&=1-frac(1+sqrt(1+8d),4d), quad s^+=sqrt(1+8d)-1. $
The conjugate square tends to zero at unity and stays below the pole.
The expression above (4.39) of @El2016[preprint v2] fails these tests.
Backflow at $Z=1$ gives $d=8/3$. Zero curvature at $Z=3$ gives
$d=32/5=$ #number("conduitZeroCurvature").

To recover the crest $P>1$, integrate the travelling equation once to
get $s A^2(ln A)''=s(A-1)-(A^2-1)$. Multiply by $A'/A^3$
and integrate from one to $P$. Both endpoint slopes vanish, leaving
$ 0=frac(s(P-1)^2,2P^2)-ln P+frac(1-P^(-2),2), quad
  s=frac(P^2(2ln P-1)+1,(P-1)^2). $
The second expression is increasing because its derivative has the
sign of $P^2-1-2P ln P$, whose derivative $2(P-1-ln P)$ is positive
for $P>1$. The quantity in (4.40) is the crest ratio.
For arbitrary $A_R$, set $d=A_L/A_R$, multiply speeds by $A_R$,
divide wavenumbers by $sqrt(A_R)$ and report excess $A_R (P-1)$.

=== Saturation and the first dark crest

For the photorefractive law $f(rho)=rho/(1+gamma rho)$ of
@El2007[preprint v1, (14)–(41), (65), (89)] the sound speed is
$c=sqrt(rho f')=sqrt(rho)/(1+gamma rho)$.
Integration gives $J=2arctan(sqrt(gamma rho))/sqrt(gamma)$.
For a step from rest to unit background the shelf satisfies
$2J(D)=J(rho_0)+J(1)$. On the right family $u=J(rho)-J(1)$, which
fixes the arctangent order in (25). The first argument of
`saturable_nls_dsw` is the shelf $D$.

Write $a^2=1+k^2/(4c^2)$ for the harmonic branch and
$a^2=1-kappa^2/(4c^2)$ for the signed solitary branch.
Since $Omega/k=u+c a$, the group term is $u+c(2a-1/a)$ and
$rho Omega_rho/k=c+rho c'/a$. Taking the logarithmic derivative
of $k^2=4c^2(a^2-1)$, using $rho c'/c=(1-gamma rho)/(2(1+gamma rho))$
and cancelling the common factors gives
$ frac(dif a,dif rho)=-frac((1+a)(1+3gamma rho+2a(1-gamma rho)),
                              2rho(1+gamma rho)(1+2a)). $
Start $a_H (D)=1$ and $a_S (1)=1$. Then
$s^+=c(1)(2a_H (1)-1/a_H (1))$ and $s^-=u(D)+c(D)a_S (D)$.
At zero saturation $a_S (D)=2/sqrt(D)-1$. For $gamma=0.2$ the
signed root first vanishes at $D approx$ #number("satNlsBlackeningD").
Continue in $a_S$ as independent variable until $a_S=-1/2$, where
the forward equation folds at $D approx$ #number("satNlsBreakdownD").
A black soliton and loss of the fit are distinct events.

For a minimum $m=D-A$ with depth $A$, set $w=s^--u(D)$.
The travelling first integral (34) is
$ rho_x^2=Q(rho)=-8rho ln(1+gamma rho)/gamma^2
     +(a_2+8/gamma)rho^2+a_3 rho-4D^2 w^2. $
Imposing $Q(D)=Q'(D)=0$ first gives
$a_2=-8D/(1+gamma D)-4w^2$ and then
$ a_3=8ln(1+gamma D)/gamma^2-8D/(gamma(1+gamma D))+8D w^2. $
This fixes (38). Substituting $Q(m)=0$ and taking the quadratic
term at the double root gives
$ w^2=frac(2m,gamma A)lr((frac(ln((1+gamma D)/(1+gamma m)),gamma A)
                      -frac(1,1+gamma D))), quad
  kappa^2=Q''(D)/2=4(c(D)^2-w^2). $
The first denominator of (41) thus contains $(1+gamma D)^2$.

For a further check put $P=sqrt(D)$, $a_0=2P/sqrt(rho)-1$ and expand
$a_H=a_0+gamma a_1+O(gamma^2)$ at fixed $D$.
The integrating factor in (72) gives
$(sqrt(rho)a_1)'=2P(4P-3sqrt(rho))/(4P-sqrt(rho))$.
With $y=sqrt(rho)$ the integrand after removal of $2P$ is
$6y+16P-64P^2/(4P-y)$. Hence
$ a_1 (1)=2P(3(1-D)+16P(1-P)+64D ln((4P-1)/(3P))). $
The bracket in the form (73) carries $64D$. Expansion of the group
term gives the corrected (74),
$ s^+=frac(8D-8P+1,2P-1)(1-gamma)
       +gamma(2+(2P-1)^(-2))a_1 (1)+O(gamma^2). $

=== Keeping the full water-wave dispersion

In depth and gravity units put
$W=k sqrt((1+B k^2)tanh(k)/k)$ and
$tilde(W)=kappa sqrt((1-B kappa^2)tan(kappa)/kappa)$.
The experiments of @Trillo2016 use dimensional
$lambda=3sqrt(g h)/(2h)$. The temporal model has
$Omega=(lambda u-v_0)k+W$ and $V=lambda u-v_0+1$.
The capillary term is that of @Carter2019.
For $lambda=2,v_0=1,B=0$, the frequency below (2.3) of @An2018a
therefore contains $W-k$ at zero background. Integrating the
travelling equation for a profile $f$ on background $beta$ gives
$ -(s+1)f+f^2+cal(K)f=-(s+1)beta+beta^2+beta, $
where $cal(K)$ has symbol $W/k$ and preserves constants. This puts
$-f$ and $-beta$ on the respective sides of (2.4).

The state derivative is $lambda k$. Integration from the opposite
edge gives
$ lambda(u_H-u_S)=integral_0^(k_H) frac(1-W'(k),k)dif k, quad
  lambda(u_S-u_H)=integral_0^(kappa_S) frac(1-tilde(W)'(q),q)dif q. $
Add $W'(k_H)$ to the harmonic transport speed and
$tilde(W)(kappa_S)/kappa_S$ to the solitary one.
Stop at loss of reality, the first pole or a crossing of the long-wave
speed. The cubic coefficient $(B-1/3)/2$ vanishes at criticality.
In gravity the real tail requires $kappa_S<pi/2$. At fixed $u_S$,
differentiation of the harmonic speed gives the extremum condition
$1-W'+k W''=0$. The first root is about $1.288086$ and quadrature
gives $u_H-u_S approx$ #number("whithamExtremumJump") for $lambda=2$.
The instability near $0.152$ and cusp estimate near $0.162$ of
@An2018a are numerical. Their exact value $2/3$ for a limiting
amplitude belongs to an exponential kernel.

A height requires a nonlinear profile, so `whitham_dsw_fit` leaves it
undefined. For the even extreme gravity profile decreasing to the right,
the quadratic term has a double root at $f(0)=(s+v_0)/2$ for
$lambda=2$. The asymptotic law of @Ehrnstrom2023[corollary 5.8] gives
$f(0)-f(x) tilde.op sqrt(pi/8)sqrt(abs(x))$ as $x$ tends to zero.
This local law alone cannot fix the jump producing that profile.
Compare the shaded regions in @fig-el_fitting_models with the optical
case, where the trough reaches zero before the fit ends.

#drawing("el_fitting_models", width: 98%, caption: [In panel (a) the transport ratio $U_R/U_L$ falls as the BBM jump grows. Read this panel from right to left. A reversal of the harmonic speed, a zero of dispersion curvature and a dark minimum at zero intensity test different properties.]) <fig-el_fitting_models>
