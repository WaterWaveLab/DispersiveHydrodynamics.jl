// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= What crosses a bore? <phenomena-bridges>

A solitary wave sent towards a rising mean can lose its identity before
it reaches the other side. A falling bed can instead amplify a leading
crest. Both questions involve a change of amplitude, but one follows
a pulse through a varying flow and the other follows a flow through
varying depth. A direct simulation measures a third effect, the time
needed for the oscillations to form.

== Solitary waves on a changing mean <sec-soliton-interaction>

Check the encounter first. A fast pulse ahead of a slower bore escapes.
A slower pulse ahead may be caught. The function `soliton_dsw_interaction`
takes the incident and outgoing backgrounds in traversal order and
assumes an encounter. Matching the asymptotic states through an
oscillatory region uses hydrodynamic reciprocity, the assumption that
reversing the mean connection preserves the solitary matching law.

=== A threshold from the KdV pulse

For the KdV equation in @sec-kdv-gp the exponential tail has
$tilde(Omega)=6u kappa+kappa^3$. The solitary speed is $6u+2a$ for
excess $a$, so $kappa^2=2a$. The derivative $(kappa^2)'=-4$ in
@eq-el-odes gives the invariant $tilde(q)=u+kappa^2/4=u+a/2$.
The harmonic derivative $(k^2)'=4$ gives $q=u-k^2/4$.
Matching the solitary invariant on the two sides gives
$ a_"out"=a_"in"+2(u_"in"-u_"out"). $
The same law follows from the solitary limit $r_2=r_3$ of
@El2016[preprint v2, (2.56)–(2.59)] since $u=r_1$ and
$a=2(r_3-r_1)$. A unit rise requires height strictly greater than
two for transmission. At equality the outgoing pulse has zero
amplitude. A negative formal answer represents trapping and the
reported outgoing height is zero. For a general coefficient $alpha$
the amplitude coordinate of this calculation is $alpha/6$ times the
physical crest excess. The invariant in those coordinates is $u+3a/alpha$.

=== A strong water wave

For classical SGN take positive depth $h$ and gravity units with $g=1$.
A simple mean keeps $u-2mu sqrt(h)$ fixed for family $mu=plus.minus 1$.
Use solitary direction $sigma=plus.minus 1$ and $e=sigma mu$.
Overtaking has $e=1$ and head-on propagation has $e=-1$.
The exact solitary limit of the modulation equations of
@Congy2025[(4.7)–(4.14)] has an additional invariant on this simple
mean. Their unrestricted three-field system lacks a third invariant.

To derive the reduced law put $z=sqrt(a/h)>0$, $r=sqrt(1+z^2)$,
$w=op("asinh") z$ and $n=z^2/(1+z^2)$.
In the mass coordinate $m$ the action equation is
$partial_t|_m (h^(3/2)F)+partial_m (sigma h^3 G)=0$.
The equality $ln((1-sqrt(n))/(1+sqrt(n)))=-2w$ reduces (4.8)–(4.9)
to the dimensionless functions
$ F=2((3z+2z^3)/3-r w), quad G=r^2(z r-w). $
Differentiating with $r'=z/r$, $w'=1/r$ gives
$ F'=2z(2z r-w)/r, quad G'=2z(2z r-w)=r F'. $
Use $partial_t|_m=partial_t+u partial_x$, $partial_m=h^(-1)partial_x$
and $h_t+u h_x=-h u_x=-mu sqrt(h)h_x$. Expansion of the two flux
derivatives and division by $h^(3/2) F'$ yield
$ h_t+(u+mu sqrt(h))h_x=0, \
  z_t+(u+sigma sqrt(h)r)z_x+sigma g_e (z)h_x/sqrt(h)=0, \
  g_e (z)=frac(3(G-e F/2),F')
   =frac(3r^3(z r-w)-e r^2((3z+2z^3)/r-3w),2z(2z r-w)). $
Along a solitary ray $(dif h)/(dif t)=sigma sqrt(h)(r-e)h_x$.
Dividing the equation for $z$ by this derivative wherever $h_x!=0$
gives $(dif z)/(dif ln h)=-g_e/(r-e)$. Across a constant region both
values are constant. Thus the invariant and its normalization are
$ Q_e=h exp(f_e (z)), quad f_e' (z)=frac(r-e,g_e (z)), quad
  f_+ (0)=0, quad f_- (1)=0. $ <eq-sgn-invariant>

Both branches are strictly increasing. Indeed $2z r-w>0$ since
$w=integral_0^z (1+t^2)^(-1/2)dif t<z$ and $r>1$.
The functions $F,G$ vanish at zero, $F'>0$, and
$(G-e F/2)'=(r-e/2)F'>0$. Hence $g_e>0$.
As $z$ tends to infinity, $r/z -> 1$, $w=O(ln z)$,
$F/z^3 -> 4/3$, $F'/z^2 -> 4$ and $G/z^4 -> 1$.
Thus $z f_e' -> 4/3$ and both primitives diverge at infinity.
The small-amplitude calculation below gives a finite lower endpoint
for overtaking and negative infinity for the head-on primitive.

To transmit, solve
$ f_e (z_"out")=f_e (z_"in")+ln(h_"in"/h_"out"), quad
  a_"out"=h_"out" z_"out"^2. $
For overtaking the right side must be positive. A drop in mean depth
therefore transmits an incident pulse from behind. A rise can trap it.
A head-on pulse of positive amplitude has a unique positive outgoing
solution for any two positive depths in this reduction. The option
`:el_fitting` applies only to overtaking. A head-on request uses the
modulation invariant and records that choice.

=== The first difference between the two water-wave predictions

Fitting gives the overtaking integrals $h/D(t)$ from @eq-serre-D,
with $t=(1+h^2 k^2/3)^(-1/2)$ or $t=(1-h^2 kappa^2/3)^(-1/2)=r$.
The latter uses $1<r<4$. Direct differentiation of
$tilde(Omega)=kappa(u+sqrt(h)(1-Y)^(-1/2))$, $Y=h^2 kappa^2/3$,
along $u'=1/sqrt(h)$ gives
$ tilde(Omega)_h=frac(kappa,sqrt(h))lr((1+frac(1+Y,2(1-Y)^(3/2)))),
  quad tilde(Omega)_kappa=u+sqrt(h)(1-Y)^(-3/2). $
Hence the right side of (5.16) in @Congy2025 must be
$ frac(dif kappa,dif h)=frac(kappa(1+Y+2(1-Y)^(3/2)),2h((1-Y)^(3/2)-1)), $
without an extra unity. Its integral agrees with their (5.18).

#proposition[
  For $p=a/h$ tending to zero, the exact overtaking invariant and the
  fitting invariant $tilde(q)=h/D(sqrt(1+p))$ first differ at order
  three. The coefficient in $(Q_+-tilde(q))/h$ is $-23/270$.
] <prop-sgn-difference>
#proof[
  Avoid subtracting nearly equal terms by writing
  $ A=frac(z r-w,z^3)=2integral_0^1 frac(t^2,sqrt(1+p t^2))dif t
     =frac(2,3)-frac(p,5)+frac(3p^2,28)-frac(5p^3,72)+O(p^4). $
  The integral follows from $(z r-w)'=2z^2/r$ and the substitution
  $z t$ in the primitive. The binomial series is uniformly convergent
  on $0 lt.eq.slant t lt.eq.slant 1$ for $abs(p) lt.eq.slant p_0<1$.
  Substituting $w=z r-z^3 A$ gives $F=2z^3(r A-1/3)$,
  $G=r^2 z^3 A$ and $F'=2z^2(r+p A)/r$.
  Using $r-1=p/(r+1)$ in @eq-sgn-invariant gives
  $ f_+'=frac(2z(r+p A),(r+1)r+3r^2 p A), quad
    f_-'=frac(2(r+1)(r+p A),z(3r^2(r+1)A-r)). $
  The denominators after removal of the explicit $z$ tend to two
  and three. Multiplying out with
  $r=1+p/2-p^2/8+p^3/16+O(p^4)$ and equating coefficients gives
  $ f_+' &= z-7z^3/12+7z^5/120+O(z^7), \
    f_-' &= frac(4,3z)+frac(19z,45)-frac(3781z^3,6300)
                     +frac(138223z^5,189000)+O(z^7). $
  In particular $g_- tilde.op 3z/2$. Subtract $4/(3z)$ before
  numerical integration and restore $(4/3)ln z$ afterwards.
  The overtaking primitive is $p/2-7p^2/48+7p^3/720+O(p^4)$.

  For the fitting law set $y=r-1$. Its logarithm is
  $ -ln D(r)=-frac(21,10)ln(1-y/3)-frac(2,5)ln(1+y/2)+frac(1,2)ln(1+y)
    =p/2-7p^2/48+41p^3/432+O(p^4). $
  The expansion of $exp(p/2-7p^2/48+c p^3)$ has quadratic coefficient
  $-7/48+1/8=-1/48$ and cubic coefficient $c-7/96+1/48$.
  Thus
  $ Q_+/h &= 1+p/2-p^2/48-61p^3/1440+O(p^4), \
    tilde(q)/h &= 1+p/2-p^2/48+37p^3/864+O(p^4). $
  Subtraction gives $-61/1440-37/864=-23/270$, as claimed.
]

The cubic term of (5.20) in @Congy2025 therefore has a plus sign.
For a further check put $Q/h=1+delta$ and write the cubic coefficient
as $c$. Equating powers gives $p=2delta+delta^2/6+
(1/36-16c)delta^3+O(delta^4)$, recovering $127/180$ and $-71/108$
in (5.30)–(5.31). With $h=1$ and $a=10^(-18)$, subtracting the
two invariants at $256$ bits and dividing by $a^3$ gives
#number("congyCubicDiff"). The exact identity concerns the solitary
modulation reduction. Its application across a bore still assumes
reciprocity.

== Shoaling, pistons and direct evolution <sec-shoaling-pde>

=== A crest entering shallow water

The slowly varying model of @El2012[(2.1)–(2.13)] assumes a weakly
nonlinear long wave on positive dimensionless still depth $d(x)$,
initially one. With $c=sqrt(d)$ the surface displacement satisfies
$ A_t+c A_x+c_x A/2+frac(3c,2d)A A_x+frac(c d^2,6)A_(x x x)=0. $
Introduce the retarded coordinate and the evolution variable
$ X=integral_(x_0)^x d(y)^(-1/2)dif y-t, quad
  T=frac(1,6)integral_(x_0)^x d(y)^(-7/4)dif y, quad U=3d^(1/4)A/2. $
The prefactor of $U$ in $A$ is $2d^(-1/4)/3$.
Its logarithmic derivative is $-c_x/(2c)$, cancelling the linear
shoaling term. The two $U_X$ terms from the linear transport cancel.
In the weak nonlinear and dispersive terms retain the leading spatial
derivative $c^(-1)partial_X$. Dividing by the prefactor and by
$c T_x=d^(-5/4)/6$ gives
$ U_T+6U U_X+beta(T)U_(X X X)=0, quad beta=d^(9/4). $
Indeed the nonlinear coefficient before division is $d^(-5/4)$ and
the dispersive one is $d/6$. On a flat segment $U_0=3A_0/2$ and
the bore rays have slopes $-6U_0,4U_0$ in $X,T$. For an expanding
rarefaction the characteristic $X/T=6U$ requires $U=X/(6T)$ in (3.8b).

A separated leading pulse $a op("sech")^2(lambda(X-X_s))$ has
$a=2beta lambda^2$ and $(dif X_s)/(dif T)=2a$ by substitution.
Multiplication by $2U$ and integration in $X$ conserves the squared
norm for a decaying wave. In the adiabatic approximation neglect
radiation from the pulse. The substitution $y=tanh(lambda(X-X_s))$
gives the norm $a^2 integral_(-1)^1 (1-y^2)(dif y)/lambda=4a^2/(3lambda)$.
Thus $a^2/lambda=4beta^2 lambda^3$ in (4.3) and $a beta^(1/3)$
stays fixed. Since the launch amplitude is $2U_0$, put
$sigma=integral_0^T beta^(-1/3)dif T$ to obtain
$ X_s=4U_0 sigma, quad A_"peak"=frac(2A_0,d), quad
  A_"background"=A_0 d^(-1/4). $
At half depth in @fig-soliton_shoaling_pde the leading height is #number("shoalingPeakRatio")
times the initial step. A separated train has scaled amplitude
$B=a beta^(1/3)$ and pulse density $nu$. Transport at speed $2B$
in $X,sigma$ gives $B_sigma+2B B_X=0$ and
$nu_sigma+(2B nu)_X=0$. For the boundary value
$B_0=2U_0 beta^(1/3)$ one has $B_0'/B_0=beta'/(3beta)$, correcting
the second expression in (4.22). A multiphase rear cannot be located
by rescaling the flat-bed edges. The output of `shoaling_undular_bore`
describes the leading pulse and background on a slowly varying bed.

=== A prescribed piston velocity

For still water of depth $h_0$ and sound speed $c_0=sqrt(g h_0)$
the simple-wave condition gives $U-2sqrt(g h_p)=-2c_0$.
Thus $h_p=h_0 max(0,1+U/(2c_0))^2$, with a dry limit for
$U lt.eq.slant -2c_0$. For a receding piston the rarefaction extends
from $max(-2c_0,c_0+3U/2)$ to $c_0$. For a positive velocity fit the
bore between $(h_p,U)$ and $(h_0,0)$, checking @prop-serre-turn or
the modified crest condition. A stationary piston gives a constant.

For defocusing waves set $c_0=sqrt(2p lambda rho_0)$ and use physical
velocity $U$ with phase gradient $U/(2p)$. The same squared ratio
holds for the density. The dark minimum vanishes at $rho_p=4rho_0$,
or $U=2c_0$. The simple shelf then needs replacement by a periodic
region. The scalar KdV call to `dispersive_piston` instead prescribes
a field increment. Use $u_L=u_R+U$ in @sec-kdv-gp.

=== What a finite-time edge measures

The function `simulate_dispersive_step` uses a periodic interval of
length $L$ centred on zero. The initial primary field is
$ u_R+frac(u_L-u_R,2)lr((tanh frac(x+L/4,w)-tanh frac(x-L/4,w))). $
The step of interest starts at $x_0=L/4$. Use the right half of the
box before the return disturbance arrives. Refine the grid and time
step separately, keeping the width $w$ fixed. To study formation time,
increase the interval before extending the observation.

For each scalar Fourier mode write
$dot(y)_k=-i omega_0 (k)y_k+N_k (y)$ with
$N_k=-i k hat(f)_k$ for the nonlinear flux. In BBM divide the flux
term by $1+d k^2$ as well. Multiplying by $exp(i omega_0 t)$ removes
the diagonal term. Classical fourth-order Runge–Kutta integration of
the remaining equation advances the profile. For a degree $p$ flux
retain $abs(j) lt.eq.slant floor((N-1)/(p+1))$. A product mode can
then reach at most $p$ times the cutoff, so shifting it by $N$ cannot
land in the retained interval. In defocusing optics the two half
nonlinear phase rotations surround one full dispersive Fourier step.
The mean phase gradient shifts the Fourier frequencies. For SGN evolve
$h,q$ from @sec-sgn-m3beta. Each stage recovers $u$ by solving
$h u-gamma(h^3 u_x)_x=h q$. The quadratic form
$integral(h u^2+gamma h^3 u_x^2)dif x$ is positive for positive
depth, allowing a preconditioned conjugate gradient iteration.

#block(breakable: false)[
  #set text(size: 9.5pt)
  #table(columns: (22%, 18%, 12%, 12%, 11%, 15%, 10%), inset: 4pt,
    table.header([*Model*], [*Step*], [*Points*], [*Length*], [*Time*], [*Time step*], [*Width*]),
    [KdV], [$1 -> 0$], [2048], [512], [16], [0.005], [1.5],
    [BBM], [$0.5 -> 0$], [2048], [1500], [240], [0.1], [5],
    [Kawahara], [$0 -> -0.06$], [3072], [3584], [6000], [1.5], [16],
    [Benjamin–Ono], [$1 -> 0$], [8192], [900], [90], [0.008], [6],
  )
]

Approach from each plateau until the departure exceeds five percent of
the jump and interpolate the two threshold crossings. The function
`measure_dsw_edges` divides each displacement from $x_0$ by elapsed
time and refines the largest crest or trough with a local parabola.
The first two or three resolved peaks near the harmonic edge estimate
the wavenumber. An unresolved spacing gives `NaN`.

#numbers-table("pdeTheoryCheck", compact: true)

The dimensionless discrepancy is
$ epsilon_s=frac(max(abs(s_"PDE"^- -s^-),abs(s_"PDE"^+ -s^+)),s^+-s^-). $
For KdV the larger absolute speed difference divided by the theoretical
fan width $4-(-6)=10$ is #number("kdvPdeRelErr").
The Benjamin–Ono step from one to zero at $t=90$ has a much larger
discrepancy, about $23$ percent of its fan width. Its slowly decaying
algebraic tails influence a threshold measurement over longer distances
than the exponential cores in the other three runs. The Kawahara core
can also radiate. These finite-time measurements include smoothing,
formation and edge location errors. They are not convergence rates.

#drawing("soliton_shoaling_pde", width: 98%, caption: [A KdV pulse crosses a unit rise only above height two. In panel (b) the local depth decreases from $1.0$ to $0.5$ and the leading crest grows faster than the background. The lower panel reports the larger absolute speed discrepancy as a percentage of each theoretical fan width.]) <fig-soliton_shoaling_pde>

=== Arithmetic precision and changes of model

#numbers-table("precisionLadder", compact: true)

The first column of errors compares with the bisection midpoint of
@sec-gravity-threshold. The second measures $abs(D(s^+)-1/Delta)$
at the rounded Serre solution for input $6/5$, evaluating the residual
and the actual rounded input at $512$ bits. The third is the absolute
averaged energy of the periodic Kawahara end at unit jump.
The last row uses $256$ bits. Smaller residuals measure how accurately
these equations were solved. The finite-time effects above remain.

To change equations, first match dimensions and frames. The dispersion
of `WaterWaveBase` takes a wavenumber magnitude, physical tension and
density. Restore the odd sign for a one-way frequency. With
`DispersiveWaterWaves` loaded, `from_dispersive_problem` accepts
conservative unforced quadratic KdV, BBM, Kawahara and Whitham problems
and the flat-bed SGN family without tension. Add $k sqrt(g h)$ to the
Kawahara frequency for a laboratory comparison. The SGN coefficient
here is half the source $beta$. Use total depth in the state.

With `VariationalWaves` loaded, `from_variational_system` evaluates
the standard KdV, BBM, Kawahara, focusing Schrödinger or SGN density
on a single harmonic trial profile. For a long-wave potential the
gradients are $b+beta+a cos theta$ and $-gamma-(omega/k)a cos theta$.
For SGN the mean depth must exceed the amplitude in magnitude.
Use a stationary periodic solution before drawing conclusions about
a nonlinear branch from such a trial average.

With `WaveTimeSteppers` loaded, `evolve_with_timestepper` advances a
real KdV, Gardner, modified KdV, BBM, Benjamin–Ono, Kawahara or Whitham
field, or the complex defocusing wave function. Supply an increasing
uniform periodic grid without the repeated endpoint. The diagonal
rates are $-i omega_0 (k)$ and the nonlinear flux is evaluated on a
padded grid. The returned `u` is the final physical field,
`evolution` holds the Fourier evolution and `times` gives the two
endpoint times.

== Reading the source formulas <sec-literature-corrections>

The table collects differences that affect a calculation, including
normalizations and the distinction between a characteristic and a front.
The locators refer to the journal unless a preprint is named.
Each right-hand entry points to the calculation that resolves the issue.

#{
  set text(size: 9.7pt)
  set par(justify: false, leading: 0.45em)
  table(columns: (32%, 68%), inset: (x: 5pt, y: 3.2pt),
    table.header([*Source and location*], [*Formula or interpretation to use*]),
    [The review of @El2016, preprint v2, (2.113)],
    [Differentiate $rho u$ in the momentum law. The phase-gradient equation alone has a different flux. See @sec-nls-riemann.],
    [The Gardner analysis of @Kamchatnov2012, (3), (8), (21), (30), (39)–(40), (84)],
    [Use $x-6W t$, the term $+V u^2$, the midpoint of the two oscillating roots and twice the Jacobi argument frequency in the cosine. Use $1-4alpha r_i$ under the radical. See @sec-gardner-bo.],
    [The same work, after (72), after (96), (118), (121)],
    [The kink travels at $4W+2l$. The unsigned height is $2abs(A-B)$. The velocities in (118) use $12r-6l,2r+4l$ and the first contact speed in (121) is $12W-6l$. See @sec-gardner-bo.],
    [The expansion of @El2017, before (A.13)],
    [The small cosine on the upper band is centred at $(u_3+u_4)/2$. See the band reconstruction in @sec-gardner-bo.],
    [The construction of @Kamchatnov2019, preprint v1, (87), (91)],
    [Use $3kappa kappa'=-V'$ and retain $t V'$ in the edge derivative. Conjugate conservation requires the simple connection in @sec-el-odes.],
    [The Serre bore of @El2006, (12), (14)–(15), (41), (65)],
    [Use the product $eta_1^2 eta_3$ in the solitary argument, divide the elliptic integrals by $2K/sqrt(eta_3-eta_1)$, use $sqrt(-P)$ in the lower interval and match $k^-$. See @sec-sgn-m3beta.],
    [The same work, (72)–(75), and @El2016, preprint v2, (4.35), (4.50)],
    [The edge extremum involves a total state derivative. The reduced harmonic field loses genuine nonlinearity at zero curvature. Use the conjugate frequency for solitary speed. See @sec-el-odes and @sec-sgn-m3beta.],
    [The crest angles in @Clamond2015c, p. 252, below (60)],
    [The interior angle $pi-2arctan abs(eta_x)$ gives $74.16 degree$ and $77.52 degree$. The paper uses $beta=2b$. See @sec-sgn-m3beta.],
    [The normalization in @Congy2021, (117)],
    [The unscaled BBM excess in transport units starts with $2U_L delta$. See @sec-bbm-conduit-whitham.],
    [The conduit formulas of @Lowman2013, (4.10), (4.25), and @El2016, preprint v2, (4.39)–(4.40)],
    [Use numerator $n-1+(m-1)Z$ and denominator $Z(3+Z)$ for the logarithmic wavenumber slope. The squared tail rate stays below the pole. Subtract one from the crest ratio to get unit-background excess. See @sec-bbm-conduit-whitham.],
    [The optical bore of @El2007, preprint v1, (25), (38), (41), (73)–(74)],
    [Use $J(rho)-J(1)$, the double-root value of $a_3$ and the background denominator $(1+gamma D)^2$. The bracket multiplier is $64D$, the numerator ends in $+1$ and the derivative factor is $2+(2sqrt(D)-1)^(-2)$. See @sec-bbm-conduit-whitham.],
    [The moving frame of @An2018a, (2.3)–(2.5)],
    [Subtract $k$ from the frequency and subtract $f,beta$ on the respective profile sides. The exact limiting height for the exponential kernel cannot be transferred to the gravity symbol. See @sec-bbm-conduit-whitham.],
    [The Kawahara problem of @Sprenger2016, after (16), (27), (30), (32), (34), after (36), figure 15],
    [Use $mu=-b$. The second harmonic denominator starts with $2m$. Restore $c_2=b_0+b_2/2$ and $m=-Delta-a^2 b_0 (-Delta)+o(a^2)$. The variance term is negative. The energy reference is (21) and the caption concerns the capillary trailing edge. See @sec-kawahara-tdsw.],
    [The two-layer thresholds of @Choi1999a, after (3.54)],
    [The weak polarity threshold is $h_1/h_2=sqrt(rho_1/rho_2)$. The reciprocal belongs to a different pole. See @sec-mcc-bores.],
    [The shear flux of @Esler2011, (2.9)–(2.10), (2.13)],
    [Use $z^2(-G/2+u u_(x x)/6)$ with the stated layer density. The last bracket contains $v h_(x x)$. See @sec-mcc-bores.],
    [The gravity expansion of @Whitham1974, (14.22) and page 562],
    [The coefficient of the squared elevation amplitude in deep water is $sqrt(g) k^(5/2)/2$. See @sec-gravity-threshold.],
    [The packet equations of @Djordjevic1977, (2.12), (2.17)–(2.18), (4.10), (4.13)],
    [Use $2/q$ and $g h/(4C^2)$ in the two mean terms. The line slopes are $plus.minus 1/sqrt(C^2/(g h)-1)$. At resonance restore $2c/(C q)$ beside $v$ in the forcing. See @sec-djordjevic-redekopp.],
    [The same work, page 709 and (3.2)],
    [Curve two makes group speed stationary. The intercept of curve five is $-35/4$ by @prop-curve-five.],
    [The resonance remark of @Hsiao2025, v2, near (2.11)],
    [The second and third harmonics can coincide without matching the fundamental, as shown by @prop-harmonics.],
    [The reductions of @Bridges2015, (9), (46)–(47)],
    [Check simplicity of the stationary characteristic. Remove the linear term in the complex equation or shift the frequency by one. See @sec-modulation-breakdown.],
    [The solitary matching law of @Congy2025, (5.16), (5.20)],
    [Remove the extra unity in the tail equation. The fitted cubic coefficient is $+37/864$ and the difference from the exact expansion is given by @prop-sgn-difference.],
    [The shoaling laws of @El2012, (3.8b), (4.3), (4.22)],
    [Use $X/(6T)$, $a^2/lambda=4beta^2 lambda^3$ and $B_0'/B_0=beta'/(3beta)$, respectively. See @sec-shoaling-pde.],
  )
}
