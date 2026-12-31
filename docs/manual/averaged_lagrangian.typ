// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= Can a periodic carrier survive a long disturbance? <averaged-lagrangian>

A wave train with real frequency can amplify slow disturbances.
Its mass transport induces a current and a mean displacement that
can reverse the stability prediction. We derive the characteristic
speeds, the unique gravity threshold and the effect of tension.

== Averaging before eliminating the mean <sec-whitham-pencil>

Let $theta_x=k$, $theta_t=-omega$ and write a mean potential with
$psi_x=beta$, $psi_t=-gamma$. For a stationary periodic profile of
first cosine amplitude $a$ and mean displacement $b$, use the average
$ macron(L)(omega,k,a,b,gamma,beta)
   =frac(1,2pi)integral_0^(2pi) cal(L)(theta,omega,k,a,b,gamma,beta)dif theta. $
Following @Whitham1965 and the Royal Society paper of
@Whitham1967a[(29)–(36)], vary the two phases independently. The coefficients of
$delta a,delta b$ give $macron(L)_a=macron(L)_b=0$. Phase variations
produce $-macron(L)_omega partial_t delta theta+macron(L)_k partial_x delta theta$
and a corresponding pair for $psi$. Integration by parts with compactly
supported variations gives the action equations. Equality of the mixed
phase derivatives supplies two more equations,
$ k_t+omega_x=0, quad A_t+B_x=0, quad
  beta_t+gamma_x=0, quad P_t+Q_x=0, \
  A=macron(L)_omega, quad B=-macron(L)_k, quad
  P=macron(L)_gamma, quad Q=-macron(L)_beta. $
The action coordinates of @Hayes1973[(2.4)–(2.8), (5.2)–(5.8)] make
the flux sign explicit. A reversal of the overall density sign reverses
both entries of each pair.

=== What is being averaged?

For a scalar potential $u=phi_x$, take
$ cal(L)=-frac(u phi_t+c u^2+m phi_(x x) phi_(x t),2)
    -frac(alpha u^3,6)+frac(d phi_(x x)^2-e phi_(x x x)^2,2). $
Integration by parts of each varied derivative gives
$u_t+c u_x+alpha u u_x+d u_(x x x)+e partial_x^5 u-m u_(x x t)=0$.
The two mixed terms each contribute half of the time derivative or its
regularization. The case $m=e=0$ includes KdV. For a real oscillator
field the choice $(phi_t^2-c^2 phi_x^2)/2-V(phi)$ gives
$phi_(t t)-c^2 phi_(x x)+V'=0$, as in the perturbation construction of
@Luke1966. For a complex field, varying $psi^*$ in
$ i(psi^* psi_t-psi psi_t^*)/2-p abs(psi_x)^2+q abs(psi)^4/2 $
gives $i psi_t+p psi_(x x)+q abs(psi)^2 psi=0$ in the convention of
@Bridges1997[(6.1)] restricted to one space dimension. The sign $p q<0$
gives defocusing waves. The Boussinesq example of @Kawahara1977
illustrates how the modulation scale selects envelope or long-wave
equations.

For total water depth $H=h+eta$, the linear vertical velocity
$-(z+h)u_x$ contributes $H^3 u_x^2/6$ after depth integration of
kinetic energy. The SGN density of @Clamond2009[(3.14)–(3.22)] is
$ cal(L)=H u^2/2+H^3 u_x^2/6-g eta^2/2+phi(H_t+(H u)_x). $
The multiplier imposes continuity. Variation in $u$ gives
$phi_x=u-(H^3 u_x)_x/(3H)$, recovering the momentum of
@sec-sgn-m3beta. For the full water column use the action of
@Luke1967 with surface energy per unit mass and $tau=sigma/rho$,
$ cal(L)=-integral_(-h)^eta (phi_t+(phi_x^2+phi_z^2)/2+g z)dif z
              -tau(sqrt(1+eta_x^2)-1). $ <eq-luke>
Variation in the potential gives Laplace's equation and both kinematic
conditions. The moving upper limit contributes the Bernoulli condition
under variation in $eta$ and the surface term contributes
$tau partial_x (eta_x/sqrt(1+eta_x^2))$.

The function `solve_periodic_wave` fixes the first elevation, scalar,
depth or density cosine coefficient and solves for the frequency and
remaining modes. Depth and density waves use zero mean mass flux.
The Euler calculation couples the surface conditions to harmonic
potential modes. Keep the mean and amplitude fixed while increasing
the number of modes. At cutoff $K$, a polynomial of degree $d$ in
the fields and their derivatives contains no harmonics above $d K$.
The sum of $exp(2pi i j n/N)$ over $j=0,dots,N-1$ vanishes unless
$N$ divides $n$, by the finite geometric series. Hence $N>d K$ suffices
for its exact mean in exact arithmetic. For nonpolynomial densities
refine the quadrature independently. The function `averaged_lagrangian`
accepts either the phase density or its average.

=== Characteristic speeds in the chosen coordinates

With $p=(k,a,beta,gamma)$ and $z=(omega,b)$ solve the stationary
equations $F(p,z)=0$. Assume $F_z$ invertible. Differentiation gives
$F_z z_(p_j)=-F_(p_j)$, so that
$ D_p f=f_p-f_z F_z^(-1)F_p, quad
  M=D_p (k,A,beta,P), quad N=D_p (omega,B,gamma,Q). $
Take the partial derivatives defining $A,B,P,Q$ before substituting
the stationary profile. Each column requires a linear solve. With no
mean keep the first two rows and $p=(k,a)$. Near a flat wave divide
the stationary amplitude equation by its trivial factor $a$ and use
$a^2$ or action as coordinate. Singular stationary equations call for
a new choice of coordinates.

In $M p_t+N p_x=0$ insert $delta p=v exp(i xi(x-lambda t))$.
A nonzero $v$ requires $p_*(lambda)=det(N-lambda M)=0$.
Distinct real roots give strict hyperbolicity. A conjugate pair gives
growth rate $abs(xi Im lambda)$, with a mixed system if real modes
remain. A repeated real root calls for an eigenspace calculation.
A loss of degree means that $M$ is singular. An identically vanishing
determinant is a singular pencil even at finite frequency.

A common nonzero factor cancels from the root condition. Replacing
$N$ by $N+v_0 M$ adds the real speed $v_0$ to each root and preserves the type.
For invertible $M$, `classify_modulation_stability` centres and scales
the spectrum before forming the polynomial, then undoes both changes.
For $a x^2+b x+c$ with positive
discriminant $D$ take $q=-(b+op("sgn")_+ (b)sqrt(D))/2$, choosing
positive sign at zero. The two roots $q/a,c/q$ use the product
relation and avoid subtracting nearly equal numbers.
For $sum_(j=0)^n c_j x^j$ with $c_n!=0$ put
$ R=2max_(j<n) abs(c_j/c_n)^(1/(n-j)). $
For $abs(x)>R$ the lower terms divided by $abs(c_n x^n)$ sum to less
than $sum_(l=1)^n 2^(-l)<1$. All roots therefore lie in the disk.
Recursively locate the real derivative roots, then bracket at most
one zero on each open interval of monotonicity. A common root of
multiplicity $m$ in the derivative has multiplicity $m+1$ in the
polynomial. After division by the real factors, simultaneous complex
Newton corrections resolve the remaining roots. Numerical decisions
close to multiple roots require a repeat at higher precision.

In Hamiltonian variables @Benzoni-Gavage2021[theorems 1 and 7] use
cycles per length $1/L$ and a signed action coordinate
$alpha=L(overline(cal(Q)(U))-cal(Q)(macron(U)))$.
With a nonsingular action Hessian their evolution matrix in our
left-hand convention is $-bb(B)nabla^2 H$. The splitting
$v_g plus.minus sqrt(alpha Delta_"MI")+O(alpha)$ involves the sign
of the product. Eliminating the mean block contributes to this index.

=== The small-amplitude test

For a regular branch expand the mean-reduced wave part as
$d(omega,k)a^2+f(omega,k)a^4+O(a^6)$.
At $d(omega_0,k)=0$, $d_omega!=0$, division of the amplitude equation
by $2a$ gives $d_omega(omega-omega_0)+2f a^2+O(a^4)=0$.
Thus $omega=omega_0+omega_2 a^2+O(a^4)$ with
$omega_2=-2f/d_omega$. The action is $I=d_omega a^2+O(a^4)$ and
the flux is $omega_0' I+O(I^2)$ since $d_k=-omega_0' d_omega$.
In coordinates $k,I$ the diagonal speeds are $omega_0'+O(I)$.
The off-diagonal entries are $omega_2/d_omega+O(I)$ and
$omega_0'' I+O(I^2)$. Expanding the determinant gives
$ lambda=omega_0' plus.minus abs(a)sqrt(omega_0'' omega_2)+O(a^2) $
away from a zero of the product. The criterion of @Lighthill1965[(11)–(16)]
is instability for a negative product. A zero needs higher orders.
Use the coefficient including the induced mean when the mean can respond.

== The unique gravity threshold <sec-gravity-threshold>

The instability of @Benjamin1967a concerns deep water.
The finite-depth calculation in the #emph[Journal of Fluid Mechanics]
by @Whitham1967[(57)–(58)] retains
the two long waves, whose limiting speeds are $plus.minus sqrt(g h)$.
Put $x=k h>0$, $s=tanh x$, $v=1-s^2$, $omega_0=sqrt(g k s)$,
$c=omega_0/k$, $C=omega_0'$ and
$ r=C/c=frac(s+x v,2s)=1/2+x/sinh(2x), quad
  D_0=frac(9s^4-10s^2+9,8s^3). $
The first elevation cosine has amplitude $a$. With $E=g a^2/2$
the positive-action convention of @Whitham1974[(16.73)–(16.80)]
gives, to quartic order on the Stokes branch,
$ macron(L) &=(gamma-beta^2/2)(h+b)-g b^2/2 \
   &quad +frac(E,2)lr((frac((omega-k beta)^2,g k tanh(k(h+b)))-1))
    -frac(k^2 D_0 E^2,2g s)+O(E^3). $
The next section derives the quartic term including tension. At fixed
mean, stationarity in $E$ gives
$omega-omega_0=g k^2 D_0 a^2/(2c)+O(a^4)$.
Write $J=g/(2omega_0)$, $ell=partial_h omega_0=k^2 v J$.
To order $a^2$ the action is $J a^2$, the mean mass flux is
$h beta+k J a^2$ and stationarity in $b$ gives
$gamma=g b+ell J a^2$. In the frame of a localized packet with no
incoming mean waves, integration gives
$ -C b+h beta=-k J a^2, quad g b-C beta=-ell J a^2. $ <eq-induced-mean>
Eliminating the two unknowns gives
$ (k beta+ell b)/a^2=-J frac(g k^2+2C k ell+h ell^2,g h-C^2). $
Since $h ell/c=r-1/2$ and $g h/c^2=x/s$, adding this shift gives
$ omega_2=frac(g k^2,2c)X, quad
  X=D_0-frac(1,x)lr((1+frac((2r-1/2)^2,x/s-r^2))). $ <eq-effective-gravity>
In deep water $D_0$ tends to one and the mean term vanishes. Thus
$omega_2=sqrt(g) k^(5/2)/2$ in that limit, also obtained by expanding
$sqrt(g k(1+k^2 a^2))$. The factor $k$ missing in (14.22) and at
the top of page 562 of @Whitham1974 matters away from unit wavenumber.

#theorem[
  The finite-depth gravity coefficient $X$ has exactly one zero on
  $x>0$. The critical product $x_c=k h_c$ satisfies
  $ 1.36278275672642006497<x_c<1.36278275672642006498. $
  The small-amplitude longitudinal modulation is hyperbolic below
  this value and unstable above it.
] <thm-gravity-root>

The key is to multiply away the positive denominators. The resulting
odd power series has just one change of sign among its nonzero
coefficients.

#proof[
  Since $sinh(2x)>2x$ and $tanh x<x$ for $x>0$, we have $r<1<x/s$.
  The two strict inequalities follow by integrating respectively
  $cosh y>1$ and $op("sech")^2 y<1$ over positive intervals.
  Therefore $D=4s x-(s+x v)^2=4s^2(x/s-r^2)>0$. Set
  $ P=8s^3 x D X=x(9s^4-10s^2+9)D-8s^3(D+(s+2x v)^2). $
  It has the sign of $X$. Substitute $s=(y-1)/(y+1)$,
  $v=4y/(y+1)^2$ with $y=exp(2x)$ and multiply by
  $128cosh^8 x=(y+1)^8/(2y^4)$. Pairing opposite powers of $y$
  gives $H=128cosh^8(x)P$ in the form
  $ H &=32x^2 sinh(8x)-40x cosh(8x)-64x cosh(6x) \
      &quad +(144x-128x^3)cosh(4x)+128x^2 sinh(4x) \
      &quad +64x cosh(2x)+768x^2 sinh(2x)-1024x^3-104x. $
  Only odd powers occur. The coefficients at one and three vanish
  since the hyperbolic terms contribute $104x+1024x^3$ at these orders.
  For odd $n gt.eq.slant 5$, the coefficient of $x^n/(n-1)!$ is
  $ a_n=32(6n-5)2^n-2(n^2-7n-12)4^n-frac(32,3)6^n
        +frac(n-11,2)8^n. $
  For example $32x^2 sinh(8x)-40x cosh(8x)$ contributes
  $32(n-1)8^(n-2)-40 dot.op 8^(n-1)$, the last term displayed.
  At indices five, seven, nine and eleven the coefficients are
  $-110592$, $-6635520$, $-244056064$ and $-4134273024$.

  For $n gt.eq.slant 13$ the two negative magnitudes divided by $8^n$
  sum to $2(n^2-7n-12)/2^n+(32/3)(3/4)^n$.
  The first decreases because
  $2(n^2-7n-12)-((n+1)^2-7(n+1)-12)=n^2-9n-6>0$.
  The second decreases geometrically. Their sum at thirteen is below
  $27/100$ whereas $(n-11)/2 gt.eq.slant 1$. Hence all subsequent
  odd coefficients are positive.

  Divide by $x^11$. The negative terms at indices five, seven and
  nine increase strictly, the term at eleven is constant and all
  positive powers increase. The exponential series converges absolutely
  on each bounded interval. Its divided sum increases from negative
  infinity to positive infinity, the latter already forced by the
  term at thirteen. Continuity gives exactly one zero.

  For the numerical enclosure use the rational endpoints $x_-,x_+$
  in the statement. Put $T=sum_(j=0)^80 (2x)^j/j!$.
  The ratio after the first omitted term is at most $2x/82<1$, so
  $ T<exp(2x)<T+frac((2x)^81,81!(1-2x/82)). $
  Apply the increasing map $y mapsto (y-1)/(y+1)$ to these bounds
  to obtain $l<s<u$. Use $1-u^2<v<1-l^2$ and
  $ 4x l-(u+x(1-l^2))^2<D<4x u-(l+x(1-u^2))^2. $
  In $P$ bound each positive product by its respective endpoints and
  reverse them for subtracted terms. In particular the lower bound
  for the quartic factor is $9l^4-10u^2+9$ and the upper bound is
  $9u^4-10l^2+9$. Rational substitution gives
  $ -176 < 10^21 P(x_-) lt -175, quad 127 < 10^21 P(x_+) < 128. $
  Finally the sign of $omega_0''$ is that of
  $2s(2x v-2x^2 s v)-(s+x v)^2=-(s-x v)^2-4x^2 s^2 v<0$.
  The sign of the Lighthill product is therefore opposite to that of
  $P$, proving the stated stability change.
]

The function `finite_depth_bf_threshold` gives #number("bfGravityThreshold").
The 256-bit root differs by #number("bfThresholdBigErr") from the midpoint
after $320$ rational bisections of $[1,2]$ with signs evaluated at $512$
bits. The proof in @thm-gravity-root uses rational bounds independently.
Near $x_c$, cancellation in @eq-effective-gravity can change the sign
reported by `whitham_gravity_modulation`. Check for `:zero_nonlinearity`
with `capillary_gravity_stability(x, zero(x))`.

== Five boundaries for capillary–gravity waves <sec-djordjevic-redekopp>

The depth Bond number $B=tau/(g h^2)$ and the carrier parameter
$z=tau k^2/g=x^2 B$ represent different experiments. At fixed depth
a change of wavenumber changes both $x$ and $z$. Write
$ q=1+z, quad omega_0^2=g k s q, quad c=omega_0/k, quad
  C=c(r+z/q), quad R=s^2-z(3-s^2), quad Delta=g h-C^2. $
Following @Djordjevic1977[(2.3)–(2.17)], retain the induced mean.
Assume $R Delta!=0$, a simple fundamental and no incident long wave.

=== How the second harmonic changes the frequency

First fix the mean surface and the current. Use units $g=k=1$ for
this calculation. Denote the vertical coordinate by $y$ and put
$T=tanh(2x)=2s/(1+s^2)$, $W=omega_0/s$. At the linear frequency take
$ eta=a cos theta+a^2 b_2 cos(2theta), \
  phi=a W sin theta frac(cosh(y+x),cosh x)
      +a^2 p_2 sin(2theta) frac(cosh(2(y+x)),cosh(2x)). $
The kinematic condition fixes $W$ and the dynamic condition gives
$omega_0^2=s q$. A third-order correction to the first harmonic
multiplies the stationary quadratic variation in the quartic average.
Its coefficient is zero. Other third harmonics are orthogonal to the
first, so these two modes suffice through order four.

For clarity expand the moving part of each integral in @eq-luke by
$integral_0^eta f dif y=eta f(0)+eta^2 f'(0)/2+eta^3 f''(0)/6+dots$.
The surface derivatives of the vertical factors are $s,2T$, and the
second derivatives are $1,4$. Using the averages of $cos^2 theta$,
$cos^2 theta cos(2theta)$ and $cos^4 theta$, respectively $1/2,1/4,3/8$,
gives the following coefficients of $a^4$.
The time term contributes
$omega_0 (b_2 p_2+b_2 W s/4+p_2 T/2+W/16)$.
The kinetic integral below the reference surface gives $-T p_2^2/2$
by integration by parts for a harmonic potential. Its moving strip gives
$-b_2 W^2(1-s^2)/8-W p_2 (1+s T)/2-W^2 s/4$.
Gravity and surface tension give $-(1+4z)b_2^2/4+3z/64$ by expanding
the surface square root. Adding these terms yields
$ L_4 &= omega_0 b_2 p_2-T p_2^2/2-(1+4z)b_2^2/4 \
      &quad +W^2(3s^2-1)b_2/8-W p_2/2-3q/16+3z/64. $
Stationarity in $p_2$ gives $T p_2=omega_0 b_2-W/2$.
Substitution in the $b_2$ equation leaves
$(omega_0^2/T-(1+4z)/2)b_2=omega_0 W/(2T)-W^2(3s^2-1)/8$.
The multiplier is $R/2$ and the right side is $q(3-s^2)/(8s)$.
Thus $b_2=q(3-s^2)/(4s R)$ in these units. In dimensional units
multiply this coefficient by $k$.

#block(breakable: false)[
  Substitution of the two stationary coefficients gives
  $ -64s^2 R L_4=(21-25s^2+6s^4)q^2
               +(-12+6s^2+3s^4)q+9s^2. $
]
Collect the same polynomial as $q R F$ where
$ F=frac(v(9-s^2)+z(3-s^2)(7-s^2),R)+8s^2-frac(3s^2 z,q). $
Restoring dimensions gives $L_4=-g k^2 q F/(64s^2)$.
Write $J=g q/(2omega_0)$, $ell=partial_h omega_0=k^2 v J$ and
$S=J^2 k^4 F/(4omega_0)$. Since $omega_0^2=g k s q$, the quartic
coefficient is $-J S/2$ by direct substitution. The wave part of the average is therefore
$ frac(a^2,4)lr((frac((omega-k beta)^2,k tanh(k(h+b)))-g q))
       -frac(J S a^4,2)+O(a^6). $
Its amplitude equation gives a frequency increment
$S a^2+k beta+ell b$ to this order.
At $z=0$, $F=(9s^4-10s^2+9)/s^2=8s D_0$,
recovering the gravity average.

=== The current carried by the packet

The action remains $J a^2$ with the new $J$. Solving @eq-induced-mean
again gives $b=-J(C k+h ell)a^2/Delta$ and
$beta=-J(g k+C ell)a^2/Delta$. In terms of the complex first potential
coefficient $A$ the elevation cosine has amplitude $a=abs(A)/J$.
Consequently
$ omega_2 &= S-J frac(g k^2+2C k ell+h ell^2,Delta)=J^2 nu, \
  nu &= frac(k^4,4omega_0)(F-G), quad
  G=frac(8(c^2+c C v q+g h v^2 q^2/4),Delta q). $ <eq-packet-shift>
For example the conversion of the mean term multiplies
$g k^2+2C k ell+h ell^2$ by $4omega_0/(J k^4 Delta)$.
The three terms become $8c^2/(Delta q)$, $8c C v/Delta$ and
$2g h v^2 q/Delta$, respectively. The longitudinal envelope in the
group frame obeys
$i A_T+(omega_0''/2)A_(X X)=nu abs(A)^2 A$.
The sign of $omega_0'' nu$ gives the same test as for elevation.
The potential amplitude has units $upright("m")^2 / upright("s")$,
so $nu$ has units $upright("s") / upright("m")^4$. The coefficient
$omega_2=J^2 nu$ of squared elevation has units
$1/(upright("m")^2 upright("s"))$.

This derivation also fixes several expressions in @Djordjevic1977.
In potential units
$beta=-k^2 c((C/c)v+2/q)abs(A)^2/Delta$.
Hence the last fraction in (2.12) is $2/q$, in agreement with (2.14).
Furthermore
$ G=frac(8,Delta q)(c+C v q/2)^2+2v^2 q, $
since $C^2+Delta=g h$. The local term $-2v^2 q$ of (2.13) therefore
places $g h/(4C^2)$ in the last part of the mean bracket of (2.17).
Reading that bracket literally would move the gravity zero to about
$1.40888$, contradicting @eq-effective-gravity.
For the homogeneous mean equation
$Delta Q_(xi xi)+g h Q_(eta eta)=0$, the ansatz $Q=f(eta-m xi)$
requires $Delta m^2+g h=0$. The characteristic lines of (2.18)
for $C^2>g h$ are $eta=plus.minus xi/sqrt(C^2/(g h)-1)+$ constant.

At long-wave resonance one cannot divide by $Delta$. Project the
time-dependent mass and potential equations onto
$(b+C beta/g)/2$ with $C=sqrt(g h)$. The forcing is
$-J(k+C ell/g)partial_x (a^2)/2$. Multiplying by $g/C$ to express
the rightgoing velocity and using $a=abs(A)/J$ gives the coefficient
$-k^2(v+2c/(C q))/2$ on $partial_x abs(A)^2$.
The mass transport term supplies $2c/(C q)$ in (4.10) and in the
prefactor of (4.13). The coupling in (4.9) stays unchanged.

For comparison, in the units $g=k=1$ the mean of @Hsiao2025[v2, (2.8)]
is $q(s-1/s)a^2/4$. The extra shift $ell q(s-1/s)/4$ added to $S$
accounts for their coefficient $c_2$ in (2.10).
Their longitudinal indices reduce to $e_"WB"=2omega_2=q nu/(2s)$
and $e_22=-4omega_0''$. These relations use the induced-mean
coefficient when comparing the stability criteria.

=== Distinguishing zeros from poles

Differentiate at fixed $g,h,tau$. The first and second derivatives
of $k s q$ are $f_1$ and $f_2/k$ with
$ f=s q, quad f_1=(1+3z)s+x v q, \
  f_2=6z s+2x v(1+3z)-2x^2 s v q, quad H=2f f_2-f_1^2. $
Twice differentiating the square root gives
$omega_0''=sqrt(g k)H/(4k^2 f^(3/2))$. Away from resonances
$H(F-G)<0$ signals longitudinal instability and $H(F-G)>0$ gives
stable small sidebands. Zeros require higher orders. The test makes
no assertion about oblique or distant spectral bands.

*Curves one and five.* The nonlinear shift vanishes at $F=G$.
At fixed $x$ put $d=C/c=r+z/q$. Multiplying by $q^2 R Delta$
clears the denominators. Indeed $q R F$ is quadratic in $z$,
$q Delta=g h q-(g s/k)(r q+z)^2$ is quadratic, and
$Delta G=8(g s/k+(g s/k)v(r q+z)+g h v^2 q/4)$ is affine.
The difference is a polynomial of degree at most four. Reject $R=0$
and $Delta=0$ before accepting a root. The lower branch lies below
the second harmonic for $x<x_c$ and reaches the gravity axis at $x_c$.
The upper root lies beyond the long-wave pole. At $x=1$ it is
#number("drX1Curve5Z").

*Curve two.* The group dispersion vanishes at $H=0$, a quadratic
in $z$. In the deep limit it becomes $3z^2+6z-1=0$, with positive
root $2/sqrt(3)-1$. The stationary velocity on page 709 of
@Djordjevic1977 is the group velocity. The phase velocity instead
satisfies $c'=(C-c)/k$.

*Curve three and higher harmonics.* Squaring
$n omega_0 (k)=omega_0 (n k)$ gives
$n s(1+z)=(1+n^2 z)tanh(n x)$. Hence
$ z_n=frac(n s-tanh(n x),n(n tanh(n x)-s)), quad z_2=frac(s^2,3-s^2). $
The second equality uses the double-angle identity.
At $x=1$ the second harmonic occurs at #number("drX1WiltonZ").
The limits are $z_2 -> 1/2$ in deep water and $z_2/x^2 -> 1/3$
in shallow water. For $n gt.eq.slant 2$, strict concavity of
$tanh$ on positive arguments gives $tanh(n x)<n s$, while
$tanh(n x)>s$ gives $n s-tanh(n x)<n tanh(n x)-s$.
Thus $0<z_n<1/n$. For $z>0$ the search for exact collisions is finite.
The default `check_harmonics` checks through eight. Increase the bound
for small $z$ when excluding all higher harmonics.

*Curve four.* The equality $C^2=g h$ gives the positive root of
$x q=s(r q+z)^2$. The constant in $s(r q+z)^2-x q$ is negative
since $s r^2<x$ and its leading coefficient is positive. Hence
one root is positive and one negative. At the positive root the
mean equations must remain coupled to the carrier.

#numbers-table("djordjevicBoundaries", compact: true)

Read the table in the curve order of @fig-djordjevic_redekopp_diagram. At $x=1$ the
third curve comes before the second in increasing $z$. At $x=2$
the first curve is absent. Sort the crossings at the chosen depth
and test a point in each interval, excluding further harmonic
resonances inside it.

#drawing("djordjevic_redekopp_diagram", width: 98%, caption: [The lower nonlinear zero meets the gravity axis at the critical depth. The other nonlinear zero lies beyond the long-wave resonance. The intermediate curves mark stationary group speed and second-harmonic resonance. Only regular points admit a scalar sideband test.]) <fig-djordjevic_redekopp_diagram>

#proposition[
  On the deep upper branch of the nonlinear zero the asymptote is
  $x=9z/4-35/4+O(1/z)$ as $z$ tends to infinity.
] <prop-curve-five>
#proof[
  Use $d=C/c$ to write $F=G$ as
  $ x(F-2v^2 q)=s q d^2 F+8s(1+d v q). $
  Seek the large root with $x/q$ near $9/4$. Uniformly for
  $2q<x<3q$, $s=1+O(exp(-4q))$, $v=O(exp(-4q))$ and
  $d=3/2-1/q+O(q exp(-4q))$. Setting $s=1$, $v=0$ gives
  $F=-(2q^2-3q+9)/(q(2q-3))$, bounded away from zero for large $q$.
  The equation after division becomes
  $ x=frac(18q^4-115q^3+221q^2-120q+36,4q(2q^2-3q+9))
          +O(q^2 exp(-4q)). $
  Indeed the rational term is $q(3/2-1/q)^2+8/F$ at $s=1$.
  Its leading term $9q/4$ lies between $2q$ and $3q$ for large $q$.
  The original right side after division has derivative
  $O(q^2 exp(-4q))$ in $x$, since $s'=v$, $v'=-2s v$ and
  $r'=O(q exp(-4q))$ there. The difference from $x$ changes sign
  and is strictly monotone for sufficiently large $q$. This selects
  the deep branch. Division of the polynomials gives
  $ 9q/4-11+frac(8q^2+276q+36,4q(2q^2-3q+9)). $
  Substitution of $q=1+z$ yields the claimed intercept, replacing
  $-61/8$ in @Djordjevic1977[(3.2)].
]

#proposition[
  Excluding resonances with the fundamental does not imply that the
  phase speeds of all positive integer harmonics are pairwise distinct.
] <prop-harmonics>
#proof[
  In the units of @Hsiao2025[v2, (1.4), (2.11)] take $x=ln(3)/2$
  and $z=19/249$. Then $tanh(n x)=(3^n-1)/(3^n+1)$.
  Substitution in $c_n^2=(1/n+n z)tanh(n x)$ gives
  $ c_1^2=134/249, quad c_2^2=c_3^2=130/249, quad
    c_4^2=5530/10209>134/249. $
  Both factors increase for real $n gt.eq.slant 4$, since
  $z-1/n^2 gt.eq.slant 19/249-1/16>0$ and $tanh$ increases.
  Thus no higher harmonic matches the fundamental. The second and
  third coincide. This refutes only the stated equivalence near
  (2.11). A simple fundamental remains possible.
]

== When the modulation equations change type <sec-modulation-breakdown>

For a reduced average $L(omega,k)$ the two equations in $k,omega$
give $delta omega=lambda delta k$ and
$ p(lambda)=L_(omega omega)lambda^2+2L_(omega k)lambda+L_(k k)=0. $
The discriminant is $-4det(nabla^2 L)$. A zero speed and a repeated
speed impose different conditions.

*Stationary flux fold.* The equality $B_k=-L_(k k)=0$ makes zero a
root. Simplicity requires $p'(0)=2L_(omega k)!=0$. A quadratic fold
also needs $B_(k k)!=0$. For $X=epsilon x$, $T=epsilon^3 t$ take
$delta k=epsilon^2 q$, $delta omega=epsilon^4 w$. Phase conservation
gives $w_X=-q_T$. In the action equation the terms of order
$epsilon^5$ are $A_k q_T+B_omega w_X+B_(k k)q q_X$ and the dispersive
correction $K q_(X X X)$. Since $B_omega=-A_k$, the reduction of
@Bridges2015[(5)–(13)] is
$ 2A_k q_T+B_(k k)q q_X+K q_(X X X)=0. $
It assumes a simple phase kernel and a nonzero dispersive coefficient
from the length-four Jordan chain. With their $k x+omega_B t$ convention
$omega_B=-omega$ and $K=-K_B$. The flux condition (9) alone leaves
simplicity to be checked.

*Coalescence.* A double root $c$ requires $p(c)=p'(c)=0$.
For $mu=L_(omega omega)!=0$ this gives $c=-L_(omega k)/mu$ and
$det(nabla^2 L)=0$. In $X=epsilon(x-c t)$, $T=epsilon^2 t$ take
$delta k=epsilon^2 q$, $delta omega=c epsilon^2 q+epsilon^3 w$.
Then $q_T+w_X=0$. The linear terms in the moving flux $B-c A$ vanish
along $(1,c)$ and in the frequency direction by the two root equations.
Its second derivative along the first direction is
$-kappa=-(partial_k+c partial_omega)^3 L$. The next balance is
$mu w_T-(kappa q^2/2+K q_(X X))_X=0$ with the sign of $K$ defined
by this equation. Taking one space derivative yields the two-way law
of @Bridges2021[(5.24)–(5.27)],
$ mu q_(T T)+(kappa q^2/2+K q_(X X))_(X X)=0. $
The nonzero quadratic and dispersive coefficients and the required
Jordan chains are additional hypotheses. A singular time coefficient
can instead signal poor coordinates. The Hessian alone cannot determine $K$.

To make the test invariant under rescaling $L$, `detect_modulation_breakdown`
normalizes the Hessian by its largest absolute entry when nonzero.
A double speed takes precedence even at $c=0$. The result is
`:degenerate_coalescence` if $kappa$ vanishes within tolerance and
`:coalescence_boussinesq` otherwise.

For the example after (46) of @Bridges2015 the displayed real equations
combine to $i Psi_t=Psi_(x x)+Psi-abs(Psi)^2 Psi$. Substituting
$Psi=Psi_0 exp(i(k x+omega_B t))$ gives
$abs(Psi_0)^2=omega_B+1-k^2$. Removing the linear terms, including
$-abs(U)^2/2$ from the density, recovers (46) and (47). Keeping them
amounts to a unit frequency shift.
