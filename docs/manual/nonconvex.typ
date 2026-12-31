// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= When a bore radiates or changes polarity <nonconvex-dsw>

A ripple can travel at the speed of a solitary crest yet carry energy
away from it. This happens when dispersion bends back. An internal bore
can also reverse the sign of its leading displacement while the depth
step keeps the same orientation. We will use a frequency match for the
first question and a signed tail parameter for the second.

== A fifth derivative and a radiating front <sec-kawahara-tdsw>

Let $q=k h$, $B=sigma/(rho g h^2)$ and
$Omega=omega sqrt(h/g)$ for a positive still-water frequency.
The Euler relation gives $F=Omega^2=(q+B q^3)tanh q$.
The signs of the curvature and of $2F F''-(F')^2$ agree, since
$Omega''=(2F F''-(F')^2)/(4F^(3/2))$.
Expanding $tanh q=q-q^3/3+2q^5/15+O(q^7)$ gives
$ F/q^2=1+(B-1/3)q^2+(2/15-B/3)q^4+O(q^6). $
Using $sqrt(1+y)=1+y/2-y^2/8+O(y^3)$ yields
$ Omega=q-b q^3+d q^5+O(q^7), quad
  b=(1-3B)/6, quad d=(19-30B-45B^2)/360. $
At $B=1/3$ the fifth-order coefficient is $1/90$.
The balance of @Iguchi2007[pp. 180, 186] takes $B-1/3$ of order
$(h/lambda)^2$ for long-wave length scale $lambda$.
Expanding $3sqrt(1+u)-2=1+3u/2+O(u^2)$ for relative surface
displacement gives the quadratic steepening in a frame moving with
the long waves. The resulting equation is
$ u_t+A u u_x+b u_(x x x)+d u_(x x x x x)=0, quad A=3/2. $
For dimensional elevation the three coefficients become
$3c_0/(2h)$, $c_0 h^2 b$, $c_0 h^4 d$ with $c_0=sqrt(g h)$.
The cubic frequency coefficient $mu$ below (16) of @Sprenger2016
is $-b$ by their (8), (15), (17). The third derivative has coefficient $b$.

For $0<B<1/3$ the exact Euler branch is concave near zero and convex
at sufficiently short wavelengths since $Omega tilde.op sqrt(B) q^(3/2)$.
Pure gravity lacks that short-wave reversal. The polynomial coefficient
$d$ even changes sign at $B=(2sqrt(30)-5)/15$. At $B=0.30$ the
first Euler inflection is near $q=0.64724$, whereas the long-wave
polynomial gives $0.55002$. Use `capillary_gravity_dsw_diagram` to
compare the two dispersions before interpreting a jump.

=== Selecting an outgoing wave

For a constant $U$ the phase and group speeds are
$ c_p=A U-b k^2+d k^4, quad c_g=A U-3b k^2+5d k^4. $
The curvature is $2k(10d k^2-3b)$, so the nonzero stationary point
of $c_g$ has $k_z^2=3b/(10d)$ when $b/d>0$.
A crest travelling at $s$ can excite a phase-locked linear wave.
Solving the quadratic $c_p=s$ and subtracting $s$ from $c_g$ gives
$ k_r^2=frac(b plus.minus sqrt(b^2+4d(s-A U)),2d), quad
  c_g-s=2k_r^2(2d k_r^2-b). $
Use the state carrying the radiation. A positive squared root radiates
ahead if the relative group velocity is positive and behind if negative.
A double root has zero relative velocity. This Cherenkov condition
selects possible wavenumbers without predicting their amplitudes.

Take $A,d>0$, $b!=0$, and subtract the left state and its transport
velocity. Choosing length $sqrt(d/abs(b))$, speed $b^2/d$ and field
$b^2/(A d)$ leaves unit nonlinear and fifth-order coefficients and
third-order sign $sigma=op("sgn")(b)$. The normalized states are
$0,-Delta$ with $Delta=A d(u_L-u_R)/b^2$. Return to physical speeds by
adding $A u_L$ after multiplication by $b^2/d$. For negative $d$ use
$v(x,t)=-u(-x,t)$, which takes $(b,d,L,R)$ to $(-b,-d,-R,-L)$.
Reflect the speeds back. A vanishing $d$ gives KdV. With $b=0$
there is no such jump scale. For positive $d$ the pure fifth-order fit
has $k_H^4=4A(u_L-u_R)/(5d)$ by integration of
$(dif k)/(dif u)=-A/(5d k^3)$. The other end lacks a real monotone tail.

=== Three distinct transitions in a weak-core fit

Consider a compression $Delta>0$. For $sigma=1$ the two equations
in @eq-el-odes reduce to
$ (dif u)/(dif k)=3k-5k^3, quad (dif u)/(dif kappa)=-3kappa-5kappa^3. $
Integrating from opposite ends gives $Delta=3Q/2-5Q^2/4$ and
$Delta=3P/2+5P^2/4$, with $Q=k_H^2$ and $P=kappa_S^2$.
The branches vanishing at zero have the rationalized expressions
$ Q=frac(4Delta,3+sqrt(9-20Delta)), quad
  P=frac(4Delta,3+sqrt(9+20Delta)). $
For $sigma=-1$ the derivatives become $-3k-5k^3$ and
$3kappa-5kappa^3$. Hence $P=k_H^2$, $Q=kappa_S^2$. Substitution
into the group and tail speeds gives the two rows below.

#table(columns: (18%, 38%, 44%), inset: 5pt,
  table.header([*Sign*], [*Left edge*], [*Right edge*]),
  [$sigma=1$], [Harmonic, $-3Q+5Q^2$], [Solitary core, $-Delta+P+P^2$],
  [$sigma=-1$], [Solitary, $-Q+Q^2$], [Harmonic, $-Delta+3P+5P^2$],
)

To recover the small solitary excess, put $delta=s_S-u_S$ and write
the travelling perturbation as $delta V(Y)$ with
$Y=sqrt(abs(delta))(x-s_S t)$. Since $op("sgn")(delta)=sigma$
for small jumps, the integrated equation becomes
$V''-V+V^2/2+delta V''''=0$. The zeroth approximation
$V_0=3op("sech")^2(Y/2)$ satisfies
$(V_0')^2=V_0^2-V_0^3/3$. Differentiation gives
$V_0''''=V_0-5V_0^2/2+5V_0^3/6$. For the linear operator
$cal(L)=partial_Y^2-1+V_0$ one obtains
$ cal(L)(Y V_0')=2V_0-V_0^2, quad cal(L)V_0=V_0^2/2, quad
  cal(L)(V_0^2)=3V_0^2-2V_0^3/3. $
Thus $V_1=-Y V_0'/2-7V_0/2+5V_0^2/4$ solves
$cal(L)V_1=-V_0''''$ and $V_1 (0)=3/4$.
The two rows give $delta=2sigma Delta/3+2Delta^2/27+O(Delta^3)$.
The formal crest $3delta+3delta^2/4$ therefore gives the signed
height $2sigma Delta+5Delta^2/9$ through second order.

For the radiating DSW (RDSW) with $sigma=1$ the phase match ahead
reads $z^2-z=P+P^2$ with $z=k_r^2$. Its only positive root is
$1+P$. At $Delta=0.06$ this gives $k_r approx$ #number("kawaharaRdswKr").
The radiation is exponentially weak for small jumps in the estimate of
@Sprenger2016[(49)]. The crossover DSW (CDSW) is a gradual change.
Three calculations explain why one should avoid assigning one exact
physical threshold to it.

The harmonic monotonicity numerator is
$(3Q-5Q^2)+2Q(10Q-3)=3Q(5Q-1)$, which vanishes at $Q=1/5$.
The curvature vanishes at $Q=3/10$. Finally
$(dif Delta)/(dif Q)=(3-5Q)/2$ vanishes at $Q=3/5$. Substitution gives
$ Delta_"gnl"=1/4, quad Delta_(k_z)=27/80, quad Delta_"fold"=9/20. $
The first test varies the adjacent state with the other one fixed.
The left state stays zero along the family in @fig-nonconvex_kawahara_capillary.
Here $(dif s^-)/(dif Q)=-3+10Q$ vanishes at $Q=3/10$.
The resulting minimum is $-9/20$, whereas at the onset of the
shading $Q=1/5$ and $s^-=-2/5$.
The classification uses the first jump to flag crossover.
An observed crossing requires the local spectrum to straddle $k_z$.
Beyond the fold the real $Q$ is unavailable. In the capillary case
this loss concerns the solitary fit, even if a bore persists.
The caption of figure 15 of @Sprenger2016 must therefore refer to
$sigma=-1$ and the trailing solitary edge, as in their section 4.4.

=== What travels at a fixed speed?

A travelling dispersive shock wave (TDSW) has a rear transition from
zero to a periodic wave of mean $-Delta$. The small waves ahead travel
at a different group speed. The region as a whole continues to grow.

#theorem[
  Suppose a smooth travelling solution in the normalized positive
  third-order equation approaches zero with its derivatives on the left
  and a periodic orbit $F$ of mean $-Delta<0$ on the right. Its speed is
  $ c=-frac(Delta,2)-frac(op("Var")(F),2Delta). $
  Every nonconstant tail moves the rear front strictly below the
  constant-state jump speed.
] <thm-tdsw-flux>
#proof[
  Integrate the travelling equation once. The zero state fixes the
  integration constant. Multiply the result by $F'$ and integrate
  again, using $F' F''''=(F' F'''-(F'')^2/2)'$. Both identities pass
  to the limiting periodic orbit,
  $ -c F+F^2/2+F''+F''''=0, \
    -c F^2/2+F^3/6+(F')^2/2+F' F'''-(F'')^2/2=0. $
  The averages of $F''$ and $F''''$ are zero because their primitives
  have equal endpoint values over a period. Write $F=-Delta+f$,
  $macron(f)=0$. The first identity gives
  $ 0=c Delta+(Delta^2-2Delta macron(f)+overline(f^2))/2. $
  Division by $Delta$ proves the claim since $overline(f^2)$ is
  positive for a nonzero continuous fluctuation.
]

For a first cosine coefficient $a$ the variance starts with $a^2/2$.
The correction in @Sprenger2016[journal (34), p. 39] must therefore
be $-a^2/(4Delta)$, in agreement with the mean balance. The plus
sign would violate conservation for every nonconstant small tail.

*Check the harmonic expansion.* Fix $K=k^2$ and put
$F=m+a cos theta+a^2(b_0+b_2 cos(2theta))+dots$,
$c=m/2+a^2 c_2+dots$. The linear equation gives $m/2=K-K^2$.
At second order the constant and twice-frequency equations are
$ m b_0/2-m c_2+1/4=0, quad
  (m/2-4K+16K^2)b_2+1/4=0. $
The fundamental at third order requires $c_2=b_0+b_2/2$.
Eliminating gives
$ b_0=2c_2-1/(2m), quad b_2=-frac(1,2m-16K+64K^2), \
  c_2=frac(3m-16K+64K^2,4m(m-8K+32K^2)). $
These fix (27) and (30). Imposing the mean in (32) gives
$m=-Delta-a^2 b_0 (-Delta)+o(a^2)$ on the leading branch.
The zero-energy reference after (36) points to (21).

*Compute the periodic end.* For $f=sum_(j=1)^N a_j cos(j theta)$
write $B_j$ for the cosine coefficients of $f^2$, $v=sum_j a_j^2/2$
and $m_j=j^2 K$. Orthogonality and the two identities above give
$ (m_j^2-m_j-c-Delta)a_j+B_j/2=0, \
  frac(Delta^3,12)+frac(v^2,4Delta)+sum_j
    lr((frac(a_j B_j,12)+frac(a_j^2 m_j (1-3m_j),4)))=0. $
Indeed $overline(f^3)=sum_j a_j B_j/2$ and integration by parts gives
$overline(F' F''')=-overline((F'')^2)$. Retaining the first harmonic
in the leading energy balance gives $a^2 approx Delta^3/(3K(3K-1))$
with $K approx (1+sqrt(1+2Delta))/2$. The function `tdsw_front_solve`
uses these estimates to start Newton iteration and increases the
number of modes as the tail decays. At $Delta=1$ the computed variance
is #number("kawaharaTdswVariance"), the speed
#number("kawaharaTdswSpeed") and the absolute averaged energy residual
#number("kawaharaTdswEnergyRes").

These are necessary matching conditions. Phase locking also requires
$omega_"nl"=k c$. A heteroclinic orbit must reach the periodic end,
whereas a homoclinic pulse returns to its starting state.
The upstream minimum phase speed $-1/4$ and $c approx -Delta/2$
suggest a transition near $1/2$. Continuation in @Sprenger2016
stopped near $0.58$, and the step simulations changed near $0.60$.
The travelling label uses $0.58$ as a numerical guide. Solving the
periodic equations alone leaves existence of the connection open.

#drawing("nonconvex_kawahara_capillary", width: 98%, caption: [The shading starts at $Delta=1/4$ ($Q=1/5$, $s^-=-0.4$), where the speed is stationary under changes in the left state at fixed right state. Along the plotted family $0 -> -Delta$, the minimum speed $-0.45$ occurs at $Q=3/10$, or $Delta=27/80$. The dotted continuations stop at the fold. The two inflection wavenumbers approach one another near the critical Bond number.]) <fig-nonconvex_kawahara_capillary>

== Two layers under a rigid lid <sec-mcc-bores>

Number the upper layer first with $rho_1<rho_2$. An upward displacement
$zeta$ gives thicknesses $eta_1=h_1-zeta$, $eta_2=h_2+zeta$ and
total depth $D=h_1+h_2$. In a frame with zero volume flux the layer
means satisfy $eta_1 u_1+eta_2 u_2=0$. Write
$G[u]=u_(x t)+u u_(x x)-u_x^2$.
The long-wave derivation of @Choi1999a[(3.16)–(3.24), (3.37)–(3.41)]
uses a leading horizontal velocity uniform in each layer.
Incompressibility then gives vertical velocity $-y u_x$ at signed
distance $y$ from the corresponding rigid boundary. Its material
acceleration is $-y G[u]$. Integrating the vertical momentum balance
from the interface gives the nonhydrostatic pressure increment
$rho_i (y^2-eta_i^2)G[u_i]/2$. Its depth integral is
$-rho_i eta_i^3 G[u_i]/3$. The increment vanishes at the moving
interface, so horizontal differentiation commutes with that integral.
The result through second order in aspect ratio, with common interface
pressure $P$ in the absence of tension, is
$ eta_(i,t)+(eta_i u_i)_x=0, quad
  u_(i,t)+u_i u_(i,x)+g zeta_x=-P_x/rho_i+
       frac(partial_x (eta_i^3 G[u_i]),3eta_i). $

For a displacement mode of speed $c$ the two continuity equations give
$delta u_1=-(c-u_1)delta zeta/eta_1$ and
$delta u_2=(c-u_2)delta zeta/eta_2$.
Equating the two pressure perturbations adds their inertial contributions,
$ sum_(i=1)^2 frac(rho_i,eta_i)(1+eta_i^2 k^2/3)(c-u_i)^2
   =g(rho_2-rho_1)+gamma k^2, $
where the small-slope pressure jump supplies interfacial tension $gamma$.
Multiplying by the depth product and scaling gives the pressure balance
of @models-integrable. At rest and zero wavenumber put
$D_r=rho_1 h_2+rho_2 h_1$. Then
$c_0^2=g h_1 h_2(rho_2-rho_1)/D_r$.
Along the rightward simple wave the slopes of the two velocities at rest
are $-c_0/h_1$ and $c_0/h_2$. Differentiating the balance gives
$ 2c_0 (rho_1/h_1+rho_2/h_2)c'
     =3c_0^2(rho_2/h_2^2-rho_1/h_1^2), quad
  c'=frac(3c_0(rho_2 h_1^2-rho_1 h_2^2),2h_1 h_2 D_r). $
The weak solitary polarity changes at $h_1/h_2=r=sqrt(rho_1/rho_2)$.
The reciprocal ratio in the discussion after (3.54) concerns a pole in
(3.52). At the limiting front the condition
$rho_1/(h_1-zeta_m)^2=rho_2/(h_2+zeta_m)^2$ gives
$zeta_m=(h_1-r h_2)/(1+r)$. Substitution in the long-wave speed
at these conjugate depths gives $c_m^2=g D(1-r)/(1+r)$, in agreement
with (3.68)–(3.69).

=== Shear and the choice of a simple wave

For the Boussinesq inertia of @Esler2011[(2.1)–(2.27)] define
$g'=g(rho_2-rho_1)/rho_0$ with reference density $rho_0$.
Use length $D$, speed $sqrt(g' D)$ and $tau=gamma/(rho_0 g' D^2)$.
Put $h=eta_2/D$, $H=h(1-h)$ and $v=u_2-u_1$.
The flux constraint yields $u_1=-h v$, $u_2=(1-h)v$.
Subtracting the momenta gives
$ h_t+(H v)_x=0, \
  v_t+partial_x (h+(1-2h)v^2/2)
   =tau h_(x x x)+frac(partial_x (h^3 G[u_2]),3h)
    -frac(partial_x ((1-h)^3 G[u_1]),3(1-h)). $
To check its conservative form set $z_t=-(z u)_x$. Expanding
$(z^3 G)_x/(3z)=z z_x G+z^2 G_x/3$ and
$G_x=u_(x x t)+u u_(x x x)-u_x u_(x x)$ gives
$ frac((z^3 G)_x,3z)+(z^2 u_(x x)/6)_t
       +partial_x (z^2(-G/2+u u_(x x)/6))=0. $
Indeed the sum reduces to $z u_(x x)(z_t+(z u)_x)/3$.
This fixes the flux for the density of (2.9)–(2.10).
Differentiating $h v$ twice gives the bracket
$2v_x h_x+v h_(x x)$ in (2.13), including the factor $v$.

The dispersionless matrix has equal diagonal entries $(1-2h)v$ and
off-diagonal entries $H,1-v^2$. For $0<h<1$, $abs(v)<1$ integrate
$(dif v)/sqrt(1-v^2)=plus.minus (dif h)/sqrt(H)$.
With $p=arcsin(v)$ and $q=arcsin(1-2h)$ the invariants are
$ L=-cos(p+q)=(1-2h)v-2sqrt(H(1-v^2)), \
  R=cos(p-q)=(1-2h)v+2sqrt(H(1-v^2)). $
The two speeds are $V_l=(3L+R)/4$, $V_r=(L+3R)/4$.
Squaring $L+R$ and $R-L$ to eliminate $v$ gives
$ H=frac(1-L R plus.minus sqrt((1-L^2)(1-R^2)),8). $
The plus sign corresponds to $abs(v)>abs(1-2h)$. Retain the physical
state to resolve reflection. At $v=1-2h$ the derivative of $R$ along
fixed $L$ vanishes. For an ordinary resting dam break below half depth
the intermediate invariants are $L_"right",R_"left"$.

=== Changing the tension

Fix $L$ and take $R_L>R_R$. Use $q=k^2$ or $-kappa^2$ and follow
the pressure root $c(0)=V_r$. Since $L+R=2(1-2h)v$ and
$(R-L)^2=16H(1-v^2)$, the dimensionless pressure equation becomes
$ F(c,R,q)=(1+H q/3)c^2-(L+R)c+V_l V_r-H q(S-H/3)=0, \
  S=tau+(R-L)^2/48, quad c_j=-F_j/F_c, quad
  frac(dif q,dif R)=frac(2q c_R,V_r-c-2q c_q). $
The last equation is @eq-el-odes on this curve. Subtract $F(c)$ from
$F(V_r)$ before dividing to obtain
$ frac(V_r-c,q)=frac(H((V_r^2+H)/3-S),(1+H q/3)(V_r+c)-L-R). $
At zero $c_R=3/4$, $F_c=(R-L)/2$ and
$c_q=-2H((V_r^2+H)/3-S)/(R-L)$. The denominator of the differential
equation is $-3q c_q+O(q^2)$, so the starting slope is
$ frac(3(R-L),2H(2H+R(R+L)-6tau)), quad
  tau_c=H/3+R(R+L)/6. $
Below critical tension integrate from zero at $R_R$ to obtain the left
harmonic speed $c+2q c_q$, then from zero at $R_L$ to get the right
solitary speed $c$. Above critical tension the signs of $q$ reverse
and the solitary edge moves to the left. Check the entire path for
critical tension, a change of invariant branch and the short-wave
condition $tau>v^2 H/3$ from the leading terms of the quadratic.
Require $V_(l,L)<s^-<V_(r,L)$, $s^+>V_(r,R)$ and $s^-<s^+$.

*Determine the crest.* For a permanent wave let $y$ denote the varying
lower depth fraction. Integration of the first equation gives
$v=c(y-y_*)/(y(1-y))$. The first integral of @Esler2011[(3.1)–(3.11)]
can be written
$ y_x^2=3P(y)/N(y), quad N(y)=A^2(1-y)+B^2 y-3tau y(1-y), \
  P(y)=c^2(y-y_*)^2+y(1-y)(-y^2+b_1 y-b_2), \
  A=c y_*, quad B=c(1-y_*). $
Here $b_1,b_2$ are constants. This follows by inserting
$u_2=c-A/y$, $u_1=c-B/(1-y)$ into the shear equation, using
$G[u]=(u-c)^2 partial_x (u_x/(u-c))$ and integrating once in space.
After collecting the slope terms the resulting derivative in $y$ is
$ frac(dif,dif y)lr((frac(c^2(y-y_*)^2,2y(1-y))-y^2/2+b_1 y/2))
    =frac(1,6)frac(dif,dif y)lr((frac(N(y)y_x^2,y(1-y)))). $
Integration with constant $-b_2/2$ gives the stated quartic.

For a solitary wave on $(h,v)$ the roots are $h,h,h+a,j$.
Evaluating $P$ at zero and one gives
$(h+a)j=(c-(1-h)v)^2$ and $(1-h-a)(1-j)=(c+h v)^2$.
Subtracting eliminates the product and gives
$h+a+j=1-2c v+v^2(1-2h)$.
Eliminating $j$ and taking the rightward root yields
$ c=v(1-2h-a)+sqrt((1-v^2)(h+a)(1-h-a)). $
Use the small root continuous from zero amplitude and check the unsquared
equation. For $h_L=5/16$, $h_R=1/4$, $v_R=0$, fixing $L=-sqrt(3)/2$
gives $v_L approx 0.138753$. At $tau=0.05$ the speeds are
#number("mccLowSMinus") and #number("mccLowSPlus").
The equation $(1/4+a)(3/4-a)=(s^+)^2$ gives
$a=1/4-sqrt(1/4-(s^+)^2) approx$ #number("mccLowAmp").
At $tau=0.09$ the speeds are #number("mccHighSMinus") and
#number("mccHighSPlus"), with a depression at the slower edge. Follow the dashed
curves in @fig-gardner_mcc_nonconvex_flux to see the solitary edge
change sides as tension increases.

*Join two constant states.* A solibore has two double roots
$h_L,h_R$, so $A=e h_L h_R$, $B=e(1-h_L)(1-h_R)$ on the same-sign
branch $e=plus.minus 1$. Then
$ c_b=A+B=e(1-h_L-h_R+2h_L h_R), quad
  v_L=e(1-2h_R), quad v_R=e(1-2h_L). $
Both $(1-2h)v$ and $H(1-v^2)=4H_L H_R$ agree across the front,
so both invariants coincide and $c_b=e/2+(L+R)/4$.
Since $N(y)=(A-c_b y)^2+(c_b^2-3tau)y(1-y)$,
$tau<c_b^2/3$ suffices for positivity throughout the interval.
The separated integral then diverges logarithmically at each double
root, giving the connecting orbit for distinct depths. Symmetric lock
exchange from rest can generate two fronts of speeds $plus.minus 1/2$.

#drawing("gardner_mcc_nonconvex_flux", width: 98%, caption: [The dotted line in the Gardner fan marks the continuous join between trigonometric and cnoidal waves. In the two-layer bore into a resting quarter layer, increasing tension moves the solitary wave from the faster edge to the slower edge.]) <fig-gardner_mcc_nonconvex_flux>
