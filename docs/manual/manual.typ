// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#set text(hyphenate: false)
#show: manual.with(
  subtitle: "Dispersive shocks, modulated waves and their stability",
  opening: [
    Release a step in water level. A train of waves can spread out where a
    hydraulic theory would place a single jump. How fast do its two ends
    travel, and when can we trust a prediction based on the ends alone?

    #drawing("hero_dsw_overview", placement: none, width: 94%, caption: [Three snapshots of a simulated KdV step show the first small ripples on the left and an isolated crest on the right. The vertical lines mark the predicted rays. Their separation grows by ten units per unit time.]) <fig-hero_dsw_overview>

    The unit step in the Korteweg–de Vries equation gives speeds
    #number("kdvUnitSMinus") and #number("kdvUnitSPlus"). We will recover both
    from a periodic wave, then ask what changes when a front emits radiation
    or the wave train becomes unstable.
  ],
  verso: [
    #text(size: 18pt, fill: navy)[Three predictions to check]
    #v(2mm)

    Start a Julia session with `DispersiveHydrodynamics` available.
    Predict a fan of width ten at unit time, a water bore moving entirely
    to the right and a change of stability near a depth of one fifth of a
    wavelength. Run the calculation below.

    #example("first")

    The speeds in the first two calculations have different units.
    The final answer is a product of depth and angular wavenumber.
    The conversions in @quickstart explain all three readings.
  ],
  guide: [
    #show ref: it => if it.element == none {it} else {
      link(it.target, destination(it.element))
    }
    #v(6mm)
    #text(size: 15pt, fill: navy)[How far can the two edges take us?]
    #v(2mm)
    Start with the measurement in @method-selection. The integrable steps
    in @models-integrable determine the mean and envelope throughout a fan.
    Follow its edges in @el-fitting to see why the harmonic edge of a
    water bore reverses its trend in @prop-serre-turn. For a travelling
    front in @nonconvex-dsw, @thm-tdsw-flux relates the speed to the
    variance of a periodic tail. For a carrier in @averaged-lagrangian,
    @thm-gravity-root locates the unique gravity threshold.
    Surface tension adds a second nonlinear boundary whose deep limit
    is given in @prop-curve-five. The example in @prop-harmonics shows
    how two harmonics can coincide even when the fundamental is isolated.
    For a pulse crossing a bore in @phenomena-bridges,
    @prop-sgn-difference finds where two transmission laws first disagree. Use the table in @sec-literature-corrections
    to compare source formulas, then try the five experiments in @tutorials.
    The catalogue in @models links the equations to the Julia reference
    in @julia-reference.
  ],
)

#set text(hyphenate: auto)
#show heading: set text(hyphenate: false)
= What governs a dispersive shock wave? <overview>

A high part of a long wave can overtake a low part. The corresponding
dispersionless equation then steepens the profile until its slope becomes
infinite. Dispersion gives waves of different lengths different speeds.
A rapidly oscillating region can open between the two states. We call
this region a dispersive shock wave (DSW). The central observation of
@Gurevich1974 is that the wavelength and amplitude can vary slowly even
when the surface itself oscillates rapidly.

== Reading the first three answers <quickstart>

*Check the scales.* In the moving coordinates of the first example the
Korteweg–de Vries (KdV) equation is $u_t+6u u_x+u_(x x x)=0$. The unit
step falls from one to zero. Linearizing about the left state gives
$omega=6k-k^3$. At the predicted wavenumber #number("kdvUnitWavenumber")
the group velocity $6-3k^2$ is $-6$. A solitary crest of height
#number("kdvUnitAmplitude") on the right has speed twice its height.
Thus the two rays $x=-6t$ and $x=4t$ enclose an interval of length $10t$.
The derivation in @sec-kdv-gp explains how the step selects both waves.

*Check the initial velocity.* For the Serre–Green–Naghdi (SGN) bore,
take the right depth and its shallow-water speed as units. The right
state is at rest. A right-going simple wave with left depth $1.2$
requires left velocity $2(sqrt(1.2)-1)$. The predicted left and right
speeds are #number("sgnDelta12SMinus") and #number("sgnDelta12SPlus").
The leading crest rises #number("sgnDelta12Amp") above the right level.
Starting both sides at rest would also send a wave to the left.
The two states adjacent to the bore would then have to be found first.

*Check the wavelength.* A periodic gravity wave in depth $h$ has
wavelength $2 pi/k$. The critical product $k h$ is
#number("bfGravityThreshold"), so the depth is about $0.217$ wavelengths.
Keeping the wavelength fixed and increasing the depth through this value
destabilizes small longitudinal sidebands at leading order. The wave
induces a current and a change in mean level. Omitting either response
changes the test in @sec-gravity-threshold.

== Choosing a method <method-selection>

First decide whether the observation concerns an entire oscillation,
its edges or the fate of a disturbance. Then use the simplest row that
retains the physical effect of interest.

#block(breakable: false)[
  #set text(size: 10pt)
  #set par(justify: false, leading: 0.43em)
  #table(
    columns: (28%, 32%, 40%), inset: (x: 4pt, y: 5pt),
    table.header([*Physical information*], [*Calculation*], [*What to check*]),
    [A step in an integrable equation],
    [Whitham modulation in @models-integrable],
    [Match both limiting states. The envelope leaves a phase constant free.],
    [A smooth flux branch and a known frequency],
    [El's edge fitting in @sec-el-odes],
    [Check the ordering, curvature and sensitivity of both speeds.],
    [A flux with an inflection],
    [Gardner sectors in @sec-gardner-bo],
    [Retain the side of the inflection when inverting the characteristic speed.],
    [Radiation or a reversal of group dispersion],
    [Kawahara fronts in @sec-kawahara-tdsw],
    [Test the direction of energy transport and the flux of the periodic tail.],
    [An interface under a lid],
    [Two-layer bores in @sec-mcc-bores],
    [Specify shear, layer order and tension. Track the physical branch.],
    [A periodic carrier with slow sidebands],
    [Averaged action in @sec-whitham-pencil],
    [Retain the mean modes and exclude resonances before testing stability.],
    [A pulse or a slowly varying bed],
    [Transmission and shoaling in @phenomena-bridges],
    [Check that the pulse meets the wave and that the bed varies slowly.],
  )
]

An exact modulation solution describes a leading approximation on scales
long compared with a period. An edge fit adds a simple-wave assumption.
A measurement at finite time includes the formation of the wave train
and the convention used to locate its ends. These distinctions matter
when comparing numbers in @sec-shoaling-pde.

== Symbols and units

The signs on $s^-$ and $s^+$ give spatial order. The subscripts H and S
identify the harmonic and solitary limits. They exchange sides under
reflection. We use the phase $theta=k x-omega t$ for a uniform wave and
$xi=x/t$ for a ray. The units below refer to dimensional water waves.
The optical density, conduit area and fields in normalized scalar
equations use their own reference scales.

#notation(key: "dh")

The parameter of an elliptic integral is the squared modulus. A wave
height in the examples is a displacement from the adjacent state unless
a crest-to-trough range is specified. A dark soliton has a positive depth
below its background. The letter $Delta$ denotes a difference in scalar
steps and a ratio of depths in water bores.

#include "models_integrable.typ"
#include "el_fitting.typ"
#include "nonconvex.typ"
#include "averaged_lagrangian.typ"
#include "phenomena_bridges.typ"
#include "tutorials.typ"

#pagebreak(weak: true)
= Equations and methods <models>

The thirteen concrete model types cover fourteen physical models.
The type `SerreGreenNaghdiModel` describes both classical SGN and
modified M3β. Check each normalization before comparing speeds or
heights. A change of frame shifts both edge speeds equally.

#models()
#model("dh-scalar-dispersion")
#model("dh-kdv-riemann")
#model("dh-nls-riemann")
#model("dh-edge-fitting")
#model("dh-bidirectional-fitting")
#model("dh-radiating-fronts")
#model("dh-nonconvex-kinks")
#model("dh-averaged-action")
#model("dh-gravity-capillary-stability")
#model("dh-modulation-breakdown")
#model("dh-soliton-transmission")

#pagebreak(weak: true)
= Julia names and sources <julia-reference>
#reference()
#pagebreak(weak: true)
#heading(level: 2, numbering: none, outlined: false)[Sources]
#show bibliography: set text(size: 10.7pt)
#show bibliography: set par(leading: 0.53em, spacing: 0.8em)
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
