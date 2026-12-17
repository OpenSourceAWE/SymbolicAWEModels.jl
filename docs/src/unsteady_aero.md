# Unsteady aerodynamics

The VSM solve is steady: it answers what the loading would be if the wing held its
current shape and inflow forever. Four corrections restore what a wing actually feels
while that state is changing. All are off by default and live on the wing's
`UnsteadyAero`, held by the `VSMEngine` of its aero mode; give one to the mode a model
flies the wing with:

```julia
unsteady = UnsteadyAero(; apparent_mass=1.0,     # thin-plate value
                        wagner=WING_LAG,         # circulation lag, one for the wing
                        separation=SECTION_LAG,  # stall lag, one per section
                        stall_delay=true)        # stall and reattachment come later
sam = SymbolicAWEModel(set, sys; transforms,
                        aero=Dict(:main_wing => ContinuousAero(; unsteady)))
```

They are independent — any of them can be used alone, except that `stall_delay` refines
the separation lag and needs it, and that the fourth, `noncirculatory=true`
([Non-circulatory loads](@ref)), replaces `apparent_mass`. For flutter, use
`UnsteadyAero(; wagner=SECTION_LAG, noncirculatory=true)` and see
[Predicting flutter](@ref). The two lags carry states and
take a `LagScope`: `NO_LAG`, `WING_LAG` or `SECTION_LAG` (see
[Lag scopes](@ref)). They need a `PARTICLE_DYNAMICS` wing flown with `ContinuousAero`
or `AeroPressure`, the modes that read their polars per panel.

## Apparent mass

### What it models

A plate cannot accelerate normal to itself without accelerating the air around it.
That entrained air resists the motion exactly as extra inertia would. For a 2D flat
plate of chord `c` the added mass per unit span is the mass of a cylinder of air of
diameter `c`:

```
m_a' = ρ·π·(c/2)² = ρ·π·c²/4
```

Over a panel of width `w` that is `m_a = ρ·π·c²·w/4`, which is
`panel_apparent_mass`. The chord and width are the build-time twins of the `chord`
and `width` equations in `panel_force_eqs`, read off the same frozen VSM mesh, so a
panel's added mass and its lift describe the same panel.

This matters more for kites than the term's obscurity suggests. A ram-air canopy is
light and broad, so the air it drags along is a large fraction of — often a multiple
of — its own mass, and leaving it out overstates every acceleration the aerodynamic
loads produce.

### How it is implemented

`apply_apparent_mass!` spreads each panel's `m_a` over the wing's structural nodes
using `aero_scatter_entries` — the *same* weights that already carry that panel's
force. The air therefore arrives exactly where the lift does, and no second
distribution scheme has to be kept in step with the first. The weights sum to one
per panel, so the wing's nodes receive the full panel mass and nothing more.

It lands in a field of its own, `apparent_mass`, rather than in `extra_mass`. This is
the whole point of the term and the reason it could not be bolted onto the existing
mass: **entrained air resists acceleration but has no weight**. Gravity is built from
`mass`, so inflating `extra_mass` would have hung a canopy's worth of nonexistent
weight off the wing. Instead the acceleration divides by the sum and gravity is left
alone:

```julia
accel = net_force ./ (mass .+ apparent_mass) .- world_damping .* vel
```

### Where the air actually goes

The air has to slow down whatever *integrates* the node's translation, and that is
often not the node. `apparent_mass_carriers` picks it, and there are three cases:

- a free `DYNAMIC` node carries its own air, through `point_acceleration`;
- a node anchored to a rigid body is *placed* by that body and integrates nothing of
  its own, so its air goes to the body, through `rigid_body_pose_expressions`;
- a node riding a Timoshenko tube's deformed centerline is placed by the two bodies
  the tube spans, which split its air by `beam_frac`, where along the element it
  sits.

The last two are not edge cases. **No node of a beam wing integrates itself**: a beam
wing keeps its mass and its motion in its beam bodies, its leading- and trailing-edge
stations are anchored to those bodies, and the great majority of its nodes ride the
strut tubes between them. Mass left on such a node would be silently inert — it
would look applied and change nothing.

Both backends reach every path through shared kernels: points via `point_eqs.jl`
(monolith) and `dynamic_point_dynamics`/`WingNodePoint` (kernel), bodies via
`rigid_body_pose_expressions` in either. All of them divide the net force while
gravity keeps reading `mass`.

Only the *translational* added mass is modelled. A plate also has an added moment of
inertia about its pitch axis (`ρπb⁴/8` per unit span) and a lift `ρπb²·V·α̇` while it
pitches; neither is applied here. [Non-circulatory loads](@ref) have both.

`apply_apparent_mass!` runs from `refresh_aero!`, next to `sync_aero_density!` and
at the density that call just read, so the entrained air tracks altitude. It clears
every node before it distributes, so switching the correction off and rebuilding
cannot leave stale inertia behind. It is a parameter, not structure, and so does
not enter the model hash.

### Approximation

The added mass is applied **isotropically**. A flat plate's true added-mass tensor
is `ρπb²` normal to the plate and near zero in the chordwise and spanwise
directions; the nodes here get the normal-direction value on all three axes. The
normal direction is the one that carries the lift and the one the correction exists
for, so the term is right where it matters and too stiff in-plane.

The alternative — an acceleration-dependent force with the correct anisotropy —
makes `D(vel)` appear on both sides of its own equation. That is a linearly implicit
DAE, and rather than a mass-matrix change it becomes an algebraic loop the solver
must iterate at every RHS evaluation, over every node of the wing. The isotropic
lumped form is unconditionally stable, costs one extra scalar per point, and keeps
the RHS explicit. If the in-plane over-stiffness ever matters, the honest fix is a
per-node anisotropic mass matrix in the wing frame, not a scale factor.

The `apparent_mass` field is a *scale*, not a switch: `1.0` is the thin-plate value,
`0.0` disables the term, and values in between trade physical fidelity for a weaker
correction. It errors on a `RIGID_DYNAMICS` wing, where the whole wing is one body
already carrying the load and the per-node scatter has no meaning.

## Non-circulatory loads

Thin-airfoil theory splits the unsteady load of a section into a circulatory part, which the Wagner lag delays, and a part that follows the motion at once, because the plate pushes the air out of its way (Theodorsen 1935). Per unit span of a plate of semi-chord `b`, pitching at `α̇` and moving normal to itself at mid-chord with normal apparent wind `w`,

```
F = ρπb²·ẇ                            at mid-chord, along the normal
M = -ρπb³·V·α̇/2 - ρπb⁴·α̈/8            about mid-chord
```

With `w = V·α + …` the first holds both the plate's inertia in heave and the lift `ρπb²·V·α̇` of a pitching section. The first term of `M` is the VSM solver's `flow_curvature`; `UnsteadyAero(; noncirculatory=true)` adds the other two, per panel (`plate_load_eqs`). It therefore needs `flow_curvature: true` in the VSM solver settings, and it replaces `apparent_mass`: `init!` refuses the two together, since both hold the entrained air.

`ẇ` and `α̈` are accelerations, which an ODE right-hand side does not have. Each panel carries two states that follow `w` and `α̇` over `noncirculatory_chords` chords of travel, `T = 0.05` by default, and the rate is read off how far they trail:

```
D(w_d) = V/(T·c)·(w - w_d),      ẇ ≈ D(w_d)
```

The load vanishes in steady flow. Smaller `T` follows the theory to higher frequencies and makes the model stiffer; it is a parameter, so changing it needs no rebuild. At the default the load trails by `0.1·k` radians at reduced frequency `k = ωb/V`.

Unlike `apparent_mass`, the loads act along each panel's normal only, carry the pitch terms, and are forces, so they need no mass on a node. They cost two states per panel; a kicked Goland wing of six tubes took about 1.16 times as long to simulate as with `apparent_mass`.

## Wagner lag

### What it models

Circulation does not appear the instant the angle of attack does. The vorticity a
change in incidence sheds has to convect downstream before the bound circulation
reaches its new steady value. Wagner's indicial function (Wagner 1925) gives the
fraction of the final circulatory lift reached after `s` semi-chords of travel:

```
φ(s) = 1 - A₁·exp(-b₁·s) - A₂·exp(-b₂·s)
```

with R. T. Jones' fit `A₁ = 0.165`, `A₂ = 0.335`, `b₁ = 0.0455`, `b₂ = 0.3` as the
defaults (Jones 1940). Jones prints `b₁ = 0.045` (his Eq. 30); `0.0455` is the value in
Table 1 of Hansen, Gaunaa & Madsen (2004). Note `φ(0) = 1 - A₁ - A₂ = 0.5`: a step in incidence produces
**half** its steady lift immediately; 90 % is reached after about 6.5 chords of travel,
and the slow term decays over about 11.

### How it is implemented

The obvious realisation of the Duhamel integral needs `dα/dt` on the right-hand
side, which is exactly the kind of state derivative that should not appear in an
ODE right-hand side. A change of variable removes it. Drive two states with

```
dxᵢ/ds = α - bᵢ·xᵢ
```

and read the deficiency off them as

```
d = Σ Aᵢ·(α - bᵢ·xᵢ),      α_E = α - d
```

After a step in `α` this reproduces `α_E = α·φ(s)`, and in steady flow every
`xᵢ → α/bᵢ`, so `d → 0` and the lag disappears — a trimmed wing is untouched. In
time, with `s = ∫2·v/c·dt`:

```
D(xᵢ) = (2·v/c)·(α - bᵢ·xᵢ)
```

which is what `wagner_lag_eqs` emits. It is the state form of Eqs. 11–12 of
Hansen, Gaunaa & Madsen (2004) without their term in the rate of change of speed, `c·U̇/(2U²)`, which they
neglect only where the reduced frequency is well below `b₁`.

The `xᵢ` are unknowns of the ODE, not columns of `SysState`, so a log does not carry
them: a run resumed from a logged `SysState` starts its lag states from steady flow,
`xᵢ = α/bᵢ`, and the deficiency it had at that moment is lost. Everything else a VSM
wing needs is in the log, its circulation in `gamma_distribution` among it.

### One deficiency per lag unit

There are **two states per lag unit**, not two per panel (see [Lag scopes](@ref)). The
lagged `α` is the mean angle of the unit's panels: each panel's apparent wind at
three-quarter chord against the airfoil axes it has *at that moment*. A section that twists
or bends with the structure therefore lags like one that pitches with the whole wing. The
angle carries no induced velocity, so it sits a downwash off the panels' own; only changes
in it drive the lag.

The unit's `deficiency` is then subtracted from the angle of attack of *every* panel
in it before the polars are read:

```
alpha_eff[i] = alpha[i] - deficiency[unit(i)]
```

Within a unit the shift is common, so the spanwise shape of its loading is untouched —
only its unsteady overall response lags.

The lag is applied to the **polar lookup** — `cl`, `cd` and `cm` all read
`alpha_eff` — while the geometric `alpha` still sets the lift and drag *directions*.
This is a modelling choice. Hansen, Gaunaa & Madsen (2004) turn the lift perpendicular to the lagged angle
instead, which adds an induced drag `(α - α_E)·C_L` (their Sec. 2.2, Eq. 24); here the
directions come from the geometry, so that term is absent.

The four lag constants are **registered parameters**, read from the wing's aero mode,
`unsteady_aero(sam.aero[wing_idx])`, like any other tunable scalar in the model. Only the
`wagner` scope itself is structure — it is what adds or removes the states — so it
alone counts by value in the model's key. A retuned lag is synced into the integrator at
the next `init!` or aerodynamic refresh, not rebuilt, which is what makes sweeping the
constants cheap. Every `init!` starts the states from steady flow, `xᵢ = α/bᵢ` at the
run's initial state (`seed_lag_states!`).

## Tuning the Wagner lag

The rates are per semi-chord travelled, so the physical time constants scale with
`c/(2·v)`. Slower rates mean a longer-lived lag. None of these force a rebuild, so a
sweep can set them between runs on one compiled model:

```julia
unsteady = unsteady_aero(sam.aero[1])
unsteady.wagner_rates = [0.0455, 0.3] .* 0.5   # twice as slow
unsteady.wagner_gains = [0.165, 0.335]         # φ(0) = 0.5
```

The gains set how much lift is withheld initially: `φ(0) = 1 - A₁ - A₂`. Raising
their sum toward 1 makes the wing start from nothing after a step; lowering it
toward 0 removes the lag's initial bite while keeping its tail.


## Separation lag

### What it models

Flow does not stall or reattach the instant the angle of attack crosses the stall
angle. The separation point moves along the chord over a few chord lengths of travel,
so a wing pitched quickly through stall keeps more lift than its static polar gives,
and one pitched back keeps less. Øye's model (Øye 1991) writes this as one state per
lagging unit, the *separation* `f` — 1 for attached flow, 0 for fully separated flow — that
relaxes toward its static value:

```
df/dt = (f_st(α) - f) / τ,      τ = T·c/V
cl    = f·cl_att(α) + (1 - f)·cl_sep(α)
```

`T` is `separation_chords`, `c` the chord and `V` the speed. `T` counts **chords**;
the sources state the constant in semichords, `c/(2V)`, so their values are twice this
`T`. The default 4 is the central value of open wind-turbine codes: QBlade's Øye model
uses about 8 semichords (QBlade), as does Faber (2018), citing Hansen et al. (2006);
OpenFAST's Øye option puts it "usually around 6" semichords (OpenFAST), and Faber
(2018) gives 6 semichords for the boundary-layer lag of Hansen, Gaunaa & Madsen (2004) in HAWC2. That is
`T` from 3 to 5. Larsen (2005, p. 70) reports that Øye himself proposed the rate `V/(4c)`,
which is `T = 4`; Øye's own paper was not available to check it.

This is a hybrid, as in OpenFAST and QBlade: Øye's single separation state with the
polar split of Hansen, Gaunaa & Madsen (2004). Øye's own model read the separated lift from an empirical
parabola rather than Kirchhoff's relation (Faber 2018, p. 7), and Hansen, Gaunaa & Madsen (2004) chain two
lags (pressure, then boundary layer) where this has one.

### The split of a polar

VortexStepMethod splits each panel's lift polar when it builds or rewrites it, after
Hansen, Gaunaa & Madsen (2004), Eqs. 14–19:

- `attached_cl` is linear through the zero-lift angle, at the steepest slope
  `max cl/(α - α0)` of the polar (their Eq. 16), so it is never below it. They take the
  maximum over the attached-flow range only; VortexStepMethod takes it over every angle
  the polar is sampled at, so a sample close to zero lift can set it. Piziali's polar, read
  off a plot, gets 8.9 per radian from its sample at -0.5°, and its attached flow then reads
  `f` near 0.35 rather than 1;
- `separated_cl` follows from Kirchhoff's flat-plate relation
  `cl = cl_att·((1 + √f)/2)²` (their Eq. 14, citing Thwaites 1960) as
  `cl_att·(1 + 3√f)/(4(1 + √f))` (their Eq. 18 with Eq. 15). VortexStepMethod then
  lowers it where needed so it never falls as the angle moves away from zero lift; that
  step is its own, not theirs;
- `static_separation` is the `f` at which `separation_lift` gives the polar back,
  `(cl - cl_sep)/(cl_att - cl_sep)` clamped to `[0, 1]` (their Eq. 17).

`separation_lift(static_separation(α), attached_cl(α), separated_cl(α))` is the
static polar to rounding, so a wing whose separation is everywhere at its static value
flies its static polars. At any *held* `f` the lift never falls as `α` grows, which is
what makes the circulation solve unique once `f` is held — see
[Stall branches](@ref). Drag and moment keep their static polars.

A VSM solve handed a separation per panel reads each panel's lift from the split at
that `f`, for that solve only; one handed none reads the static polars, so nothing
changes for a wing without the lag.

### How it is implemented

`separation_lag_eqs` emits one state per lag unit. Each panel writes its static
separation at its effective angle of attack, its effective speed and its chord
(`separation_panel_eqs`), and the unit relaxes toward the mean of its panels'
static separation at their mean speed and chord. The panels of the unit read their
lift at the unit's `f` through `panel_lift`. With the Wagner lag on too, `α` is
the lagged `alpha_eff`, so the separation follows the circulation's lag rather than
the geometry.

The VSM refresh hands every panel's unit `f` to the solve, which holds the panel's lift
there for that solve only, so the frozen induced velocity is the one of the wing the ODE
flies. `panel_separation(sam, wing_idx)` returns each refined panel's separation, 1
attached and 0 separated: that is how a run reports which panels are stalled.

`separation_chords`, `separation_start` and `stall_delay_chords` are registered
parameters, retuned without a rebuild; only the `separation` scope and `stall_delay` are
structure. A panel with flap polars
(`POLAR_MATRICES`) or a lift polar that never rises through zero lift is refused at
build, since it has no attached lift by angle alone.

### The stall delay

With the lag alone, `f` heads for its static value at the angle of this instant, so a
section pitching up starts to separate as soon as it passes its static stall angle. A
measured section does not: its flow holds on for several chords more, then a vortex
forms at the leading edge, and on the way down it reattaches later than its static polar.
`stall_delay = true` adds that delay after Goman and Khrabrov, who read the static
separation at an earlier angle (Ayancik & Mulleners 2022, Eq. 2.1):

```
df/dt = (f_st(α - Δ) - f) / τ,      Δ = T_d·(c/V)·dα/dt
```

`T_d` is `stall_delay_chords`. The rate `dα/dt` would be a state derivative on the
right-hand side, so one more state per lag unit follows the angle one chord behind and the
difference stands for the rate:

```
dα_l/dt = (α - α_l)·V/c,      Δ = L·tanh(T_d·(α - α_l)/L),      L = 10°
```

The filter and the limit `L` are this package's own. A sudden gust moves `α - α_l` by its
whole step, and without the limit `Δ` would be seven times that step; `L` is fixed, and
all results below include it. In steady flow `α_l = α`, so `Δ = 0` and the static polar is
unchanged; `init!` starts `α_l` there.

An earlier angle is not always a more attached one. The lift curve of the 2plate kite's section is flat below zero lift and steepest near 1.5°, so its `f_st` is 0.55 at zero lift (-1.7°), 1 at 1.5° and 0.84 at 5°. Pitched up quickly from near zero lift it reads the low value of the angle it came from, which holds `f` and the lift down. In the section model on that polar, with both lags on, the delay moves the lift by at most 0.09 in `cl` while the section pitches 4° ± 3° or 5° ± 3° at `k ≤ 0.1`. Pitching 4° ± 6°, which passes through zero lift, it moves it by at most 0.05 at `k = 0.02` and 0.28 at `k = 0.1`. No measurement used here tests that: at the lowest angle the measured loops below reach, `f_st` is within about 0.2 of its highest value below stall.

The lift itself gains no extra term. While `f` is still high past the static stall angle,
the section reads its lift close to the attached line, which is where the lift of the
leading-edge vortex shows up in this model. It has no vortex that travels, so it says
nothing about the pitching-moment break the vortex causes: drag and moment keep their static
polars, with and without the delay.

With the delay the two constants are fitted together and default to
`separation_chords = 2.5` and `stall_delay_chords = 7`. A `separation_chords` fitted without
the delay (4, or the 8 found below) does not carry over: it was standing in for the delay.

### Stall branches

A wing past its stall angle has more than one steady solution: the attached one it
reaches climbing through stall and the separated one it reaches coming down. The
static VSM solve picks between them by whatever circulation it starts from, which is
how a refresh can land on either. With `f` held the solve is unique — the spread of
`CL` over three circulation seeds on the 2plate wing is at most `2e-7` — and the
branch is chosen by `f`.

`init!` makes this explicit: after its first VSM solve it settles each unit from
`separation_start` to the `f` at which it is steady (`settle_lags!`, through
`VortexStepMethod.settle_separation!`), so `separation_start = 1` starts the wing on
the branch reached from attached flow and `separation_start = 0` on the one reached from
separated flow.

A wing without the separation lag reads its static polars at every refresh and keeps the
branch its last circulation is on. A plain VortexStepMethod solve picks a branch with
`solve!(solver, body_aero; separation_start)`, which settles the same way.

![Static hysteresis and settled branches; lagged sweeps](assets/separation_hysteresis.png)

The left panel is the 2plate wing (10 panels) swept up and down in inflow angle,
warm-started from the last circulation. The band where the two sweeps differ spans
36.5° to 54.75° of inflow, 18.5° wide, with up to 0.275 of `CL` between them. The lift
falls in steps rather than at once, so the band holds more than two steady solutions, and
a settled solve need not land on the one a sweep is on:

- settling from `f = 1` is the upward sweep up to its first stall at 41.5°. Past that it
  lies on the upward sweep or up to 0.14 of `CL` below it, never below the downward one;
- settling from `f = 0` is the downward sweep down to 38° (within 0.007 of `CL`). At
  36.5° to 37.5° it is already back on the attached branch, 0.12 to 0.15 above it.

The band is mostly physical, not numerical:

| panels | artificial viscosity `k` | band width |
|---|---|---|
| 10 | off | 18.5° |
| 10 | 0.035 / 0.1 / 0.3 | 17.5° / 17.25° / 18.25° |
| 20 | off | 20.5° |
| 20 | 0.035 – 0.3 | 17° – 19.5° |
| 40 | off | 21.25° |

Numerics move it by at most 2° – 3°. At 40 panels with artificial viscosity on, most
solves in the band fail (84 to 186 of 209), so the viscosity is no way through it.

The right panel is the same wing swept with the lag (`T = 4`, per panel) at three
rates in degrees per chord travelled; dashed is the way down. At 0.05°/chord it is
the static loop again (`CLmax` 1.345 against 1.327). At 1°/chord stall is delayed by
4.5° and `CLmax` rises to 1.555, and reattachment is delayed in the same way.

### Lag scopes

A `LagScope` says which panels share a lag's states:

- `NO_LAG` adds none and leaves the wing steady;
- `WING_LAG` gives the whole wing one set: two Wagner states, one separation;
- `SECTION_LAG` gives each unrefined section one set, read by the refined panels
  inside it.

One set for the wing represents the wing's *overall* unsteady response: a pitch or
heave the whole span sees, a gust that hits it evenly. It cannot represent a lag that
differs along the span. In a turn, or when steering twists one tip into stall, the
inner and outer wing stall and recover at different times; a wing-wide separation
spreads one value over both. Even in steady flight it holds the span at the *mean*
static separation, so a panel whose own static value differs from the mean reads a
little more or less lift than its static polar. Per section, each section stalls on
its own, at the cost of one set of states per section. Within a section the panels
still share one value.

Neighbouring sections couple through the induced velocity, so lags per section could in
principle grow a pattern that alternates along the span. They did not on the 2plate wing: with
one lag per panel, at 10, 20 and 40 panels, 30° to 54° of inflow, started attached or
stalled and kicked by an alternating 10⁻³ in `f`, all 36 runs settled within 200 chords to
a loading that no longer changes, with the stalled panels together in one patch or one per
half. The two halves ended alike except at 40 panels and 38° from stalled flow, where three
panels stayed stalled on one side and two on the other. Three runs kept a single stalled
panel between attached neighbours on each half (20 panels at 38° from stalled flow, 20 and
40 panels at 42° from attached flow). That patch is one panel wide at both resolutions, so
the mesh sets its width and it is not a stall cell. How many panels stall depends on where the run started.

The kernel backend builds a wing with any lag as one whole-wing component
(`ParticleWingAero`), which runs the same equations as the monolith. The scalable
one-component-per-panel form (`add_panel_wing_aero!`) is kept for wings without a
lag, because a lag unit couples the panels it spans.

### How sensitive the loads are to τ

![τ sensitivity: gust and steering near stall](assets/separation_tau.png)

Prescribed kinematics on the 2plate wing at 38° inflow, just below its static stall
at 41.5°, with a lag per panel, for `T` from 1 to 8 chords against the static wing
(settled every step, so it stays on its branch):

- **Gust**: inflow angle +6° and speed +2 m/s rising and falling over 0.3 s. The
  static wing stalls in the gust and stays on the separated branch after it (`CL`
  1.20 → 1.05). With `T = 1` or `2` the peak `CL` rises to 1.46 – 1.49 but the wing
  still ends stalled. With `T = 4` or `8` the lag carries it through: the peak is
  1.51 – 1.53 and it returns to the attached branch. **Whether a kite stays stalled
  after a gust depends on τ**, around the default.
- **Steering**: a roll rate ramped to 1.5 rad/s and back, which tilts the angle of
  attack across the span. The peak roll moment coefficient grows from 0.117 (static)
  to 0.126 (`T = 8`), 8 %, with a small overshoot when the rate returns to zero. The
  steering response depends weakly on τ.

Each step solves the VSM with every panel held at its lag state and then advances the
lag, which is what a `SECTION_LAG` unit of one panel does in a model.

### Validation against pitch-oscillation experiments

[`section_lag_model`](@ref) builds one two-dimensional section with a panel's polars and the lag equations of one lag unit, and [`section_lift_loop`](@ref) pitches it as `α = α₀ + α₁·sin(ωt)` and returns the lift loop of the last period. `test/test_section_loops.jl` runs it against the references below and fails if an error in the section tables moves, or one of the finite wing's on its deepest run; `scripts/section_loop_figures.jl` draws the figures. Reduced frequencies are `k = ωc/(2V)`. Only lift is compared, because drag and moment keep their static polars.

**Wagner lag against Jones and Theodorsen.** Pitching a section with a linear polar by 1° and dividing the lift's first harmonic by `2π·α₁` gives the lag's frequency response. It equals Jones's two-term approximation `C(k) = 1 − Σ Aᵢ·ik/(ik + bᵢ)` to 10⁻⁴ at every `k` tested, so the states integrate the indicial function they are meant to. Jones's approximation itself lies within 0.015 of Theodorsen's `C(k)` at `k` = 0.05, 0.1, 0.2 and 0.5 (Theodorsen evaluated from his Bessel-function form). The lag models the circulatory lift only: the apparent-mass lift of Theodorsen's full solution is the [apparent mass](#Apparent-mass) section's, on the nodes.

![Frequency response of the Wagner lag against Jones and Theodorsen](assets/section_loops_wagner.png)

**The measured loops.** Seven sets, all of plain airfoils; no pitch-oscillation data of a kite section was found. Each model reads the set's own static polar on its upstroke.

| set | source | Reynolds | Mach | runs | static stall: lift lost 2° past its peak |
|:--|:--|:--|:--|:--|:--|
| NACA 0012, Glasgow | Green & Giuni (2017) | 1.5·10⁶ | 0.12 | 8 | 1.39 → 0.75 |
| NACA 0015, Glasgow | same | 1.5·10⁶ | 0.12 | 8 | 1.27 → 0.96 |
| NACA 0021, Glasgow | same | 1.5·10⁶ | 0.12 | 8 | 1.15 → 1.03 |
| S809, 21 % thick, Ohio State | Ramsay et al. (1995), from IRPWIND (2017) | 1·10⁶ | – | 18 | 1.03 → 0.95 |
| NACA 0012, Ames, slow | McAlister et al. (1982) | 1–2.5·10⁶ | ≤ 0.18 | 6 | 1.37 → 0.95 |
| NACA 0012, Ames, fast | same | 3–3.9·10⁶ | 0.22–0.30 | 11 | 1.37 → 0.95 |
| NACA 0015, Piziali | Piziali (1994) | 2·10⁶ | 0.29 | 4 | 1.17 → 0.89 |

The thin NACA 0012 stalls at once; the 21 % thick NACA 0021 and S809 lose their lift over several degrees, as a section separating from its trailing edge does. The Glasgow lift is integrated from the pressures. The two NASA reports print their loops as plots only, so they were digitised from the scans, the Ames ones to about 0.01 in `cl`. The slow Ames runs use the static polar of the fast ones, the only one the report plots, and the S809 loops are not corrected for the tunnel's walls while its static polar is (Ramsay et al. 1995, pp. 7–8), so part of those errors is the data's.

**The separation lag alone, on the NACA 0012.** Eight Glasgow runs pitch by 8° about 10° (just through stall) and about 15° (deep stall).

![Lift loops of the NACA 0012 against the Glasgow measurements](assets/section_loops_glasgow.png)

Root mean square lift error over a cycle, for the static polar, both lags at `T = 4`, both lags at the best `T` for all eight runs, both lags with the stall delay, and a separation free to take the best value in `[0, 1]` at every instant:

| run | static | lags, `T = 4` | lags, `T = 8` | with stall delay | `f` free |
|:--|:--|:--|:--|:--|:--|
| 10° ± 8°, `k ≈ 0.01` | 0.20 | 0.16 | 0.14 | 0.13 | 0.01 |
| 10° ± 8°, `k ≈ 0.05` | 0.40 | 0.22 | 0.19 | 0.07 | 0.03 |
| 10° ± 8°, `k ≈ 0.10` | 0.46 | 0.27 | 0.24 | 0.14 | 0.05 |
| 10° ± 8°, `k ≈ 0.15` | 0.40 | 0.14 | 0.14 | 0.10 | 0.05 |
| 15° ± 8°, `k ≈ 0.01` | 0.21 | 0.15 | 0.12 | 0.11 | 0.02 |
| 15° ± 8°, `k ≈ 0.05` | 0.48 | 0.26 | 0.19 | 0.09 | 0.06 |
| 15° ± 8°, `k ≈ 0.10` | 0.70 | 0.41 | 0.35 | 0.15 | 0.10 |
| 15° ± 8°, `k ≈ 0.15` | 0.85 | 0.54 | 0.47 | 0.22 | 0.10 |
| all | 0.51 | 0.30 | 0.26 | 0.14 | 0.06 |

The measured lift keeps rising past the static stall to 1.9–2.4 at 15° ± 8° and `k ≥ 0.05`, then collapses and stays low until well into the downstroke. That is the leading-edge vortex. With the lags alone the model's lift peaks at 1.5, collapses less and reattaches too early.

- **Tuning `T` does not close the gap.** `T` was swept from 1 to 60 chords with everything else fixed. One `T` for all runs is best at 8 and takes the error from 0.30 to 0.26; a `T` of its own for each run, between 6 and 12, gives 0.25. With the separation lag and no Wagner lag the best `T` is 10 and the error falls from 0.31 to 0.23.
- **The polar split is not the limit.** A free `f` leaves 0.06, so lift between `cl_sep` and `cl_att` covers nearly the whole loop. What fails is the rule that `f` heads for `f_st` at the angle of this instant.
- **At `T = 8` the vortex lift**, where the measured lift is above the model's, holds 43 %, 57 % and 73 % of the remaining squared error at 15° ± 8° for `k ≈ 0.05, 0.10, 0.15`. Late reattachment is most of the rest.

![Lift error against the separation time constant](assets/section_loops_fit.png)

**The stall delay.** Its two constants were fitted on these eight runs alone: `T = 2.5` and `T_d = 7`, on a grid of 0.5 and 1 chord. The error over all eight falls to 0.14, about half of what the best `T` leaves, and at 15° ± 8° the model's lift now peaks at 1.86, 2.07 and 2.13 for `k ≈ 0.05, 0.10, 0.15`, against 1.95, 2.32 and 2.43 measured and 1.50 to 1.53 with the lags alone. Most of what is left at `k ≈ 0.05` and `0.10` is on the downstroke: the measured lift falls to 0.2–0.5, below the static stalled polar, while the model's stays near 0.6. At `k ≈ 0.15` the vortex lift still missing holds 57 % of the remaining squared error.

**On sections it was not fitted on.** Error over all runs of a set, with the constants from the Glasgow NACA 0012 everywhere:

| set | static | lags, `T = 4` | lags, `T = 8` | with stall delay | `f` free |
|:--|:--|:--|:--|:--|:--|
| NACA 0012, Glasgow (fitted) | 0.51 | 0.30 | 0.26 | **0.14** | 0.06 |
| NACA 0015, Glasgow | 0.38 | 0.22 | 0.21 | **0.11** | 0.05 |
| NACA 0021, Glasgow | 0.28 | 0.18 | 0.18 | **0.11** | 0.02 |
| S809, Ohio State | 0.24 | 0.16 | 0.16 | **0.14** | 0.03 |
| NACA 0015, Piziali | 0.37 | 0.25 | 0.21 | **0.13** | 0.04 |
| NACA 0012, Ames, Mach ≤ 0.18 | 0.58 | 0.36 | 0.35 | **0.26** | 0.12 |
| NACA 0012, Ames, Mach ≥ 0.22 | 0.41 | **0.25** | 0.30 | 0.31 | 0.09 |

![One loop of every other set](assets/section_loops_others.png)

The errors under each title are in the order of the legend. The S809 is drawn as measured points.

It is the best of the three on six sets, the thick sections included, and cuts the error of the lags at `T = 4` by 15 % (S809) to 55 % (NACA 0012, Glasgow). It is **worse than the plain lag on the fast Ames runs**, 0.31 against 0.25. There compressibility brings the stall forward: in Carr et al. (1982, table 2), the third volume on those tests, the flow at 2.5 % chord of the NACA 0012 pitching 15° ± 10° at `k = 0.1` reverses at a phase of 67° at Mach 0.145 but 8.5° at Mach 0.295, which is 5 chords earlier. Constants fitted at low Mach hold the flow on for too long. Fitted to those runs alone, the constants are `T = 1.5` and `T_d = 3`, and the error is 0.19. Mach number is not the whole story, though: Piziali's section, at Mach 0.29 but pitching by only 4°, shows no such shortening. A kite at 50 m/s apparent wind is at Mach 0.15, on the side the default was fitted on.

**Static hysteresis.** The Glasgow static sweeps run up and back down. The NACA 0012 keeps up to 0.51 more lift on the way up, in a band from 14° to 15.75°: it stalls near 15.5° and reattaches near 14°. The NACA 0021 has no such band: its two directions differ by less than 0.2, within the scatter of its stalled lift. A single static polar cannot hold the band, and neither lag has it. At `k ≈ 0.01` it explains part of the error: without lags, reading the downstroke of the static sweep while the section pitches down takes the static model's error from 0.20 to 0.15 (10° ± 8°) and from 0.21 to 0.16 (15° ± 8°). The rest is not the static band: the pitching section reattaches only near 10°, even at this frequency.

**A finite wing.** Piziali's (1994) rectangular NACA 0015 wing of aspect ratio 10 pitches about 13° and 15° by 4°, with the lift measured at seven stations of the span. The model is a whole `SymbolicAWEModel` with fixed nodes: 19 panels with `ContinuousAero`, both lags per section, the VSM solve refreshed at each of 144 steps a cycle, and the static lift measured on the same model between end plates on every panel. The constants are still those of the Glasgow NACA 0012.

![Lift loops along Piziali's wing](assets/section_loops_wing.png)

Error by station, both lags → with the stall delay:

| run | 0.25 | 0.475 | 0.80 | 0.90 | 0.966 | 0.986 | 0.995 |
|:--|:--|:--|:--|:--|:--|:--|:--|
| 13° ± 4°, `k = 0.038` | 0.14 → 0.11 | 0.09 → 0.04 | 0.07 → 0.07 | 0.05 → 0.04 | 0.06 → 0.06 | 0.12 → 0.12 | 0.49 → 0.49 |
| 15° ± 4°, `k = 0.038` | 0.16 → 0.14 | 0.12 → 0.08 | 0.09 → 0.06 | 0.06 → 0.05 | 0.08 → 0.07 | 0.15 → 0.15 | 0.55 → 0.55 |
| 15° ± 4°, `k = 0.095` | 0.22 → 0.13 | 0.21 → 0.11 | 0.12 → 0.07 | 0.10 → 0.07 | 0.12 → 0.11 | 0.19 → 0.18 | 0.58 → 0.58 |
| 15° ± 4°, `k = 0.134` | 0.24 → 0.14 | 0.24 → 0.12 | 0.13 → 0.07 | 0.10 → 0.08 | 0.14 → 0.12 | 0.20 → 0.20 | 0.60 → 0.59 |

Up to 90 % of the semispan the delay brings the error to 0.04–0.14, as on the sections. In the last 3 % no lag matters: the tip vortex lies over the upper surface of the measured wing and lifts the station at 0.995 to a `cl` of 0.9–1.1, where the model, whose circulation goes to zero at the tip, gives 0.25–0.31.

**What was tried and left out**, on a prototype of the same equations:

- *A vortex-lift state* that decays at its own rate, as in switch-free forms of the Beddoes–Leishman vortex (Boutet 2020, Eqs. 2.81–2.82). Beside the delay it took about 0.02 off the error of the thin sections and nothing off the thick ones, for a third constant.
- *Static hysteresis*, by reading the static separation at a higher angle while `f` lags below it, with the 3.5° shift that fits the Glasgow NACA 0012's static downstroke. It did not carry over: on the slowest Ames runs (`k = 0.001`) the error rose from 0.07 to 0.10, and the Glasgow NACA 0015 got worse at `k ≈ 0.01`. The band belongs to one model in one tunnel.
- *The full Beddoes–Leishman model*: its vortex runs on a timer and switches, which the ODE solver would have to locate as events, and its constants depend on the section and on Mach. It would add the moment break that this model lacks.

### Setting the constants for a kite

No measurement says how a kite section stalls while pitching. What the sets above do show is which constants move:

- `stall_delay_chords` fitted to each set on its own is 6 to 8 on the Glasgow sections, the slow Ames runs and the S809, close to the default 7. It is 3 on the fast Ames runs, at a Mach number a kite does not reach, and 9, the largest value tried, on Piziali's section. `separation_chords` is 1 to 3 on every set. Ayancik & Mulleners (2022) find the delay "largely independent of the type of the motion, the Reynolds number, and the airfoil geometry" from 7.5·10⁴ to 10⁶.
- The static polar is the airfoil-specific part: it sets `cl_att`, `cl_sep` and `f_st`, and with them how much lift the delay can add.

For a **ram-air kite**, a thick section that likely separates from the trailing edge, the closest cases are the NACA 0021 and the S809, where the defaults with the delay hold to 0.11 and 0.14. It needs its own static polar through stall. A porous or inflated canopy could differ from these rigid models.

For a **leading-edge-inflatable kite**, nothing tested is close. Its tube and thin canopy separate behind the tube on the pressure side and may stall from the leading edge. Ayancik & Mulleners (2022) state that the Goman–Khrabrov model "is not applicable to flat plate leading-edge stall cases". Take both models there, with and without the delay, as the two ends of a range, and compare what a design depends on.

What would pin the constants, for either:

- oscillating-pitch tests of a canopy section or a scaled kite near stall, at reduced frequencies around 0.05 – 0.2, where the width and phase of the lift loop give both constants directly;
- flight data with a known gust or a step steering input near stall: the time from the input to the loss of lift, and whether the kite recovers, is the gust case above;
- the same loops from a CFD solver resolving separation (URANS or DES) on a canopy section, where no flight data exists.


### Relation to issue #383

#383 is the `AeroPressure` live-polar refresh alternating between two loadings on the
SK100 kite. It is related to the stall branches but not the same thing: a refresh
warm-started from a converged circulation is a fixed point of the solve, so a
two-cycle between refreshes needs state carried from one to the next that changes the
problem. The live polar re-centring its knots on the last angle of attack is such
state. Holding `f` makes the circulation solve unique for given polars, so it removes
the branch choice from the refresh, but it does not remove a polar that changes with
the last solution. It was not reproduced here, since that needs the SK100 model.

## Predicting flutter

A wing flutters when bending and twisting feed each other: the twist's lift does work on the bending, and the air stops damping the pair. The speed at which that starts depends on the size and the phase of the unsteady loads at a few hertz, so a flutter calculation needs

```julia
UnsteadyAero(; wagner=SECTION_LAG, noncirculatory=true)
```

and `flow_curvature: true` in the VSM solver settings. With steady polars Goland's wing below becomes unstable at 37 m/s instead of 137 m/s.

[`state_jacobian`](@ref) linearises a running model about the state it is in; its eigenvalues are the modes, `real(λ)` the growth rate and `imag(λ)` the angular frequency. `examples/flutter_boundary.jl` sweeps the wind speed over a beam wing that way, bisects to the speed where a mode starts to grow, and checks it in time.

![Growth rate and frequency of the two slowest modes of Goland's wing against wind speed, and its tip after a kick just below and just above the flutter speed](assets/flutter_boundary.png)

### Validation

`test/test_flutter.jl` holds these benchmarks, with a lift slope of `2π` and without induced velocity, as the theories have it. Speeds and frequencies of the sections are `V/(b·ω_α)` and `ω/ω_α`, with `ω_α` the uncoupled pitch frequency.

| Benchmark | Model | Reference |
|---|---|---|
| Lift and moment of a section in harmonic plunge and pitch, `k` = 0.05 to 1 | amplitude within 5.3 %, phase within 2.6° | Theodorsen (1935) |
| Flutter of the standard section of NACA 496 | 1.731, 0.749 | 1.733, 0.755 (Perry 2015) |
| Flutter of a section of mass ratio 20 (`a = -0.2`, `x_α = 0.1`, `r² = 0.24`, `σ = 0.4`) | 2.170, 0.645 | 2.184, 0.649 (computed from the exact `C(k)`) |
| Goland's wing in vacuum, 12 tubes | 7.63, 15.2, 38.5, 54.2 Hz | 7.66, 15.2, 38.8, 55.3 Hz |
| Flutter of Goland's wing, strip theory, 12 tubes | 137.7 m/s, 69.2 rad/s | 135 to 138 m/s, 69.3 to 70.7 rad/s |

What remains is mostly Jones' two-term fit, whose `C(k)` is up to 0.0145 off Theodorsen's, and the trailing of the non-circulatory loads, which grows with `k`. Goland's data and the strip-theory results are read from the later sources listed under [References](@ref) as tabulating them; Goland (1945) itself was not available.

### The induced velocity

The VSM solve runs between steps, so `state_jacobian` holds the induced velocity at its last value. Changes in lift then follow the two-dimensional section, as in strip theory. On a wing of finite span that overstates them, and the flutter speed comes out low, on the safe side.

Stepping in time with `vsm_interval=1` refreshes the downwash, which responds at once, while the Wagner constants are those of an infinite span. The combination damps too much. For Goland's wing at 1.02 kg/m³, with six tubes and panels per half wing:

| | Flutter speed | Frequency |
|---|---|---|
| Induced velocity held | 149 m/s | 68 rad/s |
| Refreshed every 1 ms, default constants | 188 m/s | 54 rad/s |
| Refreshed every 1 ms, Jones' constants for aspect ratio 6 | 177 m/s | 61 rad/s |
| Published three-dimensional codes (arXiv:2611.12599, Table 5; *Aerospace* 5(3):76) | 160 to 174 m/s | 68 to 71 rad/s |

So with a refreshed downwash use Jones' finite-wing function, `1 - 0.361·exp(-0.381·s)` at aspect ratio 6 and `1 - 0.283·exp(-0.540·s)` at 3 (Jones 1940, Eqs. 28 and 29, relative to the wing's own steady lift), and still expect a flutter speed a few per cent too high:

```julia
unsteady.wagner_gains = [0.361, 0.0]
unsteady.wagner_rates = [0.381, 0.3]
```

For design, take the speed with the induced velocity held, the one row of this table that `test/test_flutter.jl` holds: strip theory gives 146.7 m/s there.

### What is not modelled

- **The unsteady wake in three dimensions.** Shed vorticity acts through each section's own lag only, so no setting reproduces the published three-dimensional flutter point.
- **Chordwise bending of the section.** The loads of a changing camber, `ż` of the camber line, have no unsteady term. Panel flutter and the flapping trailing edge of a canopy are out of reach.
- **Unsteady drag and moment near stall.** The separation lag acts on lift, so stall flutter is not validated.
- **Leading-edge suction, the rate of change of wind speed and compressibility.**
- **Kite wings themselves.** No measured flutter boundary of a soft kite was found to compare with. The benchmarks are stiff, heavy wings with 10 to 20 times the mass of the air they entrain; a kite may weigh less than that air, where the non-circulatory loads matter most.

## References

- Ayancik, F. & Mulleners, K. (2022). All you need is time to generalise the Goman–Khrabrov dynamic stall model. *Journal of Fluid Mechanics* 942, R8. <https://arxiv.org/abs/2110.08516>
- Boutet, J. (2020). *Dynamic stall modelling at low Reynolds numbers*. PhD thesis, University of Liège. <https://orbi.uliege.be/bitstream/2268/255286/1/BoutetJohanThesis.pdf>
- Carr, L. W., McCroskey, W. J., McAlister, K. W., Pucci, S. L. & Lambert, O. (1982). *An experimental study of dynamic stall on advanced airfoil sections, volume 3: hot-wire and hot-film measurements*. NASA TM-84245. <https://ntrs.nasa.gov/citations/19830009234>
- Faber, M. (2018). *A comparison of dynamic stall models and their effect on instabilities of wind turbine blades*. MSc thesis, TU Delft / DTU. <https://repository.tudelft.nl/file/File_a8ae1e52-2302-421f-87b5-26d64391846e>
- Goman, M. & Khrabrov, A. (1994). State-space representation of aerodynamic characteristics of an aircraft at high angles of attack. *Journal of Aircraft* 31(5), 1109–1115. <https://doi.org/10.2514/3.46618> (not read; the model is used as Ayancik & Mulleners 2022 give it)
- Goland, M. (1945). The flutter of a uniform cantilever wing. *Journal of Applied Mechanics* 12(4), A197–A208. (not available; not read). Its data and the flutter points compared with are read from a [METU thesis](https://open.metu.edu.tr/bitstream/handle/11511/93263/index.pdf) (2021, Tables 3.7 to 3.12), [arXiv:2611.12599](https://arxiv.org/abs/2611.12599) (Tables 4 and 5), [*Aerospace* 5(3):76](https://www.mdpi.com/2226-4310/5/3/76) (2018, Sec. 7) and the [Aeroelasticity.jl documentation](https://flow.byu.edu/Aeroelasticity.jl/dev/examples/goland-stability)
- Green, R. B. & Giuni, M. (2017). *Dynamic stall database*. University of Glasgow, CC BY 4.0. <https://doi.org/10.5525/gla.researchdata.464>
- Hansen, M. H., Gaunaa, M. & Madsen, H. Aa. (2004). *A Beddoes-Leishman type dynamic stall model in state-space and indicial formulations*. Risø-R-1354(EN), Risø National Laboratory. <https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711084/ris_r_1354.pdf>
- Hansen, M. O. L., Sørensen, J. N., Voutsinas, S., Sørensen, N. & Madsen, H. Aa. (2006). State of the art in wind turbine aerodynamics and aeroelasticity. *Progress in Aerospace Sciences* 42(4), 285–330. <https://doi.org/10.1016/j.paerosci.2006.10.002> (cited through Faber 2018; not read)
- IRPWIND (2017). *Unsteady aerodynamics open data set*. CC BY-SA 4.0. <https://doi.org/10.5281/zenodo.1135424>
- Jones, R. T. (1940). *The unsteady lift of a wing of finite aspect ratio*. NACA Report 681. <https://ntrs.nasa.gov/api/citations/19930091758/downloads/19930091758.pdf>
- Larsen, J. W. (2005). *Nonlinear dynamics of wind turbine wings*. PhD thesis, Aalborg University. <https://vbn.aau.dk/ws/files/316453126/Nonlinear_Dynamics_of_Wind_Turbine_Wings>
- McAlister, K. W., Pucci, S. L., McCroskey, W. J. & Carr, L. W. (1982). *An experimental study of dynamic stall on advanced airfoil sections, volume 2: pressure and force data*. NASA TM-84245. <https://ntrs.nasa.gov/citations/19830003778>
- OpenFAST. *AeroDyn unsteady aerodynamics theory*. <https://openfast.readthedocs.io/en/main/source/user/aerodyn/theory_ua.html>
- Øye, S. (1991). Dynamic stall simulated as time lag of separation. *Proc. 4th IEA Symposium on the Aerodynamics of Wind Turbines*, Rome, ETSU-N-118. (not available online; not read)
- Perry, B. (2015). *Re-computation of numerical results contained in NACA Report No. 496*. NASA/TP-2015-218765. <https://ntrs.nasa.gov/citations/20150014000>
- Piziali, R. A. (1994). *2-D and 3-D oscillating wing aerodynamics for a range of angles of attack including stall*. NASA TM-4632. <https://ntrs.nasa.gov/citations/19950012704>
- QBlade. *Øye dynamic stall model*. <https://docs.qblade.org/src/theory/aerodynamics/dynamic_stall/OYE_stall.html>
- Ramsay, R. R., Hoffman, M. J. & Gregorek, G. M. (1995). *Effects of grit roughness and pitch oscillations on the S809 airfoil*. NREL/TP-442-7817. <https://doi.org/10.2172/205563>
- Theodorsen, T. (1935). *General theory of aerodynamic instability and the mechanism of flutter*. NACA Report 496. <https://ntrs.nasa.gov/api/citations/19930090935/downloads/19930090935.pdf>
- Thwaites, B. (ed.) (1960). *Incompressible Aerodynamics*. Clarendon Press. (cited through Hansen, Gaunaa & Madsen 2004; not read)
- Wagner, H. (1925). Über die Entstehung des dynamischen Auftriebes von Tragflügeln. *ZAMM* 5(1), 17–35. <https://doi.org/10.1002/zamm.19250050103> (not read; the function is used as Jones 1940 fits it)
