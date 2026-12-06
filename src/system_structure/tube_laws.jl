# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
Strain-energy laws of pressurised fabric tubes, supplying the `EA`, `GA`, `GJ`, `EIy`
and `EIz` of a Timoshenko tube ([`TimoshenkoTubeModel`](@ref)) that models an inflated
leading edge or strut.

Two independent sources are available. The Breukels (2011) empirical
correlations fit a 1 m cantilever tip-force curve and cover the linear regime up
to collapse. The Comer-Levy (1963) wrinkled-section theory is analytical, needs
the fabric membrane stiffness `E·t` on top of radius and pressure, and stays
valid past collapse. Both are exposed as a [`TubeRigidityLaw`](@ref), defined by its
strain energy, that a tube evaluates at its current curvature. The Breukels functions
take the correlation constants of a tube material ([`breukels_constants`](@ref)), by
default KiteGeometry's.
"""

"""
    breukels_constants(parameters=KiteGeometry.tube_law_parameters("breukels2011"))

The constants `C1`…`C19` of the Breukels (2011) correlations held in a tube material's
`parameters`, by default KiteGeometry's.
"""
breukels_constants(parameters=KiteGeometry.tube_law_parameters("breukels2011")) =
    (; (Symbol(name) => Float64(value) for (name, value) in parameters)...)

"""Shear correction factor of a thin-walled inflated tube (kite_fem)."""
const TUBE_SHEAR_COEFF = 8 / 9

"""Poisson ratio of the isotropic tube fabric, used for the membrane shear modulus."""
const TUBE_POISSON_RATIO = 0.3

"""Bounds [`fit_softening_exponent`](@ref) searches the post-knee decay exponent in."""
const SOFTENING_EXPONENT_RANGE = (0.05, 100.0)

"""
    TubeRigidityLaw

Strain-energy law of one inflated-tube mode of a Timoshenko tube
([`TimoshenkoTubeModel`](@ref)). Its one definition is the energy per length
[`strain_energy`](@ref)`(law, x)` [J/m] of the mode's strain or curvature `x` [1/m]; its
moment is the derivative ([`law_moment`](@ref)), and called as `law(x)` it is the secant
rigidity `law_moment(law, x)/x`. `mode` picks the energy: `:bending` (`EI0` up to the
knee, then a power-law approach to `M_c`: the Breukels fit and Comer-Levy), `:saturating`
(Breukels' curve itself, `M = M_c·(1 − exp(−EI0·κ/M_c))`) or `:torsion` (Breukels,
`M = c1·atan(c2·κ)`).

$(TYPEDFIELDS)
"""
struct TubeRigidityLaw
    "Which energy this law is: `:bending`, `:saturating` or `:torsion`."
    mode::Symbol
    "Bending rigidity at zero curvature [N·m²]."
    EI0::Float64
    "Moment at the knee, where softening starts [N·m]."
    moment_knee::Float64
    "Moment the bending law saturates at [N·m]."
    moment_collapse::Float64
    "Curvature at the knee [1/m]."
    curvature_knee::Float64
    "Exponent of the post-knee power-law approach to `moment_collapse`."
    exponent::Float64
    "Slope the moment deficit leaves the knee at: `M_w/(M_c − M_w)` is C1 there."
    knee_slope::Float64
    "Torsion coefficient `c1` [N·m]."
    c1::Float64
    "Torsion coefficient `c2` [m]."
    c2::Float64
end

"""
    strain_energy(law, strain) -> Real

Strain energy of one tube mode at `strain`, per length for a [`TubeRigidityLaw`](@ref)
[J/m], even in `strain`; `rigidity·strain²/2` for a constant rigidity.
"""
strain_energy(rigidity::Real, strain) = rigidity * strain^2 / 2

function strain_energy(law::TubeRigidityLaw, strain)
    x = abs(strain)
    if law.mode === :torsion
        return law.c1 * (x * atan(law.c2 * x) - log1p((law.c2 * x)^2) / (2 * law.c2))
    elseif law.mode === :saturating
        curvature_scale = law.moment_collapse / law.EI0
        return law.moment_collapse * (x + curvature_scale * expm1(-x / curvature_scale))
    end
    x <= law.curvature_knee && return law.EI0 * x^2 / 2
    excess = 1 + (x / law.curvature_knee - 1) * law.knee_slope / law.exponent
    power = 1 - law.exponent
    integral = abs(power) < 1e-9 ? log(excess) : (excess^power - 1) / power
    return law.moment_knee * law.curvature_knee / 2 + law.moment_collapse *
        (x - law.curvature_knee) - (law.moment_collapse - law.moment_knee) *
        law.curvature_knee * law.exponent / law.knee_slope * integral
end

"""
    law_moment(law::TubeRigidityLaw, strain) -> Real

Moment [N·m] of `law`'s mode at `strain`: the derivative of its
[`strain_energy`](@ref), by automatic differentiation.
"""
law_moment(law::TubeRigidityLaw, strain) =
    ForwardDiff.derivative(x -> strain_energy(law, x), strain)

Base.broadcastable(law::TubeRigidityLaw) = Ref(law)

function (law::TubeRigidityLaw)(strain)
    abs(strain) < 1e-6 &&
        return ForwardDiff.derivative(x -> law_moment(law, x), zero(strain))
    return law_moment(law, strain) / strain
end

"""
    fit_softening_exponent(curvature, moment, curvature_knee, moment_knee,
                           moment_collapse) -> Float64

Decay exponent of the [`softening_law`](@ref) minimising the relative
moment error over sampled post-knee `(curvature, moment)`. Golden-section search over
`SOFTENING_EXPONENT_RANGE`, since the exponent enters the curvature scale too.
"""
function fit_softening_exponent(curvature, moment, curvature_knee, moment_knee,
                                moment_collapse)
    isempty(moment) && return 1.0
    function cost(log_exponent)
        law = softening_law(moment_knee, moment_collapse, curvature_knee,
                            exp(log_exponent))
        return sum(abs2, (law_moment.(law, curvature) .- moment) ./ moment)
    end
    low, high = log.(SOFTENING_EXPONENT_RANGE)
    golden = (sqrt(5) - 1) / 2
    left, right = high - golden * (high - low), low + golden * (high - low)
    cost_left, cost_right = cost(left), cost(right)
    for _ in 1:80
        if cost_left < cost_right
            high, right, cost_right = right, left, cost_left
            left = high - golden * (high - low)
            cost_left = cost(left)
        else
            low, left, cost_left = left, right, cost_right
            right = low + golden * (high - low)
            cost_right = cost(right)
        end
    end
    return exp((low + high) / 2)
end

"""
    softening_law(moment_knee, moment_collapse, curvature_knee, exponent,
                  knee_slope=moment_knee/(moment_collapse − moment_knee))
        -> TubeRigidityLaw

The `:bending` [`TubeRigidityLaw`](@ref): linear up to the knee, then a power-law
approach to `moment_collapse` leaving the knee at `knee_slope`, C1 at the default.
"""
softening_law(moment_knee, moment_collapse, curvature_knee, exponent,
              knee_slope=moment_knee / (moment_collapse - moment_knee)) =
    TubeRigidityLaw(:bending, moment_knee / curvature_knee, moment_knee,
        moment_collapse, curvature_knee, exponent, knee_slope, 0.0, 0.0)

"""
    check_tube_geometry(radius, pressure)

Error when `radius` [m] or `pressure` [bar] is not positive. Both Breukels
correlations describe a real tube, and the torsion factor `c2` takes
`log(pressure)`.
"""
function check_tube_geometry(radius, pressure)
    radius > 0 || error("Tube radius must be positive, got $radius m.")
    pressure > 0 || error("Tube pressure must be positive, got $pressure bar.")
    return nothing
end

"""
    breukels_tip_force_coefficients(radius, pressure, constants) -> (asymptote, slope)

Saturation force [N] and initial slope [N] of the Breukels 1 m cantilever curve
`P(δ) = asymptote·(1 - exp(-(slope/asymptote)·δ))` (`radius` [m], `pressure`
[bar]). Both are errors when non-positive: that is how the empirical fit
announces it is outside the range it was made in, and letting it through gives a
negative bending rigidity. The slope changes sign below a radius of roughly
`-(C8 + C6·pressure)/C7`, about 38 mm at 0.25 bar and 34 mm at 0.5 bar.
"""
function breukels_tip_force_coefficients(radius, pressure,
                                         constants=breukels_constants())
    check_tube_geometry(radius, pressure)
    (; C1, C2, C3, C4, C5, C6, C7, C8) = constants
    asymptote = (C1 * radius + C2) * pressure^2 + (C3 * radius^3 + C4)
    slope = (C5 * radius^5 + C6) * pressure + (C7 * radius + C8)
    if asymptote <= 0 || slope <= 0
        radius_min = -(C8 + C6 * pressure) / C7
        error("Breukels bending correlation is outside its fitted range at " *
              "radius $radius m, pressure $pressure bar: saturation force " *
              "$asymptote N, initial slope $slope N, one of which is " *
              "non-positive. The slope alone needs a radius above about " *
              "$(round(radius_min; digits=4)) m at this pressure.")
    end
    return asymptote, slope
end

"""
    breukels_tip_force(deflection, radius, pressure, constants) -> Float64

Tip force [N] of a 1 m inflated-tube cantilever at normalized tip `deflection`,
per the Breukels correlation (`radius` [m], `pressure` [bar]).
"""
function breukels_tip_force(deflection, radius, pressure,
                            constants=breukels_constants())
    asymptote, slope = breukels_tip_force_coefficients(radius, pressure, constants)
    return asymptote * (1 - exp(-(slope / asymptote) * deflection))
end

"""
    breukels_collapse_deflection(radius, pressure, constants) -> Float64

Normalized tip deflection at which the Breukels 1 m cantilever of `radius` [m] at
`pressure` [bar] collapses.
"""
function breukels_collapse_deflection(radius, pressure,
                                      constants=breukels_constants())
    check_tube_geometry(radius, pressure)
    (; C9, C10, C11, C12) = constants
    return (C9 * radius^4 + C10) * pressure + C11 * radius^2 + C12
end

"""
    tube_torsion_law(radius, pressure, constants) -> TubeRigidityLaw

Breukels torsional rigidity law `GJ(κ)` of an inflated tube (`radius` [m],
`pressure` [bar]). Errors when the correlation leaves its fitted range and
returns a non-positive `c1` or `c2`; `c2` does so for a large radius above
1 bar, where `log(pressure)` changes sign.
"""
function tube_torsion_law(radius, pressure, constants=breukels_constants())
    check_tube_geometry(radius, pressure)
    (; C13, C14, C15, C16, C17, C18, C19) = constants
    c1 = (C13 * radius + C14) * pressure + (C15 * radius + C16)
    c2 = C17 * radius^4 * log(pressure) + C18 * radius^3 + C19
    if c1 <= 0 || c2 <= 0
        error("Breukels torsion correlation is outside its fitted range at " *
              "radius $radius m, pressure $pressure bar: c1 = $c1 N·m, " *
              "c2 = $c2 m, one of which is non-positive. `c2` turns negative " *
              "for a large radius above 1 bar, where `log(pressure)` flips " *
              "sign.")
    end
    return TubeRigidityLaw(:torsion, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, c1, c2)
end

"""
    tube_linear_rigidities(radius, pressure, constants) -> (EA, GA, EI0, GJ0)

Small-deformation rigidities of an inflated tube from the Breukels laws:
`GJ0 = c1·c2`, shear modulus from `GJ0` and the section (`J = πr⁴/2`, `A = πr²`),
`EI0` from the initial slope of the tip-force curve with the shear share of the
deflection removed, and `EA = EI0·A/I`.
"""
function tube_linear_rigidities(radius, pressure, constants=breukels_constants())
    area = π * radius^2
    inertia = π * radius^4 / 4
    torsion_constant = 2 * inertia
    torsion = tube_torsion_law(radius, pressure, constants)
    GJ0 = torsion.c1 * torsion.c2
    GA = GJ0 / torsion_constant * area
    _, slope = breukels_tip_force_coefficients(radius, pressure, constants)
    shear_frac = slope / (TUBE_SHEAR_COEFF * GA)
    shear_frac < 1 || error(
        "Breukels shear share ≥ 1 for radius $radius, pressure $pressure")
    EI0 = slope / (3 * (1 - shear_frac))
    EA = EI0 * area / inertia
    return EA, GA, EI0, GJ0
end

"""
    tube_law_rigidities(material, diameter, pressure) -> (EA, GA, EI, GJ)

Small-deformation rigidities of a tube of `diameter` [m] at `pressure` [Pa] made of
KiteGeometry `material`, by its law and parameters. The one law known is `breukels2011`
([`tube_linear_rigidities`](@ref)).
"""
function tube_law_rigidities(material, diameter, pressure)
    law = String(material.law)
    law == "breukels2011" && return tube_linear_rigidities(diameter / 2, pressure / 1e5,
        breukels_constants(material.parameters))
    error("Tube law $law is unknown; give the model's rigidities instead.")
end

"""
    tube_bending_law(radius, pressure, constants; n_samples=120) -> TubeRigidityLaw

Breukels bending rigidity law `EI(κ)` of an inflated tube (`radius` [m],
`pressure` [bar]): moment-curvature samples from the tip-force curve (curvature
`κ = 3·(δ - δ_shear)` of the 1 m cantilever), knee seeded at half the collapse
moment, and the post-knee exponent from a least-squares fit of
`M_c - M = (M_c - M_knee)·(κ_knee/κ)^a` on the sampled tail. The knee is a fitting
anchor, not a tangency — the Breukels curve never runs at `EI0` — so the law is C0
there, not C1.
"""
function tube_bending_law(radius, pressure, constants=breukels_constants();
                          n_samples=120)
    _, GA, EI0, _ = tube_linear_rigidities(radius, pressure, constants)
    collapse = breukels_collapse_deflection(radius, pressure, constants)
    moment_collapse = breukels_tip_force(collapse, radius, pressure, constants)
    moment_knee = 0.5 * moment_collapse
    curvature_knee = moment_knee / EI0
    deflections = range(0.0, collapse; length=n_samples)[2:end]
    x = Float64[]
    y = Float64[]
    for δ in deflections
        moment = breukels_tip_force(δ, radius, pressure, constants)
        moment_knee < moment < 0.999 * moment_collapse || continue
        δ_shear = moment / (TUBE_SHEAR_COEFF * GA)
        κ = 3 * (δ - δ_shear)
        push!(x, log(curvature_knee / κ))
        push!(y, log((moment_collapse - moment) /
                     (moment_collapse - moment_knee)))
    end
    exponent = isempty(x) ? 1.0 : x \ y
    return TubeRigidityLaw(:bending, EI0, moment_knee, moment_collapse,
        curvature_knee, exponent, exponent, 0.0, 0.0)
end

"""
    tube_saturating_bending_law(radius, pressure, constants) -> TubeRigidityLaw

Breukels bending law of an inflated tube (`radius` [m], `pressure` [bar]) as
awegroup/Billow has it: the `:saturating` energy whose moment
`M = M_c·(1 − exp(−EI0·κ/M_c))` is the Breukels 1 m cantilever tip-force curve, with
`EI0` from [`tube_linear_rigidities`](@ref) and `M_c` its saturation force times 1 m.
Collapse is not modelled: the moment saturates.
"""
function tube_saturating_bending_law(radius, pressure, constants=breukels_constants())
    _, _, EI0, _ = tube_linear_rigidities(radius, pressure, constants)
    moment_collapse, _ = breukels_tip_force_coefficients(radius, pressure, constants)
    return TubeRigidityLaw(:saturating, EI0, 0.0, moment_collapse, 0.0, 0.0, 0.0,
                           0.0, 0.0)
end

# ---- Comer-Levy analytical inflated-cylinder bending (post-collapse capable) ----
# Isotropic wrinkled-section theory (Comer & Levy 1963): closed-form moment-
# curvature of a pressurised fabric tube from the linear regime, through wrinkling
# onset, to the collapse plateau — and valid past collapse, which the empirical
# Breukels tip-force correlation is not. Needs the fabric membrane stiffness E·t
# [N/m] on top of (radius, pressure); `breukels_membrane_stiffness` derives that
# E·t from Breukels so no external coupon value is required.

"""
    comer_levy_bending_stiffness(radius, membrane_stiffness) -> Float64

Pre-wrinkling bending stiffness `EI = E·t·π·r³` [N·m²] (Fichter) of a thin-walled
inflated tube of `radius` [m] and membrane stiffness `membrane_stiffness` (`E·t`,
[N/m]). Pressure enters the wrinkling/collapse limits, not this small-deflection
slope.
"""
comer_levy_bending_stiffness(radius, membrane_stiffness) =
    membrane_stiffness * π * radius^3

"""
    comer_levy_wrinkling_moment(radius, pressure) -> Float64

Wrinkling-onset moment `M_w = p·π·r³/2` [N·m] (`radius` [m], `pressure` [Pa]): the
compressed fibre's pressure pre-stress is cancelled and the fabric first goes
slack (Comer-Levy slack angle θ₀ = 0).
"""
comer_levy_wrinkling_moment(radius, pressure) = pressure * π * radius^3 / 2

"""
    comer_levy_collapse_moment(radius, pressure) -> Float64

Collapse moment `M_c = p·π·r³` [N·m] (`radius` [m], `pressure` [Pa]), the θ₀ → π
asymptote; equals `2·M_w`.
"""
comer_levy_collapse_moment(radius, pressure) = pressure * π * radius^3

"""Slack-section geometry factor `h(θ) = sin θ + (π − θ) cos θ`, monotone π → 0."""
comer_levy_h(θ) = sin(θ) + (π - θ) * cos(θ)

"""Slack-section geometry factor `n(θ) = 2π − 2θ + sin 2θ`."""
comer_levy_n(θ) = 2π - 2θ + sin(2θ)

"""
    comer_levy_point(θ, radius, pressure, membrane_stiffness) -> (κ, M)

Curvature [1/m] and moment [N·m] of the Comer-Levy wrinkled section at slack angle
`θ ∈ (0, π)`: `κ = π·p / (2·E·t·h(θ))` (radius-independent) and
`M = (p·r³/4)·π·n(θ)/h(θ)`.
"""
function comer_levy_point(θ, radius, pressure, membrane_stiffness)
    h = comer_levy_h(θ)
    return π * pressure / (2 * membrane_stiffness * h),
        pressure * radius^3 / 4 * π * comer_levy_n(θ) / h
end

"""
    comer_levy_sample_curve(radius, pressure, membrane_stiffness; n=60, frac_max=0.97)
        -> (κ, M)

Synthetic moment-curvature table [1/m], [N·m] for a tube of `radius`: linear
samples below wrinkling plus exact Comer-Levy wrinkled-section samples up to
`frac_max` of the collapse moment.
"""
function comer_levy_sample_curve(radius, pressure, membrane_stiffness;
        n=60, frac_max=0.97)
    EI = comer_levy_bending_stiffness(radius, membrane_stiffness)
    M_w = comer_levy_wrinkling_moment(radius, pressure)
    M_c = comer_levy_collapse_moment(radius, pressure)
    κ_lin = collect(range(0.0, M_w / EI; length=max(2, n ÷ 3)))
    M_lin = EI .* κ_lin
    M_cap = frac_max * M_c
    points = [comer_levy_point(θ, radius, pressure, membrane_stiffness)
              for θ in range(1.0e-3, π - 1.0e-3; length=4n)]
    keep = [M <= M_cap for (_, M) in points]
    κ_post = [κ for (κ, _) in points[keep]]
    M_post = [M for (_, M) in points[keep]]
    return vcat(κ_lin, κ_post), vcat(M_lin, M_post)
end

"""
    fit_bending_law(κ, M, moment_knee, moment_collapse) -> TubeRigidityLaw

Least-squares fit of the [`softening_law`](@ref) to sampled `(κ, M)` given the
wrinkling/collapse anchors: `EI0` from the linear region (`M < moment_knee`),
`curvature_knee = moment_knee/EI0`, and the post-wrinkling exponent from
[`fit_softening_exponent`](@ref) on the tail. No optimisation dependency.
"""
function fit_bending_law(κ, M, moment_knee, moment_collapse)
    linear = M .< moment_knee
    curvature_knee = moment_knee / (κ[linear] \ M[linear])
    post = (M .> moment_knee) .& (M .< 0.999 * moment_collapse)
    exponent = fit_softening_exponent(κ[post], M[post], curvature_knee, moment_knee,
                                      moment_collapse)
    return softening_law(moment_knee, moment_collapse, curvature_knee, exponent)
end

"""
    comer_levy_bending_law(radius, pressure, membrane_stiffness; n_samples=60)
        -> TubeRigidityLaw

Curvature-softening bending law of an inflated tube from the analytical Comer-Levy
wrinkled section (`radius` [m], `pressure` [Pa], `membrane_stiffness` `E·t` [N/m]): the
[`softening_law`](@ref), linear `EI0 = E·t·π·r³` below the wrinkling knee, then the
smooth power-law approach to the collapse moment `M_c = p·π·r³` fitted from the
closed-form section curve. The drop-in replacement for [`tube_bending_law`](@ref) and,
unlike it, valid past collapse. C1 across the knee, where the section itself has
`dM/dκ → EI0`.
"""
function comer_levy_bending_law(radius, pressure, membrane_stiffness; n_samples=60)
    κ, M = comer_levy_sample_curve(radius, pressure, membrane_stiffness; n=n_samples)
    moment_knee = comer_levy_wrinkling_moment(radius, pressure)
    moment_collapse = comer_levy_collapse_moment(radius, pressure)
    return fit_bending_law(κ, M, moment_knee, moment_collapse)
end

"""
    breukels_membrane_stiffness(radius, pressure_bar, constants) -> Float64

Membrane stiffness `E·t` [N/m] implied by the Breukels linear bending rigidity,
`E·t = EI0_breukels / (π·r³)` (inverting `EI0 = E·t·π·r³`). This sources the
Comer-Levy fabric input from the same empirical law the model already uses, so the
linear regime is unchanged and only the pressure-driven collapse branch is added.
`radius` [m], `pressure_bar` [bar]. Trustworthy only in Breukels' fitted range
(`radius ≲ 0.15 m`).
"""
function breukels_membrane_stiffness(radius, pressure_bar,
                                     constants=breukels_constants())
    _, _, EI0, _ = tube_linear_rigidities(radius, pressure_bar, constants)
    return EI0 / (π * radius^3)
end

"""
    membrane_linear_rigidities(radius, membrane_stiffness) -> (EA, GA, EI0)

Thin-walled inflated-tube axial, shear and bending rigidities from the membrane
stiffness `membrane_stiffness` (`E·t` [N/m]) and `radius` [m], all with one
consistent provenance: `EA = E·t·2πr`, `GA = G·t·2πr` with
`G·t = E·t / (2(1 + ν))` ([`TUBE_POISSON_RATIO`](@ref)), and `EI0 = E·t·π·r³`. The
Comer-Levy counterpart of [`tube_linear_rigidities`](@ref) (Breukels); torsion
`GJ` is not covered here and stays on [`tube_torsion_law`](@ref).
"""
function membrane_linear_rigidities(radius, membrane_stiffness)
    circumference = 2π * radius
    shear_stiffness = membrane_stiffness / (2 * (1 + TUBE_POISSON_RATIO))
    EA = membrane_stiffness * circumference
    GA = shear_stiffness * circumference
    EI0 = comer_levy_bending_stiffness(radius, membrane_stiffness)
    return EA, GA, EI0
end

"""
    tube_mass(radius, len; areal_density) -> Float64

Fabric mass [kg] of an inflated tube of `radius` and length `len` [m].
"""
tube_mass(radius, len; areal_density) = 2π * radius * len * areal_density
