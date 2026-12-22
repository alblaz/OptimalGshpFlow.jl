#=
Refrigerant charge (heat pump item 7): the refrigerant mass of a solved cycle, as post-processing
(the charge does not enter the solution). Sum over the zones of the two plate heat exchangers
(refrigerant channels and ports), the lines, the compressor shell and the oil.

Two-phase zones: mean density ρ̄ = ∫ [α ρ_v + (1 − α) ρ_l] over the zone, the quality varying
linearly along it (uniform heat flux), α from a void-fraction model ([`VoidFraction`](@ref)).
The void fraction sets most of the uncertainty: at the low mass fluxes of plate channels
(G ≈ 5–10 kg/(m² s) at the design point) the models differ by several times in the mean density,
and buoyancy makes the flow direction matter (evaporation upward, condensation downward).
=#

"""
    VoidFraction

Void-fraction model of a two-phase flow: `void_fraction(model, x, sat, G, flow)` (quality `x`;
`sat = (ρl, ρv, σ, μl)` saturated densities, surface tension [N/m] and liquid viscosity [Pa s] where
the model needs them, [`saturation_props`](@ref); mass flux `G` [kg/(m² s)]; `flow = (dir, b, ϕ)` the
flow direction, +1 upward, −1 downward, and the plate channel's gap `b` [m] and enlargement factor
`ϕ`: [`plate_flow`](@ref)). The six-argument form `void_fraction(model, x, ρl, ρv, G, σ)` is upward
flow.
- [`Homogeneous`](@ref): no slip;
- [`Zivi`](@ref): slip ratio `(ρl/ρv)^(1/3)` (minimum entropy production);
- [`RouhaniAxelsson`](@ref): drift flux (Rouhani & Axelsson 1970), the drift (buoyancy) term with
  the flow direction's sign, or always upward (`directional = false`, as in 7/7b);
- [`FallingFilm`](@ref): downward flow as a gravity-drained film (Nusselt), never below homogeneous;
  upward flow by another model;
- [`BhagwatGhajar`](@ref): flow-pattern independent drift flux for any inclination and flow
  direction (Bhagwat & Ghajar 2014); needs the hydraulic diameter (`flow.Dh`: [`plate_flow`](@ref),
  [`line_flow`](@ref)).
In plate channels buoyancy matters at low corrugation Froude numbers (Buscher 2021, Exp. Therm.
Fluid Sci. 126, 110380: below 1 slip depends on the flow direction, above 1 the swirl of the
corrugations makes the flow homogeneous up to a homogeneous void fraction of 0.7):
[`corrugation_froude`](@ref).
"""
abstract type VoidFraction end
"Homogeneous void fraction (no slip), see [`VoidFraction`](@ref)."
struct Homogeneous <: VoidFraction end
"Zivi (1964) void fraction, slip ratio `(ρl/ρv)^(1/3)`, see [`VoidFraction`](@ref)."
struct Zivi <: VoidFraction end
"""
    RouhaniAxelsson(; directional = false)

Rouhani–Axelsson (1970) drift-flux void fraction, see [`VoidFraction`](@ref): distribution parameter
`1 + 0.12 (1 − x)`, drift velocity `1.18 (g σ Δρ)^{1/4} (1 − x)/√ρl`. The drift is buoyancy: with
`directional = true` its sign follows the flow direction (downward flow: the vapour held back, a
void fraction above the no-drift one, capped below 1); `false` (default, as in 7/7b) always upward.
"""
struct RouhaniAxelsson <: VoidFraction
    directional::Bool
end
RouhaniAxelsson(; directional = false) = RouhaniAxelsson(directional)
"""
    FallingFilm(; upflow = RouhaniAxelsson())

Downward flow in a plate channel as a gravity-drained liquid film on both walls (Nusselt, no
interfacial shear): film thickness `δ = (3 μl Γ/(ρl (ρl − ρv) g))^{1/3}` for the liquid flow per
wetted width `Γ = G (1 − x) b/(2ϕ)`, void fraction `1 − 2ϕ δ/b`, never below the homogeneous one
(buoyancy holds the vapour back in down-flow at low corrugation Froude numbers, Buscher 2021). The
liquid it holds falls with the flow (`Γ^{1/3}`), the opposite of an upward drift model. A lower
bound of the liquid holdup (gravity alone, no vapour shear on the film; the film model also leaves
vapour in the channel as `x → 0`). Upward flow: `upflow`.
"""
struct FallingFilm{U <: VoidFraction} <: VoidFraction
    upflow::U
end
FallingFilm(; upflow::VoidFraction = RouhaniAxelsson()) = FallingFilm(upflow)

"""
    BhagwatGhajar(; Re_t = 1000)

Bhagwat & Ghajar (2014, Int. J. Multiphase Flow 59, 186–205) drift-flux void fraction, see
[`VoidFraction`](@ref): `α = U_sg/(C_o U_m + U_gm)` (their Eq. 1), the distribution parameter `C_o`
(Eqs. 10–15: density ratio, two-phase Reynolds number `U_m ρl Dh/μl`, gas volumetric fraction,
smooth-wall Colebrook friction factor, quality, inclination, void fraction) and the drift velocity
`U_gm = (0.35 sin θ + 0.45 cos θ) √(g Dh Δρ/ρl) (1 − α)^0.5 C₂ C₃ C₄` (Eqs. 16–20). The inclination
`θ` follows the flow direction (`sin θ = flow.dir`: vertical up-flow +90°, down-flow −90°, where
the drift holds the vapour back); `Dh = flow.Dh`; `C₁` (Eq. 11) 0.4 for a flat channel (a plate
gap `flow.b` given: rectangular) and 0.2 for a pipe. Implicit in `α` (both `C_o` and `U_gm` depend
on it): bracketed on [0, 1], then Newton steps (exact derivatives for AD). At `x = 1` the model
gives `α = 1/C_o < 1` below `Re_tp ≈ 2×10⁴` (their Section 4.3).

`Re_t`: the Reynolds number of the laminar–turbulent blend of `C_o` (1000 in the paper: `C_o → 2`,
a parabolic pipe profile, well below it). Chevron channels mix from Re ≈ 100–400 (single phase,
Focke and Martin), where no parabolic profile develops; `BhagwatGhajar(Re_t = 200)` is a plate
variant (our assumption, a cross-check, not a published model).
"""
struct BhagwatGhajar <: VoidFraction
    Re_t::Float64
end
BhagwatGhajar(; Re_t = 1000.0) = BhagwatGhajar(Re_t)

"Flow context of upward flow without channel geometry (the default of the six-argument forms)."
const UPFLOW = (dir = 1, b = NaN, ϕ = NaN, Dh = NaN)
"""
    plate_flow(phx, dir) -> NamedTuple

Flow context of a plate heat exchanger's channels for [`void_fraction`](@ref): direction `dir`
(+1 upward, −1 downward), gap `b`, enlargement factor `ϕ` and hydraulic diameter `Dh = 2b` (as in
the plate correlations).
"""
plate_flow(phx::PlateHeatExchanger, dir) = (dir = dir, b = phx.b, ϕ = phx.ϕ, Dh = 2phx.b)
"""
    line_flow(l::RefrigerantLine, dir = 1) -> NamedTuple

Flow context of a refrigerant line for [`void_fraction`](@ref): direction `dir` (+1 upward, as the
lines have always been taken, −1 downward, 0 horizontal) and the inner diameter as `Dh`.
"""
line_flow(l, dir = 1) = (dir = dir, b = NaN, ϕ = NaN, Dh = l.D)

"""
    corrugation_froude(G, x, ρl, ρv, b) -> Fr

Corrugation Froude number of Buscher (2021): centrifugal over buoyancy force in a cross-corrugated
channel, `c²/(g R)`, `c` the homogeneous mixture velocity and `R ≈ 2a` the radius of the curved
flow path (`a` the corrugation depth, here the gap `b`). Below 1 buoyancy dominates.
"""
function corrugation_froude(G, x, ρl, ρv, b)
    c = G * (x / ρv + (1 - x) / ρl)
    return c^2 / (9.81 * 2b)
end

"""
    void_fraction(model, x, sat, G, flow)
    void_fraction(model, x, ρl, ρv, G, σ)

Void fraction (vapour share of the flow area) at the quality `x`; arguments: [`VoidFraction`](@ref).
"""
void_fraction(m::VoidFraction, x, ρl, ρv, G, σ) = void_fraction(m, x, (ρl, ρv, σ, NaN), G, UPFLOW)
void_fraction(::Homogeneous, x, sat::Tuple, G, flow) = x / (x + (1 - x) * sat[2] / sat[1])
void_fraction(::Zivi, x, sat::Tuple, G, flow) = x / (x + (1 - x) * (sat[2] / sat[1])^(2/3))
function void_fraction(m::RouhaniAxelsson, x, sat::Tuple, G, flow)
    ρl, ρv, σ = sat[1], sat[2], sat[3]
    s = m.directional ? sign(flow.dir) : 1
    drift = 1.18 * (1 - x) * (9.81 * σ * (ρl - ρv))^(1/4) / (G * sqrt(ρl))
    D = (1 + 0.12 * (1 - x)) * (x / ρv + (1 - x) / ρl) + s * drift
    s < 0 && (D = max(D, x / ρv + 1e-3 * (1 - x) / ρl))     # down-flow: at most ≈ all vapour
    return (x / ρv) / D
end
function void_fraction(m::FallingFilm, x, sat::Tuple, G, flow)
    flow.dir < 0 || return void_fraction(m.upflow, x, sat, G, flow)
    ρl, ρv, μl = sat[1], sat[2], sat[4]
    Γ = G * (1 - x) * flow.b / (2flow.ϕ)
    δ = cbrt(3μl * Γ / (ρl * (ρl - ρv) * 9.81))
    return max(1 - 2flow.ϕ * δ / flow.b, void_fraction(Homogeneous(), x, sat, G, flow))
end

function void_fraction(m::BhagwatGhajar, x, sat::Tuple, G, flow)
    ρl, ρv, σ, μl = sat
    (x ≤ 0 || G ≤ 0) && return zero(x * ρl * G)
    g, Dh = 9.81, flow.Dh
    sθ = clamp(float(flow.dir), -1.0, 1.0)
    cθ = sqrt(1 - sθ^2)
    r = ρv / ρl
    Usg, Usl = G * x / ρv, G * (1 - x) / ρl
    Um = Usg + Usl
    β = Usg / Um
    Re = Um * ρl * Dh / μl                                             # Eq. 14
    # 0° ≥ θ ≥ −50° at a low gas Froude number (Eq. 8): C_o,1 = 0 and a negative drift (Eqs. 12, 20)
    low_down = -sind(50) ≤ sθ ≤ 0 && sqrt(ρv / (ρl - ρv)) * Usg / sqrt(g * Dh * cθ) ≤ 0.1
    C1 = isfinite(flow.b) ? 0.4 : 0.2
    Co1 = low_down ? zero(β) : (C1 - C1 * sqrt(r)) * ((2.6 - β)^0.15 - sqrt(_fanning_smooth(Re))) * (1 - x)^1.5  # Eq. 11
    μr = μl / 1e-3
    C2 = μr > 10 ? (0.434 / log10(μr))^0.15 : one(μr)                  # Eq. 17
    La = sqrt(σ / (g * (ρl - ρv))) / Dh
    C3 = La < 0.025 ? (La / 0.025)^0.9 : one(La)                      # Eq. 18
    C4 = low_down && sθ < 0 ? -1 : 1                                   # Eqs. 19, 20
    U0 = (0.35sθ + 0.45cθ) * sqrt(g * Dh * (ρl - ρv) / ρl) * C2 * C3 * C4   # Eq. 16 without (1 − α)^0.5
    A = (2 - r^2) / (1 + (Re / m.Re_t)^2)
    w = 1 / (1 + (m.Re_t / Re)^2)
    lq = log((1 + r^2 * cθ) / (1 + cθ)) / 5                           # ln of [√(…)]^(2/5)
    # Eq. 1 as h(α) = α (C_o(α) U_m + U_gm(α)) − U_sg = 0; h(0) < 0 ≤ h(1) (C_o(1) ≥ 1 ≥ β)
    h(α) = α * ((A + (exp((1 - α) * lq) + Co1) * w) * Um + U0 * sqrt(1 - α)) - Usg
    lo, hi = zero(β), one(β)
    for _ in 1:30
        mid = (lo + hi) / 2
        h(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    α = (lo + hi) / 2
    for _ in 1:2                                                      # Newton: AD derivatives of the root
        s1 = sqrt(1 - α)
        dh = (A + (exp((1 - α) * lq) * (1 - α * lq) + Co1) * w) * Um + U0 * (s1 - α / (2s1))
        α -= h(α) / dh
    end
    return α
end
# Fanning friction factor of a smooth pipe, Colebrook (1939) (Bhagwat–Ghajar's Eq. 13 with ε = 0):
# 1/√f = 4 log10(Re √f/1.256) by fixed point (a contraction), bounded below for very low Re
function _fanning_smooth(Re)
    y = 4 * log10(max(Re, 10) / 12.56)
    for _ in 1:8
        y = max(4 * log10(Re / (1.256 * y)), 0.5)
    end
    return 1 / y^2
end

# 8-point Gauss–Legendre on [0, 1]
const _GL8_NODES = (0.019855071751231856, 0.10166676129318664, 0.2372337950418355, 0.4082826787521751,
                    0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681)
const _GL8_WEIGHTS = (0.05061426814518813, 0.11119051722668724, 0.15685332293894363, 0.18134189168918100,
                      0.18134189168918100, 0.15685332293894363, 0.11119051722668724, 0.05061426814518813)

"""
    twophase_density(model, r, p, x1, x2, G) -> ρ̄ [kg/m³]

Mean density of a two-phase zone at the pressure `p` whose quality varies linearly from `x1` to
`x2` along it (8-point Gauss–Legendre), void fraction from `model` ([`VoidFraction`](@ref)) at the
mass flux `G`. Saturated densities at `p` (a blend's glide is not resolved).
"""
twophase_density(model::VoidFraction, r::AbstractRefrigerant, p, x1, x2, G, flow = UPFLOW) =
    twophase_density(model, saturation_props(model, r, p), x1, x2, G, flow)

"""
    saturation_props(model::VoidFraction, r, p) -> (ρl, ρv, σ, μl)

Saturated densities at the pressure `p`, and the surface tension and liquid viscosity where the void
model needs them (zero otherwise): computed once per pressure and passed to
`twophase_density(model, sat, x1, x2, G, flow)` for every zone at that pressure.
"""
saturation_props(model::VoidFraction, r::AbstractRefrigerant, p) =
    (ρ_bubble(r, p), ρ_dew(r, p), _void_σ(model, r, p), _void_μ(model, r, p))
_void_σ(::Union{RouhaniAxelsson, BhagwatGhajar}, r, p) = surface_tension(r, p)
_void_σ(m::FallingFilm, r, p) = _void_σ(m.upflow, r, p)
_void_σ(::VoidFraction, r, p) = zero(p)
_void_μ(::Union{FallingFilm, BhagwatGhajar}, r, p) = μ_bubble(r, p)
_void_μ(::VoidFraction, r, p) = zero(p)

function twophase_density(model::VoidFraction, sat::Tuple, x1, x2, G, flow = UPFLOW)
    return sum(_GL8_WEIGHTS[i] * _twophase_ρ(model, x1 + (x2 - x1) * _GL8_NODES[i], sat, G, flow) for i in 1:8)
end
# homogeneous: closed form, ρ̄ = ln(v₂/v₁)/((x₂ − x₁)(1/ρv − 1/ρl)), v = x/ρv + (1 − x)/ρl (the
# quadrature misses it by 1 % from x = 0 at evaporating pressures: ρ peaks there)
function twophase_density(::Homogeneous, sat::Tuple, x1, x2, G, flow = UPFLOW)
    ρl, ρv = sat[1], sat[2]
    v1, v2 = x1 / ρv + (1 - x1) / ρl, x2 / ρv + (1 - x2) / ρl
    abs(x2 - x1) < 1e-6 && return 2 / (v1 + v2)
    return log(v2 / v1) / ((x2 - x1) * (1 / ρv - 1 / ρl))
end
function _twophase_ρ(model, x, sat::Tuple, G, flow)
    α = void_fraction(model, x, sat, G, flow)
    return α * sat[2] + (1 - α) * sat[1]
end
_twophase_ρ(model, x, ρl, ρv, G, σ) = _twophase_ρ(model, x, (ρl, ρv, σ, NaN), G, UPFLOW)

"Refrigerant-side volume of a plate heat exchanger [m³]: `(np − 1)/2` channels of `b W L` (ports excluded)."
channel_volume(phx::PlateHeatExchanger) = (phx.np - 1) / 2 * phx.b * phx.W * phx.L

"""
    PlatePorts(; d = 0.02, t = 0.0004)

Port columns of a brazed plate heat exchanger on the refrigerant side: two ports (inlet, outlet) of
diameter `d` through the stack of `np` plates of pitch `b + t` (`t` plate thickness).
"""
Base.@kwdef struct PlatePorts{T <: Real}
    d::T = 0.02
    t::T = 0.0004
end
port_volume(pp::PlatePorts, phx::PlateHeatExchanger) = π / 4 * pp.d^2 * phx.np * (phx.b + pp.t)
"""
    port_flow(pp::PlatePorts, m) -> (G, flow)

Mass flux and flow context of a port column for [`void_fraction`](@ref): horizontal (the columns
run through the plate stack, normal to the plates), `Dh` the port diameter, the mass flux at the
port mouth (all the flow; it falls to zero along the column as the channels take it). Not the
channels' direction: in a down-flow condenser a drift model holds vapour stagnant in the channels
as `x → 0⁺` (Bhagwat–Ghajar: α ≈ 0.9 at G ≈ 5), which in the outlet port made the inventory jump
as the outlet turned two-phase.
"""
port_flow(pp::PlatePorts, m) = (m / (π / 4 * pp.d^2), (dir = 0, b = NaN, ϕ = NaN, Dh = pp.d))

"""
    RefrigerantLine(L, D)

A line of length `L` and inner diameter `D` [m].
"""
struct RefrigerantLine{T <: Real}
    L::T
    D::T
end
line_volume(l::RefrigerantLine) = π / 4 * l.D^2 * l.L
line_mass_flux(l::RefrigerantLine, m) = m / (π / 4 * l.D^2)

"""
    Piping(; liquid, twophase, suction, discharge, V_extra = 5e-5)

Lines of a packaged unit ([`RefrigerantLine`](@ref)): liquid (condenser → valve, saturated or
subcooled liquid), two-phase (valve → evaporator, at the evaporator inlet quality), suction
(evaporator → compressor, vapour at the suction state), discharge (compressor → condenser);
`V_extra`: liquid-side components (filter drier, sight glass) [m³]. Defaults: an indoor brine/water
unit of ≈ 6 kW, 3/8″ liquid (ID 7.9 mm, 1 m), 3/8″ two-phase (0.3 m), 5/8″ suction (ID 14 mm, 1 m),
1/2″ discharge (ID 10.9 mm, 0.7 m): assumptions, not data.
"""
Base.@kwdef struct Piping{T <: Real}
    liquid::RefrigerantLine{T} = RefrigerantLine(1.0, 0.0079)
    twophase::RefrigerantLine{T} = RefrigerantLine(0.3, 0.0079)
    suction::RefrigerantLine{T} = RefrigerantLine(1.0, 0.014)
    discharge::RefrigerantLine{T} = RefrigerantLine(0.7, 0.0109)
    V_extra::T = 5e-5
end

"""
    OilCharge(; V_oil = 1.0e-3, ρ_oil = 960.0, w = 0.10, solubility = ConstantSolubility(w),
              lubricant = Lubricant(), ΔT_sump = 15.0)

Refrigerant dissolved in the compressor oil: oil volume `V_oil` [m³] and density `ρ_oil`; the
refrigerant mass fraction w of the oil–refrigerant liquid from `solubility` ([`OilSolubility`](@ref):
[`ConstantSolubility`](@ref), [`FloryHuggins`](@ref) with the oil `lubricant`) at the suction
pressure and the sump temperature, the suction gas temperature + `ΔT_sump` (low-side shell: the sump
is warmer than the suction gas, cooler than the motor; assumption); dissolved mass `m_oil w/(1 − w)`.
Default: a constant `w` ≈ 10 % (R290 in POE VG68 sampled in running scroll compressors; 11 % in a
rotary-compressor study, 5–60 % over the literature, with the oil, pressure and sump temperature).
`V_oil`: a small scroll (≈ 1 L).
"""
struct OilCharge{T <: Real, S <: OilSolubility, L <: Lubricant}
    V_oil::T
    ρ_oil::T
    solubility::S
    lubricant::L
    ΔT_sump::T
end
function OilCharge(; V_oil = 1.0e-3, ρ_oil = 960.0, w = 0.10, solubility::OilSolubility = ConstantSolubility(float(w)),
                   lubricant::Lubricant = Lubricant(), ΔT_sump = 15.0)
    V, ρ, ΔT = promote(float(V_oil), float(ρ_oil), float(ΔT_sump))
    return OilCharge(V, ρ, solubility, lubricant, ΔT)
end
oil_mass(o::OilCharge) = o.ρ_oil * o.V_oil

"""
    dissolved_mass(o::OilCharge, refrigerant, p, T_suc) -> kg

Refrigerant dissolved in the oil at the suction pressure `p` and gas temperature `T_suc` (the sump at
`T_suc + o.ΔT_sump`): `m_oil w/(1 − w)` with w from [`dissolved_fraction`](@ref).
`dissolved_mass(o)`: the constant-fraction model's, without a state.
"""
function dissolved_mass(o::OilCharge, r, p, T_suc)
    w = dissolved_fraction(o.solubility, r, o.lubricant, p, T_suc + o.ΔT_sump)
    return oil_mass(o) * w / (1 - w)
end
dissolved_mass(o::OilCharge{<:Real, <:ConstantSolubility}) = oil_mass(o) * o.solubility.w / (1 - o.solubility.w)

"""
    CompressorCharge(; V_shell = 2.5e-3, oil = OilCharge())

Low-side scroll: free gas volume `V_shell` [m³] at the suction state (a small scroll ≈ 2–3 L,
assumption), and the refrigerant dissolved in the oil ([`OilCharge`](@ref)).
"""
Base.@kwdef struct CompressorCharge{T <: Real, O <: OilCharge}
    V_shell::T = 2.5e-3
    oil::O = OilCharge()
end

"""
    ChargeModel(; void = BhagwatGhajar(), ports = PlatePorts(), piping = Piping(),
                compressor = CompressorCharge(), scale = 0.1)

The refrigerant inventory of a cycle whose charge is an input ([`ChargeBalance`](@ref)): void
fraction, plate ports, lines and compressor, and the mass scale [kg] of the charge residuals. The
evaporator reports its channels and ports with the two-phase and suction lines and the compressor
shell gas (all at its states), the condenser its own with the discharge and liquid lines.
"""
Base.@kwdef struct ChargeModel{V <: VoidFraction, T <: Real, C <: CompressorCharge}
    void::V = BhagwatGhajar()
    ports::PlatePorts{T} = PlatePorts()
    piping::Piping{T} = Piping()
    compressor::C = CompressorCharge()
    scale::T = 0.1
end

# smooth positive part, (y + √(y² + ε²))/2: ≥ 0, ≈ max(y, 0) away from |y| ≲ ε; sp(y) − sp(−y) = y
_smoothplus(y, ε) = (y + sqrt(y^2 + ε^2)) / 2

"""
    charge_limits(; LFL = 0.038) -> NamedTuple

Charge thresholds of IEC 60335-2-40 for a flammable refrigerant of lower flammability limit `LFL`
[kg/m³] (R290: 0.038): `m1 = 4 m³ × LFL` (below: no room requirement, 152 g for R290),
`m2 = 26 m³ × LFL` (988 g), `m3 = 130 m³ × LFL` (4.94 kg). Between m1 and the edition's limit, the
room has to be large enough: [`min_room_area`](@ref).
"""
charge_limits(; LFL = 0.038) = (m1 = 4LFL, m2 = 26LFL, m3 = 130LFL)

"""
    min_room_area(m; LFL = 0.038, h0 = 0.6) -> A [m²]

Minimum floor area of an unventilated room for the charge `m` [kg], from
`m_max = 2.5 LFL^(5/4) h0 √A` (IEC 60335-2-40 Annex GG up to edition 6, EN 378-1 Annex C), `h0`
the release height (0.6 m floor-standing, 1.8 wall, 2.2 ceiling). Edition 7 (2022) adds
alternatives (enhanced tightness, ventilation) not modelled here.
"""
min_room_area(m; LFL = 0.038, h0 = 0.6) = (m / (2.5 * LFL^(5/4) * h0))^2
