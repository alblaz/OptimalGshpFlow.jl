#=
Refrigerant charge (heat pump item 7): the refrigerant mass of a solved cycle, as post-processing
(the charge does not enter the solution). Sum over the zones of the two plate heat exchangers
(refrigerant channels and ports), the lines, the compressor shell and the oil.

Two-phase zones: mean density ρ̄ = ∫ [α ρ_v + (1 − α) ρ_l] over the zone, the quality varying
linearly along it (uniform heat flux), α from a void-fraction model ([`VoidFraction`](@ref)).
The void fraction sets most of the uncertainty: at the low mass fluxes of plate channels
(G ≈ 5–10 kg/(m² s) at the design point) the drift-flux model gives a mean density several times the homogeneous one.
=#

"""
    VoidFraction

Void-fraction model of a two-phase flow: `void_fraction(model, x, ρl, ρv, G, σ)` (quality `x`,
saturated densities, mass flux `G` [kg/(m² s)], surface tension `σ` [N/m]).
- [`Homogeneous`](@ref): no slip (the lowest charge);
- [`Zivi`](@ref): slip ratio `(ρl/ρv)^(1/3)` (minimum entropy production);
- [`RouhaniAxelsson`](@ref): drift flux (Rouhani & Axelsson 1970, the usual model of charge
  studies); depends on `G` and `σ`.
"""
abstract type VoidFraction end
"Homogeneous void fraction (no slip), see [`VoidFraction`](@ref)."
struct Homogeneous <: VoidFraction end
"Zivi (1964) void fraction, slip ratio `(ρl/ρv)^(1/3)`, see [`VoidFraction`](@ref)."
struct Zivi <: VoidFraction end
"Rouhani–Axelsson (1970) drift-flux void fraction, see [`VoidFraction`](@ref)."
struct RouhaniAxelsson <: VoidFraction end

void_fraction(::Homogeneous, x, ρl, ρv, G, σ) = x / (x + (1 - x) * ρv / ρl)
void_fraction(::Zivi, x, ρl, ρv, G, σ) = x / (x + (1 - x) * (ρv / ρl)^(2/3))
function void_fraction(::RouhaniAxelsson, x, ρl, ρv, G, σ)
    g = 9.81
    drift = 1.18 * (1 - x) * (g * σ * (ρl - ρv))^(1/4) / (G * sqrt(ρl))
    return (x / ρv) / ((1 + 0.12 * (1 - x)) * (x / ρv + (1 - x) / ρl) + drift)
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
function twophase_density(model::VoidFraction, r::AbstractRefrigerant, p, x1, x2, G)
    ρl, ρv, σ = ρ_bubble(r, p), ρ_dew(r, p), surface_tension(r, p)
    return sum(_GL8_WEIGHTS[i] * _twophase_ρ(model, x1 + (x2 - x1) * _GL8_NODES[i], ρl, ρv, G, σ) for i in 1:8)
end
# homogeneous: closed form, ρ̄ = ln(v₂/v₁)/((x₂ − x₁)(1/ρv − 1/ρl)), v = x/ρv + (1 − x)/ρl (the
# quadrature misses it by 1 % from x = 0 at evaporating pressures: ρ peaks there)
function twophase_density(::Homogeneous, r::AbstractRefrigerant, p, x1, x2, G)
    ρl, ρv = ρ_bubble(r, p), ρ_dew(r, p)
    v1, v2 = x1 / ρv + (1 - x1) / ρl, x2 / ρv + (1 - x2) / ρl
    abs(x2 - x1) < 1e-6 && return 2 / (v1 + v2)
    return log(v2 / v1) / ((x2 - x1) * (1 / ρv - 1 / ρl))
end
function _twophase_ρ(model, x, ρl, ρv, G, σ)
    α = void_fraction(model, x, ρl, ρv, G, σ)
    return α * ρv + (1 - α) * ρl
end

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
    OilCharge(; V_oil = 1.0e-3, ρ_oil = 960.0, w = 0.10)

Refrigerant dissolved in the compressor oil: oil volume `V_oil` [m³] and density `ρ_oil`, mass
fraction `w` of refrigerant in the oil–refrigerant mixture (dissolved mass `m_oil w/(1 − w)`).
Default `w`: ≈ 10 % of R290 in POE VG68 sampled in running scroll compressors (Copeland's R290
scrolls use POE); 11 % in a rotary-compressor study, 5–60 % over the literature (oil, pressure and
sump temperature): the least certain term of the inventory. `V_oil`: a small scroll (≈ 1 L).
"""
Base.@kwdef struct OilCharge{T <: Real}
    V_oil::T = 1.0e-3
    ρ_oil::T = 960.0
    w::T = 0.10
end
dissolved_mass(o::OilCharge) = o.ρ_oil * o.V_oil * o.w / (1 - o.w)

"""
    CompressorCharge(; V_shell = 2.5e-3, oil = OilCharge())

Low-side scroll: free gas volume `V_shell` [m³] at the suction state (a small scroll ≈ 2–3 L,
assumption), and the refrigerant dissolved in the oil ([`OilCharge`](@ref)).
"""
Base.@kwdef struct CompressorCharge{T <: Real}
    V_shell::T = 2.5e-3
    oil::OilCharge{T} = OilCharge()
end

"""
    refrigerant_charge(S, u; void = RouhaniAxelsson(), ports = PlatePorts(), piping = Piping(),
                       compressor = CompressorCharge()) -> NamedTuple

Refrigerant mass [kg] of a solved closed cycle `S` ([`heatpump_cycle`](@ref)) at `u`, by part:
- `evaporator`: `twophase` (quality from the inlet to 1), `superheat` (vapour at the mean of the dew
  point and the outlet), `ports` (inlet two-phase at the inlet quality, outlet vapour), `volume`;
- `condenser`: `desuperheat` (vapour at the mean of discharge and dew densities), `condensation`
  (quality 1 → 0), `subcooling` (liquid), `ports` (inlet vapour, outlet liquid), `volume`;
- `lines`: `liquid` (with `V_extra`), `twophase`, `suction`, `discharge`;
- `compressor`: `shell` (gas at the suction state), `oil` (dissolved);
- `total`.
Zone lengths from the solution (area fractions, uniform channels); two-phase densities from
[`twophase_density`](@ref) with `void` at the channel (or line) mass flux. Post-processing only.
"""
function refrigerant_charge(S, u; void::VoidFraction = RouhaniAxelsson(), ports::PlatePorts = PlatePorts(),
                            piping::Piping = Piping(), compressor::CompressorCharge = CompressorCharge())
    (; evaporator, condenser) = S.components
    r = evaporator.refrigerant
    ph = physical(S, u)
    n = ph.nodes
    m, pe, pc = n.m, n.p_suc, n.pc
    # evaporator: inlet quality from the liquid enthalpy, superheat zone vapour
    ephx = evaporator.plateheatexchanger
    hl_e, hv_e = h_bubble(r, pe), h_dew(r, pe)
    x_in = (n.h_liq - hl_e) / (hv_e - hl_e)
    xs = ph.evaporator.xs
    Ve, Vpe = channel_volume(ephx), port_volume(ports, ephx)
    ρv_e = ρ_dew(r, pe)
    ρ_suc = ρ_pT(r, pe, n.T_suc; phase = :vapor)
    ρ_in = twophase_density(void, r, pe, x_in, x_in, channel_mass_flux(ephx, m))
    ev = (twophase = xs * Ve * twophase_density(void, r, pe, x_in, one(x_in), channel_mass_flux(ephx, m)),
          superheat = (1 - xs) * Ve * (ρv_e + ρ_suc) / 2,
          ports = Vpe * (ρ_in + ρ_suc))
    # condenser: desuperheating, condensation, subcooling (area fractions xd, (1 − xd)(1 − ysub), (1 − xd) ysub)
    cphx = condenser.plateheatexchanger
    Vc, Vpc = channel_volume(cphx), port_volume(ports, cphx)
    xd = ph.condenser.xd
    ysub = _ysub(ph.condenser)
    Tdis = vapour_T_ph(r, pc, n.h_dis)
    ρ_dis = ρ_pT(r, pc, Tdis; phase = :vapor)
    ρl_c = ρ_bubble(r, pc)
    cd = (desuperheat = xd * Vc * (ρ_dis + ρ_dew(r, pc)) / 2,
          condensation = (1 - xd) * (1 - ysub) * Vc * twophase_density(void, r, pc, one(xd), zero(xd), channel_mass_flux(cphx, m)),
          subcooling = (1 - xd) * ysub * Vc * ρl_c,
          ports = Vpc * (ρ_dis + ρl_c))
    # lines
    tp = piping.twophase
    ln = (liquid = (line_volume(piping.liquid) + piping.V_extra) * ρl_c,
          twophase = line_volume(tp) * twophase_density(void, r, pe, x_in, x_in, line_mass_flux(tp, m)),
          suction = line_volume(piping.suction) * ρ_suc,
          discharge = line_volume(piping.discharge) * ρ_dis)
    cp = (shell = compressor.V_shell * ρ_suc, oil = dissolved_mass(compressor.oil))
    total = sum(ev) + sum(cd) + sum(ln) + sum(cp)
    return (evaporator = (ev..., volume = Ve + 2Vpe), condenser = (cd..., volume = Vc + 2Vpc), lines = ln, compressor = cp,
            total = total)
end
_ysub(x) = haskey(x, :ysub) ? x.ysub : zero(x.xd)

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
