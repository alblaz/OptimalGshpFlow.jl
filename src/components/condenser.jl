#=
Condenser as a component (step 9c): plate condenser, refrigerant against water in counter-flow.
Two zones along the refrigerant: desuperheating (vapour from the compressor discharge to the dew
point), condensation (dew point to saturated liquid) and, with `ΔTsub > 0`, subcooling (liquid to
`T_bubble − ΔTsub`). ε-NTU in each zone, as the evaporator.
=#

"""
    Condenser(; refrigerant, secondaryfluid, plateheatexchanger, Vs, Qscale,
              condensation = LongoJH(), ΔTsub = 0, secondary_htc = Wanniarachchi())

Moving-boundary plate condenser; the water (secondary fluid, volume flow `Vs`) flows against the
refrigerant. Two zones (desuperheating + condensation), the refrigerant leaving as saturated liquid,
or with `ΔTsub > 0` three: a subcooling zone at the outlet, the refrigerant leaving at
`T_bubble − ΔTsub` (enthalpy `h_bubble − cp_l ΔTsub`). The subcooling is an input: in a machine it
follows from the refrigerant charge (without a liquid receiver the surplus liquid floods the end of
the condenser), which the model does not track.

- Ports: `Tw_in`, `Tw_out` (water), `m` (refrigerant mass flow [kg/s]), `h_in` (refrigerant
  enthalpy at the inlet, the compressor discharge [J/kg]), `pc` (condensing pressure) and `h_out`
  (outlet enthalpy, saturated liquid: to the expansion valve). In a closed cycle `m` and `h_in`
  come from the compressor; standalone, fix them and leave `pc`, `h_out` free. Transforms of the
  refrigerant ports from [`CyclePorts`](@ref).
- Unknowns: `Qd`, `Qc` (duties of the desuperheating and condensation zones,
  `Linear(0, Qscale)`), `xd` (area fraction of the desuperheating zone, `Unit()`), `Tw_m` (water
  at the zone boundary); with subcooling also `Qs` (its duty), `ysub` (its share of the area after
  the desuperheating zone, `Unit()`: area fraction `(1 − xd) ysub`) and `Tw_s` (water at the
  boundary between condensation and subcooling).
- Residuals (W, scaled by `Qscale`): in each zone the refrigerant balance, the water balance and
  the counter-flow ε-NTU relation ([`effectiveness_counterflow`](@ref); desuperheating with the
  capacity ratio of the vapour, condensation with `φ` for the glide of a blend); and
  `h_out − h_bubble(pc)` (scaled by the latent heat; `h_bubble − cp_l ΔTsub` with subcooling, and
  the three relations of the subcooling zone: liquid capacity `m cp_l`, liquid side Wanniarachchi).
- U values: condensation [`condensation_htc`](@ref) (`condensation`, default [`LongoJH`](@ref),
  over the zone length) in series with the water (`secondary_htc`, a [`PlateHeatTransfer`](@ref):
  default [`Wanniarachchi`](@ref), [`LongoWater`](@ref) for the plate of [`longo_plate`](@ref));
  desuperheating: vapour (Wanniarachchi) and water. No refrigerant pressure drop.

Guess: `guess(cond; Qd, Qc, Tw_m, xd = 0.2)` (with subcooling also `Qs`, `Tw_s`, `ysub = 0.1`); the nodes `pc` (e.g. the dew pressure at the
expected condensing temperature) and `h_out` (`h_bubble(pc)`) are guessed with the other nodes.
Post-processing: [`condenser_zones`](@ref).
"""
struct Condenser{R <: AbstractRefrigerant, P <: PlateHeatExchanger, T <: Real, S <: SecondaryFluid,
                 M <: CondensationModel, X <: CyclePorts, U <: Union{Nothing, T}, W <: PlateHeatTransfer,
                 CH <: Union{Nothing, ChargeModel}} <: AbstractComponent
    refrigerant::R
    secondaryfluid::S
    plateheatexchanger::P
    Vs::T
    Qscale::T
    condensation::M
    cycleports::X
    ΔTsub::U                # subcooling at the outlet [K]; nothing: saturated liquid (two zones)
    secondary_htc::W        # heat-transfer correlation of the water side
    charge::CH              # nothing, or a ChargeModel: outlet state an unknown, held mass a port `M` (charge as an input)
end

function Condenser(; refrigerant, secondaryfluid, plateheatexchanger, Vs, Qscale, condensation::CondensationModel = LongoJH(),
                   ΔTsub = 0, secondary_htc::PlateHeatTransfer = Wanniarachchi())
    Vs, Qscale = promote(float(Vs), float(Qscale))
    ΔTsub < 0 && throw(ArgumentError("Condenser: ΔTsub must be ≥ 0"))
    sub = iszero(ΔTsub) ? nothing : convert(typeof(Vs), ΔTsub)
    return Condenser(refrigerant, secondaryfluid, plateheatexchanger, Vs, Qscale, condensation, CyclePorts(refrigerant), sub,
                     secondary_htc, nothing)
end

"""
    with_charge(c::Condenser, model::ChargeModel; ε = 0.05)

The same condenser for a cycle whose charge is an input ([`ChargeBalance`](@ref)): the outlet state
is an unknown `y` [K], outlet enthalpy `h_bubble − cp_l y`: subcooled liquid for y > 0
(`ΔTsub = sp(y)`, the subcooling zone explicit: duty `ṁ cp_l ΔTsub`, area from the counter-flow
ε-NTU inverted), flash gas for y < 0 (the condensation zone ends at the quality
`x_out = cp_l sp(−y)/(h_dew − h_bubble)`), with the smooth positive part `sp(y) = (y + √(y² + ε²))/2`
(ε [K]): `ΔTsub x_out ≈ 0`, no regime switch. The held refrigerant mass is a port `M` (residual
`M − held_charge`). A fixed `ΔTsub` is dropped.
"""
function with_charge(c::Condenser, model::ChargeModel; ε = 0.05)
    return Condenser(c.refrigerant, c.secondaryfluid, c.plateheatexchanger, c.Vs, c.Qscale, c.condensation, c.cycleports,
                     convert(typeof(c.Vs), ε), c.secondary_htc, model)
end
with_charge(c::Condenser, ::Nothing) = c

function unknowns(c::Condenser)
    Q = Linear(0, c.Qscale)
    return (Qd = Q, Qc = Q, xd = Unit(), Tw_m = Free(), _subcooling_unknowns(c.charge, c.ΔTsub, Q)...)
end
# with a charge model the `ΔTsub` field holds the smoothing ε of the outlet state y
_subcooling_unknowns(::Nothing, ΔTsub, Q) = _subcooling_unknowns(ΔTsub, Q)
_subcooling_unknowns(::ChargeModel, ε, Q) = (y = Free(),)
_subcooling_unknowns(::Nothing, Q) = (;)
_subcooling_unknowns(::Real, Q) = (Qs = Q, ysub = Unit(), Tw_s = Free())

# outlet enthalpy: saturated liquid, or subcooled by ΔTsub (liquid cp at the bubble point)
_outlet_enthalpy(::Nothing, r, pc, hb) = hb
_outlet_enthalpy(ΔTsub::Real, r, pc, hb) = hb - cp_bubble(r, pc) * ΔTsub
function ports(c::Condenser)
    cp = c.cycleports
    return (Tw_in = Free(), Tw_out = Free(), m = cp.m, h_in = cp.h, pc = cp.p, h_out = cp.h, _charge_port(c.charge)...)
end
residual_scales(c::Condenser) = (ntuple(_ -> c.Qscale, 6)..., c.cycleports.hscale, _condenser_extra_scales(c.charge, c)...)
_condenser_extra_scales(::Nothing, c) = _subcooling_scales(c.ΔTsub, c.Qscale)
_condenser_extra_scales(m::ChargeModel, c) = (m.scale,)
_subcooling_scales(::Nothing, Q) = ()
_subcooling_scales(::Real, Q) = (Q, Q, Q)

guess(c::Condenser; Qd, Qc, Tw_m, xd = 0.2, kw...) = (Qd = Qd, Qc = Qc, xd = xd, Tw_m = Tw_m, _condenser_guess(c.charge, c.ΔTsub; kw...)...)
_condenser_guess(::Nothing, ΔTsub; kw...) = _subcooling_guess(ΔTsub; kw...)
_condenser_guess(::ChargeModel, ε; y = 2.0, kw...) = (y = y,)
_subcooling_guess(::Nothing; kw...) = (;)
_subcooling_guess(::Real; Qs, Tw_s, ysub = 0.1) = (Qs = Qs, ysub = ysub, Tw_s = Tw_s)

"""
    vapour_T_ph(r, p, h) -> T

Temperature of superheated vapour at pressure `p` and enthalpy `h` (≥ the dew enthalpy): Newton in
T on `h_pT(…; phase = :vapor)` from the dew point (no flash; four steps, quadratic convergence).
"""
function vapour_T_ph(r::AbstractRefrigerant, p, h)
    Td = T_dew(r, p)
    T = Td + (h - h_dew(r, p)) / cp_dew(r, p)
    for _ in 1:4
        T -= (h_pT(r, p, T; phase = :vapor) - h) / cp_pT(r, p, T; phase = :vapor)
        T = max(T, Td)
    end
    return T
end
# pure fluid with Clapeyron: the (T, v) flash (≈ 5 against 27 µs), linear in h below the dew point
vapour_T_ph(r::ClapeyronRefrigerant{<:Any, <:Any, <:Any, Pure}, p, h) = vapour_Tv_flash(r, p, h, :h; n = 5)[1]

# zone quantities shared by the residuals and the post-processing
function _condenser_zones(c::Condenser, x, p)
    r, sf, phx = c.refrigerant, c.secondaryfluid, c.plateheatexchanger
    pc, m = p.pc, p.m
    sat = saturated_props(r, pc)
    Td, Tb, hd, hb = sat.Td, sat.Tb, sat.hd, sat.hb
    Tdis = vapour_T_ph(r, pc, p.h_in)
    wprops(T) = (sf.ρ(T), sf.μ(T), sf.λ(T), sf.cp(T))
    sub = _subcooling_zone(c.charge, c.ΔTsub, c, x, p, sat, wprops)
    # condensation zone: water from Tw_ci (Tw_in, or Tw_s after the subcooling zone) to Tw_m
    Tw_ci, fc = sub.Tw_ci, sub.fc
    Twc = (Tw_ci + x.Tw_m) / 2
    Cwc = sf.ρ(Twc) * sf.cp(Twc) * c.Vs
    hwc = h_plate(c.secondary_htc, c.Vs, phx, wprops(Twc))
    Ac = phx.A * (1 - x.xd) * fc
    q = max(abs(x.Qc), 1e-3 * c.Qscale) / Ac
    hrc = condensation_htc(c.condensation, r, phx, m, pc, one(q), sub.x_out, q; L = (1 - x.xd) * fc * phx.L).h
    Uc = inv(inv(hwc) + inv(hrc))
    NTUc = Uc * Ac / Cwc
    φc = Cwc * (Td - Tb) / (m * (hd - hb))                  # glide of a blend (0 for a pure fluid)
    εc = effectiveness_counterflow(NTUc, zero(NTUc), φc)
    # desuperheating zone: water from Tw_m to Tw_out, vapour from Tdis to Td
    Twd = (x.Tw_m + p.Tw_out) / 2
    Cwd = sf.ρ(Twd) * sf.cp(Twd) * c.Vs
    hwd = h_plate(c.secondary_htc, c.Vs, phx, wprops(Twd))
    Tv = (Tdis + Td) / 2
    vprops = vapour_props_pT(r, pc, Tv)
    hrd = h_platehex_wanniarachchi(m / vprops[1], phx, vprops)
    Ud = inv(inv(hwd) + inv(hrd))
    NTUd = Ud * phx.A * x.xd / Cwd
    Crd = m * (p.h_in - hd) / max(Tdis - Td, 1e-6)        # mean vapour capacity
    εd = effectiveness_counterflow(NTUd, zero(NTUd), Cwd / Crd)
    return (Td = Td, Tb = Tb, hd = hd, hb = hb, Tdis = Tdis, h_out = sub.h_out, T_out = sub.T_out, Tw_ci = Tw_ci,
            hc_end = hb + sub.x_out * (hd - hb), x_out = sub.x_out, ysub = sub.ysub,
            condensation = (U = Uc, h_ref = hrc, h_water = hwc, Cw = Cwc, NTU = NTUc, φ = φc, ε = εc),
            desuperheat = (U = Ud, h_ref = hrd, h_water = hwd, Cw = Cwd, Cref = Crd, NTU = NTUd, ε = εd),
            subcooling = sub.zone)
end

# subcooling zone (counter-flow, liquid against the water entering at Tw_in): none, or its U value,
# capacities, NTU (water side) and effectiveness; fc is the share of the remaining area left to the
# condensation zone, Tw_ci the water temperature where it enters the condensation zone
_subcooling_zone(::Nothing, ΔTsub, c, x, p, sat, wprops) =
    (_subcooling_zone(ΔTsub, c, x, p, sat, wprops)..., x_out = zero(x.xd), ysub = _ysub(x))
_ysub(x) = haskey(x, :ysub) ? x.ysub : zero(x.xd)
_subcooling_zone(::Nothing, c, x, p, sat, wprops) = (Tw_ci = p.Tw_in, fc = one(x.xd), h_out = sat.hb, T_out = sat.Tb, zone = nothing)
function _subcooling_zone(ΔTsub::Real, c, x, p, sat, wprops)
    r, sf, phx, pc, m = c.refrigerant, c.secondaryfluid, c.plateheatexchanger, p.pc, p.m
    Tb, hb = sat.Tb, sat.hb
    ρl, μl, λl, cpl = sat.ρb, μ_bubble(r, pc), λ_bubble(r, pc), sat.cpb
    Tws = (p.Tw_in + x.Tw_s) / 2
    Cw = sf.ρ(Tws) * sf.cp(Tws) * c.Vs
    hw = h_plate(c.secondary_htc, c.Vs, phx, wprops(Tws))
    hl = h_platehex_wanniarachchi(m / ρl, phx, (ρl, μl, λl, cpl))
    U = inv(inv(hw) + inv(hl))
    Cl = m * cpl
    NTU = U * phx.A * (1 - x.xd) * x.ysub / Cw
    ε = effectiveness_counterflow(NTU, zero(NTU), Cw / Cl)
    return (Tw_ci = x.Tw_s, fc = 1 - x.ysub, h_out = hb - cpl * ΔTsub, T_out = Tb - ΔTsub,
            zone = (U = U, h_ref = hl, h_water = hw, Cw = Cw, Cref = Cl, NTU = NTU, ε = ε))
end

function residuals!(r, c::Condenser, x, p)
    z = _condenser_zones(c, x, p)
    zc, zd = z.condensation, z.desuperheat
    r[1] = p.m * (p.h_in - z.hd) - x.Qd                    # refrigerant, desuperheating
    r[2] = p.m * (z.hd - z.hc_end) - x.Qc                  # refrigerant, condensation (to the outlet quality: flash gas)
    r[3] = zd.Cw * (p.Tw_out - x.Tw_m) - x.Qd              # water, desuperheating zone
    r[4] = zc.Cw * (x.Tw_m - z.Tw_ci) - x.Qc               # water, condensation zone
    r[5] = zc.ε * zc.Cw * (z.Td - z.Tw_ci) - x.Qc          # ε-NTU, condensation (refrigerant enters at the dew point)
    r[6] = zd.ε * zd.Cw * (z.Tdis - x.Tw_m) - x.Qd         # ε-NTU, desuperheating
    r[7] = p.h_out - z.h_out                                # saturated (or subcooled) liquid at the outlet
    _condenser_extra_residuals!(r, c.charge, c, x, p, z)
    return nothing
end
_condenser_extra_residuals!(r, ::Nothing, c, x, p, z) = _subcooling_residuals!(r, z.subcooling, x, p, z)
_condenser_extra_residuals!(r, model::ChargeModel, c, x, p, z) = (r[8] = p.M - held_charge(c, x, p, z, model); nothing)
_subcooling_residuals!(r, ::Nothing, x, p, z) = nothing
function _subcooling_residuals!(r, s, x, p, z)
    r[8] = p.m * (z.hb - z.h_out) - x.Qs                    # refrigerant, subcooling
    r[9] = s.Cw * (x.Tw_s - p.Tw_in) - x.Qs                 # water, subcooling zone
    r[10] = s.ε * s.Cw * (z.Tb - p.Tw_in) - x.Qs            # ε-NTU, subcooling (liquid enters at the bubble point)
    return nothing
end

"""
    condenser_zones(c::Condenser, x, p) -> NamedTuple

Zone quantities of a solution (`x` physical unknowns, `p` port values): dew and bubble
temperatures `Td`, `Tb` and enthalpies at the condensing pressure, discharge temperature `Tdis`,
and per zone (`condensation`, `desuperheat`) the U value, the refrigerant- and water-side
coefficients, capacities, NTU and effectiveness. The refrigerant leaves at `hb` (saturated liquid).
"""
condenser_zones(c::Condenser, x, p) = _condenser_zones(c, x, p)

"""
    condenser_profiles(c::Condenser, x, p; n = 100) -> NamedTuple

Temperature profiles along the condenser from a solution (`x` physical unknowns, `p` port values):
area fraction `a` from the refrigerant inlet (0) to the outlet (1), refrigerant `Tr` and water `Tw`,
`n` points per zone, the zone boundary `xd`, and `end_error`: the largest difference [K] between
the far ends of the integrated profiles and the solution (`Td`, `Tw_m`, `Tw_in`).
- Desuperheating (0 … xd): counter-flow single-phase streams with the zone's U value and capacities
  (`condenser_zones`): with D = Tr − Tw along the refrigerant flow, dTr/dt = −NTU_r D and
  dTw/dt = −NTU_w D (the water leaves at t = 0), from Tdis and Tw_out.
- Condensation (xd … 1): refrigerant linear in the heat from Td to Tb (the glide of a blend), water
  from the balance; the heat fraction z obeys dz/dt = NTU (Cw D₀/Qc + (1 − φ) z), from Td and Tw_m.
"""
# charge as an input: outlet state y, the subcooling zone explicit (duty ṁ cp_l ΔTsub, water heated
# by it, area from the inverted counter-flow ε-NTU), or flash gas at the outlet quality x_out
function _subcooling_zone(::ChargeModel, ε, c, x, p, sat, wprops)
    r, sf, phx, pc, m = c.refrigerant, c.secondaryfluid, c.plateheatexchanger, p.pc, p.m
    Tb, hb, hd = sat.Tb, sat.hb, sat.hd
    ρl, μl, λl, cpl = sat.ρb, μ_bubble(r, pc), λ_bubble(r, pc), sat.cpb
    ΔTsub = _smoothplus(x.y, ε)
    x_out = cpl * _smoothplus(-x.y, ε) / (hd - hb)
    Qs = m * cpl * ΔTsub
    Cw0 = sf.ρ(p.Tw_in) * sf.cp(p.Tw_in) * c.Vs
    Tws = p.Tw_in + Qs / (2Cw0)                            # mean water temperature of the zone
    Cw = sf.ρ(Tws) * sf.cp(Tws) * c.Vs
    Tw_s = p.Tw_in + Qs / Cw
    hw = h_plate(c.secondary_htc, c.Vs, phx, wprops(Tws))
    hl = h_platehex_wanniarachchi(m / ρl, phx, (ρl, μl, λl, cpl))
    U = inv(inv(hw) + inv(hl))
    Cl = m * cpl
    NTU = ntu_counterflow(Qs / (Cw * (Tb - p.Tw_in)), Cw / Cl)
    ysub = NTU * Cw / (U * phx.A * (1 - x.xd))
    return (Tw_ci = Tw_s, fc = 1 - ysub, h_out = hb - cpl * x.y, T_out = Tb - ΔTsub, x_out = x_out, ysub = ysub,
            zone = (U = U, h_ref = hl, h_water = hw, Cw = Cw, Cref = Cl, NTU = NTU, ε = Qs / (Cw * (Tb - p.Tw_in)), Qs = Qs, Tw_s = Tw_s))
end

"""
    ntu_counterflow(ε, φ) -> NTU

Inverse of [`effectiveness_counterflow`](@ref)`(NTU, 0, φ)`: `NTU = ln((1 − φε)/(1 − ε))/(1 − φ)`
(`ε/(1 − ε)` at φ = 1); NaN beyond the largest effectiveness `min(1, 1/φ)`.
"""
function ntu_counterflow(ε, φ)
    (ε < 1 && φ * ε < 1) || return oftype(ε, NaN)
    abs(1 - φ) < 1e-6 && return ε / (1 - ε)
    return log((1 - φ * ε) / (1 - ε)) / (1 - φ)
end

function condenser_profiles(c::Condenser, x, p; n::Integer = 100)
    z = _condenser_zones(c, x, p)
    s = collect(range(0, 1, n))     # a Vector: broadcasting over a range gives ranges (extended precision), whose ends miss the next zone start by an ulp
    # desuperheating zone
    d = z.desuperheat
    NTUw = d.NTU
    NTUr = d.NTU * d.Cw / d.Cref
    k = NTUw - NTUr
    D0 = z.Tdis - p.Tw_out
    I(t) = abs(k) < 1e-12 ? D0 * t : D0 * expm1(k * t) / k                  # ∫₀ᵗ D
    Tr1 = z.Tdis .- NTUr .* I.(s)
    Tw1 = p.Tw_out .- NTUw .* I.(s)
    # condensation zone
    cz = z.condensation
    ΔTg = z.Td - z.Tb
    b = cz.NTU * (1 - cz.φ)
    a0 = cz.NTU * cz.Cw * (z.Td - x.Tw_m) / x.Qc
    Z = [abs(b) < 1e-12 ? a0 * t : a0 * expm1(b * t) / b for t in s]
    Tr2 = z.Td .- ΔTg .* Z
    Tw2 = x.Tw_m .- (x.Qc / cz.Cw) .* Z
    err = (Tr1[end] - z.Td, Tw1[end] - x.Tw_m, Tw2[end] - z.Tw_ci, (Z[end] - 1) * (z.Td - x.Tw_m))
    return _with_subcooling_profile(z.subcooling, z, x, p, s, Tr1, Tw1, Tr2, Tw2, err)
end
function _with_subcooling_profile(::Nothing, z, x, p, s, Tr1, Tw1, Tr2, Tw2, err)
    return (a = [x.xd .* s; x.xd .+ (1 - x.xd) .* s], Tr = [Tr1; Tr2], Tw = [Tw1; Tw2], xd = x.xd, xsub = one(x.xd),
            end_error = maximum(abs, err))
end
# subcooling zone: counter-flow single-phase streams from Tb (liquid) and Tw_s (water), as desuperheating
function _with_subcooling_profile(sz, z, x, p, s, Tr1, Tw1, Tr2, Tw2, err)
    NTUw, NTUr = sz.NTU, sz.NTU * sz.Cw / sz.Cref
    k = NTUw - NTUr
    D0 = z.Tb - z.Tw_ci                                   # Tw_s: unknown, or explicit (charge as an input)
    I(t) = abs(k) < 1e-12 ? D0 * t : D0 * expm1(k * t) / k
    Tr3 = z.Tb .- NTUr .* I.(s)
    Tw3 = z.Tw_ci .- NTUw .* I.(s)
    ac = (1 - x.xd) * (1 - z.ysub)                       # area fraction of the condensation zone
    xsub = x.xd + ac                                       # start of the subcooling zone
    err = (err..., Tr3[end] - z.T_out, Tw3[end] - p.Tw_in)
    return (a = [x.xd .* s; x.xd .+ ac .* s; xsub .+ (1 - xsub) .* s], Tr = [Tr1; Tr2; Tr3], Tw = [Tw1; Tw2; Tw3],
            xd = x.xd, xsub = xsub, end_error = maximum(abs, err))
end

"""
    validity(c::Condenser, x, p; ΔTpinch = 0.1, xd_tol = 1e-3)

Issues of a condenser solution: water outside its property table; pinch (within `ΔTpinch`) at the
refrigerant inlet (`Tdis − Tw_out`), at the zone boundary (`Td − Tw_m`) and at the refrigerant
outlet (`Tb − Tw_in`); a zone almost vanished (`xd`); with the charge as an input, flash gas at the
outlet (`x_out` above 1e-3) or the subcooling zone filling the condenser.
"""
function validity(c::Condenser, x, p; ΔTpinch = 0.1, xd_tol = 1e-3)
    issues = NamedTuple[]
    _secondary_issues!(issues, c.secondaryfluid, (Tw_in = p.Tw_in, Tw_m = x.Tw_m, Tw_out = p.Tw_out))
    z = _condenser_zones(c, x, p)
    z.Tdis - p.Tw_out < ΔTpinch && push!(issues, _issue(:Tdis, z.Tdis, p.Tw_out + ΔTpinch, "condenser pinch at the refrigerant inlet: Tdis - Tw_out below ΔTpinch"))
    z.Td - x.Tw_m < ΔTpinch && push!(issues, _issue(:Td, z.Td, x.Tw_m + ΔTpinch, "condenser pinch at the zone boundary: Td - Tw_m below ΔTpinch"))
    z.T_out - p.Tw_in < ΔTpinch && push!(issues, _issue(:T_out, z.T_out, p.Tw_in + ΔTpinch, "condenser pinch at the refrigerant outlet: T_out - Tw_in below ΔTpinch"))
    z.subcooling === nothing || z.Tb - z.Tw_ci < ΔTpinch &&
        push!(issues, _issue(:Tb, z.Tb, z.Tw_ci + ΔTpinch, "condenser pinch at the bubble point: Tb - Tw_s below ΔTpinch"))
    x.xd < xd_tol && push!(issues, _issue(:xd, x.xd, xd_tol, "desuperheating zone almost vanished"))
    x.xd > 1 - xd_tol && push!(issues, _issue(:xd, x.xd, 1 - xd_tol, "condensation zone almost vanished"))
    # charge as an input: short of charge (flash gas to the valve), or liquid filling the condenser
    z.x_out > 1e-3 && push!(issues, _issue(:x_out, z.x_out, 1e-3, "condenser outlet two-phase: flash gas (charge too low)"))
    z.ysub > 1 - xd_tol && push!(issues, _issue(:ysub, z.ysub, 1 - xd_tol, "subcooling zone fills the condenser (charge too high)"))
    return issues
end

"""
    CondenserDesign(; Q, Tc, Tw_in, Tw_out, secondaryfluid, U = 1100.0)

Size of a condenser at its design point, as [`EvaporatorDesign`](@ref) for the evaporator.

# Arguments
- `Q`: heat given to the water [W]
- `Tc`: condensing temperature [K]
- `Tw_in`, `Tw_out`: water inlet and outlet temperatures [K]
- `secondaryfluid`: the water, a [`SecondaryFluid`](@ref)
- `U`: assumed heat transfer coefficient [W/(m² K)], over the whole area. The default suits a condenser
  condensing ≈ 2 K above the leaving water, on the default plate (0.5 × 0.15 m): the model then gives
  ≈ 1100. A smaller condenser has more flow per channel and a higher value (≈ 1500 at a third of the
  area). Check the solved condensing temperature against `Tc`.

# Fields
Area `A` [m²] and water volume flow `Vs` [m³/s] (from [`condenser_design`](@ref)); the design point `Q`,
`Tc`, `Tw_in`, `Tw_out`, `U`; the name of the `secondaryfluid`.
"""
struct CondenserDesign{T <: Number}
    Q::T
    Tc::T
    Tw_in::T
    Tw_out::T
    secondaryfluid::String
    U::T
    A::T
    Vs::T
end

function CondenserDesign(; Q, Tc, Tw_in, Tw_out, secondaryfluid::SecondaryFluid, U = 1100.)
    Q, Tc, Tw_in, Tw_out, U = promote(float(Q), float(Tc), float(Tw_in), float(Tw_out), float(U))
    A, Vs = condenser_design(Q, Tc, Tw_in, Tw_out, secondaryfluid; U)
    return CondenserDesign(Q, Tc, Tw_in, Tw_out, secondaryfluid.name, U, A, Vs)
end

"""
    condenser_design(Q, Tc, Tw_in, Tw_out, water::SecondaryFluid; U = 1100.) -> (; A, Vs)

Basic sizing behind [`CondenserDesign`](@ref): heat transfer area `A = Q/(U ΔT_lm)` for condensation at
`Tc` against water from `Tw_in` to `Tw_out` (desuperheating neglected), and the water volume flow
`Vs = Q/(ρ cp (Tw_out − Tw_in))`.
"""
function condenser_design(Q, Tc, Tw_in, Tw_out, water::SecondaryFluid; U = 1100.)
    ΔTlm = (Tw_out - Tw_in) / log((Tc - Tw_in) / (Tc - Tw_out))
    Tm = (Tw_in + Tw_out) / 2
    return (A = Q / (U * ΔTlm), Vs = Q / (water.ρ(Tm) * water.cp(Tm) * (Tw_out - Tw_in)))
end

"""
    pressure_drop(c::Condenser, p) -> Δp

Water-side pressure drop [Pa] of the condenser at the port values `p` (e.g. from
[`port_values`](@ref)): plate heat exchanger ([`pressure_drop_evap`](@ref), Martin) at the water flow
`c.Vs` and the mean water temperature `(Tw_in + Tw_out)/2`. Only the condenser: the building
circuit is outside the system (as EN 14511, which counts the pump power for the unit's internal
resistance).
"""
pressure_drop(c::Condenser, p) = pressure_drop_evap(c.Vs, c.plateheatexchanger, c.secondaryfluid, (p.Tw_in + p.Tw_out) / 2)

"""
    pumping_power(c::Condenser, p, η)

Water pump power [W] for the condenser's water-side pressure drop ([`pressure_drop`](@ref)`(c, p)`)
at its water flow, with a constant pump (wire-to-water) efficiency `η`.
"""
pumping_power(c::Condenser, p, η) = pumping_power(pressure_drop(c, p), c.Vs, η)
