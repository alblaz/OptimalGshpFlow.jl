#=
Dynamic condenser (D2a, user 2026-12-15): the plate condenser as a moving-boundary model, the
counterpart of `DynamicEvaporator`, towards the closed cycle (D2b: condensing pressure and
subcooling from the water side and the refrigerant charge).

Three zones along the refrigerant (area fractions ζ₁, ζ₂, ζ₃ = 1 − ζ₁ − ζ₂): desuperheating (vapour
from the compressor discharge h_in to the dew point), condensation (dew point to saturated liquid)
and subcooling (saturated liquid to the outlet enthalpy h_out). Pure fluid, no refrigerant pressure
drop. States: condensing pressure `p`, `ζ₁`, `ζ₂`, `h_out`, wall temperatures `Tw₁`, `Tw₂`, `Tw₃`.
The refrigerant balances are written for the conserved quantities of the zones (mass `M_k`,
internal energy `U_k = ∫(ρh − p) dV`), the interface flows eliminated (as Rasmussen et al. in Wen &
Mishra 2018, ch. 4, Eqs. 4.8–4.16):
- total mass: d(M₁ + M₂ + M₃)/dt = ṁ_in − ṁ_out;
- total energy: d(U₁ + U₂ + U₃)/dt = ṁ_in h_in − ṁ_out h_out − Q_r;
- desuperheating: dU₁/dt − h_v dM₁/dt + p dV₁/dt = ṁ_in (h_in − h_v) − Q_r1;
- subcooling: dU₃/dt − h_l dM₃/dt + p dV₃/dt = ṁ_out (h_l − h_out) − Q_r3.
Zone 1 is vapour at the mean enthalpy (h_in + h_v)/2 (an input: the rate of h_in enters through
its column, `dh_in`), zone 2 has the mean density of the void model over x = 1 … 0 at the reference
mass flux `G_void`, zone 3 liquid at the saturated-liquid density (incompressible, ≈ 1.5 % per 5 K of
subcooling neglected) and the mean enthalpy (h_l + h_out)/2, its temperature T_b − (h_l − h_out)/c_pl.

Heat transfer: the water (quasi-steady) meets the subcooling zone first. In each zone the thermal
resistance between the refrigerant and the water entering the zone is that of the steady `Condenser`
(counter-flow ε-NTU with the same correlations: condensation `LongoJH` by default, vapour and liquid
Wanniarachchi, water `secondary_htc`, water properties at the zone mean), split between the
refrigerant–wall and wall–water sides in proportion to 1/h_ref and 1/h_water: at rest the heat
flows of the steady condenser. Walls: one temperature per zone, share of the plates' heat capacity
by area; when the boundaries move the wall is exchanged at the mean of the adjacent temperatures.
Configurations (`CondenserMode`): `Subcooled` (three zones) and `TwoPhaseOutlet` (no subcooling
zone: the refrigerant leaves two-phase at quality x_out, flash gas to the valve; two zones, the
condensation zone from x = 1 to x_out over 1 − ζ₁; ζ₂ ≡ 1 − ζ₁ and Tw₃ = Tw₂ pseudo-states, the state
vector unchanged). Switching (`simulate`): to `TwoPhaseOutlet` when ζ₃ falls to δ (the subcooling
zone merged into the condensation zone, the outlet at the bubble point), back when x_out reaches 0,
with a subcooling zone of 2δ. Mass and energy are conserved across a switch up to O(δ).
=#

"""
    CondenserMode: `Subcooled` (desuperheating, condensation, subcooling zones), `TwoPhaseOutlet`
    (no subcooling zone, two-phase outlet)

Configuration of a [`DynamicCondenser`](@ref); the argument `mode` of [`dynamics!`](@ref) and
[`loop_state`](@ref) for a [`CondenserLoop`](@ref) (default `Subcooled`), switched during [`simulate`](@ref).
"""
@enum CondenserMode Subcooled TwoPhaseOutlet

"""
    DynamicCondenser(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void,
                     void = BhagwatGhajar(), condensation = LongoJH(), secondary_htc = Wanniarachchi(),
                     Cw = plate_heat_capacity(plateheatexchanger))

Plate condenser for dynamic simulation (moving boundary, three zones: desuperheating, condensation,
subcooling; pure fluid, no refrigerant pressure drop): water volume flow `Vs` [m³/s] against the
refrigerant, void-fraction model `void` at the reference mass flux `G_void` [kg/(m² s)], wall heat
capacity `Cw` [J/K]. See [`CondenserLoop`](@ref) for the states and equations.
"""
struct DynamicCondenser{R <: AbstractRefrigerant, S <: SecondaryFluid, P <: PlateHeatExchanger, W <: PlateHeatTransfer,
                        C <: CondensationModel, V <: VoidFraction, T <: Real}
    refrigerant::R
    secondaryfluid::S
    plateheatexchanger::P
    secondary_htc::W
    condensation::C
    void::V
    Vs::T
    G_void::T
    Cw::T
    V::T                     # refrigerant-side volume [m³]
end
function DynamicCondenser(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void, void::VoidFraction = BhagwatGhajar(),
                          condensation::CondensationModel = LongoJH(), secondary_htc::PlateHeatTransfer = Wanniarachchi(),
                          Cw = plate_heat_capacity(plateheatexchanger))
    Vs, G_void, Cw = promote(float(Vs), float(G_void), float(Cw))
    return DynamicCondenser(refrigerant, secondaryfluid, plateheatexchanger, secondary_htc, condensation, void, Vs, G_void, Cw,
                            oftype(Vs, channel_volume(plateheatexchanger)))
end

"""
    CondenserLoop(; condenser::DynamicCondenser, m_in, h_in, m_out, Tw_in, dh_in = t -> 0.0)

The dynamic condenser with its boundary conditions as functions of time: refrigerant mass flow in
`m_in(t)` [kg/s] and its enthalpy `h_in(t)` [J/kg] (the compressor discharge), with its rate
`dh_in(t)` [J/(kg s)] (the inventory of the desuperheating zone depends on it), the flow out to the
valve `m_out(t)` and the water inlet temperature `Tw_in(t)` [K]. States `(p, ζ₁, ζ₂, h_out, Tw₁,
Tw₂, Tw₃)`. In the closed cycle (D2b) these become functions of the other components' states.
"""
struct CondenserLoop{C <: DynamicCondenser, F1, F2, F3, F4, F5}
    condenser::C
    m_in::F1
    h_in::F2
    m_out::F3
    Tw_in::F4
    dh_in::F5
end
CondenserLoop(; condenser::DynamicCondenser, m_in, h_in, m_out, Tw_in, dh_in = t -> 0.0) =
    CondenserLoop(condenser, m_in, h_in, m_out, Tw_in, dh_in)

dynamic_state_names(::CondenserLoop) = (:p, :ζ1, :ζ2, :h_out, :Tw1, :Tw2, :Tw3)
initial_mode(::CondenserLoop) = Subcooled
SwitchedLoop(loop::CondenserLoop, mode::CondenserMode = Subcooled; δ = 1e-3) =
    SwitchedLoop(loop, Ref(mode), Tuple{Float64, CondenserMode}[], mode, Float64(δ))

# conserved quantities (M₁, U₁, M₂, U₂, M₃, U₃, V₁, V₃) at (p, ζ₁, ζ₂, h_out) and the inlet enthalpy
function _cond_conserved(c::DynamicCondenser, p, ζ1, ζ2, h_out, h_in)
    r, V = c.refrigerant, c.V
    sat = saturation_props(c.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    h1 = (h_in + hv) / 2
    ρ1 = ρ_pT(r, p, vapour_T_ph(r, p, h1); phase = :vapor)
    ρ2 = twophase_density(c.void, sat, zero(p), one(p), c.G_void, plate_flow(c.plateheatexchanger, 1))
    α = (ρl - ρ2) / (ρl - ρv)
    ρh2 = α * ρv * hv + (1 - α) * ρl * hl
    h3 = (hl + h_out) / 2
    V1, V2, V3 = ζ1 * V, ζ2 * V, (1 - ζ1 - ζ2) * V
    return SVector(V1 * ρ1, V1 * (ρ1 * h1 - p), V2 * ρ2, V2 * (ρh2 - p), V3 * ρl, V3 * (ρl * h3 - p), V1, V3)
end

# two-phase outlet: (M₁, U₁, M₂, U₂, V₁) at (p, ζ₁, h_out); the condensation zone from x = 1 to x_out
# (below x = 0, in trial steps beyond the switch, the excess as liquid: C¹ in x_out)
function _cond_conserved_tp(c::DynamicCondenser, p, ζ1, h_out, h_in)
    r, V = c.refrigerant, c.V
    sat = saturation_props(c.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    h1 = (h_in + hv) / 2
    ρ1 = ρ_pT(r, p, vapour_T_ph(r, p, h1); phase = :vapor)
    x_out = (h_out - hl) / (hv - hl)
    flow = plate_flow(c.plateheatexchanger, 1)
    ρ2 = x_out >= 0 ? twophase_density(c.void, sat, x_out, one(x_out), c.G_void, flow) :
         (twophase_density(c.void, sat, zero(x_out), one(x_out), c.G_void, flow) - x_out * ρl) / (1 - x_out)
    α = (ρl - ρ2) / (ρl - ρv)
    ρh2 = α * ρv * hv + (1 - α) * ρl * hl
    V1, V2 = ζ1 * V, (1 - ζ1) * V
    return SVector(V1 * ρ1, V1 * (ρ1 * h1 - p), V2 * ρ2, V2 * (ρh2 - p), V1)
end

# refrigerant mass and internal energy of the condenser in the configuration `mode`
function _inventory(s::CondenserLoop, x, t = 0.0, mode::CondenserMode = Subcooled)
    if mode === TwoPhaseOutlet
        c = _cond_conserved_tp(s.condenser, x[1], x[2], x[4], s.h_in(t))
        return (c[1] + c[3], c[2] + c[4])
    end
    c = _cond_conserved(s.condenser, x[1], x[2], x[3], x[4], s.h_in(t))
    return (c[1] + c[3] + c[5], c[2] + c[4] + c[6])
end

_water_props(sf, T) = (sf.ρ(T), sf.μ(T), sf.λ(T), sf.cp(T))

# heat flows of the zones (refrigerant → wall `Qr`, wall → water `Qw`) and the water temperatures,
# from the steady ε-NTU of each zone (as `Condenser`) split at the wall; water properties at the
# zone mean by a short fixed point
function _cond_heat(c::DynamicCondenser, p, ζ1, ζ2, h_out, h_in, Tws, m_in, m_out, Tw_in, mode::CondenserMode = Subcooled)
    r, sf, phx = c.refrigerant, c.secondaryfluid, c.plateheatexchanger
    sat = saturated_props(r, p)
    Td, Tb, hd, hb = sat.Td, sat.Tb, sat.hd, sat.hb
    ρl, μl, λl, cpl = sat.ρb, μ_bubble(r, p), λ_bubble(r, p), sat.cpb
    m = (m_in + m_out) / 2
    if mode === Subcooled
        T_out, x_out = Tb - (hb - h_out) / cpl, zero(p)
        # subcooling: liquid from Tb, water from Tw_in
        hl = h_platehex_wanniarachchi(m_out / ρl, phx, (ρl, μl, λl, cpl))
        z3 = _cond_zone(c, Tb, Tw_in, Tws[3], hl, m_out * cpl, phx.A * (1 - ζ1 - ζ2), :single)
        Tw2_in = z3.Tw_out
    else                                               # no subcooling zone: the water enters the condensation zone
        T_out, x_out = Tb, (h_out - hb) / (hd - hb)
        z3 = (Qr = zero(p), Qw = zero(p), Tw_out = Tw_in + zero(p), ε = zero(p), Cw = zero(p))
        Tw2_in = Tw_in + zero(p)
    end
    # condensation: isothermal at the dew point, water from the end of the subcooling zone
    hc = condensation_htc(c.condensation, r, phx, m, p, one(p), clamp(x_out, zero(x_out), one(x_out)), one(p); L = ζ2 * phx.L).h
    z2 = _cond_zone(c, Td, Tw2_in, Tws[2], hc, Inf, phx.A * ζ2, :isothermal)
    # desuperheating: vapour from the discharge temperature
    Tdis = vapour_T_ph(r, p, h_in)
    vprops = vapour_props_pT(r, p, (Tdis + Td) / 2)
    hv = h_platehex_wanniarachchi(m_in / vprops[1], phx, vprops)
    Cv = m_in * (h_in - hd) / max(Tdis - Td, oftype(Tdis, 1e-6))
    z1 = _cond_zone(c, Tdis, z2.Tw_out, Tws[1], hv, Cv, phx.A * ζ1, :single)
    return (Td = Td, Tb = Tb, hd = hd, hb = hb, Tdis = Tdis, T_out = T_out, x_out = x_out, Qr = (z1.Qr, z2.Qr, z3.Qr), Qw = (z1.Qw, z2.Qw, z3.Qw),
            Tw_water = (z3.Tw_out, z2.Tw_out, z1.Tw_out), ε = (z1.ε, z2.ε, z3.ε), Cw = (z1.Cw, z2.Cw, z3.Cw))
end
# one zone: refrigerant entering at Tr, water at Twi, wall Tw, refrigerant coefficient hr and capacity
# Cr (Inf: isothermal), area A; water properties at the zone mean (three fixed-point steps)
function _cond_zone(c, Tr, Twi, Tw, hr, Cr, A, kind)
    z = _cond_zone_at(c, Tr, Twi, Tw, hr, Cr, A, kind, Twi)
    for _ in 1:3
        z = _cond_zone_at(c, Tr, Twi, Tw, hr, Cr, A, kind, (Twi + z.Tw_out) / 2)
    end
    return z
end
function _cond_zone_at(c, Tr, Twi, Tw, hr, Cr, A, kind, Tm)
    sf, phx = c.secondaryfluid, c.plateheatexchanger
    wp = _water_props(sf, Tm)
    Cw = wp[1] * wp[4] * c.Vs
    hw = h_plate(c.secondary_htc, c.Vs, phx, wp)
    U = inv(inv(hw) + inv(hr))
    NTU = U * A / Cw                                   # water side, as `Condenser`
    ε = effectiveness_counterflow(NTU, zero(NTU), kind === :isothermal ? zero(NTU) : Cw / Cr)   # as `Condenser`
    Rt = inv(ε * Cw)
    wr = inv(hr) / (inv(hr) + inv(hw))                 # refrigerant-side share of the resistance
    Qr = (Tr - Tw) / (wr * Rt)
    Qw = (Tw - Twi) / ((1 - wr) * Rt)
    return (Qr = Qr, Qw = Qw, Tw_out = Twi + Qw / Cw, ε = ε, Cw = Cw)
end

"""
    loop_state(s::CondenserLoop, x, t, mode = Subcooled) -> NamedTuple

Quantities of the condenser at the state `x` and time `t` in the configuration `mode`
([`CondenserMode`](@ref)): saturation and outlet temperatures, subcooling `ΔTsub` (0 with a
two-phase outlet), outlet quality `x_out` (0 when subcooled), discharge temperature, the heat flows of the zones (refrigerant → wall `Qr`,
wall → water `Qw`), the water temperatures after each zone and at the outlet `Tw_out`, the duty
`Q` (to the water) and the inputs.
"""
function loop_state(s::CondenserLoop, x, t, mode::CondenserMode = Subcooled)
    c = s.condenser
    p, ζ1, h_out = x[1], x[2], x[4]
    ζ2 = mode === Subcooled ? x[3] : 1 - ζ1
    m_in, h_in, m_out, Tw_in = s.m_in(t), s.h_in(t), s.m_out(t), s.Tw_in(t)
    z = _cond_heat(c, p, ζ1, ζ2, h_out, h_in, (x[5], x[6], x[7]), m_in, m_out, Tw_in, mode)
    return (Td = z.Td, Tb = z.Tb, hd = z.hd, hb = z.hb, Tdis = z.Tdis, T_out = z.T_out, ΔTsub = z.Tb - z.T_out, x_out = z.x_out, Qr = z.Qr, Qw = z.Qw,
            Tw_water = z.Tw_water, Tw_out = z.Tw_water[3], Q = sum(z.Qw), m_in = m_in, h_in = h_in, m_out = m_out, Tw_in = Tw_in)
end

"""
    dynamics!(dx, x, s::CondenserLoop, t)

Time derivatives of the condenser states (see [`CondenserLoop`](@ref)): the refrigerant block from
its mass matrix (ForwardDiff Jacobian of the conserved quantities; the inlet-enthalpy column times
`dh_in` to the right-hand side), the walls.
"""
function dynamics!(dx, x, s::CondenserLoop, t, mode::CondenserMode = Subcooled)
    # outside the physical domain (solver trial stages): NaN, rejected by the solver (as the evaporator)
    if !all(isfinite, x) || x[1] <= 0 || x[2] <= 0 || x[2] >= 1 || (mode === Subcooled && (x[3] <= 0 || x[2] + x[3] >= 1)) ||
       (mode === TwoPhaseOutlet && x[4] >= h_dew(s.condenser.refrigerant, x[1]))
        fill!(dx, NaN)
        return nothing
    end
    mode === TwoPhaseOutlet && return _dynamics_tp!(dx, x, s, t)
    c = s.condenser
    p, ζ1, ζ2, h_out = x[1], x[2], x[3], x[4]
    ls = loop_state(s, x, t)
    J = ForwardDiff.jacobian(z -> _cond_conserved(c, z[1], z[2], z[3], z[4], z[5]), SVector(p, ζ1, ζ2, h_out, ls.h_in))
    dhin = s.dh_in(t)
    hv, hl = ls.hd, ls.hb
    # rows: total mass, total energy, desuperheating energy, subcooling energy
    row(j) = SVector(J[1, j] + J[3, j] + J[5, j], J[2, j] + J[4, j] + J[6, j],
                     J[2, j] - hv * J[1, j] + p * J[7, j], J[6, j] - hl * J[5, j] + p * J[8, j])
    A = hcat(row(1), row(2), row(3), row(4))
    b = SVector(ls.m_in - ls.m_out, ls.m_in * ls.h_in - ls.m_out * h_out - sum(ls.Qr),
                ls.m_in * (ls.h_in - hv) - ls.Qr[1], ls.m_out * (hl - h_out) - ls.Qr[3]) - row(5) * dhin
    dr = A \ b
    for i in 1:4
        dx[i] = dr[i]
    end
    # walls: zone k between the boundaries s₀ = 0, s₁ = ζ₁, s₂ = ζ₁ + ζ₂, s₃ = 1, exchanged at the mean
    # of the adjacent temperatures
    Cw = c.Cw
    Tw1, Tw2, Tw3 = x[5], x[6], x[7]
    ds1, ds2 = dr[2], dr[2] + dr[3]
    Tb1, Tb2 = (Tw1 + Tw2) / 2, (Tw2 + Tw3) / 2
    a1, a2, a3 = ζ1, ζ2, 1 - ζ1 - ζ2
    dx[5] = ((ls.Qr[1] - ls.Qw[1]) / Cw + ds1 * (Tb1 - Tw1)) / a1
    dx[6] = ((ls.Qr[2] - ls.Qw[2]) / Cw + ds2 * (Tb2 - Tw2) - ds1 * (Tb1 - Tw2)) / a2
    dx[7] = ((ls.Qr[3] - ls.Qw[3]) / Cw - ds2 * (Tb2 - Tw3)) / a3
    return nothing
end

# two-phase outlet: (p, ζ₁, h_out) from total mass, total energy and the desuperheating zone; ζ₂ and
# Tw₃ follow (pseudo-states)
function _dynamics_tp!(dx, x, s::CondenserLoop, t)
    c = s.condenser
    p, ζ1, h_out = x[1], x[2], x[4]
    ls = loop_state(s, x, t, TwoPhaseOutlet)
    J = ForwardDiff.jacobian(z -> _cond_conserved_tp(c, z[1], z[2], z[3], z[4]), SVector(p, ζ1, h_out, ls.h_in))
    hv = ls.hd
    row(j) = SVector(J[1, j] + J[3, j], J[2, j] + J[4, j], J[2, j] - hv * J[1, j] + p * J[5, j])
    A = hcat(row(1), row(2), row(3))
    b = SVector(ls.m_in - ls.m_out, ls.m_in * ls.h_in - ls.m_out * h_out - ls.Qr[1] - ls.Qr[2],
                ls.m_in * (ls.h_in - hv) - ls.Qr[1]) - row(4) * s.dh_in(t)
    dr = A \ b
    dx[1], dx[2], dx[3], dx[4] = dr[1], dr[2], -dr[2], dr[3]
    Cw = c.Cw
    Tw1, Tw2 = x[5], x[6]
    ds1, Tb1 = dr[2], (Tw1 + Tw2) / 2
    dx[5] = ((ls.Qr[1] - ls.Qw[1]) / Cw + ds1 * (Tb1 - Tw1)) / ζ1
    dx[6] = ((ls.Qr[2] - ls.Qw[2]) / Cw - ds1 * (Tb1 - Tw2)) / (1 - ζ1)
    dx[7] = dx[6]
    return nothing
end

"""
    switch_condition(s::CondenserLoop, x, mode, δ)

Zero crossing (upwards) that ends the configuration `mode`: `Subcooled` when the subcooling zone
falls to `δ`, `TwoPhaseOutlet` when the outlet quality reaches 0.
"""
switch_condition(s::CondenserLoop, x, mode::CondenserMode, δ) = _cond_switch_condition(s.condenser, x, mode, δ)
function _cond_switch_condition(c::DynamicCondenser, x, mode::CondenserMode, δ)
    mode === Subcooled && return x[2] + x[3] - (1 - δ)
    r = c.refrigerant
    hl = h_bubble(r, x[1])
    return (hl - x[4]) / (h_dew(r, x[1]) - hl)
end

"""
    switch_mode!(x, s::CondenserLoop, mode, δ) -> new mode

Map the state at a switch: `Subcooled` → `TwoPhaseOutlet` (the subcooling zone merged into the
condensation zone, area-weighted wall, outlet at the bubble point), `TwoPhaseOutlet` → `Subcooled`
(a subcooling zone of 2δ at the bubble point).
"""
switch_mode!(x, s::CondenserLoop, mode::CondenserMode, δ) = _cond_switch_mode!(x, s.condenser, mode, δ)
function _cond_switch_mode!(x, c::DynamicCondenser, mode::CondenserMode, δ)
    hl = h_bubble(c.refrigerant, x[1])
    if mode === Subcooled
        ζ1, ζ2 = x[2], x[3]
        a3 = 1 - ζ1 - ζ2
        x[6] = (ζ2 * x[6] + a3 * x[7]) / (ζ2 + a3)
        x[7] = x[6]
        x[3] = 1 - ζ1
        x[4] = hl
        return TwoPhaseOutlet
    end
    x[3] = 1 - x[2] - 2δ
    x[4] = hl
    x[7] = x[6]
    return Subcooled
end

"""
    steady_residual!(r, x, s::CondenserLoop, t = 0.0; M = nothing, h_out = nothing)

Residual of the condenser at rest at time `t` (inputs with ṁ_in = ṁ_out): the energy balances of the
zones and the walls, and either the refrigerant charge `M` [kg] (the mass balance is then an
identity) or the outlet enthalpy `h_out` (the subcooling): exactly one of the two.
"""
function steady_residual!(r, x, s::CondenserLoop, t = 0.0; M = nothing, h_out = nothing)
    (M === nothing) == (h_out === nothing) && throw(ArgumentError("steady_residual!: give the charge M or the outlet enthalpy h_out"))
    p, ζ1, ζ2, ho = x[1], x[2], x[3], x[4]
    ls = loop_state(s, x, t)
    r[1] = M === nothing ? (ho - h_out) / 1e4 : (_inventory(s, x, t)[1] - M) / M
    r[2] = (ls.m_in * ls.h_in - ls.m_out * ho - sum(ls.Qr)) / 1e3
    r[3] = (ls.m_in * (ls.h_in - ls.hd) - ls.Qr[1]) / 1e3
    r[4] = (ls.m_out * (ls.hb - ho) - ls.Qr[3]) / 1e3
    for k in 1:3
        r[4 + k] = (ls.Qr[k] - ls.Qw[k]) / 1e3
    end
    return nothing
end
