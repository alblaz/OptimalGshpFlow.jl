#=
Dynamic evaporator with its expansion valve (D1, user 2026-12-12): the long transients of a heat pump
come from the heat exchangers, where most of the mass is, and the valve is the actuator; at low
evaporating temperature units can hunt (oscillate without settling). First step: the plate
evaporator alone, between a scroll compressor (suction) and a fixed condensing pressure and liquid
state (valve inlet), with the brine inlet temperature and the compressor speed as inputs.

Moving boundary, two zones (two-phase from the valve, superheat to the outlet), pure fluid, no
refrigerant pressure drop. States: evaporating pressure `p`, two-phase length fraction `ξ`, outlet
enthalpy `h_out`, wall temperatures `Tw1`, `Tw2`, and the valve's states. The refrigerant balances are
written for the conserved quantities of the zones (mass `M_k`, internal energy `U_k = ∫(ρh − p) dV`),
whose derivatives in the states (ForwardDiff) form the mass matrix; the interface flow is eliminated:
- total mass: d(M₁ + M₂)/dt = ṁ_in − ṁ_out;
- total energy: d(U₁ + U₂)/dt = ṁ_in h_in − ṁ_out h_out + Q_r1 + Q_r2;
- superheat zone: dU₂/dt − h_v dM₂/dt + p dV₂/dt = −ṁ_out (h_out − h_v) + Q_r2 (its energy minus the
  enthalpy carried by the interface flow ṁ₁₂ = dM₂/dt + ṁ_out, at the saturated vapour, and the
  boundary work).
Two-phase zone mean density from the void model over the inlet quality to 1 at a fixed reference
mass flux (Jensen & Tummescheit 2002: mean void invariant in time), its mean ρh = ᾱ ρ_v h_v +
(1 − ᾱ) ρ_l h_l; superheat zone at the vapour state (p, (h_v + h_out)/2).

Heat transfer: the brine (quasi-steady: ≈ 1 s residence time) meets the superheat zone first. In each
zone the thermal resistance between the brine inlet and the refrigerant is that of the steady
ε-NTU model of `Evaporator` (two-phase: 1 − e^(−NTU), Cooper × 1.5 boiling; superheat: counter-flow
with the vapour capacity, Wanniarachchi), split between the brine–wall and wall–refrigerant sides in
proportion to 1/h_brine and 1/h_ref: the heat flows of the steady evaporator at steady state, a wall
temperature between in the transients. Walls: one temperature per zone, share ξ (1 − ξ) of the
plates' heat capacity; when the boundary moves the wall is exchanged at the mean of the two
temperatures (conservative).

Zone switching (user 2026-12-13: floodback, hunting): when the two-phase zone reaches the outlet
(ξ → 1 − δ) the evaporator becomes *flooded*: one two-phase zone over the whole plate, outlet quality
`x_out < 1` (state `h_out` below the dew enthalpy), the compressor drawing wet vapour (homogeneous
density at the suction); `ξ` held at 1 and `Tw2` following `Tw1` (pseudo-states, a constant state
vector). It switches back when `x_out` reaches 1, with a superheat zone of length 2δ (hysteresis).
Mass and energy are conserved across a switch up to O(δ) (the superheat zone's content).
=#

"""
    DynamicEvaporator(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void,
                      void = BhagwatGhajar(), secondary_htc = Wanniarachchi(), Cw = plate_heat_capacity(plateheatexchanger))

Plate evaporator for dynamic simulation (moving boundary, two zones; pure fluid, no refrigerant
pressure drop): brine volume flow `Vs` [m³/s], void-fraction model `void` evaluated at the
reference mass flux `G_void` [kg/(m² s)] (time-invariant mean void), wall heat capacity `Cw` [J/K].
See [`EvaporatorValveLoop`](@ref) for the states and equations.
"""
struct DynamicEvaporator{R <: AbstractRefrigerant, S <: SecondaryFluid, P <: PlateHeatExchanger, W <: PlateHeatTransfer,
                         V <: VoidFraction, T <: Real}
    refrigerant::R
    secondaryfluid::S
    plateheatexchanger::P
    secondary_htc::W
    void::V
    Vs::T
    G_void::T
    Cw::T
    V::T                     # refrigerant-side volume [m³]
end
function DynamicEvaporator(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void, void::VoidFraction = BhagwatGhajar(),
                           secondary_htc::PlateHeatTransfer = Wanniarachchi(), Cw = plate_heat_capacity(plateheatexchanger))
    Vs, G_void, Cw = promote(float(Vs), float(G_void), float(Cw))
    return DynamicEvaporator(refrigerant, secondaryfluid, plateheatexchanger, secondary_htc, void, Vs, G_void, Cw,
                             oftype(Vs, channel_volume(plateheatexchanger)))
end

"""
    plate_heat_capacity(phx; t = 0.0004, ρ = 7900.0, c = 500.0) -> Cw [J/K]

Heat capacity of the plates of a brazed plate heat exchanger: `np` stainless plates of thickness
`t` over the projected area `L W` (corrugation included through `ϕ`), density `ρ` and specific heat `c`
(the copper braze and the end plates not counted).
"""
plate_heat_capacity(phx::PlateHeatExchanger; t = 0.0004, ρ = 7900.0, c = 500.0) = phx.np * phx.L * phx.W * phx.ϕ * t * ρ * c

"""
    BulbTXV(model::ThermostaticValve; τ = 40.0)

Thermostatic valve with its bulb: the flow of `model` ([`valve_mass_flow`](@ref)) at the superheat
the bulb senses, `T_bulb − T_e`; the bulb temperature follows the evaporator outlet with the time
constant `τ` [s] (bulb mass and contact with the suction line; typically 20–60 s). State: `T_bulb`.
"""
struct BulbTXV{M <: ThermostaticValve, T <: Real}
    model::M
    τ::T
end
BulbTXV(model::ThermostaticValve; τ = 40.0) = BulbTXV(model, oftype(model.k, τ))

"""
    PIValve(model::ElectronicValve; SH_set = model.SH_min, Kp = 0.05, Ti = 60.0, τs = 10.0, y0 = 0.6, y_min = model.y_close)

Electronic valve (orifice of `model`) with a PI superheat controller: the opening
`y = y0 + Kp (e + I/Ti)`, `e = SH_meas − SH_set` [K], clamped smoothly to `[y_min, 1]` with
back-calculation anti-windup (`dI/dt = e + (y − y_raw)/Kp`); the superheat measured by a sensor
whose temperature follows the evaporator outlet with the time constant `τs` [s]. `Kp` [1/K], `Ti` [s]:
assumptions to vary (superheat controllers are PI with adaptive and MSS functions not modelled
here). States: sensor temperature `T_s`, integral `I` [K s].
"""
struct PIValve{M <: ElectronicValve, T <: Real}
    model::M
    SH_set::T
    Kp::T
    Ti::T
    τs::T
    y0::T
    y_min::T
end
PIValve(model::ElectronicValve; SH_set = model.SH_min, Kp = 0.05, Ti = 60.0, τs = 10.0, y0 = 0.6, y_min = model.y_close) =
    PIValve(model, promote(float.((SH_set, Kp, Ti, τs, y0, y_min))...)...)

n_valve_states(::BulbTXV) = 1
n_valve_states(::PIValve) = 2

"""
    EvaporatorMode: `TwoZone` (two-phase and superheat zones), `Flooded` (two-phase outlet)

Configuration of a [`DynamicEvaporator`](@ref); the argument `mode` of [`dynamics!`](@ref) and
[`loop_state`](@ref) (default `TwoZone`), switched during [`simulate`](@ref).
"""
@enum EvaporatorMode TwoZone Flooded

"""
    SensorDelay(θ; n = 4)

Transport delay of the outlet temperature to the bulb or sensor, as `n` first-order lags of `θ/n`
each (an Erlang approximation of a dead time `θ` [s]: an ODE, and the linearised loop keeps its
phase lag). Stands also for the distributed lag of the superheat zone that two lumped zones miss
(superheat responses of evaporators: first order plus a dead time of seconds to tens of seconds).
`SensorDelay(0.0; n = 0)`: none. States `T_d1 … T_dn`.
"""
struct SensorDelay{N, T <: Real}
    θ::T
end
SensorDelay(θ; n::Int = 4) = (n >= 0 && (n == 0 || θ > 0)) ? SensorDelay{n, typeof(float(θ))}(float(θ)) :
    throw(ArgumentError("SensorDelay: n ≥ 0, θ > 0 with lags"))
n_delay_states(::SensorDelay{N}) where {N} = N

"""
    EvaporatorValveLoop(; evaporator, compressor, valve, pc, h_in, Ts_in, speed, delay = SensorDelay(0.0; n = 0))

The dynamic evaporator ([`DynamicEvaporator`](@ref)) between its expansion valve (`valve`:
[`BulbTXV`](@ref) or [`PIValve`](@ref)), fed with liquid of enthalpy `h_in` at the fixed condensing
pressure `pc`, and a [`ScrollCompressor`](@ref) `compressor` drawing the outlet vapour at the relative
speed `speed(t)`; brine inlet temperature `Ts_in(t)` [K]. Inputs are functions of time [s]. The bulb
or sensor sees the outlet temperature through `delay` ([`SensorDelay`](@ref)).

States `x` (`dynamic_state_names`): `p` [Pa], `ξ` (two-phase share of the plate length), `h_out`
[J/kg], `Tw1`, `Tw2` [K], the delay's (`T_d1 …`), then the valve's (`T_bulb`; or `T_s`, `I`). [`dynamics!`](@ref) gives
`dx/dt`; [`steady_residual!`](@ref) the scaled steady-state equations; [`loop_state`](@ref) the
quantities of a state (superheat, flows, heat).
"""
struct EvaporatorValveLoop{E <: DynamicEvaporator, C <: ScrollCompressor, V, D <: SensorDelay, F1, F2, T <: Real}
    evaporator::E
    compressor::C
    valve::V
    delay::D
    pc::T
    h_in::T
    Ts_in::F1
    speed::F2
end
function EvaporatorValveLoop(; evaporator, compressor::ScrollCompressor, valve, pc, h_in, Ts_in, speed,
                             delay::SensorDelay = SensorDelay(0.0; n = 0))
    pc, h_in = promote(float(pc), float(h_in))
    return EvaporatorValveLoop(evaporator, compressor, valve, delay, pc, h_in, Ts_in, speed)
end

dynamic_state_names(s::EvaporatorValveLoop) =
    (:p, :ξ, :h_out, :Tw1, :Tw2, _delay_state_names(s.delay)..., _valve_state_names(s.valve)...)
_delay_state_names(::SensorDelay{N}) where {N} = ntuple(i -> Symbol(:T_d, i), Val(N))
# first valve state; temperature reaching the bulb or sensor
_iv(s::EvaporatorValveLoop) = 6 + n_delay_states(s.delay)
_valve_states(s, x) = view(x, _iv(s):length(x))
_sensed(s::EvaporatorValveLoop, x, Tout) = n_delay_states(s.delay) == 0 ? Tout : x[5 + n_delay_states(s.delay)]
# delay chain rates (none without lags)
function _delay_rates!(dx, s::EvaporatorValveLoop, x, Tout)
    N = n_delay_states(s.delay)
    N == 0 && return nothing
    k = N / s.delay.θ
    dx[6] = k * (Tout - x[6])
    for i in 7:(5 + N)
        dx[i] = k * (x[i - 1] - x[i])
    end
    return nothing
end
_valve_state_names(::BulbTXV) = (:T_bulb,)
_valve_state_names(::PIValve) = (:T_s, :I)

# Cooper × 1.5 (as `evaporator_uvalue_twophase`) is h = c q^0.67: the constant c
_cooper_c(r, p) = 1.5 * 55 * (p / critical_pressure(r))^0.12 / ((-log10(p / critical_pressure(r)))^0.55 *
                  (molar_mass(r) * 1000)^0.5)

# refrigerant properties of the zones at (p, h_out): saturation, inlet quality, outlet temperature
function _zone_properties(e::DynamicEvaporator, p, h_out, h_in)
    r = e.refrigerant
    sat = saturated_props(r, p)
    Te, hl, hv, ρl, ρv = sat.Td, sat.hb, sat.hd, sat.ρb, sat.ρd
    x_in = (h_in - hl) / (hv - hl)
    Tout = vapour_T_ph(r, p, h_out)
    return (Te = Te, hl = hl, hv = hv, ρl = ρl, ρv = ρv, x_in = x_in, Tout = Tout)
end

# conserved quantities (M₁, M₂, U₁, U₂, V₂) of the refrigerant zones at (p, ξ, h_out)
function _conserved(e::DynamicEvaporator, p, ξ, h_out, h_in)
    r, V = e.refrigerant, e.V
    sat = saturation_props(e.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    x_in = (h_in - hl) / (hv - hl)
    ρ1 = twophase_density(e.void, sat, x_in, one(x_in), e.G_void, plate_flow(e.plateheatexchanger, 1))
    α1 = (ρl - ρ1) / (ρl - ρv)                                   # mean void fraction
    ρh1 = α1 * ρv * hv + (1 - α1) * ρl * hl
    h2 = (hv + h_out) / 2
    ρ2 = ρ_pT(r, p, vapour_T_ph(r, p, h2); phase = :vapor)
    V1, V2 = ξ * V, (1 - ξ) * V
    return (V1 * ρ1, V2 * ρ2, V1 * (ρh1 - p), V2 * (ρ2 * h2 - p), V2)
end

# flooded: conserved mass and internal energy (M, U) of one two-phase zone from x_in to x_out
function _conserved_flooded(e::DynamicEvaporator, p, h_out, h_in)
    r, V = e.refrigerant, e.V
    sat = saturation_props(e.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    x_in, x_out = (h_in - hl) / (hv - hl), (h_out - hl) / (hv - hl)
    flow = plate_flow(e.plateheatexchanger, 1)
    # beyond x = 1 (trial steps overshooting the switch) the excess as vapour: C¹ in x_out
    ρ1 = x_out <= 1 ? twophase_density(e.void, sat, x_in, x_out, e.G_void, flow) :
         ((1 - x_in) * twophase_density(e.void, sat, x_in, one(x_out), e.G_void, flow) + (x_out - 1) * ρv) / (x_out - x_in)
    α1 = (ρl - ρ1) / (ρl - ρv)
    return (V * ρ1, V * (α1 * ρv * hv + (1 - α1) * ρl * hl - p))
end

# heat flows of the two zones (brine → wall `Qb`, wall → refrigerant `Qr`) and the brine temperatures;
# brine properties at the zone's mean temperature (as the steady model), by a short fixed point
function _zone_heat(e::DynamicEvaporator, zp, p, ξ, h_out, Tw1, Tw2, Ts_in, m_out)
    r, phx = e.refrigerant, e.plateheatexchanger
    Te, Tout = zp.Te, zp.Tout
    # superheat zone (brine enters here): counter-flow ε-NTU with the vapour's mean capacity
    Tm = (Te + Tout) / 2
    vprops = vapour_props_pT(r, p, Tm)
    ρout = ρ_pT(r, p, Tout; phase = :vapor)
    hr2 = h_platehex_wanniarachchi(m_out / ρout, phx, (ρout, vprops[2], vprops[3], vprops[4]))   # as `Evaporator`: ρ at the outlet
    ΔTsup = Tout - Te
    Cref = ΔTsup > 1e-6 ? m_out * (h_out - zp.hv) / ΔTsup : m_out * vprops[4]     # mean vapour capacity
    z2 = _superheat_heat(e, Ts_in, Ts_in, ξ, Te, Tw2, hr2, Cref)
    for _ in 1:3
        z2 = _superheat_heat(e, Ts_in, (Ts_in + z2.Ts_m) / 2, ξ, Te, Tw2, hr2, Cref)
    end
    # two-phase zone: isothermal refrigerant, ε = 1 − e^(−NTU), Cooper's flux dependence solved for q
    z1 = _twophase_heat(e, z2.Ts_m, z2.Ts_m, p, ξ, Te, Tw1)
    for _ in 1:3
        z1 = _twophase_heat(e, z2.Ts_m, (z2.Ts_m + z1.Ts_out) / 2, p, ξ, Te, Tw1)
    end
    return (Qb1 = z1.Qb, Qr1 = z1.Qr, Qb2 = z2.Qb, Qr2 = z2.Qr, Ts_m = z2.Ts_m, Ts_out = z1.Ts_out, hr1 = z1.hr, hr2 = hr2)
end

_brine_props(sf, T) = (sf.ρ(T), sf.μ(T), sf.λ(T), sf.cp(T))

# superheat zone with the brine properties at Tsm: resistance of the steady ε-NTU split at the wall
function _superheat_heat(e::DynamicEvaporator, Ts_in, Tsm, ξ, Te, Tw2, hr2, Cref)
    sf, phx = e.secondaryfluid, e.plateheatexchanger
    bp = _brine_props(sf, Tsm)
    Cb = bp[1] * bp[4] * e.Vs
    hb = h_plate(e.secondary_htc, e.Vs, phx, bp)
    Cmin, Cmax = min(Cref, Cb), max(Cref, Cb)
    U = inv(inv(hb) + inv(hr2))
    NTU = U * phx.A * (1 - ξ) / Cmin
    Cr = Cmin / Cmax
    ε = (1 - exp(-NTU * (1 - Cr))) / (1 - Cr * exp(-NTU * (1 - Cr)))
    Rt = inv(ε * Cmin)
    wb = inv(hb) / (inv(hb) + inv(hr2))
    Qb = (Ts_in - Tw2) / (wb * Rt)
    return (Qb = Qb, Qr = (Tw2 - Te) / ((1 - wb) * Rt), Ts_m = Ts_in - Qb / Cb)
end

# two-phase zone with the brine properties at Tsm; the refrigerant-side resistance of the split as a
# function of the flux q (Cooper, ≥ 100 W/m²: no boiling below), q from q A₁ R_r(q) = |Tw1 − Te|
function _twophase_heat(e::DynamicEvaporator, Ts_m, Tsm, p, ξ, Te, Tw1)
    r, sf, phx = e.refrigerant, e.secondaryfluid, e.plateheatexchanger
    bp = _brine_props(sf, Tsm)
    Cb = bp[1] * bp[4] * e.Vs
    hb = h_plate(e.secondary_htc, e.Vs, phx, bp)
    A1 = phx.A * ξ
    c = _cooper_c(r, p)
    ΔT = Tw1 - Te
    # Newton on g(q) = q A₁ R_r(q) − |ΔT| with Float64 values, then one step in the number type of the
    # arguments (dual numbers of an outer derivative): the exact derivatives of the root
    hb0, Cb0, A10, c0, ΔT0 = _primal(hb), _primal(Cb), _primal(A1), _primal(c), abs(_primal(ΔT))
    q0 = max((c0 * ΔT0)^(1 / 0.33), 100.0)                 # refrigerant side alone: q = hr ΔT, hr = c q^0.67
    dg = 1.0
    for _ in 1:8
        g, dg = _flux_residual(q0, hb0, Cb0, A10, c0, ΔT0)
        q0 = max(q0 - g / dg, 1.0)
    end
    q = q0 - (q0 * A1 * _rr_split(q0, hb, Cb, A1, c)[1] - abs(ΔT)) / dg
    R, hr = _rr_split(q, hb, Cb, A1, c)
    U = inv(inv(hb) + inv(hr))
    Rt = inv((1 - exp(-U * A1 / Cb)) * Cb)
    Qb = (Ts_m - Tw1) / (Rt - R)
    return (Qb = Qb, Qr = ΔT / R, Ts_out = Ts_m - Qb / Cb, hr = hr)
end
# refrigerant-side share of the steady two-phase resistance, and the boiling coefficient, at the flux q
function _rr_split(q, hb, Cb, A1, c)
    hr = c * max(q, oftype(q, 100))^0.67
    U = inv(inv(hb) + inv(hr))
    ε = 1 - exp(-U * A1 / Cb)
    return (inv(hr) / (inv(hb) + inv(hr))) / (ε * Cb), hr
end
# g(q) = q A₁ R_r(q) − ΔT and its derivative (Float64 arguments: a dual number in q, own tag)
struct _FluxTag end
function _flux_residual(q::Float64, hb::Float64, Cb::Float64, A1::Float64, c::Float64, ΔT::Float64)
    qd = ForwardDiff.Dual{_FluxTag}(q, one(q))
    g = qd * A1 * _rr_split(qd, hb, Cb, A1, c)[1] - ΔT
    return ForwardDiff.value(g), ForwardDiff.partials(g, 1)
end

# valve flow, measured superheat and opening
function _valve_flow(v::BulbTXV, s, p, Te, xv)
    SH = xv[1] - Te
    return (m = valve_mass_flow(v.model, s.evaporator.refrigerant, s.pc, p, SH), SH_meas = SH, y = oftype(SH, NaN))
end
function _valve_flow(v::PIValve, s, p, Te, xv)
    SH = xv[1] - Te
    yr = _pi_raw(v, SH, xv[2])
    y = _smooth_clamp(yr, v.y_min, one(yr))
    return (m = valve_mass_flow(v.model, s.evaporator.refrigerant, s.pc, p, SH, y), SH_meas = SH, y = y, y_raw = yr)
end
_pi_raw(v::PIValve, SH, I) = v.y0 + v.Kp * (SH - v.SH_set + I / v.Ti)
# smooth clamp to [a, b] (smooth max and min, width 1 % of the range): C¹, for the ODE solver
function _smooth_clamp(y, a, b)
    w = (b - a) / 100
    lo = a + _smoothplus(y - a, w)
    return b - _smoothplus(b - lo, w)
end

# valve state derivatives
_valve_rates!(dx, v::BulbTXV, Tout, f, xv) = (dx[1] = (Tout - xv[1]) / v.τ; nothing)
function _valve_rates!(dx, v::PIValve, Tout, f, xv)
    dx[1] = (Tout - xv[1]) / v.τs
    dx[2] = (f.SH_meas - v.SH_set) + (f.y - f.y_raw) / v.Kp
    return nothing
end

"""
    loop_state(s::EvaporatorValveLoop, x, t, mode = TwoZone) -> NamedTuple

Quantities of the state `x` at time `t` in the configuration `mode` ([`EvaporatorMode`](@ref)):
evaporating (dew) temperature `Te`, outlet temperature `Tout`, superheat `SH` (outlet) and `SH_meas`
(bulb or sensor), outlet quality `x_out` (1 with a superheat zone), valve flow `m_in` and opening `y`
(NaN for a thermostatic valve), compressor flow `m_out`, heat flows (`Qb1`, `Qb2` from the brine,
`Qr1`, `Qr2` to the refrigerant), brine outlet `Ts_out`, inputs `Ts_in`, `speed`.
"""
loop_state(s::EvaporatorValveLoop, x, t, mode::EvaporatorMode = TwoZone) =
    mode === Flooded ? _loop_state_flooded(s, x, t) : _loop_state_two_zone(s, x, t)

function _loop_state_two_zone(s::EvaporatorValveLoop, x, t)
    e = s.evaporator
    p, ξ, h_out, Tw1, Tw2 = x[1], x[2], x[3], x[4], x[5]
    xv = _valve_states(s, x)
    zp = _zone_properties(e, p, h_out, s.h_in)
    sp = s.speed(t)
    m_out = compressor_mass_flow(with_speed(s.compressor, sp), e.refrigerant, p, zp.Tout, zero(p), s.pc)
    Ts_in = s.Ts_in(t)
    q = _zone_heat(e, zp, p, ξ, h_out, Tw1, Tw2, Ts_in, m_out)
    f = _valve_flow(s.valve, s, p, zp.Te, xv)
    return (Te = zp.Te, Tout = zp.Tout, SH = zp.Tout - zp.Te, SH_meas = f.SH_meas, m_in = f.m, y = f.y, m_out = m_out,
            Qb1 = q.Qb1, Qb2 = q.Qb2, Qr1 = q.Qr1, Qr2 = q.Qr2, Ts_m = q.Ts_m, Ts_out = q.Ts_out, Ts_in = Ts_in, speed = sp,
            hv = zp.hv, x_out = one(zp.hv), f = f)
end

# flooded: one two-phase zone over the plate (brine inlet on it), wet suction (homogeneous density)
function _loop_state_flooded(s::EvaporatorValveLoop, x, t)
    e, r = s.evaporator, s.evaporator.refrigerant
    p, h_out, Tw1 = x[1], x[3], x[4]
    xv = _valve_states(s, x)
    sat = saturated_props(r, p)
    Te, hl, hv = sat.Td, sat.hb, sat.hd
    x_out = (h_out - hl) / (hv - hl)
    sp = s.speed(t)
    c = with_speed(s.compressor, sp)
    ρsu = inv(x_out / sat.ρd + (1 - x_out) / sat.ρb)
    m_out = ρsu * c.Vs * c.speed * volumetric_efficiency(c, p, s.pc)
    Ts_in = s.Ts_in(t)
    z1 = _twophase_heat(e, Ts_in, Ts_in, p, one(p), Te, Tw1)
    for _ in 1:3
        z1 = _twophase_heat(e, Ts_in, (Ts_in + z1.Ts_out) / 2, p, one(p), Te, Tw1)
    end
    f = _valve_flow(s.valve, s, p, Te, xv)
    return (Te = Te, Tout = Te, SH = zero(Te), SH_meas = f.SH_meas, m_in = f.m, y = f.y, m_out = m_out,
            Qb1 = z1.Qb, Qb2 = zero(z1.Qb), Qr1 = z1.Qr, Qr2 = zero(z1.Qr), Ts_m = Ts_in, Ts_out = z1.Ts_out, Ts_in = Ts_in,
            speed = sp, hv = hv, x_out = x_out, f = f)
end

"""
    dynamics!(dx, x, s::EvaporatorValveLoop, t, mode = TwoZone)

Time derivatives of the states of the loop (see [`EvaporatorValveLoop`](@ref)) in the configuration
`mode` ([`EvaporatorMode`](@ref)): the refrigerant block from its mass matrix (ForwardDiff Jacobian
of the conserved quantities), the walls, the valve.
"""
function dynamics!(dx, x, s::EvaporatorValveLoop, t, mode::EvaporatorMode = TwoZone)
    # a non-finite state (solver stages: after a switch the integrator re-evaluates the previous
    # step in the new configuration, e.g. two zones at ξ = 1) gives NaN, which the solver rejects,
    # rather than an exception from the property functions
    if !all(isfinite, x)
        fill!(dx, NaN)
        return nothing
    end
    return mode === Flooded ? _dynamics_flooded!(dx, x, s, t) : _dynamics_two_zone!(dx, x, s, t)
end

function _dynamics_two_zone!(dx, x, s::EvaporatorValveLoop, t)
    e = s.evaporator
    p, ξ, h_out, Tw1, Tw2 = x[1], x[2], x[3], x[4], x[5]
    xv = _valve_states(s, x)
    ls = loop_state(s, x, t)
    J = ForwardDiff.jacobian(z -> SVector(_conserved(e, z[1], z[2], z[3], s.h_in)), SVector(p, ξ, h_out))
    A = vcat((J[1, :] + J[2, :])', (J[3, :] + J[4, :])', (J[4, :] - ls.hv * J[2, :] + p * J[5, :])')
    b = SVector(ls.m_in - ls.m_out, ls.m_in * s.h_in - ls.m_out * h_out + ls.Qr1 + ls.Qr2,
                -ls.m_out * (h_out - ls.hv) + ls.Qr2)
    dr = A \ b
    dx[1], dx[2], dx[3] = dr[1], dr[2], dr[3]
    # walls: ξ dTw1/dt + (Tw1 − Tw12) dξ/dt = (Qb1 − Qr1)/Cw, Tw12 the mean (exchange as the boundary moves)
    dξ = dr[2]
    dx[4] = ((ls.Qb1 - ls.Qr1) / e.Cw - (Tw1 - Tw2) / 2 * dξ) / ξ
    dx[5] = ((ls.Qb2 - ls.Qr2) / e.Cw - (Tw1 - Tw2) / 2 * dξ) / (1 - ξ)
    _delay_rates!(dx, s, x, ls.Tout)
    _valve_rates!(view(dx, _iv(s):length(x)), s.valve, _sensed(s, x, ls.Tout), ls.f, xv)
    return nothing
end

# flooded: mass and energy of the one zone for (p, h_out); ξ ≡ 1, Tw2 follows Tw1 (pseudo-states)
function _dynamics_flooded!(dx, x, s::EvaporatorValveLoop, t)
    e = s.evaporator
    p, h_out = x[1], x[3]
    ls = _loop_state_flooded(s, x, t)
    J = ForwardDiff.jacobian(z -> SVector(_conserved_flooded(e, z[1], z[2], s.h_in)), SVector(p, h_out))
    dr = J \ SVector(ls.m_in - ls.m_out, ls.m_in * s.h_in - ls.m_out * h_out + ls.Qr1)
    dx[1], dx[2], dx[3] = dr[1], zero(dr[1]), dr[2]
    dx[4] = (ls.Qb1 - ls.Qr1) / e.Cw
    dx[5] = dx[4]
    _delay_rates!(dx, s, x, ls.Tout)
    _valve_rates!(view(dx, _iv(s):length(x)), s.valve, _sensed(s, x, ls.Tout), ls.f, _valve_states(s, x))
    return nothing
end

"""
    switch_condition(s::EvaporatorValveLoop, x, mode, δ) -> g

Zero crossing (upwards) at which the evaporator changes configuration: `TwoZone` → `Flooded` when
the two-phase zone reaches `ξ = 1 − δ`; `Flooded` → `TwoZone` when the outlet quality reaches 1.
"""
function switch_condition(s::EvaporatorValveLoop, x, mode::EvaporatorMode, δ)
    mode === TwoZone && return x[2] - (1 - δ)
    r = s.evaporator.refrigerant
    hv = h_dew(r, x[1])
    return (x[3] - hv) / (hv - h_bubble(r, x[1]))
end

"""
    switch_mode!(x, s::EvaporatorValveLoop, mode, δ) -> new mode

Map the state `x` (in place) at a switch from `mode`: to `Flooded`, `ξ = 1`, outlet at the dew
point, one wall at the area-weighted mean temperature (wall energy conserved); to `TwoZone`, a
superheat zone of length `2δ` at the dew point, its wall at `Tw1`.
"""
function switch_mode!(x, s::EvaporatorValveLoop, mode::EvaporatorMode, δ)
    hv = h_dew(s.evaporator.refrigerant, x[1])
    if mode === TwoZone
        x[4] = x[2] * x[4] + (1 - x[2]) * x[5]
        x[2], x[3], x[5] = one(x[2]), hv, x[4]
        return Flooded
    end
    x[2], x[3], x[5] = 1 - 2δ, hv, x[4]
    return TwoZone
end

"""
    SwitchedLoop(loop, mode = TwoZone; δ = 1e-3)

The loop with its current configuration (the ODE parameter of [`simulate`](@ref)) and the switches
made (`switches`: time, new mode); `mode_at(w, t)` the configuration at time `t`, `loop_state(w, x, t)`.
"""
struct SwitchedLoop{L <: EvaporatorValveLoop}
    loop::L
    mode::Base.RefValue{EvaporatorMode}
    switches::Vector{Tuple{Float64, EvaporatorMode}}
    initial::EvaporatorMode
    δ::Float64
end
SwitchedLoop(loop::EvaporatorValveLoop, mode::EvaporatorMode = TwoZone; δ = 1e-3) =
    SwitchedLoop(loop, Ref(mode), Tuple{Float64, EvaporatorMode}[], mode, Float64(δ))

"Configuration of a [`SwitchedLoop`](@ref) at time `t` (after the switches up to `t`)."
function mode_at(w::SwitchedLoop, t)
    m = w.initial
    for (ts, ms) in w.switches
        ts <= t || break
        m = ms
    end
    return m
end
loop_state(w::SwitchedLoop, x, t) = loop_state(w.loop, x, t, mode_at(w, t))
dynamics!(dx, x, w::SwitchedLoop, t) = dynamics!(dx, x, w.loop, t, w.mode[])

"""
    steady_residual!(r, x, s::EvaporatorValveLoop, t = 0.0)

Steady-state equations of the loop at the inputs of time `t`, scaled: mass balance (by the
compressor flow), refrigerant energy of the whole evaporator and of the superheat zone (by
`ṁ Δh_lv`), wall balances (by the same), the valve states at rest. Zero where `dynamics!` is zero.
"""
function steady_residual!(r, x, s::EvaporatorValveLoop, t = 0.0)
    p, ξ, h_out, Tw1, Tw2 = x[1], x[2], x[3], x[4], x[5]
    ls = loop_state(s, x, t)
    Qs = ls.m_out * (ls.hv - s.h_in)
    r[1] = (ls.m_in - ls.m_out) / ls.m_out
    r[2] = (ls.m_in * s.h_in - ls.m_out * h_out + ls.Qr1 + ls.Qr2) / Qs
    r[3] = (-ls.m_out * (h_out - ls.hv) + ls.Qr2) / Qs
    r[4] = (ls.Qb1 - ls.Qr1) / Qs
    r[5] = (ls.Qb2 - ls.Qr2) / Qs
    for i in 6:(_iv(s) - 1)                                      # delay chain at the outlet temperature
        r[i] = ls.Tout - x[i]
    end
    _valve_rest!(view(r, _iv(s):length(x)), s.valve, ls, _valve_states(s, x))
    return nothing
end
_valve_rest!(r, v::BulbTXV, ls, xv) = (r[1] = ls.Tout - xv[1]; nothing)
_valve_rest!(r, v::PIValve, ls, xv) = (r[1] = ls.Tout - xv[1]; r[2] = ls.SH_meas - v.SH_set; nothing)

"""
    simulate(s::EvaporatorValveLoop, x0, tspan; mode = TwoZone, δ = 1e-3, alg, kwargs...)

Integrate the loop from the state `x0` in the configuration `mode` over `tspan` [s] (needs
`OrdinaryDiffEqRosenbrock`, package extension), switching between `TwoZone` and `Flooded` at the
zero crossings of [`switch_condition`](@ref) (superheat zone length `δ`): `Rodas5P` with a
finite-difference Jacobian by default; `kwargs` to `solve` (e.g. `tstops` at input steps, `saveat`,
`reltol`, `abstol`). Returns the ODE solution; its parameter `sol.prob.p` is the
[`SwitchedLoop`](@ref) with the switches made (`loop_state(sol.prob.p, x, t)`).
"""
function simulate end
