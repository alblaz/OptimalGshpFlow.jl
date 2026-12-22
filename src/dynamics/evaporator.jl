#=
Dynamic evaporator with its expansion valve (D1, user 2026-12-12): the long transients of a heat pump
come from the heat exchangers, where most of the mass is, and the valve is the actuator; at low
evaporating temperature units can hunt (oscillate without settling). First step: the plate
evaporator alone, between a scroll compressor (suction) and a fixed condensing pressure and liquid
state (valve inlet), with the brine inlet temperature and the compressor speed as inputs.

Moving boundary, two zones (two-phase from the valve, superheat to the outlet), pure fluid, no
refrigerant pressure drop. States: evaporating pressure `p`, two-phase length fraction `ξ`, outlet
enthalpy `h_out`, wall temperatures `Tw1`, `Tw2`, and the valve's states. The superheat zone can be
split into N cells of equal length moving with the boundary (enthalpies h₁ … h_N = h_out, walls
Tw2₁ … Tw2_N): its distributed lag (the wall and vapour along the zone), which one lumped zone
collapses into a first-order response; N = 1 is the two-zone model. The refrigerant balances are
written for the conserved quantities of the zones (mass `M_k`, internal energy `U_k = ∫(ρh − p) dV`),
whose derivatives in the states (ForwardDiff) form the mass matrix; the interface flow is eliminated:
- total mass: d(M₁ + M₂)/dt = ṁ_in − ṁ_out;
- total energy: d(U₁ + U₂)/dt = ṁ_in h_in − ṁ_out h_out + Q_r1 + Q_r2;
- superheat zone: dU₂/dt − h_v dM₂/dt + p dV₂/dt = −ṁ_out (h_out − h_v) + Q_r2 (its energy minus the
  enthalpy carried by the interface flow ṁ₁₂ = dM₂/dt + ṁ_out, at the saturated vapour, and the
  boundary work); with N cells, for each cell k (h₀ = h_v, the flows between cells eliminated from
  the outlet, ṁ_k,k+1 = ṁ_out + Σ_{j>k} dM_j/dt):
  dU_k/dt + p dV_k/dt − h_{k−1} dM_k/dt − (h_{k−1} − h_k) Σ_{j>k} dM_j/dt = ṁ_out (h_{k−1} − h_k) + Q_rk.
Two-phase zone mean density from the void model over the inlet quality to 1 at a fixed reference
mass flux (Jensen & Tummescheit 2002: mean void invariant in time), its mean ρh = ᾱ ρ_v h_v +
(1 − ᾱ) ρ_l h_l; superheat cells at the vapour states (p, (h_{k−1} + h_k)/2).

Heat transfer: the brine (quasi-steady: ≈ 1 s residence time) meets the superheat zone first. In each
zone the thermal resistance between the brine inlet and the refrigerant is that of the steady
ε-NTU model of `Evaporator` (two-phase: 1 − e^(−NTU), Cooper × 1.5 boiling; superheat: counter-flow
with the vapour capacity, Wanniarachchi), split between the brine–wall and wall–refrigerant sides in
proportion to 1/h_brine and 1/h_ref: the heat flows of the steady evaporator at steady state, a wall
temperature between in the transients; each superheat cell as a counter-flow ε-NTU from its
refrigerant inlet (brine through the cells from the outlet end). Walls: one temperature per zone or
cell, share of the plates' heat capacity by length; when the boundaries move the wall is exchanged
at the mean of the adjacent temperatures (conservative).

Dryout (user 2026-12-14, the outlet branch of the MSS line): with `x_dryout < 1` the two-phase zone
has a mist part at its high-quality end (x_d → 1, met first by the brine) with the coefficient of
saturated vapour (Claesson 2005: single-phase gas coefficient in the mist; his fit of the boiling
data with mist used a Cooper constant of 1.385 instead of 1.5, `cooper`). The split is quasi-steady:
no state of its own; the wetted share follows from the steady quality profile (the mist part
carries the heat of x_d → 1), the mist part's wall at its local steady state. The inventory is
unchanged (the mean void over x_in → 1 does not depend on the heat transfer). Dryout in plate
evaporators is uncertain (docs/dev/hunting-literature.md): a parameter for sensitivity studies. Use
it for the steady capacity, not for stability: resolved in space and time (finite volumes,
examples/distributed_outlet.jl) dryout does not stabilise the superheat loop as this quasi-steady
split does (docs/dev/ROADMAP.md, 2026-12-15).

Zone switching (user 2026-12-13: floodback, hunting): when the two-phase zone reaches the outlet
(ξ → 1 − δ) the evaporator becomes *flooded*: one two-phase zone over the whole plate, outlet quality
`x_out < 1` (state `h_out` below the dew enthalpy), the compressor drawing wet vapour (homogeneous
density at the suction); `ξ` held at 1 and `Tw2` following `Tw1` (pseudo-states, a constant state
vector). It switches back when `x_out` reaches 1, with a superheat zone of length 2δ (hysteresis).
Mass and energy are conserved across a switch up to O(δ) (the superheat zone's content).
=#

"""
    DynamicEvaporator(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void,
                      void = BhagwatGhajar(), secondary_htc = Wanniarachchi(), Cw = plate_heat_capacity(plateheatexchanger),
                      cells = 1, x_dryout = 1.0, cooper = 1.5)

Plate evaporator for dynamic simulation (moving boundary, two zones; pure fluid, no refrigerant
pressure drop): brine volume flow `Vs` [m³/s], void-fraction model `void` evaluated at the
reference mass flux `G_void` [kg/(m² s)] (time-invariant mean void), wall heat capacity `Cw` [J/K],
the superheat zone in `cells` cells moving with the boundary (its distributed lag; 1: one zone),
`void_flow_weight` w ∈ [0, 1]: the mean void at G_void + w (G(ṁ_in) − G_void), with G(ṁ_in) the
channel mass flux of the valve's flow (floored at `G_void_min`): 0 the fixed `G_void`, 1 a mean void
following the inlet flow instantly (at rest the operating point's mass flux); its value is uncertain
and it damps the superheat oscillation; dryout quality `x_dryout` (≥ 1: none; below, a quasi-steady mist part with the vapour coefficient
at the high-quality end of the two-phase zone) and the leading constant `cooper` of the Cooper ×
boiling correlation (1.5; Claesson's fit with mist: 1.385).
See [`EvaporatorValveLoop`](@ref) for the states and equations.
"""
struct DynamicEvaporator{N, R <: AbstractRefrigerant, S <: SecondaryFluid, P <: PlateHeatExchanger, W <: PlateHeatTransfer,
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
    x_dryout::T              # dryout quality (≥ 1: none)
    cooper::T                # leading constant of the Cooper boiling correlation
    void_flow_weight::T      # mean void at G_void + w (G(ṁ_in) − G_void): 0 fixed, 1 following the flow
    G_void_min::T            # its floor (a closing valve)
end
function DynamicEvaporator(; refrigerant, secondaryfluid, plateheatexchanger, Vs, G_void, void::VoidFraction = BhagwatGhajar(),
                           secondary_htc::PlateHeatTransfer = Wanniarachchi(), Cw = plate_heat_capacity(plateheatexchanger),
                           cells::Int = 1, x_dryout = 1.0, cooper = 1.5, void_flow_weight = 0.0, G_void_min = 0.2 * G_void)
    cells >= 1 || throw(ArgumentError("DynamicEvaporator: cells ≥ 1"))
    0 < x_dryout || throw(ArgumentError("DynamicEvaporator: x_dryout > 0"))
    G_void_min > 0 || throw(ArgumentError("DynamicEvaporator: G_void_min > 0"))
    0 <= void_flow_weight <= 1 || throw(ArgumentError("DynamicEvaporator: 0 ≤ void_flow_weight ≤ 1"))
    Vs, G_void, Cw, x_dryout, cooper, void_flow_weight, G_void_min =
        promote(float(Vs), float(G_void), float(Cw), float(x_dryout), float(cooper), float(void_flow_weight), float(G_void_min))
    return _dynamic_evaporator(Val(cells), refrigerant, secondaryfluid, plateheatexchanger, secondary_htc, void, Vs, G_void, Cw,
                               oftype(Vs, channel_volume(plateheatexchanger)), x_dryout, cooper, void_flow_weight, G_void_min)
end
_dynamic_evaporator(::Val{N}, r::R, sf::S, phx::P, w::W, v::V, Vs::T, G::T, Cw::T, Vol::T, xd::T, C::T, ff::T, Gmin::T) where {N, R, S, P, W, V, T} =
    DynamicEvaporator{N, R, S, P, W, V, T}(r, sf, phx, w, v, Vs, G, Cw, Vol, xd, C, ff, Gmin)
"Number of cells of the superheat zone of a [`DynamicEvaporator`](@ref)."
ncells(::DynamicEvaporator{N}) where {N} = N

"""
    plate_heat_capacity(phx; t = 0.0004, ρ = 7900.0, c = 500.0) -> Cw [J/K]

Heat capacity of the plates of a brazed plate heat exchanger: `np` stainless plates of thickness
`t` over the projected area `L W` (corrugation included through `ϕ`), density `ρ` and specific heat `c`
(the copper braze and the end plates not counted).
"""
plate_heat_capacity(phx::PlateHeatExchanger; t = 0.0004, ρ = 7900.0, c = 500.0) = phx.np * phx.L * phx.W * phx.ϕ * t * ρ * c

"""
    ValveFriction(Δp; Δps = Δp, τv = 1.0, τσ = 0.1, w = 0.05)

Friction on the stem of a thermostatic valve, kinetic `Δp` and static (breakaway) `Δps ≥ Δp`, as
pressures on the diaphragm [Pa], expressed as superheat bands through the slope of the saturation
curve at the evaporating temperature, H = Δp / (dp_sat/dT) (Clausius–Clapeyron: wider at low
evaporating temperature; constant in flow units, as the valve gain ∝ dp_sat/dT). The stem (state
`SH_v`) is stuck until the bulb signal departs from it by more than the static band H_s, then slides
(state `σ` → 1, time constant `τσ`) towards the kinetic band H_k with the time constant `τv`,
sticking again when it is reached: with H_s > H_k it jumps by H_s − H_k at breakaway (stick-slip,
the "snap" of Mithraratne & Wijeysundera 2002), with H_s = H_k a play operator. Smooth switches of
width `w` [K]. Hysteresis of this kind makes a TXV loop that is stable with a linear valve hunt
(Mithraratne & Wijeysundera 2002, measured on a Danfoss TEN2: loop ≈ 0.4 bar wide); to calibrate or
scan.
"""
struct ValveFriction{T <: Real}
    Δp::T
    Δps::T
    τv::T
    τσ::T
    w::T
end
function ValveFriction(Δp; Δps = Δp, τv = 1.0, τσ = 0.1, w = 0.05)
    Δps >= Δp || throw(ArgumentError("ValveFriction: static friction Δps ≥ kinetic Δp"))
    return ValveFriction(promote(float(Δp), float(Δps), float(τv), float(τσ), float(w))...)
end

"""
    BulbTXV(model::ThermostaticValve; τ = 40.0, friction = nothing, stroke = Inf, T_mop = Inf)

Thermostatic valve with its bulb: the flow of `model` ([`valve_mass_flow`](@ref)) at the superheat
the bulb senses, `T_bulb − T_e`; the bulb temperature follows the evaporator outlet with the time
constant `τ` [s] (bulb mass and contact with the suction line; typically 20–60 s). State: `T_bulb`;
with `friction` ([`ValveFriction`](@ref)) also the stem position as a superheat `SH_v`, at which the
flow is evaluated. Options (user 2026-12-15, superheat at high evaporating temperature):
- `stroke`: the largest lift relative to the rated one (the lift (SH − SS)/OS is 1 at the rated
  capacity): fully open beyond, the superheat then rises with the load;
- `T_mop` [K]: a MOP (limited) bulb charge: the bulb pressure stops rising at the saturation
  pressure of `T_mop + SS`, so the valve closes as the evaporating temperature reaches `T_mop`
  (it caps the evaporating pressure; the superheat rises instead).
"""
struct BulbTXV{M <: ThermostaticValve, T <: Real, F <: Union{Nothing, ValveFriction}}
    model::M
    τ::T
    friction::F
    stroke::T                # maximum lift relative to the rated one (Inf: none)
    T_mop::T                 # MOP charge: evaporating temperature at which the valve closes (Inf: none)
end
BulbTXV(model::ThermostaticValve; τ = 40.0, friction::Union{Nothing, ValveFriction} = nothing, stroke = Inf, T_mop = Inf) =
    BulbTXV(model, oftype(model.k, τ), friction, oftype(model.k, stroke), oftype(model.k, T_mop))

"""
    PIValve(model::ElectronicValve; SH_set = model.SH_min, Kp = 0.05, Ti = 60.0, τs = 10.0, y0 = 0.6, y_min = model.y_close,
            T_mop = Inf, K_mop = 10.0, τp = nothing, hold = nothing)

Electronic valve (orifice of `model`) with a PI superheat controller: the opening
`y = y0 + Kp (e + I/Ti)`, `e = SH_meas − SH_set` [K], clamped smoothly to `[y_min, 1]` with
back-calculation anti-windup (`dI/dt = e + (y − y_raw)/Kp`); the superheat measured by a sensor
whose temperature follows the evaporator outlet with the time constant `τs` [s]. `Kp` [1/K], `Ti` [s]:
assumptions to vary (superheat controllers are PI with adaptive and MSS functions not modelled
here). States: sensor temperature `T_s`, integral `I` [K s]. Fully open (y = 1) the superheat rises
above the setpoint (the integrator held by the anti-windup). MOP option (`T_mop` [K], as the MOP
function of EEV drivers): the upper limit of the opening falls as y_min + (1 − y_min)
e^(−K_mop (T_e − T_mop)⁺), capping the evaporating temperature ≈ 1/K_mop above `T_mop`.
Pressure-signal filter (`τp` [s], user 2026-12-15): the evaporating temperature in the measured
superheat lagged with the time constant `τp` (state `Te_f`), as a filtered pressure transducer or a
temperature–temperature measurement (the inlet sensor lagging like the outlet one); with the fast
pressure and the slow temperature sensor (`τp = nothing`) a drop of the evaporating pressure reads
as a rise of the superheat and the controller over-feeds the evaporator (floodback after a brine
drop, docs/dev/ROADMAP.md). Lagging the pressure signal does not cure it: τp ≳ τs makes the loop
hunt (D2b-2), so the option is off by default.
Start function (`hold`, user 2026-12-16): a function of time returning an opening to hold, or `NaN`
when the controller acts, as the start opening and start-up time of EEV drivers (at a compressor
start the suction pressure falls within a second while the sensor still reads the pipe at rest: the
controller would read a superheat and over-feed). While held the integrator tracks the held opening
(time constant 0.1 s), so the controller takes over without a bump. E.g. `hold = t -> t < 60 ? 0.4 : NaN`.
"""
struct PIValve{M <: ElectronicValve, T <: Real, P <: Union{Nothing, Real}, H}
    model::M
    SH_set::T
    Kp::T
    Ti::T
    τs::T
    y0::T
    y_min::T
    T_mop::T                 # MOP: evaporating temperature above which the opening is capped (Inf: none)
    K_mop::T                 # [1/K]
    τp::P                    # pressure-signal filter [s] (nothing: none)
    hold::H                  # start function: t -> opening held, NaN when the controller acts (nothing: none)
end
function PIValve(model::ElectronicValve; SH_set = model.SH_min, Kp = 0.05, Ti = 60.0, τs = 10.0, y0 = 0.6, y_min = model.y_close,
                 T_mop = Inf, K_mop = 10.0, τp = nothing, hold = nothing)
    v = promote(float.((SH_set, Kp, Ti, τs, y0, y_min, T_mop, K_mop))...)
    return PIValve(model, v..., τp === nothing ? nothing : oftype(v[1], τp), hold)
end

n_valve_states(::BulbTXV{M, T, Nothing}) where {M, T} = 1
n_valve_states(::BulbTXV{M, T, <:ValveFriction}) where {M, T} = 3
n_valve_states(::PIValve{M, T, Nothing}) where {M, T} = 2
n_valve_states(::PIValve{M, T, <:Real}) where {M, T} = 3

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
abstract type SensorPath end
"""
    SensorDelay(θ; n = 4)

Dead time `θ` [s] of the superheat sensor, as `n` first-order lags: [`SensorPath`](@ref OptimalGshpFlow.SensorPath).
"""
struct SensorDelay{N, T <: Real} <: SensorPath
    θ::T
end
SensorDelay(θ; n::Int = 4) = (n >= 0 && (n == 0 || θ > 0)) ? SensorDelay{n, typeof(float(θ))}(float(θ)) :
    throw(ArgumentError("SensorDelay: n ≥ 0, θ > 0 with lags"))
n_delay_states(::SensorDelay{N}) where {N} = N

"""
    SuctionLine(; L = 0.3, D = 0.0111, t = 0.0008, ρw = 8960.0, cw = 385.0, n = 1)

The suction pipe between the evaporator outlet and the bulb or sensor (strapped on it): inner
diameter `D`, wall thickness `t` [m], length `L` [m], wall density `ρw` and specific heat `cw`
(copper), insulated outside, in `n` wall segments (states `T_p1 … T_pn`). The vapour is quasi-steady
(residence time ≪ 1 s) and exchanges with the wall by forced convection at the current flow
(Gnielinski, [`nusselt_circularpipe`](@ref), vapour at the evaporator outlet): the bulb or sensor
reads the wall at the end, a thermal lag ≈ ρw cw t / h that grows at low flow (h ∝ ṁ^0.8). The
default: 1/2" copper (12.7 × 0.8 mm), bulb 0.3 m downstream.
"""
struct SuctionLine{N, T <: Real} <: SensorPath
    L::T
    D::T
    t::T
    ρw::T
    cw::T
end
SuctionLine(; L = 0.3, D = 0.0111, t = 0.0008, ρw = 8960.0, cw = 385.0, n::Int = 1) =
    n >= 1 ? SuctionLine{n, Float64}(Float64(L), Float64(D), Float64(t), Float64(ρw), Float64(cw)) :
    throw(ArgumentError("SuctionLine: n ≥ 1"))
n_delay_states(::SuctionLine{N}) where {N} = N
"Heat capacity [J/K] of the wall of a [`SuctionLine`](@ref)."
pipe_heat_capacity(l::SuctionLine) = l.ρw * l.cw * π * ((l.D + 2l.t)^2 - l.D^2) / 4 * l.L
# inside heat transfer coefficient of the vapour at (p, T), flow m
function _pipe_htc(l::SuctionLine, r, p, T, m)
    ρ, μ, λ, cp = vapour_props_pT(r, p, T)
    Re = 4 * m / (π * l.D * μ)
    return nusselt_circularpipe(Re, μ * cp / λ) * λ / l.D, cp
end
"""
    sensor_time_constant(s::EvaporatorValveLoop, x, t) -> τ [s]

Thermal time constant of the suction pipe wall at the sensor, `C / (h A)` at the state `x` (zero
without a [`SuctionLine`](@ref)).
"""
sensor_time_constant(s, x, t) = _sensor_tc(s.delay, s, x, t)
_sensor_tc(::SensorDelay, s, x, t) = 0.0
function _sensor_tc(l::SuctionLine, s, x, t)
    ls = loop_state(s, x, t)
    h, _ = _pipe_htc(l, s.evaporator.refrigerant, x[1], ls.Tout, ls.m_out)
    return pipe_heat_capacity(l) / (h * π * l.D * l.L)
end

"""
    MSSLine(; θmin, θmax, Qmin, Qmax, Te_ref = 273.15, dθdTe = 0.0)

Minimum stable superheat (MSS) of an evaporator as a function of its load and evaporating
temperature: `θmin` [K] up to `Qmin` [W], `θmax` above `Qmax`, linear between (the piecewise MSS
line of Chen et al. 2008; Huelle's MSS line), plus `dθdTe` [K/K] per kelvin of evaporating
temperature below `Te_ref` [K]. The measured MSS lines were taken at fixed evaporating and
condensing temperatures (Huang et al. 2019), so the Te dependence is not covered by them; the
suggested mechanisms (onset of nucleate boiling, friction, low refrigerant velocity) and practice
(hunting at low evaporating temperature) point to an MSS rising as Te falls. An *input* to
calibrate on measurements: the mechanism is not settled (`docs/dev/hunting-literature.md`).
"""
struct MSSLine{T <: Real}
    θmin::T
    θmax::T
    Qmin::T
    Qmax::T
    Te_ref::T
    dθdTe::T
end
MSSLine(; θmin, θmax, Qmin, Qmax, Te_ref = 273.15, dθdTe = 0.0) =
    MSSLine(promote(float.((θmin, θmax, Qmin, Qmax, Te_ref, dθdTe))...)...)
"Minimum stable superheat [K] of the [`MSSLine`](@ref) `l` at the load `Q` [W] and evaporating temperature `Te` [K]."
function minimum_stable_superheat(l::MSSLine, Q, Te = l.Te_ref)
    θ = Q <= l.Qmin ? oftype(float(Q), l.θmin) : Q >= l.Qmax ? oftype(float(Q), l.θmax) :
        l.θmin + (l.θmax - l.θmin) * (Q - l.Qmin) / (l.Qmax - l.Qmin)
    return θ + l.dθdTe * max(l.Te_ref - Te, zero(Te))
end

"""
    MistOutlet(line::MSSLine; k = 2.0)
    NoMist()

What the bulb or sensor sees at the evaporator outlet. Below the minimum stable superheat θ_MSS of
`line` the outlet carries mist (liquid reaching the outlet: Huelle; observed by Huang et al. 2019)
and the sensed superheat falls faster than the equilibrium one: SH_s = SH − k (θ_MSS − SH) for
SH < θ_MSS (≥ 0), SH above: the valve-to-sensed-superheat gain multiplied by 1 + k everywhere
below the MSS line, so that operation below it is unstable for a loop tuned above it (the MSS
line's defining property). Energy is unchanged (the outlet enthalpy is the state); only the
temperature reaching the sensor path is not in equilibrium. `k` a gain amplification (no data:
scan it; the real signal below the MSS is erratic, which a deterministic law can only bound).
`NoMist()`: the equilibrium outlet temperature (default).
"""
abstract type OutletSensing end
struct NoMist <: OutletSensing end
"""
    MistOutlet(line::MSSLine; k = 2.0)

Mist at the evaporator outlet below the minimum stable superheat of `line`: [`OutletSensing`](@ref OptimalGshpFlow.OutletSensing).
"""
struct MistOutlet{L <: MSSLine, T <: Real} <: OutletSensing
    line::L
    k::T
end
MistOutlet(line::MSSLine; k = 2.0) = MistOutlet(line, oftype(line.θmin, k))
_sensed_superheat(::NoMist, SH, Q, Te) = SH
function _sensed_superheat(m::MistOutlet, SH, Q, Te)
    θ = minimum_stable_superheat(m.line, Q, Te)
    SH >= θ && return SH
    return _smoothplus(SH - m.k * (θ - SH), oftype(SH, 0.05))       # ≥ 0, smooth (Newton from low superheat)
end

"""
    EvaporatorValveLoop(; evaporator, compressor, valve, pc, h_in, Ts_in, speed, delay = SensorDelay(0.0; n = 0),
                        outlet = NoMist())

The dynamic evaporator ([`DynamicEvaporator`](@ref)) between its expansion valve (`valve`:
[`BulbTXV`](@ref) or [`PIValve`](@ref)), fed with liquid of enthalpy `h_in` at the fixed condensing
pressure `pc`, and a [`ScrollCompressor`](@ref) `compressor` drawing the outlet vapour at the relative
speed `speed(t)`; brine inlet temperature `Ts_in(t)` [K]. Inputs are functions of time [s]. The bulb
or sensor sees the outlet temperature through `delay`: a generic dead time ([`SensorDelay`](@ref))
or the suction pipe it is strapped on ([`SuctionLine`](@ref)); `outlet` what reaches it from the
evaporator outlet ([`MistOutlet`](@ref) below a minimum stable superheat).

States `x` (`dynamic_state_names`): `p` [Pa], `ξ` (two-phase share of the plate length), the
superheat cells' outlet enthalpies (`h_1 …`, `h_out`) [J/kg], `Tw1`, the superheat cells' walls
(`Tw2`, or `Tw2_1 …`) [K], the delay's (`T_d1 …`), then the valve's (`T_bulb`; or `T_s`, `I`). [`dynamics!`](@ref) gives
`dx/dt`; [`steady_residual!`](@ref) the scaled steady-state equations; [`loop_state`](@ref) the
quantities of a state (superheat, flows, heat).
"""
struct EvaporatorValveLoop{E <: DynamicEvaporator, C <: ScrollCompressor, V, D <: SensorPath, O <: OutletSensing, F1, F2, T <: Real}
    evaporator::E
    compressor::C
    valve::V
    delay::D
    outlet::O
    pc::T
    h_in::T
    Ts_in::F1
    speed::F2
end
function EvaporatorValveLoop(; evaporator, compressor::ScrollCompressor, valve, pc, h_in, Ts_in, speed,
                             delay::SensorPath = SensorDelay(0.0; n = 0), outlet::OutletSensing = NoMist())
    pc, h_in = promote(float(pc), float(h_in))
    return EvaporatorValveLoop(evaporator, compressor, valve, delay, outlet, pc, h_in, Ts_in, speed)
end

dynamic_state_names(s::EvaporatorValveLoop) =
    (:p, :ξ, _h_names(s.evaporator)..., :Tw1, _tw_names(s.evaporator)..., _delay_state_names(s.delay)..., _valve_state_names(s.valve)...)
_h_names(::DynamicEvaporator{N}) where {N} = (ntuple(k -> Symbol(:h_, k), Val(N - 1))..., :h_out)
_tw_names(::DynamicEvaporator{N}) where {N} = N == 1 ? (:Tw2,) : ntuple(k -> Symbol(:Tw2_, k), Val(N))
_delay_state_names(::SensorDelay{N}) where {N} = ntuple(i -> Symbol(:T_d, i), Val(N))
_delay_state_names(::SuctionLine{N}) where {N} = ntuple(i -> Symbol(:T_p, i), Val(N))
# state layout: p, ξ, h_1 … h_N (= h_out), Tw1, Tw2_1 … Tw2_N, delay, valve
_ih(s::EvaporatorValveLoop) = 2 + ncells(s.evaporator)            # h_out
_iTw1(s::EvaporatorValveLoop) = 3 + ncells(s.evaporator)
_id(s::EvaporatorValveLoop) = 4 + 2 * ncells(s.evaporator)        # first delay state
_iv(s::EvaporatorValveLoop) = _id(s) + n_delay_states(s.delay)    # first valve state
_valve_states(s, x) = view(x, _iv(s):length(x))
_hs(s::EvaporatorValveLoop, x) = ntuple(k -> x[2 + k], Val(ncells(s.evaporator)))
_tws(s::EvaporatorValveLoop, x) = ntuple(k -> x[_iTw1(s) + k], Val(ncells(s.evaporator)))
# temperature reaching the bulb or sensor
_sensed(s::EvaporatorValveLoop, x, Tout) = n_delay_states(s.delay) == 0 ? Tout : x[_iv(s) - 1]
# delay chain rates (none without lags)
_delay_rates!(dx, s::EvaporatorValveLoop, x, ls, p) = _path_rates!(dx, s.delay, s, x, ls, p)
function _path_rates!(dx, d::SensorDelay, s, x, ls, p)
    N = n_delay_states(d)
    N == 0 && return nothing
    k, i0 = N / d.θ, _id(s)
    dx[i0] = k * (ls.Tsens - x[i0])
    for i in (i0 + 1):(i0 + N - 1)
        dx[i] = k * (x[i - 1] - x[i])
    end
    return nothing
end
# suction pipe: vapour through the wall segments (quasi-steady, ε = 1 − e^(−NTU) per segment)
function _path_rates!(dx, l::SuctionLine{N}, s, x, ls, p) where {N}
    h, cp = _pipe_htc(l, s.evaporator.refrigerant, p, ls.Tout, ls.m_out)
    a = exp(-h * π * l.D * l.L / N / (ls.m_out * cp))
    C = pipe_heat_capacity(l) / N
    Tv, i0 = ls.Tsens, _id(s)
    for i in 0:(N - 1)
        Tw = x[i0 + i]
        Tv2 = Tw + (Tv - Tw) * a
        dx[i0 + i] = ls.m_out * cp * (Tv - Tv2) / C
        Tv = Tv2
    end
    return nothing
end
_valve_state_names(v::BulbTXV) = n_valve_states(v) == 1 ? (:T_bulb,) : (:T_bulb, :SH_v, :σ)
_valve_state_names(v::PIValve) = v.τp === nothing ? (:T_s, :I) : (:T_s, :I, :Te_f)

# Cooper × 1.5 (as `evaporator_uvalue_twophase`) is h = c q^0.67: the constant c
_cooper_c(r, p, C = 1.5) = C * 55 * (p / critical_pressure(r))^0.12 / ((-log10(p / critical_pressure(r)))^0.55 *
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


# conserved quantities of the zones at (p, ξ, h_1 … h_N): SVector (M₁, U₁, M₂₁ … M₂N, U₂₁ … U₂N, V_cell)
function _conserved(e::DynamicEvaporator{N}, p, ξ, hs::NTuple{N}, h_in, G = e.G_void) where {N}
    r, V = e.refrigerant, e.V
    sat = saturation_props(e.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    x_in = (h_in - hl) / (hv - hl)
    ρ1 = twophase_density(e.void, sat, x_in, one(x_in), G, plate_flow(e.plateheatexchanger, 1))
    α1 = (ρl - ρ1) / (ρl - ρv)                                   # mean void fraction
    ρh1 = α1 * ρv * hv + (1 - α1) * ρl * hl
    V1, Vc = ξ * V, (1 - ξ) * V / N
    ρc = ntuple(k -> ρ_pT(r, p, vapour_T_ph(r, p, (_h_prev(hs, hv, k) + hs[k]) / 2); phase = :vapor), Val(N))
    Mc = ntuple(k -> Vc * ρc[k], Val(N))
    Uc = ntuple(k -> Vc * (ρc[k] * (_h_prev(hs, hv, k) + hs[k]) / 2 - p), Val(N))
    return SVector(V1 * ρ1, V1 * (ρh1 - p), Mc..., Uc..., Vc)
end
# enthalpy at the inlet of superheat cell k (the dew point for the first)
_h_prev(hs, hv, k) = k == 1 ? oftype(hs[1], hv) : hs[k - 1]

# the mass flux of the mean void: G_void + w (G(ṁ_in) − G_void), w = `void_flow_weight` (0: the fixed
# reference; 1: the channel mass flux of the valve's flow at (p, valve states)), smoothly floored at
# `G_void_min`. A function of
# states only (the valve flow depends on p and the valve states), so the conserved quantities stay
# functions of the state: mass and energy are conserved exactly, the valve states enter the mass
# matrix (their rates known explicitly). With w = 1 at rest the mean void is at the operating point's
# mass flux (Rasmussen et al. in Wen & Mishra 2018: over a wide operating range the mean void should
# follow the condition). How fast and how fully the in-situ void follows a flow change is uncertain
# (the whole zone at the inlet flow, instantly, is the upper bound): the weight brackets it; it damps
# the superheat oscillation markedly (docs/dev/ROADMAP.md, 2026-12-15)
function _void_flux(s::EvaporatorValveLoop, p, xv)
    e = s.evaporator
    iszero(e.void_flow_weight) && return e.G_void + zero(p) * zero(eltype(xv))
    m = _valve_flow(s.valve, s, p, T_dew(e.refrigerant, p), xv).m
    G = e.G_void + e.void_flow_weight * (channel_mass_flux(e.plateheatexchanger, m) - e.G_void)
    Gm = e.G_void_min
    return Gm + _softplus(G - Gm, oftype(G, 0.05 * Gm))
end

# refrigerant mass and internal energy of the evaporator in the configuration `mode`
function _inventory(s::EvaporatorValveLoop, x, mode::EvaporatorMode = TwoZone)
    e = s.evaporator
    G = _void_flux(s, x[1], _valve_states(s, x))
    mode === Flooded && return _conserved_flooded(e, x[1], x[_ih(s)], s.h_in, G)
    N = ncells(e)
    c = _conserved(e, x[1], x[2], _hs(s, x), s.h_in, G)
    M, U = c[1], c[2]
    for k in 1:N
        M += c[2 + k]
        U += c[2 + N + k]
    end
    return (M, U)
end

# flooded: conserved mass and internal energy (M, U) of one two-phase zone from x_in to x_out
function _conserved_flooded(e::DynamicEvaporator, p, h_out, h_in, G = e.G_void)
    r, V = e.refrigerant, e.V
    sat = saturation_props(e.void, r, p)
    ρl, ρv = sat[1], sat[2]
    hl, hv = h_bubble(r, p), h_dew(r, p)
    x_in, x_out = (h_in - hl) / (hv - hl), (h_out - hl) / (hv - hl)
    flow = plate_flow(e.plateheatexchanger, 1)
    # beyond x = 1 (trial steps overshooting the switch) the excess as vapour: C¹ in x_out
    ρ1 = x_out <= 1 ? twophase_density(e.void, sat, x_in, x_out, G, flow) :
         ((1 - x_in) * twophase_density(e.void, sat, x_in, one(x_out), G, flow) + (x_out - 1) * ρv) / (x_out - x_in)
    α1 = (ρl - ρ1) / (ρl - ρv)
    return (V * ρ1, V * (α1 * ρv * hv + (1 - α1) * ρl * hl - p))
end

# heat flows of the two zones (brine → wall `Qb`, wall → refrigerant `Qr`) and the brine temperatures;
# brine properties at the zone's mean temperature (as the steady model), by a short fixed point
function _zone_heat(e::DynamicEvaporator{N}, zp, p, ξ, hs, Tw1, Tw2s, Ts_in, m_out) where {N}
    r, phx = e.refrigerant, e.plateheatexchanger
    Te = zp.Te
    Tn = ntuple(k -> vapour_T_ph(r, p, hs[k]), Val(N))            # cell outlet temperatures (Tn[N] = Tout)
    F = promote_type(typeof(p), typeof(ξ), eltype(Tn), typeof(Tw1), typeof(Tw2s[1]), typeof(Ts_in), typeof(m_out))
    Qb, Qr = MVector{N, F}(undef), MVector{N, F}(undef)
    Ts = convert(F, Ts_in)
    # superheat cells from the outlet (brine inlet) to the boundary: counter-flow ε-NTU with the cell's
    # mean vapour capacity, from the cell's refrigerant inlet temperature
    for k in N:-1:1
        Ti = k == 1 ? convert(F, Te) : convert(F, Tn[k - 1])
        hi = k == 1 ? convert(F, zp.hv) : convert(F, hs[k - 1])
        To = Tn[k]
        vprops = vapour_props_pT(r, p, (Ti + To) / 2)
        ρo = ρ_pT(r, p, To; phase = :vapor)
        hr = h_platehex_wanniarachchi(m_out / ρo, phx, (ρo, vprops[2], vprops[3], vprops[4]))   # as `Evaporator`: ρ at the outlet
        ΔT = To - Ti
        Cref = ΔT > 1e-6 ? m_out * (hs[k] - hi) / ΔT : m_out * vprops[4]        # mean vapour capacity
        a = (1 - ξ) / N
        z = _superheat_heat(e, Ts, Ts, a, Ti, Tw2s[k], hr, Cref)
        for _ in 1:3
            z = _superheat_heat(e, Ts, (Ts + z.Ts_m) / 2, a, Ti, Tw2s[k], hr, Cref)
        end
        Qb[k], Qr[k], Ts = z.Qb, z.Qr, z.Ts_m
    end
    # two-phase zone: isothermal refrigerant, ε = 1 − e^(−NTU), Cooper's flux dependence solved for q;
    # beyond the dryout quality a mist part
    z1 = _twophase_zone_heat(e, Ts, p, ξ, Te, Tw1, zp.x_in, one(Te), m_out)
    return (Qb1 = z1.Qb, Qr1 = z1.Qr, Qb2 = Tuple(Qb), Qr2 = Tuple(Qr), Ts_m = Ts, Ts_out = z1.Ts_out, hr1 = z1.hr, f_wet = z1.f_wet)
end

# the two-phase zone (plate share ξ, qualities x_in → x_end) with the brine entering at Ts: the wetted
# part (Cooper boiling, wall Tw1) alone, or with dryout at `e.x_dryout` < x_end also a mist part at
# the high-quality end (first met by the brine), with the coefficient of saturated vapour at the flow
# `m` (Claesson 2005: single-phase gas coefficient in the mist), quasi-steady (its wall at the
# local steady state; the zone's wall capacity stays with the wetted part). The wetted share f of the
# zone follows from the quasi-steady quality profile: the mist part carries the heat of x_d → x_end,
# Q_m (x_d − x_in) = Q_w (x_end − x_d).
function _twophase_zone_heat(e::DynamicEvaporator, Ts, p, ξ, Te, Tw1, x_in, x_end, m)
    xd = e.x_dryout
    if xd >= x_end || xd <= x_in
        z = _wet_heat(e, Ts, p, ξ, Te, Tw1)
        return (Qb = z.Qb, Qr = z.Qr, Ts_out = z.Ts_out, hr = z.hr, f_wet = one(z.Qr))
    end
    hg = _mist_htc(e, p, m)
    # Float64 safeguarded Newton on f (bracket [0, 1]: R(0) > 0 > R(1)), derivative by a dual number
    # with its own tag, then one Newton step in the number type of the arguments
    a = (_primal(Ts), _primal(p), _primal(ξ), _primal(Te), _primal(Tw1), _primal(x_in), _primal(x_end), _primal(hg))
    lo, hi, f0, dR = 0.0, 1.0, 0.5, -1.0
    for _ in 1:30
        fd = ForwardDiff.Dual{_DryTag}(f0, one(f0))
        R = _mist_split(e, fd, a...).R
        r0, dR = ForwardDiff.value(R), ForwardDiff.partials(R, 1)
        r0 > 0 ? (lo = f0) : (hi = f0)
        f1 = f0 - r0 / dR
        f1 = lo < f1 < hi ? f1 : (lo + hi) / 2
        abs(f1 - f0) < 1e-12 && (f0 = f1; break)
        f0 = f1
    end
    zf = _mist_split(e, f0, Ts, p, ξ, Te, Tw1, x_in, x_end, hg)
    f = f0 - zf.R / dR
    z = _mist_split(e, f, Ts, p, ξ, Te, Tw1, x_in, x_end, hg)
    return (Qb = z.Qw.Qb + z.Qm, Qr = z.Qw.Qr + z.Qm, Ts_out = z.Qw.Ts_out, hr = z.Qw.hr, f_wet = f)
end
struct _DryTag end

# the wetted part with the brine entering at Ts (brine properties at the part's mean temperature)
function _wet_heat(e, Ts, p, ξ, Te, Tw1)
    z = _twophase_heat(e, Ts, Ts, p, ξ, Te, Tw1)
    for _ in 1:3
        z = _twophase_heat(e, Ts, (Ts + z.Ts_out) / 2, p, ξ, Te, Tw1)
    end
    return z
end

# mist part (share (1 − f) ξ, quasi-steady ε-NTU, brine properties at its inlet) and wetted part (share
# f ξ) at the wetted share f; R = Q_m (x_d − x_in) − Q_w (x_end − x_d)
function _mist_split(e, f, Ts, p, ξ, Te, Tw1, x_in, x_end, hg)
    sf, phx = e.secondaryfluid, e.plateheatexchanger
    bp = _brine_props(sf, Ts)
    Cb = bp[1] * bp[4] * e.Vs
    hb = h_plate(e.secondary_htc, e.Vs, phx, bp)
    U = inv(inv(hb) + inv(hg))
    Qm = (1 - exp(-U * phx.A * ξ * (1 - f) / Cb)) * Cb * (Ts - Te)
    Qw = _wet_heat(e, Ts - Qm / Cb, p, ξ * f, Te, Tw1)
    return (R = Qm * (e.x_dryout - x_in) - Qw.Qr * (x_end - e.x_dryout), Qm = Qm, Qw = Qw)
end

# coefficient of saturated vapour at the mass flow m (Wanniarachchi, as the superheat zone)
function _mist_htc(e::DynamicEvaporator, p, m)
    r = e.refrigerant
    ρv = ρ_dew(r, p)
    return h_platehex_wanniarachchi(m / ρv, e.plateheatexchanger, (ρv, μ_dew(r, p), λ_dew(r, p), cp_dew(r, p)))
end

_brine_props(sf, T) = (sf.ρ(T), sf.μ(T), sf.λ(T), sf.cp(T))

# superheat cell (plate share `a`, refrigerant inlet `Te`) with the brine properties at Tsm: resistance
# of the steady ε-NTU split at the wall
function _superheat_heat(e::DynamicEvaporator, Ts_in, Tsm, a, Te, Tw2, hr2, Cref)
    sf, phx = e.secondaryfluid, e.plateheatexchanger
    bp = _brine_props(sf, Tsm)
    Cb = bp[1] * bp[4] * e.Vs
    hb = h_plate(e.secondary_htc, e.Vs, phx, bp)
    Cmin, Cmax = min(Cref, Cb), max(Cref, Cb)
    U = inv(inv(hb) + inv(hr2))
    NTU = U * phx.A * a / Cmin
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
    c = _cooper_c(r, p, e.cooper)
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
function _valve_flow(v::BulbTXV{M, T, Nothing}, s, p, Te, xv) where {M, T}
    SH = _txv_signal(v, xv[1], Te)
    return (m = valve_mass_flow(v.model, s.evaporator.refrigerant, s.pc, p, _txv_lift(v, SH)), SH_meas = SH, y = oftype(SH, NaN))
end
# the superheat signal of the bulb: with a MOP (limited) charge the bulb pressure stops rising at the
# saturation pressure of T_mop + SS, so the valve closes as the evaporating temperature reaches T_mop
# (smooth minimum, width 0.2 K)
_txv_signal(v::BulbTXV, Tb, Te) =
    isfinite(v.T_mop) ? (Tb - _smoothplus(Tb - (v.T_mop + v.model.SS), oftype(Tb, 0.2))) - Te : Tb - Te
# the signal limited by the stroke: the lift (SH − SS)/OS at most `stroke` (rated lift 1)
function _txv_lift(v::BulbTXV, SH)
    isfinite(v.stroke) || return SH
    m = v.model
    l = (SH - m.SS) / m.OS
    return m.SS + m.OS * (l - _smoothplus(l - v.stroke, oftype(l, 0.02)))
end
# with friction: the flow at the stem position SH_v; the friction band in K at the evaporating pressure
function _valve_flow(v::BulbTXV{M, T, <:ValveFriction}, s, p, Te, xv) where {M, T}
    r = s.evaporator.refrigerant
    SH, SHv = _txv_signal(v, xv[1], Te), xv[2]
    dpdT = (h_dew(r, p) - h_bubble(r, p)) / (Te * (1 / ρ_dew(r, p) - 1 / ρ_bubble(r, p)))   # Clausius–Clapeyron
    return (m = valve_mass_flow(v.model, r, s.pc, p, _txv_lift(v, SHv)), SH_meas = SH, y = oftype(SH, NaN), H = v.friction.Δp / dpdT)
end
# smooth dead zone of half-width H: zero inside, e − sign(e) H outside (C¹, width w)
_dead_zone(e, H, w) = _smoothplus(e - H, w) - _smoothplus(-e - H, w)
"Friction band [K] of a [`BulbTXV`](@ref) with [`ValveFriction`](@ref) at the state `x` (zero without)."
friction_band(s::EvaporatorValveLoop, x, t = 0.0) = _friction_band(s.valve, loop_state(s, x, t).f)
_friction_band(v, f) = 0.0
_friction_band(v::BulbTXV{M, T, <:ValveFriction}, f) where {M, T} = f.H
function _valve_flow(v::PIValve, s, p, Te, xv, t = nothing)
    SH = xv[1] - _measured_Te(v, Te, xv)
    yr = _pi_raw(v, SH, xv[2])
    yh = _held(v, t)
    y = isnan(yh) ? _smooth_clamp(yr, v.y_min, _mop_cap(v, Te, yr)) : yh + zero(yr)
    return (m = valve_mass_flow(v.model, s.evaporator.refrigerant, s.pc, p, SH, y), SH_meas = SH, y = y, y_raw = yr, Te = Te + zero(SH),
            held = !isnan(yh))
end
_valve_flow(v, s, p, Te, xv, t) = _valve_flow(v, s, p, Te, xv)
# the opening held by the start function at t (NaN: the controller acts)
_held(v::PIValve, t) = (v.hold === nothing || t === nothing) ? NaN : float(v.hold(t))
# the evaporating temperature in the measured superheat: instantaneous, or filtered (state Te_f)
_measured_Te(v::PIValve{M, T, Nothing}, Te, xv) where {M, T} = Te
_measured_Te(v::PIValve{M, T, <:Real}, Te, xv) where {M, T} = xv[3]
# the upper limit of the opening: 1, or with a MOP y_min + (1 − y_min) e^(−K_mop (Te − T_mop)⁺): the
# valve throttles as the evaporating temperature exceeds T_mop (proportional; the superheat integrator
# is held by the anti-windup); the evaporating temperature settles ≈ 1/K_mop above T_mop
_mop_cap(v::PIValve, Te, y) =
    isfinite(v.T_mop) ? v.y_min + (1 - v.y_min) * exp(-v.K_mop * _smoothplus(Te - v.T_mop, oftype(Te, 0.1))) : one(y)
_pi_raw(v::PIValve, SH, I) = v.y0 + v.Kp * (SH - v.SH_set + I / v.Ti)
# smooth clamp to [a, b] (smooth max and min, width 1 % of the range): C¹, for the ODE solver
function _smooth_clamp(y, a, b)
    w = (b - a) / 100
    lo = a + _softplus(y - a, w)
    return b - _softplus(b - lo, w)
end
# softplus with exponential tails (w log(1 + e^(y/w))): away from the limits the clamp is the identity
# to e^(−d/w), so the anti-windup term (y − y_raw)/Kp vanishes there (the algebraic smooth plus left
# ≈ 1 mK of superheat offset at rest)
_softplus(y, w) = y > 0 ? y + w * log1p(exp(-y / w)) : w * log1p(exp(y / w))

# valve state derivatives
_valve_rates!(dx, v::BulbTXV{M, T, Nothing}, Tout, f, xv) where {M, T} = (dx[1] = (Tout - xv[1]) / v.τ; nothing)
function _valve_rates!(dx, v::BulbTXV{M, T, <:ValveFriction}, Tout, f, xv) where {M, T}
    fr = v.friction
    e, σ = f.SH_meas - xv[2], xv[3]
    Hk, Hs = f.H, f.H * fr.Δps / fr.Δp
    Hσ = Hs - (Hs - Hk) * σ                                     # threshold: static when stuck, kinetic when sliding
    target = inv(1 + exp(-(sqrt(e^2 + fr.w^2) - Hσ) / fr.w))   # sliding where |e| exceeds it
    dx[1] = (Tout - xv[1]) / v.τ
    dx[2] = σ * _dead_zone(e, Hk, fr.w) / fr.τv
    dx[3] = (target - σ) / fr.τσ
    return nothing
end
function _valve_rates!(dx, v::PIValve, Tout, f, xv)
    dx[1] = (Tout - xv[1]) / v.τs
    # held: the integrator tracks the held opening (y_raw → y in ≈ 0.1 s: d y_raw/dt ≈ (Kp/Ti) dI/dt)
    dx[2] = f.held ? v.Ti / v.Kp * (f.y - f.y_raw) / 0.1 : (f.SH_meas - v.SH_set) + (f.y - f.y_raw) / v.Kp
    v.τp === nothing || (dx[3] = (f.Te - xv[3]) / v.τp)
    return nothing
end

"""
    loop_state(s::EvaporatorValveLoop, x, t, mode = TwoZone) -> NamedTuple

Quantities of the state `x` at time `t` in the configuration `mode` ([`EvaporatorMode`](@ref)):
evaporating (dew) temperature `Te`, outlet temperature `Tout`, superheat `SH` (outlet) and `SH_meas`
(bulb or sensor), temperature reaching the sensor path `Tsens` (`Tout` unless [`MistOutlet`](@ref)),
outlet quality `x_out` (1 with a superheat zone), valve flow `m_in` and opening `y`
(NaN for a thermostatic valve), compressor flow `m_out`, heat flows (`Qb1`, `Qb2` from the brine,
`Qr1`, `Qr2` to the refrigerant; per superheat cell `Qb_cells`, `Qr_cells`), brine outlet `Ts_out`,
inputs `Ts_in`, `speed`.
"""
loop_state(s::EvaporatorValveLoop, x, t, mode::EvaporatorMode = TwoZone) =
    mode === Flooded ? _loop_state_flooded(s, x, t) : _loop_state_two_zone(s, x, t)

function _loop_state_two_zone(s::EvaporatorValveLoop, x, t)
    e = s.evaporator
    p, ξ, Tw1 = x[1], x[2], x[_iTw1(s)]
    hs = _hs(s, x)
    h_out = hs[end]
    xv = _valve_states(s, x)
    zp = _zone_properties(e, p, h_out, s.h_in)
    sp = s.speed(t)
    m_out = compressor_mass_flow(with_speed(s.compressor, sp), e.refrigerant, p, zp.Tout, zero(p), s.pc)
    Ts_in = s.Ts_in(t)
    q = _zone_heat(e, zp, p, ξ, hs, Tw1, _tws(s, x), Ts_in, m_out)
    f = _valve_flow(s.valve, s, p, zp.Te, xv, t)
    Tsens = zp.Te + _sensed_superheat(s.outlet, zp.Tout - zp.Te, q.Qr1 + sum(q.Qr2), zp.Te)
    return (Te = zp.Te, Tout = zp.Tout, Tsens = Tsens, SH = zp.Tout - zp.Te, SH_meas = f.SH_meas, m_in = f.m, y = f.y, m_out = m_out,
            Qb1 = q.Qb1, Qb2 = sum(q.Qb2), Qr1 = q.Qr1, Qr2 = sum(q.Qr2), Ts_m = q.Ts_m, Ts_out = q.Ts_out, Ts_in = Ts_in, speed = sp,
            hv = zp.hv, x_out = one(zp.hv), Qb_cells = q.Qb2, Qr_cells = q.Qr2, f = f)
end

_zeros(q, ::Val{N}) where {N} = ntuple(_ -> zero(q), Val(N))      # (a function: no closure over a reassigned variable)

# flooded: one two-phase zone over the plate (brine inlet on it), wet suction (homogeneous density)
function _loop_state_flooded(s::EvaporatorValveLoop, x, t)
    e, r = s.evaporator, s.evaporator.refrigerant
    p, h_out, Tw1 = x[1], x[_ih(s)], x[_iTw1(s)]
    xv = _valve_states(s, x)
    sat = saturated_props(r, p)
    Te, hl, hv = sat.Td, sat.hb, sat.hd
    x_out = (h_out - hl) / (hv - hl)
    sp = s.speed(t)
    c = with_speed(s.compressor, sp)
    ρsu = inv(x_out / sat.ρd + (1 - x_out) / sat.ρb)
    m_out = ρsu * c.Vs * c.speed * volumetric_efficiency(c, p, s.pc)
    Ts_in = s.Ts_in(t)
    # (x_out > 1 only in trial steps beyond the switch, the density's C¹ extension: no mist part there)
    z1 = _twophase_zone_heat(e, Ts_in, p, one(p), Te, Tw1, (s.h_in - hl) / (hv - hl), min(x_out, one(x_out)), m_out)
    f = _valve_flow(s.valve, s, p, Te, xv, t)
    return (Te = Te, Tout = Te, Tsens = Te, SH = zero(Te), SH_meas = f.SH_meas, m_in = f.m, y = f.y, m_out = m_out,
            Qb1 = z1.Qb, Qb2 = zero(z1.Qb), Qr1 = z1.Qr, Qr2 = zero(z1.Qr), Ts_m = Ts_in, Ts_out = z1.Ts_out, Ts_in = Ts_in,
            speed = sp, hv = hv, x_out = x_out, Qb_cells = _zeros(z1.Qb, Val(ncells(e))), Qr_cells = _zeros(z1.Qr, Val(ncells(e))), f = f)
end

"""
    dynamics!(dx, x, s::EvaporatorValveLoop, t, mode = TwoZone)

Time derivatives of the states of the loop (see [`EvaporatorValveLoop`](@ref)) in the configuration
`mode` ([`EvaporatorMode`](@ref)): the refrigerant block from its mass matrix (ForwardDiff Jacobian
of the conserved quantities), the walls, the valve.
"""
function dynamics!(dx, x, s::EvaporatorValveLoop, t, mode::EvaporatorMode = TwoZone)
    # a state outside the physical domain (solver stages: non-finite after a switch, when the
    # integrator re-evaluates the previous step in the new configuration, e.g. two zones at ξ = 1;
    # a negative pressure or two-phase length in a large trial step) gives NaN, which the solver
    # rejects, rather than an exception from the property functions
    if !all(isfinite, x) || x[1] <= 0 || (mode === TwoZone && x[2] <= 0)
        fill!(dx, NaN)
        return nothing
    end
    return mode === Flooded ? _dynamics_flooded!(dx, x, s, t) : _dynamics_two_zone!(dx, x, s, t)
end

function _dynamics_two_zone!(dx, x, s::EvaporatorValveLoop, t)
    e = s.evaporator
    N = ncells(e)
    p, ξ, Tw1 = x[1], x[2], x[_iTw1(s)]
    hs, tw = _hs(s, x), _tws(s, x)
    ls = _loop_state_two_zone(s, x, t)
    iv = _iv(s)
    _valve_rates!(view(dx, iv:length(x)), s.valve, _sensed(s, x, ls.Tsens), ls.f, _valve_states(s, x))
    # conserved quantities as functions of (p, ξ, h…) and, with the mean void following the flow, of
    # the valve states (their rates known: moved to the right-hand side)
    J = !iszero(e.void_flow_weight) ? _conserved_jacobian(s, x, p, ξ, hs, Val(n_valve_states(s.valve))) :
        ForwardDiff.jacobian(z -> _conserved(e, z[1], z[2], ntuple(k -> z[2 + k], Val(N)), s.h_in), SVector(p, ξ, hs...))
    # rows: total mass, total energy, energy of each superheat cell (interface flows eliminated)
    A = MMatrix{N + 2, N + 2, eltype(J)}(undef)
    b = MVector{N + 2, eltype(J)}(undef)
    for j in 1:(N + 2)
        A[1, j], A[2, j] = _total_rows(J, j, N)
    end
    b[1] = ls.m_in - ls.m_out
    b[2] = ls.m_in * s.h_in - ls.m_out * hs[N] + ls.Qr1 + ls.Qr2
    for k in 1:N
        hp = _h_prev(hs, ls.hv, k)
        for j in 1:(N + 2)
            A[2 + k, j] = _cell_row(J, j, k, N, p, hp, hs[k])
        end
        b[2 + k] = ls.m_out * (hp - hs[k]) + ls.Qr_cells[k]
    end
    for j in (N + 3):size(J, 2)                   # valve-state columns × their rates
        dv = dx[iv + j - N - 3]
        r1, r2 = _total_rows(J, j, N)
        b[1] -= r1 * dv
        b[2] -= r2 * dv
        for k in 1:N
            b[2 + k] -= _cell_row(J, j, k, N, p, _h_prev(hs, ls.hv, k), hs[k]) * dv
        end
    end
    dr = SMatrix(A) \ SVector(b)
    for i in 1:(N + 2)
        dx[i] = dr[i]
    end
    # walls: each cell's wall energy, with the wall exchanged at the moving boundaries at the mean of the
    # adjacent temperatures (boundary j moves at (1 − j/N) dξ/dt; the outlet end fixed)
    dξ, Cw, iw = dr[2], e.Cw, _iTw1(s)
    Tb0 = (Tw1 + tw[1]) / 2
    dx[iw] = ((ls.Qb1 - ls.Qr1) / Cw + dξ * (Tb0 - Tw1)) / ξ
    for k in 1:N
        Tl = k == 1 ? Tb0 : (tw[k - 1] + tw[k]) / 2
        Tr = k == N ? tw[k] : (tw[k] + tw[k + 1]) / 2
        vl, vr = (1 - (k - 1) / N) * dξ, (1 - k / N) * dξ
        dx[iw + k] = ((ls.Qb_cells[k] - ls.Qr_cells[k]) / Cw - vl * (Tl - tw[k]) + vr * (Tr - tw[k])) / ((1 - ξ) / N)
    end
    _delay_rates!(dx, s, x, ls, x[1])
    return nothing
end

# flooded with the mean void following the flow: the valve-state columns × their rates to the right
function _flooded_rates(s, x, p, h_out, rhs, dx, iv, ::Val{NV}) where {NV}
    e = s.evaporator
    xv = _valve_states(s, x)
    J = ForwardDiff.jacobian(z -> SVector(_conserved_flooded(e, z[1], z[2], s.h_in, _void_flux(s, z[1], ntuple(k -> z[2 + k], Val(NV))))),
                             SVector(p, h_out, ntuple(k -> xv[k], Val(NV))...))
    c1, c2 = zero(eltype(J)), zero(eltype(J))
    for k in 1:NV
        c1 += J[1, 2 + k] * dx[iv + k - 1]
        c2 += J[2, 2 + k] * dx[iv + k - 1]
    end
    return SMatrix{2, 2}(J[1, 1], J[2, 1], J[1, 2], J[2, 2]) \ (rhs - SVector(c1, c2))
end

# flooded: mass and energy of the one zone for (p, h_out); ξ ≡ 1, the superheat cells' enthalpies and
# walls follow h_out and Tw1 (pseudo-states)
# the rows of the mass matrix: total mass and total energy (column j of the Jacobian of the conserved
# quantities), and the energy of superheat cell k with the interface flows eliminated
function _total_rows(J, j, N)
    r1, r2 = J[1, j], J[2, j]
    for k in 1:N
        r1 += J[2 + k, j]
        r2 += J[2 + N + k, j]
    end
    return r1, r2
end
function _cell_row(J, j, k, N, p, hp, hk)
    down = zero(eltype(J))
    for i in (k + 1):N
        down += J[2 + i, j]
    end
    return J[2 + N + k, j] + p * J[2N + 3, j] - hp * J[2 + k, j] - (hp - hk) * down
end
# Jacobian of the conserved quantities in (p, ξ, h…, valve states) (the mean void following the flow)
function _conserved_jacobian(s, x, p, ξ, hs::NTuple{N}, ::Val{NV}) where {N, NV}
    e = s.evaporator
    xv = _valve_states(s, x)
    z0 = SVector(p, ξ, hs..., ntuple(k -> xv[k], Val(NV))...)
    return ForwardDiff.jacobian(z -> _conserved(e, z[1], z[2], ntuple(k -> z[2 + k], Val(N)), s.h_in,
                                                _void_flux(s, z[1], ntuple(k -> z[N + 2 + k], Val(NV)))), z0)
end
function _dynamics_flooded!(dx, x, s::EvaporatorValveLoop, t)
    e = s.evaporator
    N = ncells(e)
    p, h_out = x[1], x[_ih(s)]
    ls = _loop_state_flooded(s, x, t)
    iv = _iv(s)
    _valve_rates!(view(dx, iv:length(x)), s.valve, _sensed(s, x, ls.Tsens), ls.f, _valve_states(s, x))
    rhs = SVector(ls.m_in - ls.m_out, ls.m_in * s.h_in - ls.m_out * h_out + ls.Qr1)
    dr = !iszero(e.void_flow_weight) ? _flooded_rates(s, x, p, h_out, rhs, dx, iv, Val(n_valve_states(s.valve))) :
         ForwardDiff.jacobian(z -> SVector(_conserved_flooded(e, z[1], z[2], s.h_in)), SVector(p, h_out)) \ rhs
    dx[1], dx[2] = dr[1], zero(dr[1])
    for k in 1:N                                  # cell enthalpies follow the outlet (pseudo-states)
        dx[2 + k] = dr[2]
    end
    iw = _iTw1(s)
    dx[iw] = (ls.Qb1 - ls.Qr1) / e.Cw
    for k in 1:N                                  # superheat walls follow Tw1 (pseudo-states)
        dx[iw + k] = dx[iw]
    end
    _delay_rates!(dx, s, x, ls, x[1])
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
    return (x[_ih(s)] - hv) / (hv - h_bubble(r, x[1]))
end

"""
    switch_mode!(x, s::EvaporatorValveLoop, mode, δ) -> new mode

Map the state `x` (in place) at a switch from `mode`: to `Flooded`, `ξ = 1`, outlet (and the
superheat cells) at the dew point, one wall at the area-weighted mean temperature (wall energy
conserved); to `TwoZone`, a superheat zone of length `2δ` at the dew point, its walls at `Tw1`.
"""
function switch_mode!(x, s::EvaporatorValveLoop, mode::EvaporatorMode, δ)
    N = ncells(s.evaporator)
    hv = h_dew(s.evaporator.refrigerant, x[1])
    iw = _iTw1(s)
    if mode === TwoZone
        Tw = x[2] * x[iw]
        for k in 1:N
            Tw += (1 - x[2]) / N * x[iw + k]
        end
        x[2] = one(x[2])
        mode_new = Flooded
    else
        Tw = x[iw]
        x[2] = 1 - 2δ
        mode_new = TwoZone
    end
    x[iw] = Tw
    for k in 1:N
        x[2 + k], x[iw + k] = hv, Tw
    end
    return mode_new
end

"""
    SwitchedLoop(loop, mode = TwoZone; δ = 1e-3)

The loop with its current configuration (the ODE parameter of [`simulate`](@ref)) and the switches
made (`switches`: time, new mode); `mode_at(w, t)` the configuration at time `t`, `loop_state(w, x, t)`.
"""
struct SwitchedLoop{L, M}
    loop::L
    mode::Base.RefValue{M}
    switches::Vector{Tuple{Float64, M}}
    initial::M
    δ::Float64
end
SwitchedLoop(loop::EvaporatorValveLoop, mode::EvaporatorMode = TwoZone; δ = 1e-3) =
    SwitchedLoop(loop, Ref(mode), Tuple{Float64, EvaporatorMode}[], mode, Float64(δ))
# the configuration a loop starts in by default
initial_mode(::EvaporatorValveLoop) = TwoZone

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
compressor flow), refrigerant energy of the whole evaporator and of each superheat cell (by
`ṁ Δh_lv`), wall balances (by the same), the delay and valve states at rest. Zero where `dynamics!` is zero.
"""
function steady_residual!(r, x, s::EvaporatorValveLoop, t = 0.0)
    N = ncells(s.evaporator)
    hs = _hs(s, x)
    ls = _loop_state_two_zone(s, x, t)
    Qs = ls.m_out * (ls.hv - s.h_in)
    r[1] = (ls.m_in - ls.m_out) / ls.m_out
    r[2] = (ls.m_in * s.h_in - ls.m_out * hs[N] + ls.Qr1 + ls.Qr2) / Qs
    for k in 1:N
        r[2 + k] = (ls.m_out * (_h_prev(hs, ls.hv, k) - hs[k]) + ls.Qr_cells[k]) / Qs
    end
    iw = _iTw1(s)
    r[iw] = (ls.Qb1 - ls.Qr1) / Qs
    for k in 1:N
        r[iw + k] = (ls.Qb_cells[k] - ls.Qr_cells[k]) / Qs
    end
    for i in _id(s):(_iv(s) - 1)                                 # delay chain at the outlet temperature
        r[i] = ls.Tsens - x[i]
    end
    _valve_rest!(view(r, _iv(s):length(x)), s.valve, ls, _valve_states(s, x))
    return nothing
end
_valve_rest!(r, v::BulbTXV{M, T, Nothing}, ls, xv) where {M, T} = (r[1] = ls.Tsens - xv[1]; nothing)
# with friction any stem position inside the band is at rest: the centred one
_valve_rest!(r, v::BulbTXV{M, T, <:ValveFriction}, ls, xv) where {M, T} =
    (r[1] = ls.Tsens - xv[1]; r[2] = ls.SH_meas - xv[2]; r[3] = xv[3]; nothing)
# the integrator at rest: e + (y − y_raw)/Kp = 0 (SH = setpoint unless the opening is limited: fully
# open, closed, or by the MOP, then the superheat departs from it)
function _valve_rest!(r, v::PIValve, ls, xv)
    r[1] = ls.Tsens - xv[1]
    r[2] = (ls.SH_meas - v.SH_set) + (ls.f.y - ls.f.y_raw) / v.Kp
    v.τp === nothing || (r[3] = ls.Te - xv[3])
    return nothing
end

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
