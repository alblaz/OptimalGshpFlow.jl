#=
Expansion valve of the closed cycle (heat pump item 6b): the valve meters the refrigerant from the
condensing pressure to the evaporator; its flow and its control law set the superheat at the
evaporator outlet, which becomes an unknown of the evaporator (`ValveSuperheat`, at least 1 K so
that both zones exist). Isenthalpic: the liquid line node `h_liq` stays the evaporator inlet.

Flow through the orifice: m = C √(ρ_l Δp), ρ_l the saturated liquid density at the condensing
pressure, Δp = pc − p_suc (the evaporator's refrigerant pressure drop, a few kPa against ≈ 10 bar,
is neglected). Danfoss rates its valves with this law: the C of the ETS 6-18 R290 capacity table
(42 points, te +10…−30 °C, tc 30…50 °C, 0 K subcooling and superheat) is constant within 0.1 %;
subcooling raises the capacity only through the enthalpy (Danfoss's correction factor for R290,
1.04 at 4 K, is the enthalpy gain), not the mass flow.
=#

"""
    ExpansionValveModel

Flow and control of an [`ExpansionValve`](@ref): [`ThermostaticValve`](@ref) (bulb on the
evaporator outlet, opening growing with the superheat) or [`ElectronicValve`](@ref) (stepper valve
with a superheat controller).
"""
abstract type ExpansionValveModel end

"""
    ThermostaticValve(; k = 1.08221e-11, p0 = 16000.0, b = 1.85e-7, SS = 3.0, OS = 4.0, scale = 1.0)

Thermostatic expansion valve: `m = C_r(te, pc) (ΔT − SS)/OS √(ρ_l Δp)` for a superheat `ΔT` above
the static superheat `SS` (closed below), rated capacity at the opening superheat `OS`, and

`C_r(te, pc) = scale k (p_sat(te + SS + OS) − p_sat(te) − p0) (1 − b (pc − 12 bar))`,

the bulb-pressure form of the rated flow coefficient: the same superheat opens the valve less at
low evaporation temperature (the bulb's pressure–temperature slope falls), so the superheat rises at
cold conditions; `b` is the inlet-pressure effect of an unbalanced port.

Defaults: Danfoss TD 1 orifice 5, R290 (data sheet AI218286432213en-000601, capacities at OS 4 K,
te −40…+15 °C, tc 25…55 °C, liquid 4 K subcooled): fit within ±5.5 % for te −30…+10 °C (−13 % at
−40, −9 % at +15 °C); static superheat 3 K (Danfoss store listing of the TD 1 R290); evaluated with
the cycle's refrigerant as the bulb charge. `scale` sizes the valve (same characteristic, larger
orifice): see [`thermostatic_scale`](@ref). No capacity limit beyond the linear opening.
"""
struct ThermostaticValve{T <: Real} <: ExpansionValveModel
    k::T
    p0::T
    b::T
    SS::T
    OS::T
    scale::T
end
ThermostaticValve(; k = 1.08221e-11, p0 = 16000.0, b = 1.85e-7, SS = 3.0, OS = 4.0, scale = 1.0) =
    ThermostaticValve(promote(float.((k, p0, b, SS, OS, scale))...)...)

"""
    ElectronicValve(; C = 2.0357e-6, SH_close = 4.0, SH_min = 6.0, SH_max = 10.0, y_close = 0.1, ε = 1e-3)

Electronic (stepper) expansion valve with a superheat controller: `m = y C √(ρ_l Δp)`, the opening
`y ∈ (0, 1]` linear in the capacity (Danfoss: capacity control range 10–100 %), `C` the fully open
flow coefficient (default: Danfoss ETS 6-18, fitted to its R290 table, 10–11 kW fully open in a
6 kW heat pump's range). The controller holds the superheat on the load-defined reference of the
Danfoss EKD 316 (factory settings): `SH_close` at no load, `SH_min` at `y_close` (10 %), rising
linearly to `SH_max` fully open (the manual places this curve between the minimum stable superheat
and the evaporator's mean temperature difference, and warns against references below 2–4 K). A
fixed setpoint: `SH_close = SH_min = SH_max`.

When the demand exceeds the fully open capacity the valve saturates (`y = 1`) and the superheat
rises above the reference: a smoothed complementarity (Fischer–Burmeister, `ε`) between `1 − y ≥ 0`
and `ΔT − SH_ref(y) ≥ 0`, so the solver needs no regime switch. Below `y_close` the valve is outside
its control range (a validity issue).
"""
struct ElectronicValve{T <: Real} <: ExpansionValveModel
    C::T
    SH_close::T
    SH_min::T
    SH_max::T
    y_close::T
    ε::T
end
ElectronicValve(; C = 2.0357e-6, SH_close = 4.0, SH_min = 6.0, SH_max = 10.0, y_close = 0.1, ε = 1e-3) =
    ElectronicValve(promote(float.((C, SH_close, SH_min, SH_max, y_close, ε))...)...)

"Superheat reference of an [`ElectronicValve`](@ref) at the opening `y` (load-defined, EKD 316)."
superheat_reference(v::ElectronicValve, y) =
    y < v.y_close ? v.SH_close + (v.SH_min - v.SH_close) * y / v.y_close :
                    v.SH_min + (v.SH_max - v.SH_min) * (y - v.y_close) / (1 - v.y_close)

# orifice law: the flow coefficient times √(ρ_l Δp)
_orifice(r, pc, pe) = sqrt(ρ_bubble(r, pc) * max(pc - pe, zero(pc)))

"Rated flow coefficient `C_r(te, pc)` [m²] of a [`ThermostaticValve`](@ref) (opening superheat `OS`)."
function rated_coefficient(v::ThermostaticValve, r::AbstractRefrigerant, pe, pc)
    Te = T_dew(r, pe)
    return v.scale * v.k * (_dew_pressure_near(r, Te + v.SS + v.OS, pe) - pe - v.p0) * (1 - v.b * (pc - 12e5))
end

# dew pressure at T from a nearby pressure p: Newton on T_dew with the Clausius–Clapeyron slope
# dp/dT = Δh_lv/(T Δv_lv) (generic in the number type: the bulb pressure inside the residuals; the
# spline refrigerant's `_p_dew` goes through CoolProp)
function _dew_pressure_near(r::AbstractRefrigerant, T, p)
    for _ in 1:4
        Td = T_dew(r, p)
        p += (T - Td) * (h_dew(r, p) - h_bubble(r, p)) / (Td * (1 / ρ_dew(r, p) - 1 / ρ_bubble(r, p)))
    end
    return p
end

"""
    valve_mass_flow(model, r, pc, pe, ΔT, y = nothing) -> m

Refrigerant mass flow through the valve at the condensing pressure `pc`, evaporator pressure `pe`
and outlet superheat `ΔT` ([`ThermostaticValve`](@ref)) or opening `y` ([`ElectronicValve`](@ref)).
"""
valve_mass_flow(v::ThermostaticValve, r, pc, pe, ΔT, y = nothing) =
    rated_coefficient(v, r, pe, pc) * max(ΔT - v.SS, zero(ΔT)) / v.OS * _orifice(r, pc, pe)
valve_mass_flow(v::ElectronicValve, r, pc, pe, ΔT, y) = y * v.C * _orifice(r, pc, pe)

"""
    thermostatic_scale(r, Q, Te, Tc; valve = ThermostaticValve()) -> scale

The `scale` of a [`ThermostaticValve`](@ref) whose rated capacity (opening superheat `OS`, saturated
liquid at the condensing temperature `Tc`, dew point `Te`) is `Q` [W]: the valve selected for a duty.
"""
function thermostatic_scale(r::AbstractRefrigerant, Q, Te, Tc; valve = ThermostaticValve())
    pe, pc = _p_dew(r, Te), _p_bubble(r, Tc)
    m = Q / (h_dew(r, pe) - h_bubble(r, pc))
    return m / (rated_coefficient(valve, r, pe, pc) / valve.scale * _orifice(r, pc, pe))
end

"""
    ExpansionValve(; refrigerant, model)

Expansion valve of a closed cycle ([`heatpump_cycle`](@ref)`(…; valve)`), with a flow and control
`model` ([`ThermostaticValve`](@ref), [`ElectronicValve`](@ref)). The evaporator's superheat becomes
an unknown (`ValveSuperheat`).

- Ports: `pc` (inlet pressure), `p_suc`, `T_suc` (evaporator outlet: the superheat `T_suc −
  T_dew(p_suc)` the bulb or sensor sees), `m`. Transforms from [`CyclePorts`](@ref).
- Unknowns: none (thermostatic) or the opening `y` (electronic, `Box(0, 1.5)`).
- Residuals: the mass flow `m − valve_mass_flow(…)` (scaled by the nominal flow), and for the
  electronic valve the control complementarity (K).

Post-processing: [`valve_state`](@ref).
"""
struct ExpansionValve{R <: AbstractRefrigerant, M <: ExpansionValveModel, T <: Real} <: AbstractComponent
    refrigerant::R
    model::M
    mscale::T
    cycleports::CyclePorts{T}
end

function ExpansionValve(; refrigerant, model::ExpansionValveModel)
    cp = CyclePorts(refrigerant)
    T = typeof(cp.pscale)
    # nominal flow: dew 0 °C, condensing 40 °C, rated opening (thermostatic) or 60 % open (electronic)
    pe, pc = _p_dew(refrigerant, 273.15), _p_bubble(refrigerant, 313.15)
    mscale = _nominal_valve_flow(model, refrigerant, pc, pe)
    return ExpansionValve(refrigerant, model, T(mscale), cp)
end
_nominal_valve_flow(v::ThermostaticValve, r, pc, pe) = Float64(rated_coefficient(v, r, pe, pc) * _orifice(r, pc, pe))
_nominal_valve_flow(v::ElectronicValve, r, pc, pe) = Float64(0.6 * v.C * _orifice(r, pc, pe))

unknowns(v::ExpansionValve) = _valve_unknowns(v.model)
_valve_unknowns(::ThermostaticValve) = (;)
_valve_unknowns(::ElectronicValve) = (y = Box(0.0, 1.5),)

function ports(v::ExpansionValve)
    cp = v.cycleports
    return (pc = cp.p, p_suc = cp.p, T_suc = Free(), m = cp.m)
end
residual_scales(v::ExpansionValve) = _valve_scales(v.model, v)
_valve_scales(::ThermostaticValve, v) = (v.mscale,)
_valve_scales(::ElectronicValve, v) = (v.mscale, 1.0)

guess(v::ExpansionValve; y = 0.6) = _valve_guess(v.model, y)
_valve_guess(::ThermostaticValve, y) = (;)
_valve_guess(::ElectronicValve, y) = (y = y,)

_valve_opening(::ThermostaticValve, x) = nothing
_valve_opening(::ElectronicValve, x) = x.y

function residuals!(r, v::ExpansionValve, x, p)
    ΔT = p.T_suc - T_dew(v.refrigerant, p.p_suc)
    y = _valve_opening(v.model, x)
    r[1] = p.m - valve_mass_flow(v.model, v.refrigerant, p.pc, p.p_suc, ΔT, y)
    _control_residual!(r, v.model, ΔT, y)
    return nothing
end
_control_residual!(r, ::ThermostaticValve, ΔT, y) = nothing
function _control_residual!(r, v::ElectronicValve, ΔT, y)
    a, b = 1 - y, ΔT - superheat_reference(v, y)       # fully open (a = 0, b ≥ 0) or on the reference (b = 0)
    r[2] = a + b - sqrt(a^2 + b^2 + v.ε^2)
    return nothing
end

"""
    valve_state(v::ExpansionValve, x, p) -> NamedTuple

Superheat `ΔT` at the evaporator outlet, opening `y` (electronic) or relative opening
`(ΔT − SS)/OS` (thermostatic), superheat reference `SH_ref` (electronic), pressure difference `Δp`
and mass flow, from the physical unknowns `x` and port values `p` of the valve.
"""
function valve_state(v::ExpansionValve, x, p)
    r = v.refrigerant
    ΔT = p.T_suc - T_dew(r, p.p_suc)
    return _valve_state(v.model, r, ΔT, x, p)
end
_valve_state(m::ThermostaticValve, r, ΔT, x, p) =
    (ΔT = ΔT, y = (ΔT - m.SS) / m.OS, SH_ref = NaN, Δp = p.pc - p.p_suc, m = valve_mass_flow(m, r, p.pc, p.p_suc, ΔT))
_valve_state(m::ElectronicValve, r, ΔT, x, p) =
    (ΔT = ΔT, y = x.y, SH_ref = superheat_reference(m, x.y), Δp = p.pc - p.p_suc, m = valve_mass_flow(m, r, p.pc, p.p_suc, ΔT, x.y))

"""
    validity(v::ExpansionValve, x, p)

Issues of a valve solution: a thermostatic valve near closing (`ΔT − SS < 0.1 OS`); an electronic
valve below its control range (`y < y_close`). A fully open electronic valve (superheat above the
reference, the valve limits the capacity) is a valid state: see `valve_state(…).y`.
"""
function validity(v::ExpansionValve, x, p)
    s = valve_state(v, x, p)
    return _valve_issues(v.model, s)
end
function _valve_issues(m::ThermostaticValve, s)
    issues = NamedTuple[]
    s.y < 0.1 && push!(issues, _issue(:ΔT, s.ΔT, m.SS + 0.1m.OS, "thermostatic valve almost closed: superheat near the static superheat"))
    return issues
end
function _valve_issues(m::ElectronicValve, s)
    issues = NamedTuple[]
    s.y < m.y_close && push!(issues, _issue(:y, s.y, m.y_close, "electronic valve below its control range (10 %)"))
    return issues
end
