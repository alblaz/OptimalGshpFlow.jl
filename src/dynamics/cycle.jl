#=
Closed-cycle dynamics (D2b, user 2026-12-15): the dynamic evaporator with its expansion valve
(`EvaporatorValveLoop`), the scroll compressor (quasi-steady: mass flow and discharge enthalpy at the
instantaneous pressures and suction state) and the dynamic condenser (`DynamicCondenser`) in one
refrigerant circuit. The condensing pressure and the liquid state at the valve are the condenser's
states; the total refrigerant charge is conserved, so the subcooling follows from it.

States: the evaporator loop's (p_e, ξ, h…, walls, sensor path, valve) followed by the condenser's
(p_c, ζ₁, ζ₂, h_c, Tw₁…₃). The refrigerant block of both components is solved together: one mass
matrix from the Jacobian of all the conserved quantities in all the refrigerant states, because they
are coupled — the evaporator's inventory depends on its inlet enthalpy (the condenser outlet h_c),
the condenser's desuperheating zone on the discharge enthalpy (the evaporator outlet and both
pressures). The explicit time dependence of the discharge enthalpy through the compressor speed is
neglected in the inventory (a speed step changes the desuperheating zone's vapour mass by a few
tenths of a gram). Configurations (`CycleMode`): the evaporator's (`TwoZone`, `Flooded`: wet suction, the compressor
drawing the homogeneous two-phase density and its discharge enthalpy lowered by the liquid part)
times the condenser's (`Subcooled`, `TwoPhaseOutlet`: flash gas to the valve, whose flow falls as
√(ρ_in/ρ_l) with the homogeneous inlet density); the refrigerant unknowns of the mass matrix are those
of the active configurations, the others pseudo-states (as in each component). `simulate` switches
each component at its own zero crossing. A mean void following the flow is not available in the
closed cycle yet.

The pipes between the components (D2c-1, user 2026-12-16): the discharge line (compressor →
condenser) and the liquid line (condenser → valve) as well-mixed volumes of fixed mass with an
enthalpy state, M dh/dt = ṁ (h_in − h): the condenser sees the discharge line's enthalpy, the valve
and the evaporator the liquid line's. Without them the inventory of each component depended on the
other's states at the same instant (the condenser's vapour zone on the evaporator outlet through the
discharge enthalpy, the evaporator's void on the condenser outlet), and the joint mass matrix became
nearly singular with a flooded evaporator (scaled conditioning 10⁻⁶–10⁻⁹ against 0.02–0.04 for the
blocks alone: a combination of the two components' states changing no inventory). With the lines
the coupling goes through states with explicit rates and the mass matrix splits into the
components' blocks. Mass is conserved exactly (the lines' masses are constant and not counted in
the charge `M` of evaporator and condenser), energy with the lines' M h.

The compressor's thermal mass (D2c-2, user 2026-12-16, option A′): optionally a lumped shell
(`CompressorShell`: shell, motor, scrolls and oil at one temperature T_k, the fictitious isothermal
wall of Winandy et al. 2002 and Dardenne et al. 2015) receiving the electromechanical losses
(α ṁ w + W0, the scroll model's), heating the suction gas (low-side shell: the gas cools the motor)
and losing heat to the air of the enclosure. The heating enters the refrigerant's energy only (the
discharge enthalpy h_su + w + Q_su/ṁ): the mass flow and the internal work stay those of the fitted
model, whose leakage term was identified with the steady suction heating included. At rest the
shell's loss to the air replaces the fixed fraction ξ; after a stop the shell is colder and takes
heat from the refrigerant until it has warmed up again.
=#

"""
    CompressorShell(; C = 25 * 480 + 0.9 * 2000, UA_amb = 3.0, UA_su = 6.88, m_ref = 0.045, T_amb = 293.15)

Thermal mass of a hermetic low-side scroll compressor in a [`HeatPumpLoop`](@ref): heat capacity `C`
[J/K] of shell, motor, scrolls and oil at one temperature; conductance `UA_amb` [W/K] to the air at
`T_amb` [K] (inside the heat-pump enclosure); conductance to the suction gas `UA_su (ṁ/m_ref)^0.8`
[W/K] (Reynolds analogy, Dardenne et al. 2015). Its wall temperature `T_k` is a state of the loop:
`C dT_k/dt = W_loss − Q_su − UA_amb (T_k − T_amb)`, with the electromechanical losses `W_loss` of the
[`ScrollCompressor`](@ref) and `Q_su = UA_su (ṁ/m_ref)^0.8 (T_k − T_su)` added to the discharge
enthalpy (replaces the shell-loss fraction ξ of the compressor).

Defaults (generic, assumptions): a small hermetic scroll of ≈ 25 kg (steel, c ≈ 480 J/(kg K)) with
0.9 kg of oil (≈ 2000 J/(kg K)); 0.3 m² of shell at ≈ 10 W/(m² K) (natural convection and radiation
in still air; Cuevas et al. 2010 measured 18 W/K, 36 W/(m² K) on a 0.5 m² shell in a calorimeter with
forced air); the suction conductance identified by Dardenne et al. (2015, 6.88 W/K at 0.045 kg/s).
"""
struct CompressorShell{T <: Real}
    C::T
    UA_amb::T
    UA_su::T
    m_ref::T
    T_amb::T
end
function CompressorShell(; C = 25 * 480 + 0.9 * 2000, UA_amb = 3.0, UA_su = 6.88, m_ref = 0.045, T_amb = 293.15)
    C > 0 && UA_amb >= 0 && UA_su >= 0 && m_ref > 0 || throw(ArgumentError("CompressorShell: C, m_ref > 0, UA ≥ 0"))
    return CompressorShell(promote(float.((C, UA_amb, UA_su, m_ref, T_amb))...)...)
end

#= Refrigerant dissolved in the compressor oil (D2c-8, user 2026-12-21): optionally an oil sump in the
shell (`OilSump`, with a `CompressorShell`), a thermal node of its own (user 2026-12-21, after the oil at
the shell's lumped temperature T_k ≈ 77 °C held 2.5 wt % running against ≈ 10 % measured, and its
swing with T_k over on/off cycles undercharged the circuit): the oil temperature T_o exchanges with the
shell (`UA_ko`) and with the suction gas (`UA_os (ṁ/m_ref)^0.8`, part of the suction heating), the
thermal networks of hermetic compressors with an oil node (e.g. the UFSC/Embraco models of
reciprocating compressors) reduced to two nodes. The states T_o and the dissolved refrigerant mass M_d
follow T_k. M_d relaxes toward the solubility at the suction pressure and T_o
([`dissolved_fraction`](@ref)): ṁ_des = G (w − w_eq), w = M_d/(M_d + m_oil), with the running
conductance `G_run` while the compressor runs (agitated sump, foaming: Fortkamp et al. 2012) and the
quiescent one `G_rest` over a stop (diffusion; [`oil_after_stop`](@ref)). The desorbed vapour joins the
suction gas: the evaporator delivers ṁ − ṁ_des, the compressor draws ṁ. The heat of desorption
(liquid at T_o to the suction state) is taken from the oil. Mass is conserved with M_d. Over a stop the
shell cools to the air and the oil with it ([`oil_after_stop`](@ref)). =#

"""
    OilSump(; oil = OilCharge(solubility = R290_POE22_NRTL, lubricant = POE22), A = 0.015, k_run = 0.8, G_rest = 1e-5,
            c_oil = 2000.0, UA_ko = 4.0, UA_os = 10.0, m_ref = 0.045)

Oil sump of a [`HeatPumpLoop`](@ref) with a [`CompressorShell`](@ref): the oil (`oil.ρ_oil oil.V_oil`
[kg], its `solubility` and `lubricant`; `ΔT_sump` unused) as a thermal node of heat capacity
`C_o = c_oil m_oil` [J/K] at the temperature T_o, with the conductances `UA_ko` to the shell and
`UA_os (ṁ/m_ref)^0.8` to the suction gas [W/K] (the shell's heat capacity should then exclude the
oil's); the mass-transfer conductances [kg/s per unit of refrigerant mass fraction]: running
`G_run = k_run A` (free surface `A` [m²], `k_run` [kg/(m² s)]) and at rest `G_rest`.

Defaults (assumptions): `k_run` ≈ 0.8 kg/(m² s) from Fortkamp et al. (2012, Test 4: R134a/POE ISO 10
depressurized, ≈ 40 g desorbed in 58 s from a 40 mm tube at a supersaturation ≈ 0.65, with foaming);
`A`: a sump of ≈ 14 cm diameter (time constant m_oil/G_run ≈ 80 s for 0.96 kg of oil). `G_rest`:
diffusion into quiescent oil (penetration theory, D ≈ 1e-9 m²/s, ρ A √(D/(π t)) at t ≈ 10 min), a
time constant of about a day: refrigerant migrating into the oil over long stops, not over the stops
of on/off cycling. Both uncertain by a factor of several. Thermal (assumptions): the ratio
UA_ko/(UA_ko + UA_os) ≈ 0.29 puts the running oil ≈ 30 % of the way from the suction gas to the
shell's lumped temperature, so that R290 in POE holds ≈ 9 wt % at the reference point (≈ 10 %
sampled in running scroll compressors); their sum, a time constant C_o/(UA_ko + UA_os) ≈ 140 s.
"""
struct OilSump{O <: OilCharge, T <: Real}
    oil::O
    G_run::T
    G_rest::T
    C_o::T
    UA_ko::T
    UA_os::T
    m_ref::T
end
function OilSump(; oil::OilCharge = OilCharge(solubility = R290_POE22_NRTL, lubricant = POE22), A = 0.015, k_run = 0.8, G_rest = 1e-5,
                 c_oil = 2000.0, UA_ko = 4.0, UA_os = 10.0, m_ref = 0.045)
    A > 0 && k_run > 0 && G_rest >= 0 && c_oil > 0 && UA_ko >= 0 && UA_os >= 0 && m_ref > 0 ||
        throw(ArgumentError("OilSump: A, k_run, c_oil, m_ref > 0; G_rest, UA ≥ 0"))
    v = promote(float(k_run * A), float(G_rest), float(c_oil * oil_mass(oil)), float(UA_ko), float(UA_os), float(m_ref))
    return OilSump(oil, v...)
end
_oil_gas_UA(o::OilSump, m) = o.UA_os * (max(m, zero(m)) / o.m_ref)^0.8

# the oil's refrigerant mass fraction and its equilibrium value at the pressure p and the oil temperature T
_oil_w(o::OilSump, M_d) = M_d / (M_d + oil_mass(o.oil))
_oil_w_eq(o::OilSump, r, p, T) = dissolved_fraction(o.oil.solubility, r, o.oil.lubricant, p, T)
"Refrigerant dissolved in the oil at equilibrium [kg] at the pressure `p` and the oil temperature `T`."
oil_equilibrium(o::OilSump, r, p, T) = (w = _oil_w_eq(o, r, p, T); oil_mass(o.oil) * w / (1 - w))
# the desorption flow [kg/s] (negative: absorption) with the conductance G
_desorption(o::OilSump, r, M_d, p, T, G) = G * (_oil_w(o, M_d) - _oil_w_eq(o, r, p, T))
# heat taken from the oil per kg desorbed: from the dissolved liquid (saturated liquid at T) to the suction state
_desorption_dh(r, h_suc, T) = h_suc - h_bubble(r, p_sat(r, T))

"""
    CycleMode(evaporator::EvaporatorMode, condenser::CondenserMode)

Configuration of a [`HeatPumpLoop`](@ref): the evaporator's ([`EvaporatorMode`](@ref)) and the
condenser's ([`CondenserMode`](@ref)); default `CycleMode(TwoZone, Subcooled)`.
"""
struct CycleMode
    evaporator::EvaporatorMode
    condenser::CondenserMode
end
const NORMAL = CycleMode(TwoZone, Subcooled)

"""
    HeatPumpLoop(; evaporator::DynamicEvaporator, condenser::DynamicCondenser, compressor::ScrollCompressor,
                 valve, Ts_in, Tw_in, speed, delay = SensorDelay(0.0; n = 0), M_dis = 4e-3, M_liq = 25e-3)

The closed refrigerant circuit: evaporator with its expansion `valve` ([`BulbTXV`](@ref),
[`PIValve`](@ref)) and sensor path `delay`, compressor (`speed(t)`), condenser; inputs the brine
inlet `Ts_in(t)` and the water inlet `Tw_in(t)` [K]. States: those of the evaporator loop (see
[`EvaporatorValveLoop`](@ref)) followed by the condenser's `(p_c, ζ1, ζ2, h_c, Tw1_c, Tw2_c, Tw3_c)`
(see [`CondenserLoop`](@ref)), then the enthalpies of the discharge line `h_dl` and of the
liquid line `h_ll`: well-mixed pipe volumes of fixed refrigerant mass `M_dis`, `M_liq` [kg] (defaults:
1 m of 1/2" tube with vapour, 1 m of 3/8" tube with liquid; time constants M/ṁ ≈ 0.2 s and 1.2 s
at 20 g/s), not counted in the charge. With a `shell` ([`CompressorShell`](@ref)) its wall
temperature `T_k` follows, and with an `oil` sump ([`OilSump`](@ref)) the refrigerant mass dissolved
in the oil `M_d` [kg] as the last state. See [`dynamics!`](@ref), [`steady_residual!`](@ref), [`loop_state`](@ref).
"""
struct HeatPumpLoop{E <: DynamicEvaporator, C <: DynamicCondenser, K <: ScrollCompressor, V, D <: SensorPath, F1, F2, F3, T <: Real,
                    S <: Union{Nothing, CompressorShell}, O <: Union{Nothing, OilSump}}
    evaporator::E
    condenser::C
    compressor::K
    valve::V
    delay::D
    Ts_in::F1
    Tw_in::F2
    speed::F3
    M_dis::T
    M_liq::T
    shell::S
    oil::O
end
function HeatPumpLoop(; evaporator::DynamicEvaporator, condenser::DynamicCondenser, compressor::ScrollCompressor, valve,
                      Ts_in, Tw_in, speed, delay::SensorPath = SensorDelay(0.0; n = 0), M_dis = 4e-3, M_liq = 25e-3,
                      shell::Union{Nothing, CompressorShell} = nothing, oil::Union{Nothing, OilSump} = nothing)
    oil === nothing || shell !== nothing || throw(ArgumentError("HeatPumpLoop: an oil sump needs a compressor shell (the oil at its temperature)"))
    iszero(evaporator.void_flow_weight) ||
        throw(ArgumentError("HeatPumpLoop: a mean void following the flow (void_flow_weight > 0) is not available in the closed cycle yet"))
    M_dis > 0 && M_liq > 0 || throw(ArgumentError("HeatPumpLoop: line masses M_dis, M_liq > 0"))
    return HeatPumpLoop(evaporator, condenser, compressor, valve, delay, Ts_in, Tw_in, speed, promote(float(M_dis), float(M_liq))..., shell, oil)
end

# the evaporator loop seen by the evaporator at the condenser's pressure and outlet enthalpy
_evaporator_view(s::HeatPumpLoop, pc, hc) =
    EvaporatorValveLoop(s.evaporator, s.compressor, s.valve, s.delay, NoMist(), promote(pc, hc)..., s.Ts_in, s.speed)
_n_evaporator_states(s::HeatPumpLoop) = 3 + 2 * ncells(s.evaporator) + n_delay_states(s.delay) + n_valve_states(s.valve)
_ic(s::HeatPumpLoop) = _n_evaporator_states(s) + 1          # first condenser state
_idl(s::HeatPumpLoop) = _ic(s) + 7                          # discharge line enthalpy (then the liquid line's)
_ik(s::HeatPumpLoop) = _ic(s) + 9                           # the compressor shell's temperature (with a shell)
_iTo(s::HeatPumpLoop) = _ic(s) + 10                         # the oil's temperature (with an oil sump)
_iMd(s::HeatPumpLoop) = _ic(s) + 11                         # the refrigerant dissolved in the oil (with an oil sump)

dynamic_state_names(s::HeatPumpLoop) = (dynamic_state_names(_evaporator_view(s, 1.0, 1.0))...,
                                        :p_c, :ζ1, :ζ2, :h_c, :Tw1_c, :Tw2_c, :Tw3_c, :h_dl, :h_ll,
                                        (s.shell === nothing ? () : (:T_k,))..., (s.oil === nothing ? () : (:T_o, :M_d))...)

# the shell's temperature in the state (nothing without a shell)
_shell_T(s::HeatPumpLoop, x) = s.shell === nothing ? nothing : x[_ik(s)]
# the refrigerant dissolved in the oil in the state (zero without an oil sump), and the desorption flow while running
_oil_M(s::HeatPumpLoop, x) = s.oil === nothing ? zero(eltype(x)) : x[_iMd(s)]
_running_desorption(::Nothing, s, x, pe) = zero(pe)
_running_desorption(o::OilSump, s, x, pe) = _desorption(o, s.evaporator.refrigerant, x[_iMd(s)], pe, x[_iTo(s)], o.G_run)
_oil_T(s::HeatPumpLoop, x) = s.oil === nothing ? nothing : x[_iTo(s)]

# the compressor at the suction state: mass flow, discharge enthalpy and power; with a wet suction
# (flooded evaporator) the homogeneous density of the suction state and the suction temperature at
# saturation (the discharge enthalpy lowered by the liquid part h_v − h_suc). The electromechanical
# losses `W_loss` and, with a shell at `Tk`, its heat to the suction gas `Q_su` (else the gas
# receives (1 − ξ) of the shaft power, `Q_su` = the losses less ξ W_sh)
function _compressor(s::HeatPumpLoop, pe, h_suc, pc, t, flooded::Bool, Tk = nothing, To = nothing)
    r = s.evaporator.refrigerant
    c = with_speed(s.compressor, s.speed(t))
    if flooded
        sat = saturated_props(r, pe)
        x = (h_suc - sat.hb) / (sat.hd - sat.hb)
        m = inv(x / sat.ρd + (1 - x) / sat.ρb) * c.Vs * c.speed * volumetric_efficiency(c, pe, pc)
        Tsuc = sat.Td
        cs = compressor_state(c, r, pe, Tsuc, zero(pe), pc, m)
    else
        Tsuc = vapour_T_ph(r, pe, h_suc)
        m = compressor_mass_flow(c, r, pe, Tsuc, zero(pe), pc)
        cs = compressor_state(c, r, pe, Tsuc, zero(pe), pc, m)
    end
    Wsh = cs.W * c.η_drive
    mw = (Wsh - c.W0 * c.speed) / (1 + c.α)                 # internal (compression) power
    W_loss = Wsh - mw
    Q_os = _oil_gas_heat(s.oil, To, m, Tsuc)
    Q_su = _shell_heat(s.shell, Tk, m, Tsuc, W_loss, c.ξ * Wsh) + Q_os
    return (m = m, h_dis = h_suc + (mw + Q_su) / m, W = cs.W, W_loss = W_loss, Q_su = Q_su, Q_os = Q_os)
end
# the oil's heat to the suction gas (zero without an oil sump)
_oil_gas_heat(::Nothing, To, m, Tsuc) = zero(m)
_oil_gas_heat(o::OilSump, To, m, Tsuc) = _oil_gas_UA(o, m) * (To - Tsuc)
_shell_heat(::Nothing, Tk, m, Tsuc, W_loss, ξW) = W_loss - ξW
_shell_heat(k::CompressorShell, Tk, m, Tsuc, W_loss, ξW) = _shell_UA(k, m) * (Tk - Tsuc)
_shell_UA(k::CompressorShell, m) = k.UA_su * (max(m, zero(m)) / k.m_ref)^0.8
# the shell's loss to the air (without a shell: the fraction ξ of the shaft power)
_shell_loss(::Nothing, Tk, cs) = cs.W_loss - cs.Q_su + cs.Q_os
_shell_loss(k::CompressorShell, Tk, cs) = k.UA_amb * (Tk - k.T_amb)
# the valve flow with a two-phase inlet (flash gas): × √(ρ_in/ρ_l), ρ_in homogeneous at the inlet
# quality of the liquid line (smoothly 1 below the bubble point)
function _flash_factor(s::HeatPumpLoop, pc, h)
    r = s.condenser.refrigerant
    hl, hv = h_bubble(r, pc), h_dew(r, pc)
    x = min(_softplus((h - hl) / (hv - hl), oftype(h, 1e-3)), one(h))
    ρl, ρv = ρ_bubble(r, pc), ρ_dew(r, pc)
    return sqrt(inv(x * ρl / ρv + (1 - x)))
end

# the evaporator's and the condenser's quantities at a state and configuration
function _cycle_states(s::HeatPumpLoop, x, t, mode::CycleMode)
    ic = _ic(s)
    pc, ζ1, hc = x[ic], x[ic + 1], x[ic + 3]
    ζ2 = mode.condenser === Subcooled ? x[ic + 2] : 1 - ζ1
    h_dl, h_ll = x[ic + 7], x[ic + 8]
    ev = _evaporator_view(s, pc, h_ll)
    xe = view(x, 1:(ic - 1))
    flooded = mode.evaporator === Flooded
    le = flooded ? _loop_state_flooded(ev, xe, t) : _loop_state_two_zone(ev, xe, t)
    cs = _compressor(s, x[1], x[_ih(ev)], pc, t, flooded, _shell_T(s, x), _oil_T(s, x))
    m_v = le.m_in * _flash_factor(s, pc, h_ll)
    m_des = _running_desorption(s.oil, s, x, x[1])
    zc = _cond_heat(s.condenser, pc, ζ1, ζ2, hc, h_dl, (x[ic + 4], x[ic + 5], x[ic + 6]), cs.m, m_v, s.Tw_in(t), mode.condenser)
    return (ev = ev, xe = xe, le = le, cs = cs, m_v = m_v, zc = zc, ζ2 = ζ2, h_dl = h_dl, h_ll = h_ll, m_des = m_des)
end

"""
    loop_state(s::HeatPumpLoop, x, t, mode = CycleMode(TwoZone, Subcooled)) -> NamedTuple

The evaporator loop's quantities (`evaporator`, see [`loop_state`](@ref) of an
[`EvaporatorValveLoop`](@ref)), the condenser's (`condenser`), the compressor flow `m_comp`, the
valve flow `m_valve` (with flash gas reduced), the discharge enthalpy `h_dis` and power `W`, the
heating capacity `Q_h` (to the water), `COP`, the condensing temperature `Tc`, the subcooling `ΔTsub`
and the condenser outlet quality `x_c`; the enthalpies of the discharge line `h_dl` (at the
condenser inlet) and of the liquid line `h_ll` (at the valve); the compressor's electromechanical
losses `W_loss`, its and the oil's heat to the suction gas `Q_su` (the oil's `Q_os`) and its loss to the air `Q_amb` (without a
[`CompressorShell`](@ref): the fraction ξ of the shaft power); the refrigerant desorbed from the oil
`m_des` [kg/s] (zero without an [`OilSump`](@ref)).
"""
function loop_state(s::HeatPumpLoop, x, t, mode::CycleMode = NORMAL)
    q = _cycle_states(s, x, t, mode)
    Qh = sum(q.zc.Qw)
    return (evaporator = q.le, condenser = q.zc, h_dis = q.cs.h_dis, W = q.cs.W, Q_h = Qh, COP = Qh / q.cs.W, Tc = q.zc.Td,
            ΔTsub = q.zc.Tb - q.zc.T_out, x_c = q.zc.x_out, Tw_out = q.zc.Tw_water[3], m_comp = q.cs.m, m_valve = q.m_v,
            h_dl = q.h_dl, h_ll = q.h_ll, W_loss = q.cs.W_loss, Q_su = q.cs.Q_su, Q_amb = _shell_loss(s.shell, _shell_T(s, x), q.cs), m_des = q.m_des, Q_os = q.cs.Q_os)
end
loop_state(w::SwitchedLoop{<:HeatPumpLoop}, x, t) = loop_state(w.loop, x, t, mode_at(w, t))

# the refrigerant unknowns of a configuration: evaporator (p_e, ξ, h_1 … h_N) or flooded (p_e, h_out),
# condenser (p_c, ζ₁, ζ₂, h_c) or with a two-phase outlet (p_c, ζ₁, h_c); their indices in x
_ref_indices(s::HeatPumpLoop, mode::CycleMode) =
    (_evap_indices(s, mode.evaporator)..., _cond_indices(_ic(s), mode.condenser)...)
_evap_indices(s, m::EvaporatorMode) = m === Flooded ? (1, 2 + ncells(s.evaporator)) : ntuple(identity, 2 + ncells(s.evaporator))
_cond_indices(ic, m::CondenserMode) = m === Subcooled ? (ic, ic + 1, ic + 2, ic + 3) : (ic, ic + 1, ic + 3)
# the same with the configuration as types (a tuple of known length)
_ref_indices(s::HeatPumpLoop, ::Val{TWO}, ::Val{SUB}) where {TWO, SUB} =
    ((TWO ? ntuple(identity, Val(2 + ncells(s.evaporator))) : (1, 2 + ncells(s.evaporator)))...,
     (SUB ? (_ic(s), _ic(s) + 1, _ic(s) + 2, _ic(s) + 3) : (_ic(s), _ic(s) + 1, _ic(s) + 3))...)

# all the conserved quantities of a configuration at the unknowns z (the refrigerant unknowns, then
# the line enthalpies; the other states from x): the evaporator's (inlet at the liquid line), then the
# condenser's (inlet at the discharge line)
function _cycle_conserved(s::HeatPumpLoop, z, x, idx, mode::CycleMode, t)
    e, N = s.evaporator, ncells(s.evaporator)
    y = _fill(x, z, idx)
    ic = _ic(s)
    pe, pc, ζ1, hc, h_dl, h_ll = y[1], y[ic], y[ic + 1], y[ic + 3], y[ic + 7], y[ic + 8]
    ce = mode.evaporator === Flooded ? SVector(_conserved_flooded(e, pe, y[2 + N], h_ll)) :
         _conserved(e, pe, y[2], ntuple(k -> y[2 + k], Val(N)), h_ll)
    cc = mode.condenser === Subcooled ? _cond_conserved(s.condenser, pc, ζ1, y[ic + 2], hc, h_dl) :
         _cond_conserved_tp(s.condenser, pc, ζ1, hc, h_dl)
    return vcat(ce, cc)
end

# x with the entries at idx replaced by z (in the number type of z)
_fill(x, z, idx) = [(k = findfirst(==(i), idx); k === nothing ? convert(eltype(z), x[i]) : z[k]) for i in eachindex(x)]

"""
    dynamics!(dx, x, s::HeatPumpLoop, t, mode = CycleMode(TwoZone, Subcooled))

Time derivatives of the closed circuit in the configuration `mode` ([`CycleMode`](@ref)): the
refrigerant block of evaporator and condenser from one mass matrix (ForwardDiff Jacobian of all the
conserved quantities in the active refrigerant unknowns), then the walls, pseudo-states, sensor path
and valve.
"""
function dynamics!(dx, x, s::HeatPumpLoop, t, mode::CycleMode = NORMAL)
    ic = _ic(s)
    N = ncells(s.evaporator)
    two, sub = mode.evaporator === TwoZone, mode.condenser === Subcooled
    if !all(isfinite, x) || x[1] <= 0 || x[ic] <= x[1] || x[ic + 1] <= 0 || x[ic + 1] >= 1 ||
       (two && (x[2] <= 0 || x[2] >= 1)) || (sub && (x[ic + 2] <= 0 || x[ic + 1] + x[ic + 2] >= 1)) ||
       (!sub && x[ic + 3] >= h_dew(s.condenser.refrigerant, x[ic]))
        fill!(dx, NaN)
        return nothing
    end
    # the active unknowns as a tuple of a length known to the compiler (one method per configuration)
    if two
        sub ? _cycle_dynamics!(dx, x, s, t, mode, _ref_indices(s, Val(true), Val(true))) :
        _cycle_dynamics!(dx, x, s, t, mode, _ref_indices(s, Val(true), Val(false)))
    else
        sub ? _cycle_dynamics!(dx, x, s, t, mode, _ref_indices(s, Val(false), Val(true))) :
        _cycle_dynamics!(dx, x, s, t, mode, _ref_indices(s, Val(false), Val(false)))
    end
    return nothing
end
function _cycle_dynamics!(dx, x, s::HeatPumpLoop, t, mode::CycleMode, idx::NTuple{NZ, Int}) where {NZ}
    ic = _ic(s)
    N = ncells(s.evaporator)
    two, sub = mode.evaporator === TwoZone, mode.condenser === Subcooled
    e, c = s.evaporator, s.condenser
    q = _cycle_states(s, x, t, mode)
    le, zc, cs, m_v, ev, xe = q.le, q.zc, q.cs, q.m_v, q.ev, q.xe
    pe, pc, ζ1, hc = x[1], x[ic], x[ic + 1], x[ic + 3]
    il = _idl(s)
    jidx = (idx..., il, il + 1)
    nz = NZ
    z0 = SVector(ntuple(k -> x[jidx[k]], Val(NZ + 2)))
    J = ForwardDiff.jacobian(z -> _cycle_conserved(s, z, x, jidx, mode, t), z0)
    nE = two ? 2N + 3 : 2                          # evaporator conserved quantities
    ne = two ? N + 2 : 2                           # evaporator unknowns
    A = zeros(eltype(J), nz, nz + 2)              # the last two columns: the line enthalpies
    b = zeros(eltype(J), nz)
    m_c = cs.m
    m_e = m_c - q.m_des                            # the evaporator's outflow: the compressor's less the desorbed vapour
    h_e = x[_ih(ev)]
    if two
        hs = _hs(ev, xe)
        for j in 1:(nz + 2)
            A[1, j], A[2, j] = _total_rows(J, j, N)
            for k in 1:N
                A[2 + k, j] = _cell_row(J, j, k, N, pe, _h_prev(hs, le.hv, k), hs[k])
            end
        end
        b[1] = m_v - m_e
        b[2] = m_v * q.h_ll - m_e * hs[N] + le.Qr1 + le.Qr2
        for k in 1:N
            b[2 + k] = m_e * (_h_prev(hs, le.hv, k) - hs[k]) + le.Qr_cells[k]
        end
    else
        for j in 1:(nz + 2)
            A[1, j], A[2, j] = J[1, j], J[2, j]
        end
        b[1] = m_v - m_e
        b[2] = m_v * q.h_ll - m_e * h_e + le.Qr1
    end
    hv, hl = zc.hd, zc.hb
    if sub
        for j in 1:(nz + 2)
            A[ne + 1, j] = J[nE + 1, j] + J[nE + 3, j] + J[nE + 5, j]
            A[ne + 2, j] = J[nE + 2, j] + J[nE + 4, j] + J[nE + 6, j]
            A[ne + 3, j] = J[nE + 2, j] - hv * J[nE + 1, j] + pc * J[nE + 7, j]
            A[ne + 4, j] = J[nE + 6, j] - hl * J[nE + 5, j] + pc * J[nE + 8, j]
        end
        b[ne + 1] = m_c - m_v
        b[ne + 2] = m_c * q.h_dl - m_v * hc - sum(zc.Qr)
        b[ne + 3] = m_c * (q.h_dl - hv) - zc.Qr[1]
        b[ne + 4] = m_v * (hl - hc) - zc.Qr[3]
    else
        for j in 1:(nz + 2)
            A[ne + 1, j] = J[nE + 1, j] + J[nE + 3, j]
            A[ne + 2, j] = J[nE + 2, j] + J[nE + 4, j]
            A[ne + 3, j] = J[nE + 2, j] - hv * J[nE + 1, j] + pc * J[nE + 5, j]
        end
        b[ne + 1] = m_c - m_v
        b[ne + 2] = m_c * q.h_dl - m_v * hc - zc.Qr[1] - zc.Qr[2]
        b[ne + 3] = m_c * (q.h_dl - hv) - zc.Qr[1]
    end
    # the lines: explicit rates, their part of the conserved quantities' rates to the right-hand side
    dh_dl = m_c * (cs.h_dis - q.h_dl) / s.M_dis
    dh_ll = m_v * (hc - q.h_ll) / s.M_liq
    for i in 1:nz
        b[i] -= A[i, nz + 1] * dh_dl + A[i, nz + 2] * dh_ll
    end
    dr = view(A, :, 1:nz) \ b
    dx[il], dx[il + 1] = dh_dl, dh_ll
    _shell_rate!(dx, s.shell, x, s, cs)
    _oil_rate!(dx, s.oil, x, s, q.m_des, h_e, cs.Q_os)
    # evaporator: refrigerant, walls (pseudo-states when flooded), sensor path, valve
    iw = _iTw1(ev)
    Cw = e.Cw
    if two
        for i in 1:(N + 2)
            dx[i] = dr[i]
        end
        ξ, Tw1 = x[2], xe[iw]
        tw = _tws(ev, xe)
        dξ = dr[2]
        Tb0 = (Tw1 + tw[1]) / 2
        dx[iw] = ((le.Qb1 - le.Qr1) / Cw + dξ * (Tb0 - Tw1)) / ξ
        for k in 1:N
            Tl = k == 1 ? Tb0 : (tw[k - 1] + tw[k]) / 2
            Tr = k == N ? tw[k] : (tw[k] + tw[k + 1]) / 2
            vl, vr = (1 - (k - 1) / N) * dξ, (1 - k / N) * dξ
            dx[iw + k] = ((le.Qb_cells[k] - le.Qr_cells[k]) / Cw - vl * (Tl - tw[k]) + vr * (Tr - tw[k])) / ((1 - ξ) / N)
        end
    else
        dx[1], dx[2] = dr[1], zero(dr[1])
        for k in 1:N
            dx[2 + k] = dr[2]
        end
        dx[iw] = (le.Qb1 - le.Qr1) / Cw
        for k in 1:N
            dx[iw + k] = dx[iw]
        end
    end
    dxe = view(dx, 1:(ic - 1))
    _delay_rates!(dxe, ev, xe, le, pe)
    _valve_rates!(view(dxe, _iv(ev):(ic - 1)), s.valve, _sensed(ev, xe, le.Tsens), le.f, _valve_states(ev, xe))
    # condenser: refrigerant and walls
    Ccw = c.Cw
    T1, T2, T3 = x[ic + 4], x[ic + 5], x[ic + 6]
    Tb1 = (T1 + T2) / 2
    dx[ic], dx[ic + 1] = dr[ne + 1], dr[ne + 2]
    ds1 = dr[ne + 2]
    if sub
        dx[ic + 2], dx[ic + 3] = dr[ne + 3], dr[ne + 4]
        ζ2 = x[ic + 2]
        ds2 = ds1 + dr[ne + 3]
        Tb2 = (T2 + T3) / 2
        dx[ic + 4] = ((zc.Qr[1] - zc.Qw[1]) / Ccw + ds1 * (Tb1 - T1)) / ζ1
        dx[ic + 5] = ((zc.Qr[2] - zc.Qw[2]) / Ccw + ds2 * (Tb2 - T2) - ds1 * (Tb1 - T2)) / ζ2
        dx[ic + 6] = ((zc.Qr[3] - zc.Qw[3]) / Ccw - ds2 * (Tb2 - T3)) / (1 - ζ1 - ζ2)
    else
        dx[ic + 2], dx[ic + 3] = -ds1, dr[ne + 3]
        dx[ic + 4] = ((zc.Qr[1] - zc.Qw[1]) / Ccw + ds1 * (Tb1 - T1)) / ζ1
        dx[ic + 5] = ((zc.Qr[2] - zc.Qw[2]) / Ccw - ds1 * (Tb1 - T2)) / (1 - ζ1)
        dx[ic + 6] = dx[ic + 5]
    end
    return nothing
end

# the shell's wall temperature
_shell_rate!(dx, ::Nothing, x, s, cs) = nothing
function _shell_rate!(dx, k::CompressorShell, x, s, cs)
    ik = _ik(s)
    dx[ik] = (cs.W_loss - (cs.Q_su - cs.Q_os) - _shell_loss(k, x[ik], cs)) / k.C
    return nothing
end

# the oil: heated by the shell, cooled by the suction gas and by desorption; the dissolved refrigerant
_oil_rate!(dx, ::Nothing, x, s, m_des, h_suc, Q_os) = nothing
function _oil_rate!(dx, o::OilSump, x, s, m_des, h_suc, Q_os)
    ik, io = _ik(s), _iTo(s)
    Q_ko = o.UA_ko * (x[ik] - x[io])
    dx[ik] -= Q_ko / s.shell.C
    dx[io] = (Q_ko - Q_os - m_des * _desorption_dh(s.evaporator.refrigerant, h_suc, x[io])) / o.C_o
    dx[_iMd(s)] = -m_des
    return nothing
end

# refrigerant mass of the circuit (evaporator + condenser, and the refrigerant dissolved in the oil; the
# lines' fixed masses not counted) and its energy (internal energy of evaporator and condenser, M h of
# the lines; not the dissolved refrigerant's) in a configuration
function _inventory(s::HeatPumpLoop, x, t = 0.0, mode::CycleMode = NORMAL)
    idx = _ref_indices(s, mode)
    c = _cycle_conserved(s, [x[i] for i in idx], x, idx, mode, t)
    il = _idl(s)
    El = s.M_dis * x[il] + s.M_liq * x[il + 1]
    if mode.evaporator === TwoZone
        N = ncells(s.evaporator)
        Me, Ue = c[1], c[2]
        for k in 1:N
            Me += c[2 + k]
            Ue += c[2 + N + k]
        end
        nE = 2N + 3
    else
        Me, Ue, nE = c[1], c[2], 2
    end
    Me += _oil_M(s, x)
    mode.condenser === Subcooled && return (Me + c[nE + 1] + c[nE + 3] + c[nE + 5], Ue + c[nE + 2] + c[nE + 4] + c[nE + 6] + El)
    return (Me + c[nE + 1] + c[nE + 3], Ue + c[nE + 2] + c[nE + 4] + El)
end

"""
    steady_residual!(r, x, s::HeatPumpLoop, t = 0.0; M)

The closed circuit at rest with the refrigerant charge `M` [kg] (evaporator + condenser + dissolved in
the oil sump, if any), in the
normal configuration: the evaporator loop's rest equations at the condenser's pressure and the
liquid line's enthalpy, the condenser's energy and wall balances with the compressor flow in (at the
discharge line's enthalpy) and the valve flow out, the charge, the lines at the discharge and
the condenser outlet enthalpies, with a [`CompressorShell`](@ref) its heat balance and with an
[`OilSump`](@ref) the oil at its solubility.
"""
function steady_residual!(r, x, s::HeatPumpLoop, t = 0.0; M)
    ic = _ic(s)
    pc, hc, h_dl, h_ll = x[ic], x[ic + 3], x[ic + 7], x[ic + 8]
    ev = _evaporator_view(s, pc, h_ll)
    xe = view(x, 1:(ic - 1))
    steady_residual!(view(r, 1:(ic - 1)), xe, ev, t)
    ls = loop_state(s, x, t)
    zc = ls.condenser
    m = ls.m_comp
    Qs = m * (zc.hd - zc.hb)
    r[ic] = (_inventory(s, x, t)[1] - M) / M
    r[ic + 1] = (m * h_dl - ls.m_valve * hc - sum(zc.Qr)) / Qs
    r[ic + 2] = (m * (h_dl - zc.hd) - zc.Qr[1]) / Qs
    r[ic + 3] = (ls.m_valve * (zc.hb - hc) - zc.Qr[3]) / Qs
    for k in 1:3
        r[ic + 3 + k] = (zc.Qr[k] - zc.Qw[k]) / Qs
    end
    r[ic + 7] = (h_dl - ls.h_dis) / (zc.hd - zc.hb)
    r[ic + 8] = (h_ll - hc) / (zc.hd - zc.hb)
    if s.shell !== nothing                                  # the shell's heat balance
        Q_ko = s.oil === nothing ? zero(Qs) : s.oil.UA_ko * (x[_ik(s)] - x[_iTo(s)])
        r[_ik(s)] = (ls.W_loss - ls.Q_su + ls.Q_os - ls.Q_amb - Q_ko) / Qs
    end
    if s.oil !== nothing                                    # the oil's heat balance, at its solubility
        r[_iTo(s)] = (s.oil.UA_ko * (x[_ik(s)] - x[_iTo(s)]) - ls.Q_os) / Qs
        r[_iMd(s)] = _oil_w(s.oil, x[_iMd(s)]) - _oil_w_eq(s.oil, s.evaporator.refrigerant, x[1], x[_iTo(s)])
    end
    return nothing
end

# switching: each component at its own zero crossing (the evaporator's on the evaporator states, the
# condenser's on the condenser states)
initial_mode(::HeatPumpLoop) = NORMAL
SwitchedLoop(loop::HeatPumpLoop, mode::CycleMode = NORMAL; δ = 1e-3) =
    SwitchedLoop(loop, Ref(mode), Tuple{Float64, CycleMode}[], mode, Float64(δ))
dynamics!(dx, x, w::SwitchedLoop{<:HeatPumpLoop}, t) = dynamics!(dx, x, w.loop, t, w.mode[])

"""
    switch_conditions(s::HeatPumpLoop, x, mode, δ, t = 0.0) -> (evaporator, condenser)

The zero crossings (upwards) that end each component's configuration (see [`switch_condition`](@ref));
the condenser's also when its condensation zone falls to `δ` or the discharge reaches the dew point
(wet compression after a deep floodback: the desuperheating zone vanishes): not configurations of
the model, `simulate` stops there with a warning.
"""
function switch_conditions(s::HeatPumpLoop, x, mode::CycleMode, δ, t = 0.0)
    ic = _ic(s)
    ev = _evaporator_view(s, x[ic], x[ic + 8])
    # hysteresis on both sides at the evaporator outlet: back from flooded only once the outlet is
    # superheated by δ (in quality), not at x = 1 (likewise the condenser: back to subcooled at x = −δ) (the circuit can slide along the boundary: the valve
    # over-feeding while the condenser drains, the outlet held at saturation)
    ge = switch_condition(ev, view(x, 1:(ic - 1)), mode.evaporator, δ) - (mode.evaporator === Flooded ? δ : zero(δ))
    # the condenser: its own switch, or its condensation zone vanishing (vapour on subcooled liquid,
    # e.g. wet compression after a severe floodback: a configuration not modelled, the integration stops)
    gc = _cond_switch_condition(s.condenser, view(x, ic:length(x)), mode.condenser, δ) - (mode.condenser === TwoPhaseOutlet ? δ : zero(δ))
    gv = mode.condenser === Subcooled ? δ - x[ic + 2] : x[ic + 1] - (1 - δ)
    return (ge, max(gc, gv, _wet_discharge(s, x, mode, δ, t)))
end
"""
    switch_mode!(x, s::HeatPumpLoop, mode, δ, which) -> new mode

Map the state at a switch of the component `which` (1: evaporator, 2: condenser); `nothing` when the
condenser's condensation zone vanished (no configuration to switch to).
"""
# the condenser inlet (the discharge line) within δ (in quality) of the dew point: > 0
function _wet_discharge(s::HeatPumpLoop, x, mode::CycleMode, δ, t)
    ic = _ic(s)
    h_dis = x[ic + 7]
    r = s.condenser.refrigerant
    hd, hl = h_dew(r, x[ic]), h_bubble(r, x[ic])
    return (hd - h_dis) / (hd - hl) + δ
end

function switch_mode!(x, s::HeatPumpLoop, mode::CycleMode, δ, which::Int, t = 0.0)
    ic = _ic(s)
    if which == 1
        ev = _evaporator_view(s, x[ic], x[ic + 8])
        return CycleMode(switch_mode!(view(x, 1:(ic - 1)), ev, mode.evaporator, δ), mode.condenser)
    end
    ζ2 = mode.condenser === Subcooled ? x[ic + 2] : 1 - x[ic + 1]
    (ζ2 <= 2δ || _wet_discharge(s, x, mode, δ, t) >= 0) && return nothing
    return CycleMode(mode.evaporator, _cond_switch_mode!(view(x, ic:length(x)), s.condenser, mode.condenser, δ))
end

# start-up (D2c-1, user 2026-12-16): the compressor stops and the electronic valve closes at the same
# time, a discharge check valve holds the high side (or a liquid-line solenoid with a thermostatic
# valve): the two sides are isolated (Li & Alleyne 2010, case I) and each keeps the charge it held at
# the stop. After a long stop each side is a closed vessel at its secondary fluid's temperature (the
# brine pump's pre-run, the heating circulator running): saturated at that temperature, liquid and
# vapour. At the start the vessel is mapped to a configuration of the moving-boundary model with its
# mass conserved (the energy off by the small superheat of the first zone; Li & Alleyne switch with
# the mass conserved likewise): the evaporator two-zone (a saturated vapour zone over the two-phase
# zone at its mean void) or flooded (an outlet quality below 1) as the charge requires, the
# condenser subcooled with saturated liquid pooled at the outlet (a short liquid zone `ζ_min`, the
# vapour zone holding the rest, or with more liquid a longer liquid zone under a short vapour zone).

"""
    side_charges(s::HeatPumpLoop, x, t = 0.0, mode = CycleMode(TwoZone, Subcooled)) -> (M_e, M_c)

Refrigerant charge [kg] of the low side (evaporator) and of the high side (condenser) at the state `x`;
the refrigerant dissolved in the oil (an [`OilSump`](@ref)'s state `M_d`) in neither.
"""
function side_charges(s::HeatPumpLoop, x, t = 0.0, mode::CycleMode = NORMAL)
    idx = _ref_indices(s, mode)
    c = _cycle_conserved(s, [x[i] for i in idx], x, idx, mode, t)
    N = ncells(s.evaporator)
    Me = mode.evaporator === TwoZone ? c[1] + sum(c[k] for k in 3:(2 + N)) : c[1]
    return (Me, _inventory(s, x, t, mode)[1] - Me - _oil_M(s, x))
end

# the dew pressure at T (Newton on T_dew from a pressure p of the same order)
function _p_dew(r::AbstractRefrigerant, T, p)
    for _ in 1:20
        p0 = p
        p = _dew_pressure_near(r, T, p)
        abs(p - p0) < 1e-9 * p && return p
    end
    return p
end

"""
    rest_state(s::HeatPumpLoop, M_e, M_c, t = 0.0; T_pipe = s.Ts_in(t), y_start = 0.5, ζ_min = 0.02,
               SH_rest = 0.1, pe0 = 4e5, pc0 = 1e6, T_shell) -> (x, mode)

The circuit after a long stop with the two sides isolated (the electronic valve closed, a discharge
check valve; or a liquid-line solenoid), each with the charge it held at the stop (`M_e` low side,
`M_c` high side [kg], see [`side_charges`](@ref)): the evaporator saturated at the brine inlet
temperature `Ts_in(t)`, the condenser at the water inlet temperature `Tw_in(t)`, their walls at
these temperatures; the suction pipe and the valve's sensor or bulb at `T_pipe` [K]. The state and
configuration from which [`simulate`](@ref) starts the compressor: each side's mass conserved in a
configuration of the moving-boundary model (the evaporator two-zone with a saturated vapour zone,
superheated by `SH_rest` [K] for the model, or flooded; the condenser subcooled, with saturated
liquid pooled in the last zone, its vapour and liquid zones at least `ζ_min`). A [`PIValve`](@ref) starts at the
opening `y_start` (its integrator set to it: a start opening handed over to the controller without a
bump); a [`BulbTXV`](@ref) at its bulb's reading. `pe0`, `pc0`: starting guesses of the pressures.
With a [`CompressorShell`](@ref), the shell at `T_shell` [K] (default: the air temperature `T_amb`); with
an [`OilSump`](@ref) the oil at `T_oil` (default `T_shell`) and the refrigerant dissolved in it `M_d`
[kg] (default: at equilibrium with the low side's pressure at `T_oil`, a long stop), not part of `M_e`.
"""
function rest_state(s::HeatPumpLoop, M_e, M_c, t = 0.0; T_pipe = s.Ts_in(t), y_start = 0.5, ζ_min = 0.02, SH_rest = 0.1,
                    pe0 = 4e5, pc0 = 1e6, T_shell = s.shell === nothing ? nothing : s.shell.T_amb, T_oil = T_shell, M_d = nothing)
    e, c = s.evaporator, s.condenser
    r, N = e.refrigerant, ncells(e)
    Ts, Tw = s.Ts_in(t), s.Tw_in(t)
    pe, pc = _p_dew(r, Ts, float(pe0)), _p_dew(r, Tw, float(pc0))
    hc = h_bubble(r, pc)
    hl, hv = h_bubble(r, pe), h_dew(r, pe)
    # low side: two-zone (vapour over the two-phase zone, linear in ξ) or flooded (outlet quality)
    ρe = M_e / e.V
    ρ_full = _conserved_flooded(e, pe, hv, hc)[1] / e.V
    if ρe <= ρ_full
        hs = ntuple(k -> h_superheated(r, pe, SH_rest * k / N), Val(N))
        c0, c1 = _conserved(e, pe, 0.0, hs, hc), _conserved(e, pe, 1.0, hs, hc)
        mv, m2 = sum(c0[k] for k in 3:(2 + N)), c1[1]
        ξ = (M_e - mv) / (m2 - mv)
        ξ > 0 || throw(ArgumentError("rest_state: the low side holds less than saturated vapour at the brine temperature (superheated at rest: not modelled)"))
        emode, he = TwoZone, collect(hs)
    else
        x_in = (hc - hl) / (hv - hl)
        a, b = x_in + 1e-6, 1.0                  # the mass falls with the outlet quality
        _conserved_flooded(e, pe, hl + a * (hv - hl), hc)[1] >= M_e ||
            throw(ArgumentError("rest_state: the low side holds more than the evaporator at its inlet quality (liquid-full: not modelled)"))
        for _ in 1:60
            m = (a + b) / 2
            _conserved_flooded(e, pe, hl + m * (hv - hl), hc)[1] > M_e ? (a = m) : (b = m)
        end
        ξ, emode = 1.0, Flooded
        he = [fill(hv, N - 1); hl + (a + b) / 2 * (hv - hl)]
    end
    Te = T_dew(r, pe)
    xe = [pe; ξ; he; fill(Ts, N + 1); fill(T_pipe, n_delay_states(s.delay)); _rest_valve_states(s.valve, Te, T_pipe, y_start)]
    length(xe) == _n_evaporator_states(s) || throw(ArgumentError("rest_state: valve not supported"))
    # high side: subcooled configuration with saturated liquid in the last zone (at least ζ_min long: the
    # liquid pooled at the outlet, no switch at the start), the vapour zone at the discharge of the
    # starting compressor; the zone lengths from the mass (linear in them)
    h_dis = _compressor(s, pe, he[end], pc, t, emode === Flooded, T_shell, s.oil === nothing ? nothing : T_oil).h_dis
    m1 = _cond_conserved(c, pc, 1.0, 0.0, hc, h_dis)[1]           # the whole condenser as the vapour zone,
    m2 = _cond_conserved(c, pc, 0.0, 1.0, hc, h_dis)[3]           # … as the condensation zone,
    ml = c.V * ρ_bubble(r, pc)                                     # … as liquid
    ζ3 = ζ_min
    ζ1 = ((1 - ζ3) * m2 + ζ3 * ml - M_c) / (m2 - m1)              # the vapour zone holding the rest
    if ζ1 < ζ_min                                                  # more liquid: a longer liquid zone
        ζ1 = ζ_min
        ζ3 = (M_c - ζ1 * m1 - (1 - ζ1) * m2) / (ml - m2)
    end
    1 - ζ1 - ζ3 > ζ_min || throw(ArgumentError("rest_state: the high side holds almost only vapour or liquid (not modelled)"))
    ζ2, cmode = 1 - ζ1 - ζ3, Subcooled
    x = [xe; pc; ζ1; ζ2; hc; Tw; Tw; Tw; h_dis; hc]           # the lines: at the starting discharge, saturated liquid
    s.shell === nothing || push!(x, T_shell)
    if s.oil !== nothing
        push!(x, T_oil)
        push!(x, M_d === nothing ? oil_equilibrium(s.oil, r, pe, T_oil) : M_d)
    end
    return x, CycleMode(emode, cmode)
end
# the valve's states at rest: the sensor or bulb at the pipe temperature, a PI controller's integrator
# at the start opening (and its filtered evaporating temperature at Te)
function _rest_valve_states(v::PIValve, Te, T_pipe, y_start)
    SH = T_pipe - Te
    I = v.Ti * ((y_start - v.y0) / v.Kp - SH + v.SH_set)
    return v.τp === nothing ? [T_pipe, I] : [T_pipe, I, Te]
end
_rest_valve_states(v::BulbTXV{M, T, Nothing}, Te, T_pipe, y_start) where {M, T} = [T_pipe]
_rest_valve_states(v, Te, T_pipe, y_start) = Float64[]

# on/off cycling (D2c-2b, user 2026-12-16): at a stop the valve closes with the compressor and a check
# valve isolates the sides; the circulator keeps the water flowing through the condenser, which reaches
# the water temperature within seconds (its wall and refrigerant against the water flow's capacity
# rate), and the brine pump's pre-run brings the evaporator to the brine temperature before the start.
# What a stop carries over to the next start: the charge of each side (as at the stop) and the
# compressor shell's temperature, cooling to the air (no flow) over its own time constant C/UA_amb.

"""
    PeriodicHold(y, t_hold, period; t0 = 0.0)

Start function of a [`PIValve`](@ref) (`hold`) for on/off cycling: the opening `y` held for `t_hold`
[s] after each start at `t0 + k period`, then the controller (NaN).
"""
struct PeriodicHold{T <: Real}
    y::T
    t_hold::T
    period::T
    t0::T
end
PeriodicHold(y, t_hold, period; t0 = 0.0) = PeriodicHold(promote(float.((y, t_hold, period, t0))...)...)
(h::PeriodicHold)(t) = mod(t - h.t0, h.period) < h.t_hold ? h.y : oftype(h.y, NaN)

"""
    shell_after_stop(s::HeatPumpLoop, T_k, t_off) -> T_k

The compressor shell's temperature after a stop of `t_off` [s] from `T_k` [K]: cooling to the air
(`C dT/dt = −UA_amb (T − T_amb)`, no refrigerant flow). `nothing` without a [`CompressorShell`](@ref).
"""
shell_after_stop(s::HeatPumpLoop, T_k, t_off) = _shell_after_stop(s.shell, T_k, t_off)
_shell_after_stop(::Nothing, T_k, t_off) = nothing
_shell_after_stop(k::CompressorShell, T_k, t_off) = k.T_amb + (T_k - k.T_amb) * exp(-k.UA_amb * t_off / k.C)

"""
    oil_after_stop(s::HeatPumpLoop, M_d, T_k, T_o, p, t_off; n = 20) -> (M_d, T_k, T_o)

The compressor over a stop of `t_off` [s] with an [`OilSump`](@ref), from the dissolved refrigerant
`M_d` [kg], the shell at `T_k` and the oil at `T_o` [K]: the shell cooling to the air and exchanging
with the oil (`UA_ko`), no gas flow; the oil relaxing toward its solubility at the low side's pressure
`p` [Pa] with the conductance at rest `G_rest` (classic Runge–Kutta, at least `n` steps and at most a
fifth of the shortest time constant each). The dissolved difference is taken from (or given to) the
low side's charge. `nothing` without an oil sump.
"""
oil_after_stop(s::HeatPumpLoop, M_d, T_k, T_o, p, t_off; n::Integer = 20) = _oil_after_stop(s.oil, s, M_d, T_k, T_o, p, t_off, n)
_oil_after_stop(::Nothing, s, M_d, T_k, T_o, p, t_off, n) = nothing
function _oil_after_stop(o::OilSump, s, M_d, T_k, T_o, p, t_off, n)
    r, k = s.evaporator.refrigerant, s.shell
    h_v = h_dew(r, p)
    function f(y)
        M, Tk, To = y
        Q_ko = o.UA_ko * (Tk - To)
        m_abs = -_desorption(o, r, M, p, To, o.G_rest)
        return SVector(m_abs, (-k.UA_amb * (Tk - k.T_amb) - Q_ko) / k.C, (Q_ko - m_abs * _desorption_dh(r, h_v, To)) / o.C_o)   # absorbed vapour (saturated at p) releases its heat
    end
    rate = max(o.G_rest / oil_mass(o.oil), o.UA_ko / o.C_o + o.UA_ko / k.C, k.UA_amb / k.C)
    n = max(n, ceil(Int, 5 * t_off * rate))
    h = t_off / n
    y = SVector(float(M_d), float(T_k), float(T_o))
    for _ in 1:n
        k1 = f(y); k2 = f(y + h / 2 * k1); k3 = f(y + h / 2 * k2); k4 = f(y + h * k3)
        y += h / 6 * (k1 + 2k2 + 2k3 + k4)
    end
    return (y[1], y[2], y[3])
end

"""
    degradation_coefficient(Q, W, period, Q_ss, W_ss) -> (; Cd, CR, COP_ratio)

The cycling degradation coefficient of EN 14825 from a cycle of length `period` [s] delivering the
heat `Q` [J] with the electric energy `W` [J], against the steady capacity `Q_ss` and power `W_ss`
[W]: the capacity ratio `CR = Q/(Q_ss period)` and `COP_cyc/COP_ss = CR/(Cd CR + 1 − Cd)` solved
for `Cd` (1: no loss; the standard's default 0.9).
"""
function degradation_coefficient(Q, W, period, Q_ss, W_ss)
    CR = Q / (Q_ss * period)
    ρ = (Q / W) / (Q_ss / W_ss)
    return (Cd = (1 - CR / ρ) / (1 - CR), CR = CR, COP_ratio = ρ)
end

"""
    simulate_onoff(s::HeatPumpLoop, x0, t_on, t_off, n; mode = CycleMode(TwoZone, Subcooled), y_start = 0.5,
                   dt = 0.25, δ = 1e-2, alg, kwargs...) -> (cycles, sol)

On/off cycling from the running state `x0` (configuration `mode`) stopped at `t = 0` (needs
`OrdinaryDiffEqRosenbrock`): `n` cycles of a stop of `t_off` and a run of `t_on` [s]. Each start from
[`rest_state`](@ref) with the side charges at the stop ([`side_charges`](@ref)) and the shell cooled
over the stop ([`shell_after_stop`](@ref)); a [`PIValve`](@ref) with a [`PeriodicHold`](@ref)
(`t0 = t_off`, period `t_on + t_off`) starts at its held opening (else at `y_start`). `cycles`: per
cycle the start `t_start`, the heat `Q` and electric energy `W` [J] of the run (trapezoids at
`dt`), the shell's temperature at the start `T_shell`, the side charges `M_e`, `M_c`, the refrigerant
dissolved in the oil `M_d` (an [`OilSump`](@ref): absorbed from the low side over the stop,
[`oil_after_stop`](@ref); else 0) and the `retcode`; `sol` the last run. With a steady reference see [`degradation_coefficient`](@ref).
Assumptions: the sides at rest at each start (stops of minutes: the condenser against the flowing
water, the evaporator after the brine pump's pre-run); the heat the high side gives to the water
during the stop and the brine pump's and circulator's power not counted.
"""
function simulate_onoff end
