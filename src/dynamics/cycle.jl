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
tenths of a gram). Both components in their normal configuration (superheat at the evaporator
outlet, subcooled liquid at the valve); the zone switching of the two (floodback, flash gas) and a
mean void following the flow are not available in the closed cycle yet.
=#

"""
    HeatPumpLoop(; evaporator::DynamicEvaporator, condenser::DynamicCondenser, compressor::ScrollCompressor,
                 valve, Ts_in, Tw_in, speed, delay = SensorDelay(0.0; n = 0))

The closed refrigerant circuit: evaporator with its expansion `valve` ([`BulbTXV`](@ref),
[`PIValve`](@ref)) and sensor path `delay`, compressor (`speed(t)`), condenser; inputs the brine
inlet `Ts_in(t)` and the water inlet `Tw_in(t)` [K]. States: those of the evaporator loop (see
[`EvaporatorValveLoop`](@ref)) followed by the condenser's `(p_c, ζ1, ζ2, h_c, Tw1_c, Tw2_c, Tw3_c)`
(see [`CondenserLoop`](@ref)). See [`dynamics!`](@ref), [`steady_residual!`](@ref), [`loop_state`](@ref).
"""
struct HeatPumpLoop{E <: DynamicEvaporator, C <: DynamicCondenser, K <: ScrollCompressor, V, D <: SensorPath, F1, F2, F3}
    evaporator::E
    condenser::C
    compressor::K
    valve::V
    delay::D
    Ts_in::F1
    Tw_in::F2
    speed::F3
end
function HeatPumpLoop(; evaporator::DynamicEvaporator, condenser::DynamicCondenser, compressor::ScrollCompressor, valve,
                      Ts_in, Tw_in, speed, delay::SensorPath = SensorDelay(0.0; n = 0))
    iszero(evaporator.void_flow_weight) ||
        throw(ArgumentError("HeatPumpLoop: a mean void following the flow (void_flow_weight > 0) is not available in the closed cycle yet"))
    return HeatPumpLoop(evaporator, condenser, compressor, valve, delay, Ts_in, Tw_in, speed)
end

# the evaporator loop seen by the evaporator at the condenser's pressure and outlet enthalpy
_evaporator_view(s::HeatPumpLoop, pc, hc) =
    EvaporatorValveLoop(s.evaporator, s.compressor, s.valve, s.delay, NoMist(), promote(pc, hc)..., s.Ts_in, s.speed)
_n_evaporator_states(s::HeatPumpLoop) = 3 + 2 * ncells(s.evaporator) + n_delay_states(s.delay) + n_valve_states(s.valve)
_ic(s::HeatPumpLoop) = _n_evaporator_states(s) + 1          # first condenser state

dynamic_state_names(s::HeatPumpLoop) = (dynamic_state_names(_evaporator_view(s, 1.0, 1.0))...,
                                        :p_c, :ζ1, :ζ2, :h_c, :Tw1_c, :Tw2_c, :Tw3_c)

# the discharge enthalpy and the compressor power at the suction state and the pressures
function _discharge(s::HeatPumpLoop, pe, Tsuc, pc, m, t)
    c = with_speed(s.compressor, s.speed(t))
    return compressor_state(c, s.evaporator.refrigerant, pe, Tsuc, zero(pe), pc, m)
end

"""
    loop_state(s::HeatPumpLoop, x, t) -> NamedTuple

The evaporator loop's quantities (`evaporator`, see [`loop_state`](@ref) of an
[`EvaporatorValveLoop`](@ref)), the condenser's (`condenser`, see [`CondenserLoop`](@ref)), the
compressor's discharge enthalpy `h_dis` and power `W`, the heating capacity `Q_h` (to the water),
`COP`, and the condensing temperature `Tc`, subcooling `ΔTsub`.
"""
function loop_state(s::HeatPumpLoop, x, t)
    ic = _ic(s)
    pc, ζ1, ζ2, hc = x[ic], x[ic + 1], x[ic + 2], x[ic + 3]
    ev = _evaporator_view(s, pc, hc)
    le = _loop_state_two_zone(ev, view(x, 1:(ic - 1)), t)
    cs = _discharge(s, x[1], le.Tout, pc, le.m_out, t)
    zc = _cond_heat(s.condenser, pc, ζ1, ζ2, hc, cs.h_out, (x[ic + 4], x[ic + 5], x[ic + 6]), le.m_out, le.m_in, s.Tw_in(t))
    Qh = sum(zc.Qw)
    return (evaporator = le, condenser = zc, h_dis = cs.h_out, W = cs.W, Q_h = Qh, COP = Qh / cs.W, Tc = zc.Td,
            ΔTsub = zc.Tb - zc.T_out, Tw_out = zc.Tw_water[3], m_comp = le.m_out, m_valve = le.m_in)
end

# refrigerant mass and internal energy of the circuit (evaporator + condenser)
function _inventory(s::HeatPumpLoop, x, t = 0.0)
    ic = _ic(s)
    ev = _evaporator_view(s, x[ic], x[ic + 3])
    Me, Ue = _inventory(ev, view(x, 1:(ic - 1)))
    le = _loop_state_two_zone(ev, view(x, 1:(ic - 1)), t)
    h_dis = _discharge(s, x[1], le.Tout, x[ic], le.m_out, t).h_out
    c = _cond_conserved(s.condenser, x[ic], x[ic + 1], x[ic + 2], x[ic + 3], h_dis)
    return (Me + c[1] + c[3] + c[5], Ue + c[2] + c[4] + c[6])
end

# all the conserved quantities as functions of the refrigerant states z = (p_e, ξ, h_1 … h_N, p_c, ζ₁,
# ζ₂, h_c): the evaporator's (2N + 3) and the condenser's (8); the discharge enthalpy at the suction
# state and mass flow of the compressor (speed at t)
function _cycle_conserved(s::HeatPumpLoop, z, ::Val{N}, t) where {N}
    e, r = s.evaporator, s.evaporator.refrigerant
    pe, ξ = z[1], z[2]
    hs = ntuple(k -> z[2 + k], Val(N))
    pc, ζ1, ζ2, hc = z[N + 3], z[N + 4], z[N + 5], z[N + 6]
    ce = _conserved(e, pe, ξ, hs, hc)
    Tsuc = vapour_T_ph(r, pe, hs[N])
    m = compressor_mass_flow(with_speed(s.compressor, s.speed(t)), r, pe, Tsuc, zero(pe), pc)
    h_dis = _discharge(s, pe, Tsuc, pc, m, t).h_out
    cc = _cond_conserved(s.condenser, pc, ζ1, ζ2, hc, h_dis)
    return vcat(ce, cc)
end

"""
    dynamics!(dx, x, s::HeatPumpLoop, t)

Time derivatives of the closed circuit: the refrigerant block of evaporator and condenser from one
mass matrix (ForwardDiff Jacobian of all the conserved quantities in all the refrigerant states),
then the walls, the sensor path and the valve.
"""
function dynamics!(dx, x, s::HeatPumpLoop, t)
    ic = _ic(s)
    N = ncells(s.evaporator)
    if !all(isfinite, x) || x[1] <= 0 || x[2] <= 0 || x[2] >= 1 || x[ic] <= x[1] || x[ic + 1] <= 0 || x[ic + 2] <= 0 ||
       x[ic + 1] + x[ic + 2] >= 1
        fill!(dx, NaN)
        return nothing
    end
    e, c = s.evaporator, s.condenser
    pc, ζ1, ζ2, hc = x[ic], x[ic + 1], x[ic + 2], x[ic + 3]
    xe = view(x, 1:(ic - 1))
    ev = _evaporator_view(s, pc, hc)
    le = _loop_state_two_zone(ev, xe, t)
    cs = _discharge(s, x[1], le.Tout, pc, le.m_out, t)
    zc = _cond_heat(c, pc, ζ1, ζ2, hc, cs.h_out, (x[ic + 4], x[ic + 5], x[ic + 6]), le.m_out, le.m_in, s.Tw_in(t))
    hs = _hs(ev, xe)
    z0 = SVector(x[1], x[2], hs..., pc, ζ1, ζ2, hc)
    J = ForwardDiff.jacobian(z -> _cycle_conserved(s, z, Val(N), t), z0)
    nE = 2N + 3                                    # evaporator conserved quantities
    nz = N + 6
    A = MMatrix{N + 6, N + 6, eltype(J)}(undef)
    b = MVector{N + 6, eltype(J)}(undef)
    # evaporator rows (as `_dynamics_two_zone!`), over all the refrigerant columns
    for j in 1:nz
        A[1, j], A[2, j] = _total_rows(J, j, N)
        for k in 1:N
            A[2 + k, j] = _cell_row(J, j, k, N, x[1], _h_prev(hs, le.hv, k), hs[k])
        end
    end
    b[1] = le.m_in - le.m_out
    b[2] = le.m_in * hc - le.m_out * hs[N] + le.Qr1 + le.Qr2
    for k in 1:N
        b[2 + k] = le.m_out * (_h_prev(hs, le.hv, k) - hs[k]) + le.Qr_cells[k]
    end
    # condenser rows (as `dynamics!` of a `CondenserLoop`): its conserved quantities from row nE + 1
    hv, hl = zc.hd, zc.hb
    for j in 1:nz
        A[N + 3, j] = J[nE + 1, j] + J[nE + 3, j] + J[nE + 5, j]
        A[N + 4, j] = J[nE + 2, j] + J[nE + 4, j] + J[nE + 6, j]
        A[N + 5, j] = J[nE + 2, j] - hv * J[nE + 1, j] + pc * J[nE + 7, j]
        A[N + 6, j] = J[nE + 6, j] - hl * J[nE + 5, j] + pc * J[nE + 8, j]
    end
    m_c, m_v = le.m_out, le.m_in                   # compressor into the condenser, valve out of it
    b[N + 3] = m_c - m_v
    b[N + 4] = m_c * cs.h_out - m_v * hc - sum(zc.Qr)
    b[N + 5] = m_c * (cs.h_out - hv) - zc.Qr[1]
    b[N + 6] = m_v * (hl - hc) - zc.Qr[3]
    dr = SMatrix(A) \ SVector(b)
    # evaporator: refrigerant, walls, sensor path, valve
    for i in 1:(N + 2)
        dx[i] = dr[i]
    end
    ξ, Tw1 = x[2], xe[_iTw1(ev)]
    tw = _tws(ev, xe)
    dξ, Cw, iw = dr[2], e.Cw, _iTw1(ev)
    Tb0 = (Tw1 + tw[1]) / 2
    dx[iw] = ((le.Qb1 - le.Qr1) / Cw + dξ * (Tb0 - Tw1)) / ξ
    for k in 1:N
        Tl = k == 1 ? Tb0 : (tw[k - 1] + tw[k]) / 2
        Tr = k == N ? tw[k] : (tw[k] + tw[k + 1]) / 2
        vl, vr = (1 - (k - 1) / N) * dξ, (1 - k / N) * dξ
        dx[iw + k] = ((le.Qb_cells[k] - le.Qr_cells[k]) / Cw - vl * (Tl - tw[k]) + vr * (Tr - tw[k])) / ((1 - ξ) / N)
    end
    dxe = view(dx, 1:(ic - 1))
    _delay_rates!(dxe, ev, xe, le, x[1])
    _valve_rates!(view(dxe, _iv(ev):(ic - 1)), s.valve, _sensed(ev, xe, le.Tsens), le.f, _valve_states(ev, xe))
    # condenser: refrigerant and walls
    for i in 1:4
        dx[ic + i - 1] = dr[N + 2 + i]
    end
    Ccw = c.Cw
    T1, T2, T3 = x[ic + 4], x[ic + 5], x[ic + 6]
    ds1, ds2 = dr[N + 4], dr[N + 4] + dr[N + 5]
    Tb1, Tb2 = (T1 + T2) / 2, (T2 + T3) / 2
    dx[ic + 4] = ((zc.Qr[1] - zc.Qw[1]) / Ccw + ds1 * (Tb1 - T1)) / ζ1
    dx[ic + 5] = ((zc.Qr[2] - zc.Qw[2]) / Ccw + ds2 * (Tb2 - T2) - ds1 * (Tb1 - T2)) / ζ2
    dx[ic + 6] = ((zc.Qr[3] - zc.Qw[3]) / Ccw - ds2 * (Tb2 - T3)) / (1 - ζ1 - ζ2)
    return nothing
end

"""
    steady_residual!(r, x, s::HeatPumpLoop, t = 0.0; M)

The closed circuit at rest with the refrigerant charge `M` [kg] (evaporator + condenser): the
evaporator loop's rest equations at the condenser's pressure and outlet enthalpy, the condenser's
energy and wall balances with the compressor flow in and the valve flow out, and the charge.
"""
function steady_residual!(r, x, s::HeatPumpLoop, t = 0.0; M)
    ic = _ic(s)
    pc, hc = x[ic], x[ic + 3]
    ev = _evaporator_view(s, pc, hc)
    xe = view(x, 1:(ic - 1))
    steady_residual!(view(r, 1:(ic - 1)), xe, ev, t)
    ls = loop_state(s, x, t)
    zc = ls.condenser
    m = ls.m_comp
    Qs = m * (zc.hd - zc.hb)
    r[ic] = (_inventory(s, x, t)[1] - M) / M
    r[ic + 1] = (m * ls.h_dis - ls.m_valve * hc - sum(zc.Qr)) / Qs
    r[ic + 2] = (m * (ls.h_dis - zc.hd) - zc.Qr[1]) / Qs
    r[ic + 3] = (ls.m_valve * (zc.hb - hc) - zc.Qr[3]) / Qs
    for k in 1:3
        r[ic + 3 + k] = (zc.Qr[k] - zc.Qw[k]) / Qs
    end
    return nothing
end
