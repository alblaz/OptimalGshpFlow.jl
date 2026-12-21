#= Refrigerant outgassing from the compressor oil at start-up (D2c-8, user 2026-12-21): the reference
machine of examples/cycling_cd.jl with an oil sump (`OilSump`: 0.96 kg of POE, R290 solubility from
`R290_POE22_NRTL`, desorption while running with `G_run`, absorption at rest with `G_rest`).

Usage (repo examples/ env; ≈ 2 min setup):
    include("examples/oil_outgassing.jl")
    m = cycling_machine(); mo = with_oil(m)
    cs = cold_start(m, mo)                        # after a long stop: with and without the oil
    report_cold_start(cs)
    oil_cd_table(m; CRs = (0.2, 0.5))             # Cd with and without the oil, conductance variants
=#
include(joinpath(@__DIR__, "cycling_cd.jl"))
using Printf

"""
    with_oil(m; oil = OilSump())

The machine `m` (from `cycling_machine`) with the oil sump `oil`: the shell's heat capacity less the
oil's (now a node of its own), the steady state with the oil's temperature and dissolved refrigerant
(the circuit's charge as without the oil, the dissolved mass added: a fixed point), its heat output
and power (the reference of Cd).
"""
function with_oil(m; oil = OilSump())
    k = m.shell
    shell = CompressorShell(C = k.C - oil.C_o, UA_amb = k.UA_amb, UA_su = k.UA_su, m_ref = k.m_ref, T_amb = k.T_amb)
    H = m.mk(m.valve, shell, oil)
    r = H.evaporator.refrigerant
    lk = loop_state(m.mk(m.valve, m.shell), m.x, 0.0)
    To = (oil.UA_ko * m.x[end] + oil.UA_os * lk.evaporator.Tout) / (oil.UA_ko + oil.UA_os)
    x = [m.x; To; oil_equilibrium(oil, r, m.x[1], To)]
    for _ in 1:3
        x = solve(NonlinearProblem((res, y, _) -> steady_residual!(res, y, H; M = m.M + x[end]), x), NEWTON_BT; abstol = 1e-10).u
    end
    ls = loop_state(H, x, 0.0)
    return merge(m, (x = x, oil = oil, M_d = x[end], shell = shell, Q = ls.Q_h, W = ls.W, y = ls.evaporator.y,
                     T_shell = x[end - 2], T_oil = x[end - 1]))
end

# the start from the rest after a long stop: each side with its charge at the stop, the shell at
# `T_shell`; with the oil, its equilibrium at the low side's rest pressure and T_shell. The refrigerant
# it took over its running content came from the high side (approximation: over a long stop the sides
# equalize through the compressor and the valve, which `rest_state` does not model; the low side of
# this machine holds ≈ 30 g, the oil at 20 °C ≈ 110 g)
function _cold_rest(m, H, T_shell, y_start)
    oil = H.oil
    M_e, M_c = side_charges(H, m.x)
    if oil === nothing
        return rest_state(H, M_e, M_c; y_start = y_start, T_shell = T_shell)
    end
    xr0, _ = rest_state(H, M_e, M_c; y_start = y_start, T_shell = T_shell, T_oil = T_shell, M_d = m.M_d)
    Meq = oil_equilibrium(oil, H.evaporator.refrigerant, xr0[1], T_shell)
    return rest_state(H, M_e, M_c - (Meq - m.M_d); y_start = y_start, T_shell = T_shell, T_oil = T_shell, M_d = Meq)
end

"""
    cold_start(m, mo; t_end = 1200.0, T_shell = 293.15, dt = 5.0, t_hold = 30.0)

Start after a long stop (shell at the enclosure's `T_shell`, oil at equilibrium with the low side),
without (`m`) and with the oil (`mo = with_oil(m)`): time series of the heat output, power, shell
temperature, evaporating temperature, desorption flow and dissolved mass.
"""
function cold_start(m, mo; t_end = 1200.0, T_shell = 293.15, dt = 5.0, t_hold = 30.0)
    v = m.valve
    ys = m.y - 0.02
    valve = PIValve(v.model; SH_set = v.SH_set, Kp = v.Kp, Ti = v.Ti, τs = v.τs, y0 = v.y0, y_min = v.y_min,
                    hold = t -> t < t_hold ? ys : NaN)
    out = map(((m, nothing), (mo, mo.oil))) do (mm, oil)
        H = mm.mk(valve, mm.shell, oil)
        xr, mr = _cold_rest(mm, H, T_shell, ys)
        sol = simulate(H, xr, (0.0, t_end); mode = mr, δ = 1e-2, saveat = 0.0:dt:t_end, tstops = [t_hold], reltol = 1e-6, abstol = 1e-8)
        w = sol.prob.p
        ls = [loop_state(w, u, t) for (t, u) in zip(sol.t, sol.u)]
        (t = sol.t, Q = [l.Q_h for l in ls], W = [l.W for l in ls], Te = [l.evaporator.Te for l in ls],
         T_k = [u[length(dynamic_state_names(H)) - (oil === nothing ? 0 : 2)] for u in sol.u],
         T_o = oil === nothing ? fill(NaN, length(sol.t)) : [u[end - 1] for u in sol.u],
         m_des = [l.m_des for l in ls], M_d = oil === nothing ? zeros(length(sol.t)) : [u[end] for u in sol.u],
         retcode = sol.retcode, M_d0 = oil === nothing ? 0.0 : xr[end])
    end
    return (none = out[1], oil = out[2], Q_ss = m.Q, W_ss = m.W, Q_ss_oil = mo.Q, W_ss_oil = mo.W, M_d_run = mo.M_d)
end

_trapz(t, y) = sum((t[i] - t[i - 1]) * (y[i] + y[i - 1]) / 2 for i in 2:length(t))

function report_cold_start(cs)
    for (lbl, c, Qs, Ws) in (("without oil", cs.none, cs.Q_ss, cs.W_ss), ("with oil", cs.oil, cs.Q_ss_oil, cs.W_ss_oil))
        Q, W = _trapz(c.t, c.Q), _trapz(c.t, c.W)
        T = c.t[end] - c.t[1]
        @printf("%-12s %s: heat %.0f kJ (deficit %.0f kJ against steady), electricity %.0f kJ, COP %.3f (steady %.3f)\n",
                lbl, c.retcode, Q / 1e3, (Qs * T - Q) / 1e3, W / 1e3, Q / W, Qs / Ws)
        @printf("             T_k %.1f → min %.1f °C; Te min %.1f °C; dissolved %.0f g at the start → %.0f g (running equilibrium %.0f g)\n",
                c.T_k[1] - 273.15, minimum(c.T_k) - 273.15, minimum(c.Te) - 273.15, 1e3c.M_d0, 1e3c.M_d[end], 1e3cs.M_d_run)
    end
    println("  t [s]   Q_h none / oil [W]   Te none / oil [°C]   T_k none / oil [°C]   T_o [°C]   m_des [g/s]   M_d [g]")
    for (i, t) in enumerate(cs.none.t)                  # the runs' samples matched by time (switches add points)
        (t <= 60 && mod(t, 10) == 0) || mod(t, 120) == 0 || continue
        j = findfirst(==(t), cs.oil.t)
        j === nothing && continue
        @printf("%7.0f   %6.0f / %6.0f     %6.2f / %6.2f     %6.2f / %6.2f     %6.2f     %6.3f      %5.0f\n", t, cs.none.Q[i], cs.oil.Q[j],
                cs.none.Te[i] - 273.15, cs.oil.Te[j] - 273.15, cs.none.T_k[i] - 273.15, cs.oil.T_k[j] - 273.15, cs.oil.T_o[j] - 273.15,
                1e3cs.oil.m_des[j], 1e3cs.oil.M_d[j])
    end
end

"""
    oil_cd_table(m; CRs = (0.2, 0.5), t_on = 600.0, variants)

Cd at the run fractions `CRs` without the oil and with oil sumps (`variants`: name => OilSump; the
thermal conductances scaled at a fixed ratio, i.e. the same running oil temperature, other time constants;
"near shell": the running oil ≈ 80 % of the way from the suction gas to the shell, as measured in hermetic
reciprocating compressors, the other end of the bracket).
"""
function oil_cd_table(m; CRs = (0.2, 0.5), t_on = 600.0,
                      variants = ("default" => OilSump(), "k_run/3" => OilSump(k_run = 0.8 / 3), "UA/3" => OilSump(UA_ko = 4 / 3, UA_os = 10 / 3),
                                  "UA×3" => OilSump(UA_ko = 12.0, UA_os = 30.0), "G_rest×30" => OilSump(G_rest = 3e-4),
                                  "near shell" => OilSump(UA_ko = 12.0, UA_os = 3.0)))
    rows = NamedTuple[]
    for CR in CRs
        c = cycling_cd(m, CR, t_on)
        push!(rows, (CR = CR, case = "no oil", Cd = c.Cd, COP_ratio = c.COP_ratio, CR_e = c.CR, retcode = c.retcode))
        @printf("CR %.2f  %-10s Cd %.3f  COP ratio %.4f  (%s)\n", CR, "no oil", c.Cd, c.COP_ratio, c.retcode)
        for (name, oil) in variants
            mo = with_oil(m; oil = oil)
            c = cycling_cd(mo, CR, t_on; oil = oil)
            push!(rows, (CR = CR, case = name, Cd = c.Cd, COP_ratio = c.COP_ratio, CR_e = c.CR, retcode = c.retcode))
            @printf("CR %.2f  %-10s Cd %.3f  COP ratio %.4f  (%s)\n", CR, name, c.Cd, c.COP_ratio, c.retcode)
        end
    end
    return rows
end

"""
    oil_margin_table(; margins = (0.0, 0.05, 0.1), CRs = (0.2,), t_on = 600.0, variants)

The oil's effect on Cd against the circuit's charge: the study machine charged `margins` above its design
charge (2 K subcooling; no receiver, so the extra charge subcools the condenser), Cd without the oil and
with the oil sumps of `variants` (both ends of the bracket of the running oil temperature).
"""
function oil_margin_table(; margins = (0.0, 0.05, 0.1), CRs = (0.2,), t_on = 600.0,
                          variants = ("default" => OilSump(), "near shell" => OilSump(UA_ko = 12.0, UA_os = 3.0)))
    out = []
    for mg in margins
        m = cycling_machine(; charge_margin = mg)
        @printf("margin %3.0f %%: charge %.0f g, subcooling %.1f K, Tc %.2f °C, Q %.0f W, COP %.3f\n",
                100mg, 1e3m.M, m.subcooling, m.Tc - 273.15, m.Q, m.Q / m.W); flush(stdout)
        for CR in CRs
            c0 = cycling_cd(m, CR, t_on)
            @printf("  CR %.2f  no oil      Cd %.3f  COP ratio %.4f  (%s)\n", CR, c0.Cd, c0.COP_ratio, c0.retcode); flush(stdout)
            push!(out, (margin = mg, CR = CR, variant = "no oil", c0...))
            for (name, oil) in variants
                mo = with_oil(m; oil = oil)
                c = cycling_cd(mo, CR, t_on; oil = oil)
                @printf("  CR %.2f  %-10s  Cd %.3f  COP ratio %.4f  (%s), running: %.0f g dissolved, subcooling with the oil %.1f K\n",
                        CR, name, c.Cd, c.COP_ratio, c.retcode, 1e3mo.M_d, _subcooling(mo)); flush(stdout)
                push!(out, (margin = mg, CR = CR, variant = name, c...))
            end
        end
    end
    return out
end
function _subcooling(mo)
    zc = loop_state(mo.mk(mo.valve, mo.shell, mo.oil), mo.x, 0.0).condenser
    return zc.Tb - zc.T_out
end

