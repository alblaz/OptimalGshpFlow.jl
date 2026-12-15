#= Distributed evaporator outlet for the hunting study (user 2026-12-14): does the dryout front
fluctuate by itself (Huelle; Gruhle & Isermann 1985: the steep drop of the boiling coefficient at
dryout "almost a switch", outlet fluctuations with constant inputs), and is such a fluctuation
physical or an artefact of the discretisation? A study model, not a system component: the moving-
boundary `DynamicEvaporator` averages the dryout front out (its quasi-steady mist part stabilises
the loop, docs/dev/ROADMAP.md), so the plate channel is discretised here into `n` finite volumes.

Model (same plate, brine, valve, compressor and suction line as `examples/dynamic_evaporator.jl`):
- refrigerant: uniform pressure p (no pressure drop), cell-centred enthalpies h₁ … h_n with upwind
  faces; cell inventories M(p, h), U(p, h) from the local void fraction of the void model at the
  cell's quality (vapour beyond the dew point, blended over ±0.5 % of the latent heat); per cell
  d(V M)/dt = ṁᵢ₋₁ − ṁᵢ and d(V U)/dt = ṁᵢ₋₁ hᵢ₋₁ − ṁᵢ hᵢ + Qᵢ, the inner flows eliminated from the
  inlet, ṗ from the compressor flow at the outlet. The energy capacity ∂U/∂h − h ∂M/∂h is positive
  for any void model (well posed; the earlier inventory over each cell's quality interval was not
  at the dew point);
- refrigerant-side coefficient: φ(x) × Cooper × `cooper` boiling (h = c q^0.67 with q = h (T_w − T_e),
  explicit; φ a quality shape, `phi_longo`, `phi_amalfi`, `phi_convective`) up to dryout, the saturated-vapour coefficient (Wanniarachchi) beyond; the change at
  `x_d` over a quality width `w` (smoothstep): the "switch"; with x_d = 1 the switch is at the dew
  point (boiling → vapour), present in any finite-volume evaporator;
- walls: one temperature per cell; brine: quasi-steady, counter-flow (enters at cell n), ε-NTU per
  cell; suction line: one wall node (`SuctionLine` formulas); PI valve on the sensed superheat
  (sensor lag τs on the pipe wall temperature), or a fixed opening (`Kp = 0`: open loop).

Usage:
    include("examples/distributed_outlet.jl")
    r = ClapeyronRefrigerant("R290"); ref = reference_point(r; Tb = 273.15, Vf = 0.6)
    F = fv_loop(r, ref; n = 20)
    x = fv_steady(F, fv_guess(F, ref))
    sol = fv_simulate(F, x, 600.0)
=#
include(joinpath(@__DIR__, "dynamic_evaporator.jl"))
using OrdinaryDiffEqBDF: FBDF
using OrdinaryDiffEqRosenbrock: DiscreteCallback, terminate!
const OG = OptimalGshpFlow
const ForwardDiff = OG.ForwardDiff

struct FVLoop{R, S, P, W, V, L, C, F1, F2, VD, PH}
    r::R
    sf::S
    phx::P
    htc::W
    valve::V                 # PIValve
    line::L                  # SuctionLine (one node)
    comp::C
    n::Int
    Vs::Float64              # brine volume flow
    Cw::Float64              # wall heat capacity (all cells)
    V::Float64               # refrigerant volume
    pc::Float64
    h_in::Float64
    Ts_in::F1
    speed::F2
    x_d::Float64             # dryout quality
    w::Float64               # quality width of the coefficient change
    cooper::Float64
    y_fixed::Float64         # opening when open loop (Kp = 0)
    void::VD                 # void-fraction model of the cell inventories
    G_void::Float64
    phi::PH                  # quality shape of the boiling coefficient: h = φ(x) × Cooper
end

"""
    fv_loop(r, ref; n = 20, SH_set = 3.5, Kp = 0.1, Ti = 60.0, τs = 10.0, x_d = 1.0, w = 0.02, cooper = 1.5,
            Ts_in = t -> ref.Ts_in, speed = t -> 1.0, y_fixed = 0.6)

The finite-volume evaporator loop at the reference point of `examples/dynamic_evaporator.jl`.
"""
function fv_loop(r, ref; n = 20, SH_set = 3.5, Kp = 0.1, Ti = 60.0, τs = 10.0, x_d = 1.0, w = 0.02, cooper = 1.5,
                 Ts_in = t -> ref.Ts_in, speed = t -> 1.0, y_fixed = 0.6, void = BhagwatGhajar(), phi = one)
    v = eev(r; SH_set = SH_set, Kp = Kp, Ti = Ti, τs = τs)
    return FVLoop(r, BRINE_PROPS, PHX, BRINE_HTC, v, SuctionLine(), ref.sc, n, ref.Vs, plate_heat_capacity(PHX),
                  channel_volume(PHX), ref.pc, ref.h_liq, Ts_in, speed, x_d, w, cooper, y_fixed, void,
                  OG.channel_mass_flux(PHX, ref.m), phi)
end

_iTw(F) = F.n + 2
_ip(F) = 2F.n + 2            # suction pipe wall
_is(F) = 2F.n + 3            # PI sensor state
_iI(F) = 2F.n + 4            # PI integral

# homogeneous density and temperature at (p, h)
function _fv_rho_T(r, p, h)
    sat = OG.saturated_props(r, p)
    if h < sat.hd
        x = (h - sat.hb) / (sat.hd - sat.hb)
        return (inv(x / sat.ρd + (1 - x) / sat.ρb), sat.Td + zero(h))
    end
    T = OG.vapour_T_ph(r, p, h)
    return (ρ_pT(r, p, T; phase = :vapor), T)
end
# conserved mass and internal energy per volume of a cell at its enthalpy h (cell-centred state): the
# local void fraction of the void model at the cell's quality (two-phase), the vapour state beyond the
# dew point, blended over ±δ around it (δ = 0.5 % of the latent heat). The capacity of the energy
# balance, ∂U/∂h − h ∂M/∂h, is α′(x) [ρv (1 − x) + ρl x] / (hv − hl) > 0 in the two-phase range (for
# any void model with α′ ≥ 0) and ρ in the vapour: well posed (the inventory over each cell's quality
# interval, with a cell partly vapour, was not: its capacity could vanish at the dew point)
function _fv_cell_MU(F, p, h)
    r = F.r
    hl, hv = h_bubble(r, p), h_dew(r, p)
    δ = 0.005 * (hv - hl)
    h <= hv - δ && return _fv_twophase_MU(F, p, (h - hl) / (hv - hl), hl, hv)
    h >= hv + δ && return _fv_vapour_MU(r, p, h)
    s = _smoothstep((h - (hv - δ)) / (2δ))
    m1, u1 = _fv_twophase_MU(F, p, min((h - hl) / (hv - hl), one(h)), hl, hv)
    m2, u2 = _fv_vapour_MU(r, p, max(h, hv))
    return ((1 - s) * m1 + s * m2, (1 - s) * u1 + s * u2)
end
function _fv_twophase_MU(F, p, x, hl, hv)
    sat = OG.saturation_props(F.void, F.r, p)
    ρl, ρv = sat[1], sat[2]
    α = OG.void_fraction(F.void, clamp(x, zero(x), one(x)), sat, F.G_void, OG.plate_flow(F.phx, 1))
    return (α * ρv + (1 - α) * ρl, α * ρv * hv + (1 - α) * ρl * hl - p)
end
function _fv_vapour_MU(r, p, h)
    ρ = ρ_pT(r, p, OG.vapour_T_ph(r, p, h); phase = :vapor)
    return (ρ, ρ * h - p)
end

_smoothstep(z) = z <= 0 ? zero(z) : z >= 1 ? one(z) : z^2 * (3 - 2z)

# everything at a state: heat flows, flows, valve; with `pdot` the rates
function fv_state(F::FVLoop, x, t)
    r, n, phx = F.r, F.n, F.phx
    p = x[1]
    sat = OG.saturated_props(r, p)
    Te, hl, hv = sat.Td, sat.hb, sat.hd
    A, Vc, Cwc = phx.A / n, F.V / n, F.Cw / n
    T = promote_type(eltype(x), Float64)
    Tr, Q, Qb = (zeros(T, n) for _ in 1:3)
    J = Vector{Matrix{T}}(undef, n)                             # ∂(M, U)/∂(p, h) of each cell [per volume]
    for i in 1:n
        hi = x[1 + i]
        Tr[i] = _fv_rho_T(r, p, hi)[2]
        J[i] = ForwardDiff.jacobian(z -> collect(_fv_cell_MU(F, z[1], z[2])), [p, hi])
    end
    sp = F.speed(t)
    c = with_speed(F.comp, sp)
    m_out = _fv_rho_T(r, p, x[1 + n])[1] * c.Vs * c.speed * volumetric_efficiency(c, p, F.pc)   # homogeneous at the outlet
    # coefficients: boiling (Cooper, explicit in ΔT) → vapour (Wanniarachchi at the saturated vapour)
    cc = OG._cooper_c(r, p, F.cooper)
    ρv = sat.ρd
    hg = h_platehex_wanniarachchi(m_out / ρv, phx, (ρv, μ_dew(r, p), λ_dew(r, p), cp_dew(r, p)))
    Tb = F.Ts_in(t)
    bp = OG._brine_props(F.sf, Tb)
    Cb = bp[1] * bp[4] * F.Vs
    hb = h_plate(F.htc, F.Vs, phx, bp)
    εb = 1 - exp(-hb * A / Cb)
    for i in n:-1:1                                           # brine from the outlet end
        Tw = x[_iTw(F) + i - 1]
        Qb[i] = εb * Cb * (Tb - Tw)
        Tb -= Qb[i] / Cb
        xq = (x[1 + i] - hl) / (hv - hl)
        ΔT = OG._smoothplus(Tw - Te, 0.05)
        hw = F.phi(clamp(xq, zero(xq), one(xq))) * (cc * ΔT^0.67)^(1 / 0.33)
        s = _smoothstep((xq - (F.x_d - F.w / 2)) / F.w)
        Q[i] = (hw + s * (hg - hw)) * A * (Tw - Tr[i])
    end
    # valve (PI on the sensed superheat; Kp = 0: fixed opening)
    v = F.valve
    SH = x[_is(F)] - Te
    if v.Kp > 0
        yr = OG._pi_raw(v, SH, x[_iI(F)])
        y = OG._smooth_clamp(yr, v.y_min, one(yr))
    else
        yr = y = oftype(SH, F.y_fixed)
    end
    m_in = valve_mass_flow(v.model, r, F.pc, p, SH, y)
    return (p = p, Te = Te, hl = hl, hv = hv, J = J, Tr = Tr, Q = Q, Qb = Qb, m_in = m_in, m_out = m_out,
            SH = Tr[n] - Te, SH_meas = SH, y = y, yr = yr, Ts_out = Tb, Vc = Vc, Cwc = Cwc)
end

function fv_rhs!(dx, x, F::FVLoop, t)
    n = F.n
    # a trial stage outside the physical domain: NaN, rejected by the solver (as `dynamics!`)
    if !all(isfinite, x) || x[1] <= 0 || any(x[1 + i] <= h_bubble(F.r, x[1]) for i in 1:n)
        fill!(dx, NaN)
        return nothing
    end
    s = fv_state(F, x, t)
    # cell chain for a given ṗ: ḣᵢ from the energy balance, ṁᵢ from the mass balance; ṁ_n(ṗ) linear
    # cell i (cell-centred state hᵢ, upwind faces): d(V M)/dt = ṁᵢ₋₁ − ṁᵢ, d(V U)/dt = ṁᵢ₋₁ hᵢ₋₁ − ṁᵢ hᵢ + Qᵢ
    # with M, U functions of (p, hᵢ): ṁᵢ eliminated, ḣᵢ from the energy balance, ṁᵢ from the mass balance
    function chain!(pdot, dx)
        m, hin = s.m_in, oftype(s.p, F.h_in)
        for i in 1:n
            hi = x[1 + i]
            Mp, Mh = s.Vc * s.J[i][1, 1], s.Vc * s.J[i][1, 2]
            Up, Uh = s.Vc * s.J[i][2, 1], s.Vc * s.J[i][2, 2]
            hd = (m * (hin - hi) + s.Q[i] + (hi * Mp - Up) * pdot) / (Uh - hi * Mh)
            dx === nothing || (dx[1 + i] = hd)
            m -= Mp * pdot + Mh * hd
            hin = hi
        end
        return m
    end
    m0, m1 = chain!(zero(s.p), nothing), chain!(one(s.p), nothing)
    pdot = (s.m_out - m0) / (m1 - m0)
    dx[1] = pdot
    chain!(pdot, dx)
    for i in 1:n
        dx[_iTw(F) + i - 1] = (s.Qb[i] - s.Q[i]) / s.Cwc
    end
    # suction line wall (one node) and the PI states
    l = F.line
    Tout = s.Tr[n]
    hp, cp = OG._pipe_htc(l, F.r, s.p, Tout, s.m_out)
    a = exp(-hp * π * l.D * l.L / (s.m_out * cp))
    Tp = x[_ip(F)]
    dx[_ip(F)] = s.m_out * cp * (Tout - (Tp + (Tout - Tp) * a)) / pipe_heat_capacity(l)
    v = F.valve
    dx[_is(F)] = (Tp - x[_is(F)]) / v.τs
    dx[_iI(F)] = v.Kp > 0 ? (s.SH_meas - v.SH_set) + (s.y - s.yr) / v.Kp : zero(s.p)
    return nothing
end

"""
    fv_guess(F, ref) -> x

A state from the moving-boundary steady state of the same loop (PI valve, suction line): two-phase
cells up to the boundary (quality linear), superheat cells beyond (enthalpy linear), walls between.
"""
function fv_guess(F::FVLoop, ref)
    v = F.valve
    L = evaporator_loop(F.r, ref; valve = eev(F.r; SH_set = v.SH_set, Kp = max(v.Kp, 0.05), Ti = v.Ti, τs = v.τs), delay = SuctionLine(),
                        Ts_in = F.Ts_in, speed = F.speed)
    xm = steady_state(L, initial_state(L, ref))
    p, ξ, hout = xm[1], xm[2], xm[3]
    hl, hv = h_bubble(F.r, p), h_dew(F.r, p)
    n = F.n
    h = [(i - 0.5) / n <= ξ ? F.h_in + (hv - F.h_in) * min((i / n) / ξ, 0.999) : hv + (hout - hv) * ((i / n) - ξ) / (1 - ξ) for i in 1:n]
    Tw = [(i / n) <= ξ ? xm[4] : xm[5] for i in 1:n]
    return [p; h; Tw; xm[6]; xm[7]; xm[8]]
end

"""
    fv_steady(F, x0) -> x

The loop at rest (all rates zero; the PI integral free): NonlinearSolve.
"""
function fv_steady(F::FVLoop, x0; t = 0.0)
    f!(res, x, _) = fv_rhs!(res, x, F, t)
    # finite-difference Jacobian (dual numbers would nest with the cells' own ForwardDiff Jacobians)
    for alg in (NewtonRaphson(; linesearch = NonlinearSolve.BackTracking(), autodiff = AutoFiniteDiff()), TrustRegion(; autodiff = AutoFiniteDiff()))
        sol = solve(NonlinearProblem(f!, x0), alg; abstol = 1e-6, maxiters = 100)
        SciMLBase.successful_retcode(sol) && return convert(Vector{Float64}, sol.u)
    end
    error("fv_steady: not converged")
end

"""
    fv_simulate(F, x0, T; saveat = 0.1, kw...)

Integrate the finite-volume loop over `T` seconds (FBDF, finite-difference Jacobian; stops after `wall` seconds of wall clock).
"""
function fv_simulate(F::FVLoop, x0, T; saveat = 0.1, reltol = 1e-6, abstol = 1e-8, alg = FBDF(autodiff = AutoFiniteDiff()),
                     wall = 600.0, kw...)
    deadline = time() + wall                                  # wall-clock limit: terminate (retcode Terminated)
    cb = DiscreteCallback((u, t, integ) -> time() > deadline, terminate!)
    return solve(ODEProblem((dx, x, p, t) -> fv_rhs!(dx, x, p, t), collect(float.(x0)), (0.0, float(T)), F), alg;
                 saveat = saveat, reltol = reltol, abstol = abstol, callback = cb, kw...)
end

# fluctuation (peak to peak) of the outlet superheat, the sensed superheat and the position of the
# dew point (in cells) after `from` seconds
function fv_fluctuation(F::FVLoop, sol; from = sol.t[end] / 2)
    idx = findall(>=(from), sol.t)
    SH = [fv_state(F, sol.u[i], sol.t[i]).SH for i in idx]
    SHm = [sol.u[i][_ip(F)] - fv_state(F, sol.u[i], sol.t[i]).Te for i in idx]
    zd = [_dew_position(F, sol.u[i]) for i in idx]
    return (SH = extrema(SH), SH_pp = -(reverse(extrema(SH))...), sensed_pp = -(reverse(extrema(SHm))...), z_dew = extrema(zd))
end
# position of the dew point along the plate (0–1), interpolated in enthalpy between cell outlets
function _dew_position(F, x)
    hv = h_dew(F.r, x[1])
    n = F.n
    hprev = F.h_in
    for i in 1:n
        hi = x[1 + i]
        hi >= hv && return ((i - 1) + (hv - hprev) / (hi - hprev)) / n
        hprev = hi
    end
    return 1.0
end

"""
    fv_case(r, ref, x0; n, x_d = 1.0, w = 0.02, SH_set = 3.5, Kp = 0.1, settle = 1500.0, T = 600.0, dT = 0.3, log = nothing)

Settle the loop from `x0` (a state of the same `n`), apply a brine step of −`dT` and report the
fluctuation over the last half of `T` seconds; returns (row, settled state).
"""
function fv_case(r, ref, x0; n, x_d = 1.0, w = 0.02, SH_set = 3.5, Kp = 0.1, settle = 1500.0, T = 600.0, dT = 0.3, log = nothing,
                 Ts = ref.Ts_in, speed = 1.0)
    t0 = time()
    F = fv_loop(r, ref; n = n, x_d = x_d, w = w, SH_set = SH_set, Kp = Kp, Ts_in = t -> Ts, speed = t -> speed)
    s1 = fv_simulate(F, x0, settle; saveat = settle)
    SciMLBase.successful_retcode(s1.retcode) || error("settling: ", s1.retcode, " at t = ", s1.t[end])
    xs = s1.u[end]
    Fs = fv_loop(r, ref; n = n, x_d = x_d, w = w, SH_set = SH_set, Kp = Kp, Ts_in = t -> t < 10 ? Ts : Ts - dT, speed = t -> speed)
    s2 = fv_simulate(Fs, xs, T; saveat = 0.1, tstops = [10.0])
    f = fv_fluctuation(Fs, s2; from = T / 2)
    st = fv_state(F, xs, 0.0)
    ev = fv_eigs(F, xs)[1]
    row = (n = n, maxRe = real(ev), period = abs(imag(ev)) > 0 ? 2π / abs(imag(ev)) : Inf, x_d = x_d, w = w, SH_set = SH_set, Kp = Kp, Te = st.Te, SH0 = st.SH, Q = sum(st.Q), z_dew0 = _dew_position(F, xs),
           SH_pp = f.SH_pp, sensed_pp = f.sensed_pp, z_dew = f.z_dew, ok = string(s1.retcode, "/", s2.retcode), steps = s2.stats.naccept,
           time = time() - t0)
    line = string("FV B", round(Int, Ts - 273.15), " speed ", speed, " n=", n, " x_d=", x_d, " w=", w, " set=", SH_set, " Kp=", Kp, ": Te ", round(row.Te - 273.15, digits = 2), " SH ", round(row.SH0, digits = 2),
                  " Q ", round(row.Q), " dew ", round(row.z_dew0, digits = 3), " maxRe ", round(row.maxRe, sigdigits = 2), " period ", round(row.period), " s | after step: outlet SH p-p ", round(row.SH_pp, digits = 3),
                  " K, sensed p-p ", round(row.sensed_pp, digits = 3), " K, dew ", round.(row.z_dew, digits = 3), "  ", row.ok, " steps ", row.steps,
                  " ", round(row.time), " s")
    println(line)
    log === nothing || open(io -> println(io, line), log, "a")
    return row, xs
end

# eigenvalue of largest real part of the loop linearised at x (central differences)
function fv_eigs(F, x; h = 1e-7)
    n = length(x); J = zeros(n, n); dp, dm = zeros(n), zeros(n)
    for j in 1:n
        δ = h * max(abs(x[j]), 1.0); xp = copy(x); xp[j] += δ; xm = copy(x); xm[j] -= δ
        fv_rhs!(dp, xp, F, 0.0); fv_rhs!(dm, xm, F, 0.0); J[:, j] = (dp - dm) / (2δ)
    end
    ev = eigvals(J)
    return ev[argmax(real.(ev))], ev
end

# a state of `n_old` cells carried to `n` cells (enthalpy and wall temperature linear in position)
function fv_remesh(x, n_old, n, h_in)
    z_old = (0:n_old) ./ n_old
    h_old = [h_in; x[2:(1 + n_old)]]
    Tw_old = x[(n_old + 2):(2n_old + 1)]
    zc_old = ((1:n_old) .- 0.5) ./ n_old
    lin(zs, vs, z) = (i = clamp(searchsortedlast(zs, z), 1, length(zs) - 1); vs[i] + (vs[i + 1] - vs[i]) * (z - zs[i]) / (zs[i + 1] - zs[i]))
    h = [lin(z_old, h_old, i / n) for i in 1:n]
    Tw = [lin(zc_old, Tw_old, clamp((i - 0.5) / n, zc_old[1], zc_old[end])) for i in 1:n]
    return [x[1]; h; Tw; x[(2n_old + 2):end]]
end

# quality shapes of the boiling coefficient (multipliers of Cooper), normalised to a mean of 1 over
# x = 0.2 … 1 (the inlet quality ≈ 0.2–0.25): the steady capacity stays close to Cooper alone
# - `phi_amalfi`: rising to a peak at x = 0.1, then falling to 40 % of the peak at x = 1 (the local
#   infrared data of Amalfi et al. 2016, R245fa, plate: rise to x ≈ 0.05–0.1, about half the peak
#   at x ≈ 0.2–0.45; extrapolated linearly beyond);
# - `phi_convective`: increasing with quality (the convective term of averaged plate correlations).
_norm(f) = (xs = range(0.2, 1.0, length = 401); f0 = x -> f(x); m = sum(f0, xs) / length(xs); x -> f0(x) / m)
const phi_amalfi = _norm(x -> x <= 0.1 ? 0.7 + 3x : 1.0 - 0.6 * (x - 0.1) / 0.9)
const phi_convective = _norm(x -> 0.6 + 0.8x)
# the local BPHE data of Longo et al. 2022 (R32/R410A, T_sat 10 °C, G 10–39 kg/m²s): rising with
# quality from ≈ 60 % of the peak at x = 0.4 to the peak at x ≈ 0.9; the drop at dryout inception
# (x ≈ 0.9–0.95) is the dryout switch of the model (`x_d`, `w`)
const phi_longo = _norm(x -> 0.6 + 0.4 * clamp((x - 0.4) / 0.5, 0.0, 1.0))
