#=
Circulator pumps: electric power at a duty point (volume flow, pressure rise). A constant
wire-to-water efficiency, or a catalog circulator (performance curves of a speed-controlled pump,
from its data sheet) with its speed range: below the minimum-speed curve the pump cannot run (the
loop would need less head than the pump gives at its lowest speed), above the maximum-speed curve
it cannot deliver.
=#

"""
    Circulator

Electric power of a pump at a duty point: [`circulator_power`](@ref)`(pump, V, Δp, ρ)`.
[`ConstantEfficiencyPump`](@ref), [`CatalogCirculator`](@ref).
"""
abstract type Circulator end

"Pump of constant wire-to-water efficiency `η` (no speed limits)."
struct ConstantEfficiencyPump{T <: Real} <: Circulator
    η::T
end

"""
    CatalogCirculator(name, curves; ρ_ref = 998.0)

Speed-controlled circulator from its catalog curves: `curves` a vector of NamedTuples
`(Q, H, P1)` (vectors: flow [m³/h], head [m], electric input [W]), one per speed setting, from the
highest (maximum speed) to the lowest (minimum speed), each with flow increasing. At a duty point
the head is interpolated between the two neighbouring curves at that flow (linear in head) and
the power with the same weight; outside the curves' flow range they are extended linearly (head
not below zero). Head is independent of the fluid; `P1` is the catalog's (water at `ρ_ref`): the
hydraulic part scales with the density, not modelled (a brine of 1050 kg/m³: ≈ +5 % on it).
"""
struct CatalogCirculator{T <: Real} <: Circulator
    name::String
    Q::Vector{Vector{T}}            # [m³/h]
    H::Vector{Vector{T}}            # [m]
    P1::Vector{Vector{T}}           # [W]
    ρ_ref::T
end
function CatalogCirculator(name::AbstractString, curves; ρ_ref = 998.0)
    T = Float64
    Q = [collect(T, c.Q) for c in curves]
    all(issorted, Q) || throw(ArgumentError("CatalogCirculator: the flows of each curve must increase"))
    return CatalogCirculator{T}(String(name), Q, [collect(T, c.H) for c in curves], [collect(T, c.P1) for c in curves], T(ρ_ref))
end

# linear interpolation in x (sorted), linear extrapolation beyond the ends
function _interp(x, xs, ys)
    n = length(xs)
    i = x <= xs[1] ? 1 : x >= xs[end] ? n - 1 : searchsortedlast(xs, x)
    i = clamp(i, 1, n - 1)
    return ys[i] + (ys[i+1] - ys[i]) * (x - xs[i]) / (xs[i+1] - xs[i])
end

"""
    circulator_power(pump, V, Δp, ρ) -> NamedTuple

Electric power `P1` [W] of `pump` delivering the volume flow `V` [m³/s] against the pressure rise
`Δp` [Pa] of a fluid of density `ρ`, and `status`: `:ok`, `:below_min_speed` (the loop needs less
head than the minimum-speed curve gives at that flow: the pump cannot run that slowly; `P1` of the
minimum-speed curve at that flow), `:above_max_speed` (more head than the maximum-speed curve;
`P1` of that curve). `setting`: the position between the curves, 0 at the maximum-speed curve and 1
at the minimum (catalog pumps; `NaN` otherwise). `η`: wire-to-water efficiency `V Δp / P1`.
"""
function circulator_power(p::ConstantEfficiencyPump, V, Δp, ρ)
    P = V * Δp / p.η
    return (P1 = P, status = :ok, setting = NaN, η = p.η)
end
function circulator_power(p::CatalogCirculator, V, Δp, ρ)
    Q, H = 3600V, Δp / (ρ * 9.81)
    Hc(i) = max(_interp(Q, p.Q[i], p.H[i]), 0.0)
    Pc(i) = _interp(Q, p.Q[i], p.P1[i])
    n = length(p.Q)
    H > Hc(1) && return (P1 = Pc(1), status = :above_max_speed, setting = 0.0, η = V * Δp / Pc(1))
    H < Hc(n) && return (P1 = Pc(n), status = :below_min_speed, setting = 1.0, η = V * Δp / Pc(n))
    i = 1
    while i < n - 1 && Hc(i + 1) > H
        i += 1
    end
    w = (Hc(i) - H) / max(Hc(i) - Hc(i + 1), 1e-12)
    P = (1 - w) * Pc(i) + w * Pc(i + 1)
    return (P1 = P, status = :ok, setting = (i - 1 + w) / (n - 1), η = V * Δp / P)
end

"""
    read_circulator(path; name = basename(path)) -> CatalogCirculator

A [`CatalogCirculator`](@ref) from a CSV file with the columns `pwm,curve,Q,H,P1` (one row per
point; `#` comment lines; curves numbered from the maximum speed).
"""
function read_circulator(path; name = splitext(basename(path))[1], ρ_ref = 998.0)
    rows = [split(l, ',') for l in eachline(path) if !startswith(l, '#') && !startswith(l, "pwm")]
    ids = sort(unique(parse(Int, r[2]) for r in rows))
    curves = map(ids) do k
        rs = [r for r in rows if parse(Int, r[2]) == k]
        (Q = [parse(Float64, r[3]) for r in rs], H = [parse(Float64, r[4]) for r in rs], P1 = [parse(Float64, r[5]) for r in rs])
    end
    return CatalogCirculator(name, curves; ρ_ref = ρ_ref)
end

"""
    GenericCirculator(; H0 = 8.5, Qmax = 6.0, n_min = 0.35, P0 = 4.0, EEI = 0.23)

A speed-controlled circulator without manufacturer data. Affinity laws on a maximum-speed curve
`H = H0 (1 − (Q/Qmax)²)` (`H0` [m], `Qmax` [m³/h]), speeds from `n_min` to 1 (below `n_min`: the
pump cannot run, `:below_min_speed`). Electric power `P1 = P0 + ρ g Q H / η`, `P0` [W] the
electronics' floor and `η = η_max (1 − (q/q_b − 1)²)` the wire-to-water efficiency of the hydraulics
and motor at the relative flow `q = Q/(n Qmax)` (best efficiency at `q_b = 1/√3`, where `Q H` is
largest). `η_max` follows from the energy efficiency index `EEI` of the EU Ecodesign regulation for
circulators (Regulation (EC) 641/2009, amended by (EU) 622/2012: reference control curve through the
maximum `Q H` point and half its head, load profile 100/75/50/25 % at 6/15/35/44 % of the time,
`P_ref = 1.7 P_hyd + 17 (1 − e^{−0.3 P_hyd})`, `C20% = 0.49`; [`circulator_eei`](@ref)); 0.23 is the
regulation's benchmark for the best circulators. `n_min` and `P0` are assumptions typical of small EC
circulators, not data of a product.
"""
struct GenericCirculator{T <: Real} <: Circulator
    H0::T
    Qmax::T
    n_min::T
    P0::T
    η_max::T
end
function GenericCirculator(; H0 = 8.5, Qmax = 6.0, n_min = 0.35, P0 = 4.0, EEI = 0.23)
    H0, Qmax, n_min, P0, EEI = promote(float.((H0, Qmax, n_min, P0, EEI))...)
    # P_L,avg = P0 + S/η_max over the load profile: η_max from the EEI in closed form
    unit = GenericCirculator(H0, Qmax, n_min, zero(P0), one(P0))
    S = _eei_profile(unit).P_L
    Pref = _eei_profile(unit).P_ref
    target = EEI * Pref / 0.49
    target > P0 || throw(ArgumentError("GenericCirculator: EEI $EEI not reachable with P0 = $P0 W"))
    η_max = S / (target - P0)
    η_max < 1 || throw(ArgumentError("GenericCirculator: EEI $EEI needs η_max = $η_max ≥ 1"))
    return GenericCirculator(H0, Qmax, n_min, P0, η_max)
end

function circulator_power(p::GenericCirculator, V, Δp, ρ)
    Q, H = 3600V, Δp / (ρ * 9.81)
    n = sqrt(max(H / p.H0 + (Q / p.Qmax)^2, 0.0))
    status = n < p.n_min ? :below_min_speed : n > 1 ? :above_max_speed : :ok
    ne = clamp(n, p.n_min, 1.0)
    qb = 1 / sqrt(3)
    q = Q / (ne * p.Qmax)
    η = max(p.η_max * (1 - (q / qb - 1)^2), 0.02 * p.η_max)
    P = p.P0 + V * Δp / η
    return (P1 = P, status = status, setting = (1 - ne) / (1 - p.n_min), η = V * Δp / P)
end

# the EEI load profile of a circulator (Regulation 641/2009 as amended by 622/2012, Annex II):
# Q100, H100 at the largest Q H of the maximum-speed curve, the reference control curve from there
# to half the head at zero flow, P1 at 100/75/50/25 % of Q100 weighted 0.06/0.15/0.35/0.44
function _eei_profile(p::GenericCirculator; ρ = 998.0, Qmax = p.Qmax, H0 = p.H0)
    Q100, H100 = Qmax / sqrt(3), 2H0 / 3
    Phyd = Q100 * H100 * 2.72                                  # [W], Q in m³/h, H in m
    Href(Q) = H100 / 2 + H100 / 2 * Q / Q100
    P(f) = circulator_power(p, f * Q100 / 3600, Href(f * Q100) * ρ * 9.81, ρ).P1
    PL = 0.06P(1.0) + 0.15P(0.75) + 0.35P(0.5) + 0.44P(0.25)
    return (P_L = PL, P_ref = 1.7Phyd + 17 * (1 - exp(-0.3Phyd)), P_hyd = Phyd)
end

"""
    circulator_eei(p::GenericCirculator) -> EEI

Energy efficiency index of the circulator by the procedure of the EU Ecodesign regulation
(641/2009 as amended by 622/2012), with `C20% = 0.49`.
"""
function circulator_eei(p::GenericCirculator)
    e = _eei_profile(p)
    return e.P_L / e.P_ref * 0.49
end
