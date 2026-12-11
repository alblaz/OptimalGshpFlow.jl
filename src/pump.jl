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
