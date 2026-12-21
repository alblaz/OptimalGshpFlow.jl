#= Refrigerant dissolved in the compressor oil (feature/oil-solubility, user 2026-12-21).

The refrigerant mass fraction w of the oil–refrigerant liquid in equilibrium with refrigerant vapour
at the pressure p and the oil temperature T, for any refrigerant of the property interface:
- `FloryHuggins`: the extended Flory–Huggins model of Tesser et al. (1999, J. Fluorine Chem. 99,
  29–36), the activity of the refrigerant a = p/p_sat(T) as a function of the oil fraction φ,
      ln a = ln(1 − φ) + φ (1 − 1/r) + χ(T, φ) φ²,    χ = (d0 + d1/T + d2 ln T)(1 + b1 φ + b2 φ²),
  with r = M_oil/M_ref; with the size ratio from the molar masses φ is the oil mass fraction. One to
  five parameters fitted to solubility data (`examples/oil_solubility.jl`); Tesser's sets for R134a,
  R125, R32 with POE oils; the athermal limit (χ = 0, `d0 = 0`) as an uncalibrated bound.
- `NRTL`: the NRTL activity model (mole fractions from the molar masses); fitted sets for R290 with
  POE ISO 22 and two mineral oils (`R290_POE22_NRTL`, …).
- `ConstantSolubility(w)`: a fixed fraction (the inventory's default before this model).
The oil enters through its molar mass only (`Lubricant`). Blends: treated as one pseudo-component at
their bubble pressure (a simplification: the dissolved composition is not resolved).
=#

"""
    Lubricant(; name = "POE ISO 22", M = 0.5406)

Compressor oil for [`dissolved_fraction`](@ref): molar mass `M` [kg/mol] (the mean of a commercial
oil). Default: POE ISO 22, 540.6 g/mol (Czubinski et al. 2020, Table 3).
"""
struct Lubricant{T <: Real}
    name::String
    M::T
end
Lubricant(; name = "POE ISO 22", M = 0.5406) = Lubricant(String(name), float(M))

"Model of the refrigerant mass fraction dissolved in the compressor oil ([`dissolved_fraction`](@ref))."
abstract type OilSolubility end

"""
    ConstantSolubility(w)

A fixed refrigerant mass fraction `w` of the oil–refrigerant liquid, at any pressure and temperature.
"""
struct ConstantSolubility{T <: Real} <: OilSolubility
    w::T
end

"""
    FloryHuggins(; d0 = 1.0, d1 = 0.0, d2 = 0.0, b1 = 0.0, b2 = 0.0)

Extended Flory–Huggins solubility (Tesser et al. 1999): ln a = ln(1 − φ) + φ (1 − 1/r) + χ φ², oil
mass fraction φ, r = M_oil/M_ref, χ = (d0 + d1/T + d2 ln T)(1 + b1 φ + b2 φ²). Tesser's variants:
1 (all five), 2 (`d0 = 1`, `b1`, `b2`), 3 (`d0 = 1`, `b1`). `FloryHuggins(d0 = 0)`: χ = 0, the
athermal mixture (no fitted parameter; an upper bound for refrigerants less soluble than ideal).
"""
struct FloryHuggins{T <: Real} <: OilSolubility
    d0::T
    d1::T
    d2::T
    b1::T
    b2::T
end
FloryHuggins(; d0 = 1.0, d1 = 0.0, d2 = 0.0, b1 = 0.0, b2 = 0.0) = FloryHuggins(promote(float.((d0, d1, d2, b1, b2))...)...)

_chi_T(m::FloryHuggins, T) = m.d0 + m.d1 / T + m.d2 * log(T)

"""
    oil_activity(m::FloryHuggins, T, w, r) -> a

Activity p/p_sat of the refrigerant at the refrigerant mass fraction `w` of the liquid and the
oil-to-refrigerant molar-mass ratio `r`.
"""
function oil_activity(m::FloryHuggins, T, w, r)
    φ = 1 - w
    return exp(log(w) + φ * (1 - 1 / r) + _chi_T(m, T) * (1 + m.b1 * φ + m.b2 * φ^2) * φ^2)
end

"""
    NRTL(; a12, b12, a21, b21, α = 0.3)

NRTL activity of the refrigerant (1) in the oil (2), mole fractions from the molar masses:
ln γ1 = x2² [τ21 (G21/(x1 + x2 G21))² + τ12 G12/(x2 + x1 G12)²], τij = aij + bij/T, Gij = exp(−α τij);
a = x1 γ1. Monotone in x1 over the fitted range, where a χ(T, φ) of Flory–Huggins can split the
liquid spuriously; close to PC-SAFT up to a ≈ 0.95 for R290/POE (`examples/oil_solubility.jl`).
"""
struct NRTL{T <: Real} <: OilSolubility
    a12::T
    b12::T
    a21::T
    b21::T
    α::T
end
NRTL(; a12, b12, a21, b21, α = 0.3) = NRTL(promote(float.((a12, b12, a21, b21, α))...)...)

function oil_activity(m::NRTL, T, w, r)
    x1 = w / (w + (1 - w) / r); x2 = 1 - x1
    τ12, τ21 = m.a12 + m.b12 / T, m.a21 + m.b21 / T
    G12, G21 = exp(-m.α * τ12), exp(-m.α * τ21)
    return x1 * exp(x2^2 * (τ21 * (G21 / (x1 + x2 * G21))^2 + τ12 * G12 / (x2 + x1 * G12)^2))
end

"""
    R290_POE22_NRTL, R290_MO3GS_NRTL, R290_MO4GS_NRTL

NRTL (α = 0.3) fitted in `examples/oil_solubility.jl` to R290 with POE ISO 22 (Czubinski et al.
2020, 283–353 K, w ≤ 0.25) and the mineral oils 3GS and 4GS (Wang et al. 2021, 253–343 K, w ≤ 0.39),
with the oils [`POE22`](@ref), [`MO3GS`](@ref), [`MO4GS`](@ref).
"""
const R290_POE22_NRTL = NRTL(a12 = 1.3575, b12 = 18.865, a21 = -4.4417, b21 = 902.76)
const R290_MO3GS_NRTL = NRTL(a12 = -2.5964, b12 = 1548.2, a21 = -0.97663, b21 = -115.36)
const R290_MO4GS_NRTL = NRTL(a12 = 1.1065, b12 = 560.94, a21 = -1.928, b21 = 136.37)
"Lubricants of the solubility data: POE ISO 22 (540.6 g/mol), mineral oils 3GS (318.62) and 4GS (302.87 g/mol)."
const POE22 = Lubricant("POE ISO 22", 0.5406)
const MO3GS = Lubricant("MO 3GS", 0.31862)
const MO4GS = Lubricant("MO 4GS", 0.30287)

"""
    dissolved_fraction(model::OilSolubility, refrigerant, oil::Lubricant, p, T; w_max = 0.99) -> w

Refrigerant mass fraction of the oil–refrigerant liquid at the vapour pressure `p` [Pa] and the oil
temperature `T` [K]: the activity [`oil_activity`](@ref) = p/[`p_sat`](@ref)(T) inverted for w
(safeguarded Newton in ln w on the values, then one Newton step in the input number type: exact
ForwardDiff derivatives); a ≥ a(w_max) (refrigerant condensing on the oil): `w_max`.
"""
dissolved_fraction(m::ConstantSolubility, r::AbstractRefrigerant, oil::Lubricant, p, T; w_max = 0.99) = oftype(float(p * T), m.w)
function dissolved_fraction(m::OilSolubility, r::AbstractRefrigerant, oil::Lubricant, p, T; w_max = 0.99)
    F = typeof(float(p * T * oil.M))
    rM = oil.M / molar_mass(r)
    la = log(p / p_sat(r, T))                                       # target ln a (number type F)
    g(u, T, la) = log(oil_activity(m, T, exp(u), rM)) - la
    Tv, lav = ForwardDiff.value(T), ForwardDiff.value(la)
    lo, hi = log(1e-12), log(w_max)
    g(hi, Tv, lav) >= 0 || return F(w_max)
    g(lo, Tv, lav) >= 0 && return F(1e-12)
    dg(u) = ForwardDiff.derivative(v -> g(v, Tv, lav), u)
    u = clamp(lav, lo, hi)                                          # Raoult-like start: ln w ≈ ln a
    for _ in 1:80
        gu = g(u, Tv, lav)
        abs(gu) < 1e-12 && break
        gu > 0 ? (hi = u) : (lo = u)
        d = dg(u)
        un = u - gu / d
        u = (d > 0 && lo < un < hi) ? un : (lo + hi) / 2            # bisection when Newton leaves the bracket
    end
    return F(exp(u - g(u, T, la) / dg(u)))                         # carries the derivatives in p, T
end

"""
    p_sat(refrigerant, T) -> p

Saturation pressure [Pa] at the temperature `T` [K]; blends: the bubble pressure. Generic method:
Newton on `T_bubble(p) = T` in log p with the Clausius–Clapeyron slope (exact for a pure fluid),
safeguarded by bisection within [`pressure_bounds`](@ref). `ClapeyronRefrigerant` (pure): explicit
from the superancillaries ([`saturation_T`](@ref)).
"""
function p_sat(r::AbstractRefrigerant, T)
    pmin, pmax = pressure_bounds(r)
    lo, hi = log(oftype(float(T), pmin)), log(oftype(float(T), pmax))
    lp = (lo + hi) / 2
    for _ in 1:80
        p = exp(lp)
        Tb = T_bubble(r, p)
        f = Tb - T
        abs(f) < 1e-10 * T && break
        f < 0 ? (lo = lp) : (hi = lp)
        dTdlp = p * Tb * (1 / ρ_dew(r, p) - 1 / ρ_bubble(r, p)) / (h_dew(r, p) - h_bubble(r, p))
        ln = lp - f / dTdlp
        lp = (dTdlp > 0 && lo < ln < hi) ? ln : (lo + hi) / 2
    end
    return exp(lp)
end
