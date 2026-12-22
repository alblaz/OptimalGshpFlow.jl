#=
(T, v) state layer for `ClapeyronRefrigerant`.

With temperature T [K] and molar volume v [m³/mol] as the state, every property is an explicit
evaluation of the Helmholtz energy (no inner iteration, exact automatic differentiation). A model
that carries (T, v) among its unknowns closes the state with the pressure residual
`pressure_residual(r, T, v, p) = p_Tv(r, T, v)/p - 1`; the outer Newton iteration then acts as the
warm start of the volume solve.

The volume is molar (as in Clapeyron); all outputs are per kg, as in the rest of the package.
=#

"""
    volume_pT(r::ClapeyronRefrigerant, p, T; phase = :unknown)

Molar volume [m³/mol] at `(p, T)` (inner volume solve). Use it to build initial guesses for the
(T, v) unknowns.
"""
volume_pT(r::ClapeyronRefrigerant, p, T; phase = :unknown) = Clapeyron.volume(r.eos, p, T, r.z; phase = phase)

"Pressure [Pa] at temperature `T` [K] and molar volume `v` [m³/mol]."
p_Tv(r::ClapeyronRefrigerant, T, v) = Clapeyron.pressure(r.eos, v, T, r.z)
"Specific enthalpy [J/kg] at `(T, v)`."
h_Tv(r::ClapeyronRefrigerant, T, v) = Clapeyron.VT_enthalpy(r.eos, v, T, r.z) / r.M
"Specific entropy [J/kg/K] at `(T, v)`."
s_Tv(r::ClapeyronRefrigerant, T, v) = Clapeyron.VT_entropy(r.eos, v, T, r.z) / r.M
"Isobaric specific heat [J/kg/K] at `(T, v)`."
cp_Tv(r::ClapeyronRefrigerant, T, v) = Clapeyron.VT_isobaric_heat_capacity(r.eos, v, T, r.z) / r.M
"Isochoric specific heat [J/kg/K] at `(T, v)`."
cv_Tv(r::ClapeyronRefrigerant, T, v) = Clapeyron.VT_isochoric_heat_capacity(r.eos, v, T, r.z) / r.M
"Density [kg/m³] at molar volume `v` [m³/mol]."
ρ_Tv(r::ClapeyronRefrigerant, T, v) = r.M / v

"Viscosity [Pa s] at `(T, v)`."
μ_Tv(r::ClapeyronRefrigerant, T, v) = _transport_Tv(r, :viscosity, T, v)
"Thermal conductivity [W/m/K] at `(T, v)`."
λ_Tv(r::ClapeyronRefrigerant, T, v) = _transport_Tv(r, :conductivity, T, v)

# EntropyScaling evaluates the residual entropy of its own equation of state at (T, v)
function _transport_Tv(r::ClapeyronRefrigerant{<:Any, EntropyScalingTransport}, prop, T, v)
    if prop === :viscosity
        return EntropyScaling.VT_viscosity(r.transport_model, v, T, r.z)
    else
        return EntropyScaling.VT_thermal_conductivity(r.transport_model, v, T, r.z)
    end
end

# CoolProp with (mass density, T) inputs: no flash, derivatives by central differences
_transport_Tv(r::ClapeyronRefrigerant{<:Any, CoolPropTransport}, prop, T, v) =
    _coolprop(r.transport_model, COOLPROP_DT, _coolprop_key(prop), r.M / v, T, 1e-6, 1e-6)

"""
    pressure_residual(r, T, v, p)

Scaled residual `p_Tv(r, T, v)/p - 1` that closes a (T, v) state at pressure `p`.
"""
pressure_residual(r::ClapeyronRefrigerant, T, v, p) = p_Tv(r, T, v) / p - 1

"""
    volume_transform(r) = Above(r.vmin)
    volume_from_R(r, u) = from_R(volume_transform(r), u)   # r.vmin * (1 + exp(u))
    volume_to_R(r, v)   = to_R(volume_transform(r), v)     # log(v / r.vmin - 1)

Map between the molar volume, bounded below by the co-volume `r.vmin`, and an unbounded unknown
on a log scale (like the pressure). Liquid states map to `u ≈ 0`, vapour at low reduced
pressure to `u ≈ 4–6`.
"""
volume_transform(r::ClapeyronRefrigerant) = Above(r.vmin)
"Molar volume from the unbounded unknown `u`: [`volume_transform`](@ref)."
volume_from_R(r::ClapeyronRefrigerant, u) = from_R(volume_transform(r), u)
"Unbounded unknown of the molar volume `v`: [`volume_transform`](@ref)."
volume_to_R(r::ClapeyronRefrigerant, v) = to_R(volume_transform(r), v)

########################
# saturation at T      #
########################

"""
    saturation_T(r::ClapeyronRefrigerant, T) -> (p, v_l, v_v)

Saturation pressure [Pa] and molar volumes [m³/mol] of saturated liquid and vapour of a pure
fluid at temperature `T` [K].

When the CoolProp fluid file provides superancillary equations (Bell et al., Chebyshev expansions
in T accurate to ≈ 1e-12, `r.superancillary == true`; true for all common refrigerants) this is
an explicit evaluation (≈ 0.2 µs, exact AD) with no inner iteration. Otherwise it falls back to
Clapeyron's saturation solver.

Valid for `r.Ttriple < T < r.Tcrit`; the superancillaries return `NaN` outside. Combine with the
(T, v) functions, e.g. the dew-point enthalpy is `h_Tv(r, T, v_v)`. Mixtures (dew and bubble
points with glide) are not covered (see the roadmap, glide branch).
"""
function saturation_T(r::ClapeyronRefrigerant, T)
    ispure(r) || throw(ArgumentError("saturation_T is implemented for pure fluids only"))
    p, vl, vv = r.superancillary ? _saturation_superanc(r.eos.pures[1], T) : _saturation_solve(r.eos.pures[1], T)
    F = typeof(float(T))                 # Clapeyron may return Float64 NaN for a Dual T: concrete for callers
    return convert(F, p), convert(F, vl), convert(F, vv)
end

# saturation pressure [Pa] of a pure fluid at temperature `T` [K], explicit ([`saturation_T`](@ref));
# blends: the generic bubble-pressure method of `p_sat` (src/oil.jl)
p_sat(r::ClapeyronRefrigerant{<:Any, <:Any, <:Any, Pure}, T) = saturation_T(r, T)[1]

# Clapeyron loads the superancillaries of a CoolProp fluid file as the ancillary (initial-guess)
# equations, available through x0_psat and x0_sat_pure
function _saturation_superanc(pure, T)
    vl, vv = Clapeyron.x0_sat_pure(pure, T)
    return Clapeyron.x0_psat(pure, T), vl, vv
end
_saturation_solve(pure, T) = Clapeyron.saturation_pressure(pure, T)

# the ancillaries are superancillaries if they satisfy the phase equilibrium to near round-off
# (sampled inside (Ttriple, Tcrit): for R744 the triple point is above 0.6 Tc)
function _has_superancillary(pure, Ttriple, Tc)
    Tlow = isfinite(Ttriple) ? Ttriple : 0.5Tc
    for T in Tlow .+ (Tc - Tlow) .* (0.2, 0.5, 0.9)
        p, vl, vv = _saturation_superanc(pure, T)
        all(isfinite, (p, vl, vv)) || return false
        gl = Clapeyron.VT_gibbs_free_energy(pure, vl, T)
        gv = Clapeyron.VT_gibbs_free_energy(pure, vv, T)
        # no relative pressure test on the liquid: dp/dv is huge there (1.6e-8 for R290 at 142 K);
        # ordinary ancillaries are off by ~1e-3
        pv = Clapeyron.pressure(pure, vv, T)
        (abs(pv / p - 1) < 1e-8 && abs(gl - gv) / (Clapeyron.R̄ * T) < 1e-10) || return false
    end
    return true
end

########################
# vapour flashes (T, v) #
########################

# Helmholtz energy of a (T, v) state and its first and second derivatives (one `∂2f`, ≈ 0.5 µs):
# molar pressure, enthalpy and entropy and their partial derivatives in T and v
# (∂h/∂T)_v = cv + v (∂p/∂T)_v, (∂h/∂v)_T = T (∂p/∂T)_v + v (∂p/∂v)_T, (∂s/∂T)_v = cv/T,
# (∂s/∂v)_T = (∂p/∂T)_v (Maxwell)
function _tv_derivatives(r::ClapeyronRefrigerant, T, v)
    H, g, A = Clapeyron.∂2f(r.eos, v, T, r.z)
    p, s = -g[1], -g[2]
    p_v, p_T, cv = -H[1, 1], -H[1, 2], -T * H[2, 2]
    return (p = p, h = A + T * s + p * v, s = s, p_T = p_T, p_v = p_v,
            h_T = cv + v * p_T, h_v = T * p_T + v * p_v, s_T = cv / T, s_v = p_T)
end

"""
    vapour_Tv_flash(r::ClapeyronRefrigerant, p, y, kind::Symbol; n = 6) -> (T, v)

Superheated vapour (pure fluid) at pressure `p` and specific enthalpy (`kind = :h`, [J/kg]) or
entropy (`:s`, [J/kg/K]) `y`: temperature [K] and molar volume [m³/mol]. Newton in (T, ln v) on the
explicit Helmholtz derivatives, from the saturated vapour at `p` ([`saturation_dew`](@ref)), `n`
steps (quadratic convergence: machine precision in 4–5 for discharge states; the last steps carry
the exact derivatives for AD). No inner volume solve, unlike `h_pT`, `h_ps` (≈ 5 µs against 27–31 µs
for R290). Below the dew point (a solver iterate) the temperature continues linearly along the
isobar with the saturated vapour's `cp` (`T_dew exp(Δs/cp)` for the entropy), at the dew volume.
"""
function vapour_Tv_flash(r::ClapeyronRefrigerant, p, y, kind::Symbol; n = 6)
    Td, vd = saturation_dew(r, p)
    T, lv = Td, log(vd)
    ym = y * r.M                                            # molar
    # below the dew point (a solver iterate): continue linearly in T along the isobar, with the
    # saturated vapour's cp (or cp/T): C¹ at the dew point, no metastable states
    q0 = _tv_derivatives(r, Td, vd)
    yd = kind === :h ? q0.h : q0.s
    if ym < yd
        cp = q0.h_T - q0.h_v * q0.p_T / q0.p_v               # (∂h/∂T)_p
        return (kind === :h ? Td + (ym - yd) / cp : Td * exp((ym - yd) / cp)), vd
    end
    for _ in 1:n
        v = exp(lv)
        q = _tv_derivatives(r, T, v)
        f1 = q.p - p
        f2, a21, a22 = kind === :h ? (q.h - ym, q.h_T, q.h_v * v) : (q.s - ym, q.s_T, q.s_v * v)
        a11, a12 = q.p_T, q.p_v * v
        det = a11 * a22 - a12 * a21
        T -= (a22 * f1 - a12 * f2) / det
        lv -= (a11 * f2 - a21 * f1) / det
    end
    return T, exp(lv)
end

"""
    vapour_props_pT(r, p, T) -> (ρ, μ, λ, cp)

Density, viscosity, thermal conductivity and isobaric heat capacity of a vapour at `(p, T)`: one
volume solve for a `ClapeyronRefrigerant` (then explicit in (T, v)), four `_pT` calls otherwise.
"""
function vapour_props_pT(r::ClapeyronRefrigerant, p, T)
    v = volume_pT(r, p, T; phase = :vapor)
    return (ρ_Tv(r, T, v), μ_Tv(r, T, v), λ_Tv(r, T, v), cp_Tv(r, T, v))
end
vapour_props_pT(r::AbstractRefrigerant, p, T) =
    (ρ_pT(r, p, T; phase = :vapor), μ_pT(r, p, T; phase = :vapor), λ_pT(r, p, T; phase = :vapor), cp_pT(r, p, T; phase = :vapor))

"""
    saturated_props(r, p) -> (; Td, Tb, hd, hb, ρd, ρb, cpb)

Dew and bubble temperatures, enthalpies and densities and the saturated liquid's isobaric heat
capacity at the pressure `p`: one saturation evaluation for a pure `ClapeyronRefrigerant` (the rest
explicit in (T, v): ≈ 4 µs against ≈ 3 µs per separate call), the separate calls otherwise.
"""
saturated_props(r::ClapeyronRefrigerant, p) = ispure(r) ? _saturated_props_pure(r, p) : _saturated_props(r, p)
saturated_props(r::AbstractRefrigerant, p) = _saturated_props(r, p)
function _saturated_props_pure(r::ClapeyronRefrigerant, p)
    T, vl, vv = _saturation_temperature_pure(r, p)
    return (Td = T, Tb = T, hd = h_Tv(r, T, vv), hb = h_Tv(r, T, vl), ρd = r.M / vv, ρb = r.M / vl, cpb = cp_Tv(r, T, vl))
end
_saturated_props(r, p) = (Td = T_dew(r, p), Tb = T_bubble(r, p), hd = h_dew(r, p), hb = h_bubble(r, p), ρd = ρ_dew(r, p),
                          ρb = ρ_bubble(r, p), cpb = cp_bubble(r, p))
