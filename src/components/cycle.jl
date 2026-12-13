#=
Closed cycle (step 9d): port transforms shared by the components of the refrigerant loop, and the
compressor as a component. The loop: evaporator (outlet `p_suc`, `T_suc`, mass flow `m`) →
compressor (discharge enthalpy `h_dis` at the condensing pressure `pc`) → condenser (outlet
`h_out` = saturated liquid at `pc`) → expansion valve (isenthalpic: the condenser outlet node is
the evaporator inlet `hei`) → evaporator.
=#

"""
    CyclePorts(refrigerant; Te = 273.15)

Transforms of the refrigerant-loop ports, the same in every component built for `refrigerant` (all
ports of a node must have the same transform): pressure `p` ([`pressure_transform`](@ref)),
enthalpy `h` (`Linear` from the saturated liquid at `Te`, in units of the latent heat), mass flow
`m` (`Above(0, 1)`: log scale, independent of the machine size). `pscale` (dew pressure at `Te`)
and `hscale` (latent heat at `Te`) scale the residuals of these ports.
"""
struct CyclePorts{T <: Real}
    p::LogBox{T}
    h::Linear{T}
    m::Above{T}
    pscale::T
    hscale::T
end

function CyclePorts(r::AbstractRefrigerant; Te = 273.15)
    p0 = _p_dew(r, Te)
    hl, Δh = h_bubble(r, p0), h_dew(r, p0) - h_bubble(r, p0)
    hl, Δh, p0 = Float64(hl), Float64(Δh), Float64(p0)
    return CyclePorts(pressure_transform(r), Linear(hl, Δh), Above(0.0, 1.0), p0, Δh)
end

"""
    vapour_h_ps(r, p, s) -> h

Enthalpy of superheated vapour at pressure `p` and entropy `s` (≥ the dew entropy), generic in the
number type: for a pure `ClapeyronRefrigerant` the (T, v) flash [`vapour_Tv_flash`](@ref), for a
blend [`h_ps`](@ref) (`phase = :vapor`), Newton in T on
`s_pT` (`∂s/∂T = cp/T`) from the dew point otherwise.
"""
vapour_h_ps(r::ClapeyronRefrigerant, p, s) =      # `ispure` from the type: resolved at compile time
    ispure(r) ? h_Tv(r, vapour_Tv_flash(r, p, s, :s; n = 5)...) : h_ps(r, p, s; phase = :vapor)
vapour_h_ps(r::AbstractRefrigerant, p, s) = h_pT(r, p, _vapour_T_ps(r, p, s); phase = :vapor)

# superheated-vapour temperature at (p, s): Newton in T on s_pT from the dew point
function _vapour_T_ps(r::AbstractRefrigerant, p, s)
    Td = T_dew(r, p)
    T = Td * exp((s - s_dew(r, p)) / cp_dew(r, p))
    for _ in 1:4
        T -= (s_pT(r, p, T; phase = :vapor) - s) * T / cp_pT(r, p, T; phase = :vapor)
        T = max(T, Td)
    end
    return T
end

"""
    compression_state(r, pe, Tsuc, Δp, pc, ηis) -> (; h_in, h_out)

As [`compression`](@ref), on the property interface for every refrigerant (generic in the number
type, so the compressor can sit inside a residual; the spline `Refrigerant` goes through its
superheat table instead of CoolProp, see [`vapour_h_ps`](@ref)).
"""
function compression_state(r::AbstractRefrigerant, pe, Tsuc, Δp, pc, ηis)
    su = _suction_state(r, pe, Tsuc, Δp)      # adiabatic suction pressure drop (none: no work)
    h_is = vapour_h_ps(r, pc, s_pT(r, su.p, su.T; phase = :vapor))
    return (h_in = su.h, h_out = su.h + (h_is - su.h) / ηis)
end

# suction state at the compressor inlet: the evaporator outlet (pe, Tsuc) after an adiabatic
# suction pressure drop Δp (isenthalpic, Newton in T: two steps reach machine precision)
function _suction_state(r::AbstractRefrigerant, pe, Tsuc, Δp)
    h = h_pT(r, pe, Tsuc; phase = :vapor)
    iszero(Δp) && return (p = pe + zero(h), T = Tsuc + zero(h), h = h)
    ps, T = pe - Δp, Tsuc
    for _ in 1:2
        T -= (h_pT(r, ps, T; phase = :vapor) - h) / cp_pT(r, ps, T; phase = :vapor)
    end
    return (p = ps, T = T, h = h)
end

"""
    CompressorModel

Efficiency model of a [`Compressor`](@ref): [`ConstantEfficiency`](@ref) (isentropic efficiency,
displacement from the evaporator) or [`ScrollCompressor`](@ref) (semi-empirical, own displacement).
"""
abstract type CompressorModel end

"""
    ConstantEfficiency(ηis; ξ = 0.07)

Constant isentropic efficiency `ηis` (discharge enthalpy `h_in + Δh_is/ηis`) and a fraction `ξ` of
the electric power lost through the envelope: electric power `m Δh_is/(ηis (1 − ξ))`, overall
(electric isentropic) efficiency `ηis (1 − ξ)`. No displacement of its own: in a closed cycle the
mass flow is the evaporator's `ρ_sup Vref` (`Vref` includes the volumetric efficiency).
"""
struct ConstantEfficiency{T <: Real} <: CompressorModel
    ηis::T
    ξ::T
end
ConstantEfficiency(ηis; ξ = 0.07) = ConstantEfficiency(promote(float(ηis), float(ξ))...)

"""
    ScrollCompressor(; Vs, rv = 2.609, α = 0.347, W0 = 223.0 * Vs / CUEVAS_VS, c_leak = 0.17 / 8.7, n_leak = 1.0, ξ = 0.07,
                     speed = 1.0, η_drive = 1.0)

Semi-empirical scroll compressor (after Winandy et al. 2002, Lemort et al. 2009), displacement
`Vs` [m³/s] at the nominal speed, relative speed `speed` (variable-speed drive):
- compression: isentropic from the suction state to the built-in volume `v_su/rv`, then at constant
  volume to the discharge pressure (under- or over-compression): internal work
  `w = (h_int − h_su) + v_int (pc − p_int)`;
- electric power `W = ((1 + α) m w + W0 speed)/η_drive` (electromechanical losses: proportional
  and a torque loss growing with the speed, Dardenne et al. 2015; `η_drive` the efficiency of a
  frequency converter, 1 for the fixed-speed data of the fit);
- discharge enthalpy `h_su + (1 − ξ) W η_drive/m` (a fraction `ξ` of the shaft power lost through
  the shell);
- mass flow `m = ρ_su Vs speed η_vol`, `η_vol = 1 − c_leak (pc/p_su − 1)^n_leak / speed` (leakage
  through a fixed area, independent of the speed: a larger share at low speed).

Defaults (generic): the parameters identified by Cuevas et al. (2010, Appl. Therm. Eng. 30,
605–615) for a hermetic R134a scroll of 28.8 m³/h: built-in volume ratio 2.609, proportional loss
0.347, constant loss 223 W (`W0` scaled with the displacement, [`with_displacement`](@ref)); leakage
from their volumetric efficiency, linear in the pressure ratio from ≈ 1 at 1.3 to 0.83 at 9.7
(`c_leak = 0.17/8.7`, `n_leak = 1`); `ξ = 0.07` assumed. At a small R290 heat-pump compressor's size
the overall efficiency comes out ≈ 0.70, a few % above manufacturer data of such compressors, and
more at low speed (the constant loss, scaled down to a small size, is small: a heating season with
an inverter came out ≈ 10 % above a manufacturer fit, on/off ≈ 6 %): absolute COPs are optimistic,
comparisons at the same compressor hold. Parameters of a specific compressor can be supplied as
private data (`load_data(:compressor, name)`).
Any refrigerant: the built-in-volume
state is a `(T, v)` evaluation for a `ClapeyronRefrigerant`, a Newton in `(p, T)` on the property
interface otherwise (spline `Refrigerant`).
"""
struct ScrollCompressor{T <: Real} <: CompressorModel
    Vs::T
    rv::T
    α::T
    W0::T
    c_leak::T
    n_leak::T
    ξ::T
    speed::T
    η_drive::T
end
const CUEVAS_VS = 28.8 / 3600                       # displacement of the scroll of Cuevas et al. (2010) [m³/s]
ScrollCompressor(; Vs, rv = 2.609, α = 0.347, W0 = 223.0 * Vs / CUEVAS_VS, c_leak = 0.17 / 8.7, n_leak = 1.0, ξ = 0.07,
                 speed = 1.0, η_drive = 1.0) =
    ScrollCompressor(promote(float.((Vs, rv, α, W0, c_leak, n_leak, ξ, speed, η_drive))...)...)

"""
    with_displacement(m::ScrollCompressor, Vs) -> ScrollCompressor

The same compressor resized to the displacement `Vs` [m³/s]: the constant loss `W0` scaled with it,
the other parameters kept (a model of one size applied to a machine of another).
"""
with_displacement(m::ScrollCompressor, Vs) =
    ScrollCompressor(oftype(m.Vs, Vs), m.rv, m.α, m.W0 * Vs / m.Vs, m.c_leak, m.n_leak, m.ξ, m.speed, m.η_drive)

"The same [`ScrollCompressor`](@ref) at the relative speed `speed` (same type: nothing recompiled)."
with_speed(m::ScrollCompressor, speed) = ScrollCompressor(m.Vs, m.rv, m.α, m.W0, m.c_leak, m.n_leak, m.ξ, oftype(m.Vs, speed), m.η_drive)

"Volumetric efficiency of a [`ScrollCompressor`](@ref) at suction pressure `ps`, discharge `pc` (and its speed)."
volumetric_efficiency(m::ScrollCompressor, ps, pc) = 1 - m.c_leak * max(pc / ps - 1, zero(pc / ps))^m.n_leak / m.speed

# isentropic compression from (ps, Ts) to the built-in molar volume v/rv: Newton in T on
# s(T, v) = s_su (∂s/∂T at constant v = cv/T); returns (p_int, h_int, v_int specific)
function _builtin_state(r::ClapeyronRefrigerant, ps, Ts, rv)
    vm_su = volume_pT(r, ps, Ts; phase = :vapor)
    s_su = s_Tv(r, Ts, vm_su)
    vm = vm_su / rv
    T = Ts * rv^(0.12 + zero(rv))                     # ≈ the isentropic temperature (κ ≈ 1.12)
    for _ in 1:6
        T -= (s_Tv(r, T, vm) - s_su) * T / cv_Tv(r, T, vm)
    end
    return (p = p_Tv(r, T, vm), h = h_Tv(r, T, vm), v = vm / r.M)
end
# any refrigerant: Newton in (p, T) on s(p, T) = s_su, ρ(p, T) = rv ρ_su (finite-difference
# Jacobian, relative steps 1e-6; generic in the number type)
function _builtin_state(r::AbstractRefrigerant, ps, Ts, rv)
    s_su, ρ_su = s_pT(r, ps, Ts; phase = :vapor), ρ_pT(r, ps, Ts; phase = :vapor)
    ρ_in = rv * ρ_su
    # start on the isentrope (vapour side) at the pressure of an ideal gas with κ ≈ 1.1
    p = ps * rv^(1.1 + zero(rv))
    T = _vapour_T_ps(r, p, s_su)
    for _ in 1:8
        f1, f2 = s_pT(r, p, T; phase = :vapor) - s_su, ρ_pT(r, p, T; phase = :vapor) / ρ_in - 1
        dp, dT = 1e-6 * p, 1e-6 * T
        a11 = (s_pT(r, p + dp, T; phase = :vapor) - s_su - f1) / dp
        a12 = (s_pT(r, p, T + dT; phase = :vapor) - s_su - f1) / dT
        a21 = (ρ_pT(r, p + dp, T; phase = :vapor) / ρ_in - 1 - f2) / dp
        a22 = (ρ_pT(r, p, T + dT; phase = :vapor) / ρ_in - 1 - f2) / dT
        det = a11 * a22 - a12 * a21
        p -= (a22 * f1 - a12 * f2) / det
        T = max(T - (a11 * f2 - a21 * f1) / det, T_dew(r, p) + 0.1)    # stay in the vapour
    end
    return (p = p, h = h_pT(r, p, T; phase = :vapor), v = 1 / ρ_in)
end

"""
    compressor_state(model, r, pe, Tsuc, Δp, pc, m) -> (; h_in, h_out, W)

Compressor at the evaporator outlet `(pe, Tsuc)`, suction pressure drop `Δp`, discharge pressure
`pc` and mass flow `m`: suction enthalpy `h_in`, discharge enthalpy `h_out` and electric power `W`.
Generic in the number type (inside the residuals).
"""
function compressor_state(model::ConstantEfficiency, r::AbstractRefrigerant, pe, Tsuc, Δp, pc, m)
    c = compression_state(r, pe, Tsuc, Δp, pc, model.ηis)
    return (h_in = c.h_in, h_out = c.h_out, W = m * (c.h_out - c.h_in) / (1 - model.ξ))
end
function compressor_state(model::ScrollCompressor, r::AbstractRefrigerant, pe, Tsuc, Δp, pc, m)
    su = _suction_state(r, pe, Tsuc, Δp)
    bi = _builtin_state(r, su.p, su.T, model.rv)
    w = (bi.h - su.h) + bi.v * (pc - bi.p)
    Wsh = (1 + model.α) * m * w + model.W0 * model.speed     # shaft (and motor) power
    return (h_in = su.h, h_out = su.h + (1 - model.ξ) * Wsh / m, W = Wsh / model.η_drive)
end

"""
    compressor_mass_flow(model::ScrollCompressor, r, pe, Tsuc, Δp, pc) -> m

Refrigerant mass flow of a compressor with its own displacement: `ρ_su Vs η_vol`.
"""
function compressor_mass_flow(model::ScrollCompressor, r::AbstractRefrigerant, pe, Tsuc, Δp, pc)
    su = _suction_state(r, pe, Tsuc, Δp)
    return ρ_pT(r, su.p, su.T; phase = :vapor) * model.Vs * model.speed * volumetric_efficiency(model, su.p, pc)
end

# mass-flow mode of the evaporator in a closed cycle with this compressor model (dispatch, so that
# the cycle type is inferred on every Julia version): the evaporator's `ρ_sup Vref`, or the port set
# by a compressor with its own displacement
cycle_mass_flow_mode(::CompressorModel) = ImposedMassFlow()
cycle_mass_flow_mode(::ScrollCompressor) = PortMassFlow()

"""
    Compressor(; refrigerant, ηis = nothing, ξ = 0.07, Δp_suction = 0.0, model = ConstantEfficiency(ηis; ξ))

Compressor of a closed cycle with an efficiency `model` ([`CompressorModel`](@ref)): by default a
constant isentropic efficiency `ηis` and envelope loss `ξ` ([`ConstantEfficiency`](@ref)), the
mass flow then being the evaporator's `ρ_sup Vref` (see B11); with a model that has its own
displacement ([`ScrollCompressor`](@ref)) the compressor sets the mass flow and
[`heatpump_cycle`](@ref) makes the evaporator take it from its port ([`PortMassFlow`](@ref)).
`Δp_suction`: an adiabatic suction pressure drop (see [`compressor_power`](@ref)).

- Ports: `p_suc`, `T_suc` (evaporator outlet), `m`, `pc` (condensing pressure) and `h_dis`
  (discharge enthalpy). Transforms from [`CyclePorts`](@ref).
- No internal unknowns; residual `h_dis − h_out(p_suc, T_suc, pc, m)` scaled by the latent heat, and
  for a model with a displacement `m − ρ_su Vs η_vol`, scaled by the design mass flow.

Power: [`compressor_power`](@ref)`(c::Compressor, p)`.
"""
struct Compressor{R <: AbstractRefrigerant, M <: CompressorModel, T <: Real} <: AbstractComponent
    refrigerant::R
    model::M
    Δp_suction::T
    mscale::T
    cycleports::CyclePorts{T}
end

function Compressor(; refrigerant, ηis = nothing, ξ = 0.07, Δp_suction = 0.0, model = nothing)
    model = something(model, ηis === nothing ? nothing : ConstantEfficiency(ηis; ξ = ξ))
    model === nothing && throw(ArgumentError("Compressor: give `ηis` or a `model`"))
    cp = CyclePorts(refrigerant)
    T = typeof(cp.pscale)
    return Compressor(refrigerant, model, T(Δp_suction), T(_mass_scale(model, refrigerant)), cp)
end
_mass_scale(::CompressorModel, r) = 1.0
_mass_scale(m::ScrollCompressor, r) = Float64(ρ_dew(r, _p_dew(r, 273.15)) * m.Vs)   # nominal speed

function ports(c::Compressor)
    cp = c.cycleports
    return (p_suc = cp.p, T_suc = Free(), m = cp.m, pc = cp.p, h_dis = cp.h)
end
residual_scales(c::Compressor) = _compressor_scales(c.model, c)
_compressor_scales(::CompressorModel, c) = (c.cycleports.hscale,)
_compressor_scales(::ScrollCompressor, c) = (c.cycleports.hscale, c.mscale)

_compressor_state(c::Compressor, p) = compressor_state(c.model, c.refrigerant, p.p_suc, p.T_suc, c.Δp_suction, p.pc, p.m)

function residuals!(r, c::Compressor, x, p)
    r[1] = p.h_dis - _compressor_state(c, p).h_out
    _compressor_mass_residual!(r, c.model, c, p)
    return nothing
end
_compressor_mass_residual!(r, ::CompressorModel, c, p) = nothing
_compressor_mass_residual!(r, model::ScrollCompressor, c, p) =
    (r[2] = p.m - compressor_mass_flow(model, c.refrigerant, p.p_suc, p.T_suc, c.Δp_suction, p.pc); nothing)

"""
    compressor_power(c::Compressor, p) -> W

Electric power of the compressor [W] at the port values `p` (e.g. from [`port_values`](@ref)):
`m (h_out − h_in)/(1 − ξ)` for [`ConstantEfficiency`](@ref), `(1 + α) m w + W0` for
[`ScrollCompressor`](@ref).
"""
compressor_power(c::Compressor, p) = _compressor_state(c, p).W
