"""
`PlateHeatExchanger` is a type that contains all the properties that describe plate heat exchangers

`A` total heat exchange surface area of the plate heat exchanger\\
`L` plate length\\
`W` plate width\\
`H` heat exchanger height\\
`np` number of plates\\
`ϕ` surface enlargement factor \\
`b` pressing depth\\
`β` chevron angle [°], measured from the main flow direction (Martin, Amalfi, Longo, manufacturers):
large β = "hard" plate (more heat transfer and friction); Wanniarachchi's angle is `90 − β`\\
"""
struct PlateHeatExchanger{T <: Number}
   A::T
   L::T
   W::T
   H::T
   np::Int
   ϕ::T
   b::T
   β::T
end

"""
    PlateHeatExchanger(; A, L, W, b = 0.002, ϕ = 1.189, β = 60.0)
    PlateHeatExchanger(A, L, W; b, ϕ, β)

Plate heat exchanger of total area `A` [m²] with plates of length `L` and width `W` [m], pressing depth
`b` [m], surface enlargement `ϕ` and chevron angle `β` [°]. The number of plates follows from the area.

`β` from the flow direction (60°: hard plate; before the convention was fixed, the plates were given
as `β = 30` in Wanniarachchi's sense, the same plate).
"""
function PlateHeatExchanger(A,L,W; b=0.002, ϕ=1.189, β = 60.)
    np =  round(Int, A/(L*W)/ϕ) + 2        # number of total plates, i.e. including the two "blind" plates on the side
    H = (np-1)/2 * b                     # total height of the secondary fluid channels 
    return PlateHeatExchanger(A,L,W,H,np,ϕ,b,β)
end
function PlateHeatExchanger(; A, L, W, b = 0.002, ϕ = 1.189, β = 60.)
    A, L, W, b, ϕ, β = promote(float(A), float(L), float(W), float(b), float(ϕ), float(β))
    return PlateHeatExchanger(A, L, W; b, ϕ, β)
end

"""
`h_platehex_wanniarachchi(V, platehex, properties)`

compute the convective heat transfer coefficient for a liquid flowing in a plate heat exchanger according to the correlation suggested by Wanniarachchi.

`V`                              volume flow rate, 
`T`                              temperature, 
`platehex::PlateHeatExchanger`   plate heat exchanger geometrical parameters, 
`properties`                     fluid properties, 

Wanniarachchi et al. (1995) measure the chevron angle from the direction perpendicular to the flow:
the correlation takes `90 − platehex.β` (`β` from the flow direction, see [`PlateHeatExchanger`](@ref)).
"""
function h_platehex_wanniarachchi(V, platehex::PlateHeatExchanger, fluidproperties)    
    
    (; W, H, b) = platehex     # not getfield.(Ref(platehex), fieldnames(...)): not inferred on Julia 1.10
    β = 90 - platehex.β            # Wanniarachchi's angle: from the perpendicular to the flow
    ρ, μ, λ, cp = fluidproperties

    us = V/(H*W)                  # speed of the secondary fluid 
    dh = 2*b                       # hydraulic diameter 

    Redh = ρ * us * dh / μ           # Reynolds

    Pr = cp * μ /  λ
    jNul = 3.65/(β^0.455 * Redh^0.339)
    jNut = 12.6/(β^1.142) * Redh^(0.642 + 0.00111*β)
    jNu  = (jNul^3 + jNut^3)^(1/3) 
    Nudh = jNu * Pr^(1/3) # * (μ/μw)^0.17 # I approximate this to 1 for simplicity
    h = Nudh*λ/dh

    return h #, Redh, us, np
end



# function platehex_wanniarachchi(V, T, platehex::PlateHeatExchanger, fluidproperties)    
    
#     A, L, H, np, ϕ, b, β = getfield.(Ref(platehex), fieldnames(PlateHeatExchanger))    
#     ρ, μ, λ, cp = fluidproperties.ρ(T), fluidproperties.μ(T), fluidproperties.λ(T), fluidproperties.cp(T)

#     us = V/(H*W)                  # speed of the secondary fluid 
#     dh = 2*b                       # hydraulic diameter 

#     Redh = ρ * us * dh / μ           # Reynolds
#     # @show Redh
#     Pr = cp * μ /  λ
#     jNul = 3.65/(β^0.455 * Redh^0.339)
#     jNut = 12.6/(β^1.142) * Redh^(0.642 + 0.00111*β)
#     jNu  = (jNul^3 + jNut^3)^(1/3) 
#     Nudh = jNu * Pr^(1/3) # * (μ/μw)^0.17 # I approximate this to 1 for simplicity
#     h = Nudh*λ/dh

#     return h, Redh, us, Pr, jNul, JNut, jNu, Nudh
# end



# getfield.(Ref(my_obj), fieldnames(MyStruct))
#platehex = PlateHeatExchanger(1.,0.2, 0.06)
# A, L, H, np, ϕ, b, β = getfield.(Ref(platehex), fieldnames(PlateHeatExchanger))
"""
    PlateHeatTransfer

Single-phase heat-transfer correlation of a plate heat exchanger channel (secondary fluid side).
Common interface: [`h_plate`](@ref)`(model, V, phx, (ρ, μ, λ, cp))`, the coefficient per unit of the
heat-transfer area `phx.A` (which includes the enlargement factor `ϕ`), from the volume flow `V`
through the channels of one side, the plate geometry and the fluid properties. Parameters of a
correlation (coefficients, validity range, conventions) are fields of its type. Models:
[`Wanniarachchi`](@ref) (default), [`MartinLeveque`](@ref), [`PowerLawNusselt`](@ref) (calibrated
fits, e.g. [`LongoWater`](@ref)). A new correlation: a subtype and an `h_plate` method.
"""
abstract type PlateHeatTransfer end

"Wanniarachchi et al. (1995), as [`h_platehex_wanniarachchi`](@ref) (the default)."
struct Wanniarachchi <: PlateHeatTransfer end

"""
    MartinLeveque(; c = 0.122, q = 0.374)

Martin (1996), generalized Lévêque equation (VDI Heat Atlas):
`Nu = c Pr^(1/3) (ξ Re² sin 2β)^q`, `d_h = 2b/ϕ`, `ξ` the friction factor of [`f_Martin`](@ref)
(heat transfer consistent with the pressure drop), viscosity correction neglected. Laminar and
turbulent, any chevron angle: the choice for the brine (Pr ≈ 60, Re ≈ 100).
"""
struct MartinLeveque{T <: Real} <: PlateHeatTransfer
    c::T
    q::T
end
MartinLeveque(; c = 0.122, q = 0.374) = MartinLeveque(promote(float(c), float(q))...)

"""
    PowerLawNusselt(C, m, n; Re_range = (0, Inf))

Calibrated power law of a specific plate (modified Wilson plot, as Longo and co-workers):
`Nu = C Re^m Pr^n`, `d_h = 2b`, `Re = G d_h/μ` from the channel mass flux `G = ρV/(W b N_c)`, the
coefficient referred to the projected plate area `L W` (divided by `ϕ` here, for the area `phx.A`).
`Re_range`: the range of the fit (documentation and [`plate_reynolds`](@ref) checks; not enforced).
"""
struct PowerLawNusselt{T <: Real} <: PlateHeatTransfer
    C::T
    m::T
    n::T
    Re_range::Tuple{T, T}
end
PowerLawNusselt(C, m, n; Re_range = (0.0, Inf)) = PowerLawNusselt(promote(float.((C, m, n))...)..., float.(Re_range))

"""
    LongoWater() -> PowerLawNusselt

Water-side calibration of Longo's brazed plate heat exchanger (Longo & Gasparella 2007, Longo 2010,
2012: L = 278 mm, W = 72 mm, β = 65°, b = 2 mm, ϕ = 1.24): `Nu = 0.277 Re^0.766 Pr^0.333`,
`200 < Re < 1200`, `5 < Pr < 10`. For that plate ([`longo_plate`](@ref), the plate of the
refrigerant correlations `LongoJH`) and water.
"""
LongoWater() = PowerLawNusselt(0.277, 0.766, 0.333; Re_range = (200.0, 1200.0))

"""
    h_plate(model::PlateHeatTransfer, V, phx::PlateHeatExchanger, (ρ, μ, λ, cp)) -> h

Heat-transfer coefficient [W/(m² K)] of the volume flow `V` through the channels of one side of `phx`.
"""
h_plate(::Wanniarachchi, V, phx::PlateHeatExchanger, props) = h_platehex_wanniarachchi(V, phx, props)

function h_plate(model::MartinLeveque, V, phx::PlateHeatExchanger, props)
    ρ, μ, λ, cp = props
    dh = 2phx.b / phx.ϕ
    Re = plate_reynolds(V, phx, ρ, μ) / phx.ϕ           # on d_h = 2b/ϕ
    ξ = f_Martin(Re, phx.β)
    Nu = model.c * (cp * μ / λ)^(1/3) * (ξ * Re^2 * sind(2phx.β))^model.q
    return Nu * λ / dh
end

function h_plate(model::PowerLawNusselt, V, phx::PlateHeatExchanger, props)
    ρ, μ, λ, cp = props
    Re = plate_reynolds(V, phx, ρ, μ)
    return model.C * Re^model.m * (cp * μ / λ)^model.n * λ / (2phx.b) / phx.ϕ
end

"Reynolds number `ρ v 2b/μ` of the volume flow `V` in the channels of one side (`d_h = 2b`, as [`PowerLawNusselt`](@ref))."
plate_reynolds(V, phx::PlateHeatExchanger, ρ, μ) = ρ * V / (phx.W * phx.b * (phx.np - 1) / 2) * 2phx.b / μ

"""
    longo_plate(np) -> PlateHeatExchanger

Longo's brazed plate heat exchanger plate (L = 278 mm flow length, W = 72 mm, b = 2 mm, ϕ = 1.24,
β = 65°) with `np` plates: the plate of the refrigerant correlations (`LongoJH`, Longo 2010/2012).
"""
longo_plate(np::Integer) = PlateHeatExchanger((np - 2) * 0.278 * 0.072 * 1.24, 0.278, 0.072; b = 0.002, ϕ = 1.24, β = 65.0)
