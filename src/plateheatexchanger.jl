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
Constructor 
===========

PlateHeatExchanger(A,L,W; b=0.002, ϕ=1.189, β = 60.)

`β` from the flow direction (60°: hard plate; before the convention was fixed, the plates were given
as `β = 30` in Wanniarachchi's sense, the same plate).
"""
function PlateHeatExchanger(A,L,W; b=0.002, ϕ=1.189, β = 60.)
    np =  round(Int, A/(L*W)/ϕ) + 2        # number of total plates, i.e. including the two "blind" plates on the side
    H = (np-1)/2 * b                     # total height of the secondary fluid channels 
    return PlateHeatExchanger(A,L,W,H,np,ϕ,b,β)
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