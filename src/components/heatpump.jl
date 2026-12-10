#=
Closed heat-pump cycle (step 9d): evaporator, compressor, condenser and borehole as one
`ComponentSystem`, with the standard node names, and an initial guess from a few temperatures.
=#

"""
    heatpump_cycle(; evaporator, compressor, condenser, borehole, Tb, Tw_in, valve = nothing) -> ComponentSystem

Closed cycle: a cycle [`Evaporator`](@ref) (`hei = nothing`), a [`Compressor`](@ref), a
[`Condenser`](@ref) and a [`BoreholeHX`](@ref), all for the same refrigerant. The expansion valve is
isenthalpic: the condenser outlet and the evaporator inlet share the node `h_liq`. Without a
`valve` the superheat is the evaporator's `ΔTsup` (a perfect superheat control); with an
[`ExpansionValve`](@ref) the superheat is an unknown of the evaporator (`ValveSuperheat`) set by the
valve's flow and control (component `valve`, on the nodes `pc`, `p_suc`, `T_suc`, `m`).

Nodes: `T_cold`, `T_warm` (brine), `Tb` (borehole wall, fixed; not the undisturbed ground `Tg`), `p_suc`, `T_suc` (evaporator outlet), `m`
(refrigerant mass flow), `pc` (condensing pressure), `h_dis` (discharge enthalpy), `h_liq`
(liquid line), `Tw_in` (fixed), `Tw_out` (water). Guess with [`heatpump_guess`](@ref); change the
borehole wall or water temperature with [`set_fixed`](@ref).
"""
function heatpump_cycle(; evaporator::Evaporator, compressor::Compressor, condenser::Condenser, borehole::BoreholeHX,
                        Tb, Tw_in, valve::Union{Nothing, ExpansionValve} = nothing)
    evaporator.hei === nothing ||
        throw(ArgumentError("heatpump_cycle: the evaporator needs `hei = nothing` (inlet enthalpy from the condenser)"))
    # a compressor with its own displacement sets the mass flow: the evaporator takes it from its port
    evaporator = with_mass_flow(evaporator, cycle_mass_flow_mode(compressor.model))
    return _heatpump_cycle(valve, evaporator, compressor, condenser, borehole, Tb, Tw_in)
end

function _heatpump_cycle(::Nothing, evaporator, compressor, condenser, borehole, Tb, Tw_in)
    sys = ComponentSystem((evaporator = evaporator, compressor = compressor, condenser = condenser, borehole = borehole);
        nodes = (T_cold = (:evaporator => :Ts_out, :borehole => :Tin),
                 T_warm = (:evaporator => :Ts_in, :borehole => :Tout),
                 Tb = (:borehole => :Tb,),
                 p_suc = (:evaporator => :p_suc, :compressor => :p_suc),
                 T_suc = (:evaporator => :T_suc, :compressor => :T_suc),
                 m = (:evaporator => :m, :compressor => :m, :condenser => :m),
                 pc = (:compressor => :pc, :condenser => :pc),
                 h_dis = (:compressor => :h_dis, :condenser => :h_in),
                 h_liq = (:condenser => :h_out, :evaporator => :hei),
                 Tw_in = (:condenser => :Tw_in,),
                 Tw_out = (:condenser => :Tw_out,)),
        fixed = (Tb = Tb, Tw_in = Tw_in))
    # node transforms by field access, in the node order above: concrete on every Julia version.
    # ComponentSystem looks them up by port name, which is concrete only if the literal `nodes` is
    # constant-propagated (not on Julia 1.10: abstract system type, everything solved with it
    # inferred on it, Clapeyron included)
    pe, pk, pd, pb = ports(evaporator), ports(compressor), ports(condenser), ports(borehole)
    return _with_nodetransforms(sys, (pe.Ts_out, pe.Ts_in, pb.Tb, pe.p_suc, pe.T_suc, pe.m, pk.pc, pk.h_dis, pd.h_out,
                                      pd.Tw_in, pd.Tw_out))
end

function _heatpump_cycle(valve::ExpansionValve, evaporator, compressor, condenser, borehole, Tb, Tw_in)
    evaporator = with_superheat(evaporator, ValveSuperheat())
    sys = ComponentSystem((evaporator = evaporator, compressor = compressor, condenser = condenser, borehole = borehole,
                           valve = valve);
        nodes = (T_cold = (:evaporator => :Ts_out, :borehole => :Tin),
                 T_warm = (:evaporator => :Ts_in, :borehole => :Tout),
                 Tb = (:borehole => :Tb,),
                 p_suc = (:evaporator => :p_suc, :compressor => :p_suc, :valve => :p_suc),
                 T_suc = (:evaporator => :T_suc, :compressor => :T_suc, :valve => :T_suc),
                 m = (:evaporator => :m, :compressor => :m, :condenser => :m, :valve => :m),
                 pc = (:compressor => :pc, :condenser => :pc, :valve => :pc),
                 h_dis = (:compressor => :h_dis, :condenser => :h_in),
                 h_liq = (:condenser => :h_out, :evaporator => :hei),
                 Tw_in = (:condenser => :Tw_in,),
                 Tw_out = (:condenser => :Tw_out,)),
        fixed = (Tb = Tb, Tw_in = Tw_in))
    pe, pk, pd, pb = ports(evaporator), ports(compressor), ports(condenser), ports(borehole)
    return _with_nodetransforms(sys, (pe.Ts_out, pe.Ts_in, pb.Tb, pe.p_suc, pe.T_suc, pe.m, pk.pc, pk.h_dis, pd.h_out,
                                      pd.Tw_in, pd.Tw_out))
end

"""
    heatpump_guess(sys; Te, Tc, T_cold, T_warm, Tw_out, ΔTsup = evaporator.ΔTsup, y = 0.6) -> u0

Initial guess of a [`heatpump_cycle`](@ref) from the dew temperatures of evaporation `Te` and
condensation `Tc`, and the brine and water temperatures: the refrigerant states, mass flow and
zone duties follow from the cycle (compression at the guessed pressures, saturated liquid). With a
valve: the superheat `ΔTsup` and the opening `y` of an electronic valve.
"""
function heatpump_guess(sys::ComponentSystem; Te, Tc, T_cold, T_warm, Tw_out, ΔTsup = sys.components.evaporator.ΔTsup, y = 0.6)
    (; evaporator, compressor, condenser) = sys.components
    r = evaporator.refrigerant
    pe, pc = _p_dew(r, Te), _p_dew(r, Tc)
    Tsuc = Te + ΔTsup
    m = _guess_mass_flow(compressor.model, r, pe, Tsuc, compressor.Δp_suction, pc, evaporator.Vref)
    h_dis = compressor_state(compressor.model, r, pe, Tsuc, compressor.Δp_suction, pc, m).h_out
    hb, hd = h_bubble(r, pc), h_dew(r, pc)
    h_liq = _outlet_enthalpy(condenser.ΔTsub, r, pc, hb)
    Qe, Qsup = m * (h_dew(r, pe) - h_liq), m * (h_pT(r, pe, Tsuc; phase = :vapor) - h_dew(r, pe))
    Qd, Qc, Qs = m * (h_dis - hd), m * (hd - hb), m * (hb - h_liq)
    Tw_in = sys.nodefixed[findfirst(==(:Tw_in), _nodenames(sys))]
    Q1 = Qd + Qc + Qs
    return initial_guess(sys;
        evaporator = (Te = Te, Qe = Qe, Qsup = Qsup, Ts_m = T_warm - (T_warm - T_cold) * Qsup / (Qe + Qsup), ΔTsup = ΔTsup),
        _valve_guess_kw(sys.components, y)...,
        condenser = (Qd = Qd, Qc = Qc, Tw_m = Tw_out - (Tw_out - Tw_in) * Qd / Q1,
                     _subcooling_cycle_guess(condenser.ΔTsub, Qs, Tw_in + (Tw_out - Tw_in) * Qs / Q1)...),
        nodes = (T_cold = T_cold, T_warm = T_warm, p_suc = pe, T_suc = Tsuc, m = m, pc = pc, h_dis = h_dis,
                 h_liq = h_liq, Tw_out = Tw_out))
end

_valve_guess_kw(components, y) = haskey(components, :valve) ? (valve = (y = y,),) : (;)
_guess_mass_flow(::CompressorModel, r, pe, Tsuc, Δp, pc, Vref) = ρ_pT(r, pe, Tsuc; phase = :vapor) * Vref
_guess_mass_flow(model::ScrollCompressor, r, pe, Tsuc, Δp, pc, Vref) = compressor_mass_flow(model, r, pe, Tsuc, Δp, pc)
_subcooling_cycle_guess(::Nothing, Qs, Tw_s) = (;)
_subcooling_cycle_guess(::Real, Qs, Tw_s) = (Qs = Qs, Tw_s = Tw_s)
