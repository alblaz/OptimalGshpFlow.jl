#=
Refrigerant inventory of the closed cycle (heat pump item 7) and the charge as an input (7b): the
mass each part holds, shared by the post-processing (`refrigerant_charge`) and the residuals of a
cycle whose charge is given (`ChargeBalance`; evaporator and condenser with a `ChargeModel` report
their mass on a port `M`).
=#

# evaporator side, all at its states: two-phase zone (inlet quality → 1), superheat zone (vapour at
# the mean of the dew point and outlet densities), ports (inlet at the inlet quality, outlet
# vapour), the two-phase line (valve → evaporator) and the suction line, the compressor shell gas
# (low-side scroll, suction state). Saturation properties once (`saturation_props`).
function _evaporator_inventory(c::Evaporator, xs, pe, hei, T_suc, m, model::ChargeModel)
    r, phx, void, piping = c.refrigerant, c.plateheatexchanger, model.void, model.piping
    sat = saturation_props(void, r, pe)
    hl, hv = h_bubble(r, pe), h_dew(r, pe)
    x_in = (hei - hl) / (hv - hl)
    V, Vp = channel_volume(phx), port_volume(model.ports, phx)
    G = channel_mass_flux(phx, m)
    ρ_suc = ρ_pT(r, pe, T_suc; phase = :vapor)
    tp = piping.twophase
    fl = plate_flow(phx, 1)                             # evaporation upward (inlet at the bottom)
    Gp, pfl = port_flow(model.ports, m)                 # port columns: horizontal
    hx = (twophase = xs * V * twophase_density(void, sat, x_in, one(x_in), G, fl),
          superheat = (1 - xs) * V * (sat[2] + ρ_suc) / 2,
          ports = Vp * (twophase_density(void, sat, x_in, x_in, Gp, pfl) + ρ_suc))
    lines = (twophase = line_volume(tp) * twophase_density(void, sat, x_in, x_in, line_mass_flux(tp, m), line_flow(tp)),
             suction = line_volume(piping.suction) * ρ_suc)
    oil = dissolved_mass(model.compressor.oil, r, pe, T_suc)           # oil at the suction state
    return (hx = hx, lines = lines, shell = model.compressor.V_shell * ρ_suc, oil = oil)
end

# condenser side, from its zone quantities `z` (discharge temperature, outlet quality, subcooling
# area): desuperheating (vapour, mean of discharge and dew densities), condensation (quality
# 1 → x_out), subcooling (liquid), ports (inlet vapour, outlet at x_out), the discharge line and
# the liquid line (at x_out: flash gas when short of charge, else liquid)
function _condenser_inventory(c::Condenser, xd, z, pc, m, model::ChargeModel)
    r, phx, void, piping = c.refrigerant, c.plateheatexchanger, model.void, model.piping
    sat = saturation_props(void, r, pc)
    V, Vp = channel_volume(phx), port_volume(model.ports, phx)
    G = channel_mass_flux(phx, m)
    ρ_dis = ρ_pT(r, pc, z.Tdis; phase = :vapor)
    fl = plate_flow(phx, -1)                            # condensation downward (vapour in at the top)
    ρ_out = twophase_density(void, sat, z.x_out, z.x_out, port_flow(model.ports, m)...)   # port columns: horizontal
    lq = piping.liquid
    hx = (desuperheat = xd * V * (ρ_dis + sat[2]) / 2,
          condensation = (1 - xd) * (1 - z.ysub) * V * twophase_density(void, sat, one(xd), z.x_out, G, fl),
          subcooling = (1 - xd) * z.ysub * V * sat[1],
          ports = Vp * (ρ_dis + ρ_out))
    lines = (liquid = (line_volume(lq) + piping.V_extra) * twophase_density(void, sat, z.x_out, z.x_out, line_mass_flux(lq, m), line_flow(lq)),
             discharge = line_volume(piping.discharge) * ρ_dis)
    return (hx = hx, lines = lines)
end

"""
    held_charge(c::Evaporator, x, p, model::ChargeModel)
    held_charge(c::Condenser, x, p, model::ChargeModel)

Refrigerant mass [kg] a cycle evaporator or condenser reports when the charge is an input, at its
internal unknowns `x` and ports `p`: its channels and ports, with the evaporator the two-phase and
suction lines, the compressor shell gas and the refrigerant dissolved in the oil (at the suction
state, [`dissolved_mass`](@ref)), with the condenser the discharge and liquid lines (the parts at
their states: no property evaluated twice).
"""
function held_charge(c::Evaporator, x, p, model::ChargeModel)
    e = _evaporator_inventory(c, x.xs, p.p_suc, p.hei, p.T_suc, p.m, model)
    return sum(e.hx) + sum(e.lines) + e.shell + e.oil
end
held_charge(c::Condenser, x, p, model::ChargeModel) = held_charge(c, x, p, _condenser_zones(c, x, p), model)
function held_charge(c::Condenser, x, p, z, model::ChargeModel)
    k = _condenser_inventory(c, x.xd, z, p.pc, p.m, model)
    return sum(k.hx) + sum(k.lines)
end

"""
    ChargeBalance(; refrigerant, M, model = ChargeModel())

The refrigerant charge `M` [kg] as an input of a closed cycle (`heatpump_cycle(…; charge)`): one
residual, `M_e + M_c − M` (scaled by `M`), with the masses reported by the evaporator and the
condenser on the nodes `M_e`, `M_c` ([`held_charge`](@ref): channels, ports, lines, shell gas, the
refrigerant dissolved in the oil with the evaporator). The condenser outlet state follows
([`with_charge`](@ref)): subcooling, or flash gas when the charge is short.
"""
struct ChargeBalance{R <: AbstractRefrigerant, T <: Real, C <: ChargeModel} <: AbstractComponent
    refrigerant::R
    M::T
    model::C
end
ChargeBalance(; refrigerant, M, model::ChargeModel = ChargeModel()) = ChargeBalance(refrigerant, float(M), model)
unknowns(::ChargeBalance) = (;)
ports(::ChargeBalance) = (M_e = Free(), M_c = Free())
residual_scales(b::ChargeBalance) = (b.M,)
function residuals!(r, b::ChargeBalance, x, p)
    r[1] = p.M_e + p.M_c - b.M
    return nothing
end

"""
    refrigerant_charge(S, u; void = BhagwatGhajar(), ports = PlatePorts(), piping = Piping(),
                       compressor = CompressorCharge()) -> NamedTuple

Refrigerant mass [kg] of a solved closed cycle `S` ([`heatpump_cycle`](@ref)) at `u`, by part:
- `evaporator`: `twophase` (quality from the inlet to 1), `superheat` (vapour at the mean of the dew
  point and the outlet), `ports` (inlet two-phase at the inlet quality, outlet vapour), `volume`;
- `condenser`: `desuperheat` (vapour at the mean of discharge and dew densities), `condensation`
  (quality 1 → the outlet quality: 0, or flash gas with the charge as an input), `subcooling`
  (liquid), `ports` (inlet vapour, outlet), `volume`;
- `lines`: `liquid` (with `V_extra`; two-phase if the condenser lets flash gas through), `twophase`,
  `suction`, `discharge`;
- `compressor`: `shell` (gas at the suction state), `oil` (dissolved);
- `total`.
Zone lengths from the solution (area fractions, uniform channels); two-phase densities from
[`twophase_density`](@ref) with `void` at the channel (or line) mass flux. For a cycle with a
[`ChargeBalance`](@ref), pass its model and parts to reproduce its charge.
"""
function refrigerant_charge(S, u; void::VoidFraction = BhagwatGhajar(), ports::PlatePorts = PlatePorts(),
                            piping::Piping = Piping(), compressor::CompressorCharge = CompressorCharge())
    (; evaporator, condenser) = S.components
    model = ChargeModel(void = void, ports = ports, piping = piping, compressor = compressor)
    ph = physical(S, u)
    n = ph.nodes
    e = _evaporator_inventory(evaporator, ph.evaporator.xs, n.p_suc, n.h_liq, n.T_suc, n.m, model)
    z = _condenser_zones(condenser, ph.condenser, port_values(S, u, :condenser))
    k = _condenser_inventory(condenser, ph.condenser.xd, z, n.pc, n.m, model)
    lines = (liquid = k.lines.liquid, twophase = e.lines.twophase, suction = e.lines.suction, discharge = k.lines.discharge)
    cp = (shell = e.shell, oil = e.oil)
    total = sum(e.hx) + sum(k.hx) + sum(lines) + sum(cp)
    ephx, cphx = evaporator.plateheatexchanger, condenser.plateheatexchanger
    return (evaporator = (e.hx..., volume = channel_volume(ephx) + 2port_volume(ports, ephx)),
            condenser = (k.hx..., volume = channel_volume(cphx) + 2port_volume(ports, cphx)),
            lines = lines, compressor = cp, total = total)
end
