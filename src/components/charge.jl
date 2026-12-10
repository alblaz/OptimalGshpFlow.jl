#=
Refrigerant inventory of the closed cycle (heat pump item 7) and the charge as an input (7b): the
mass each part holds, shared by the post-processing (`refrigerant_charge`) and the residuals of a
cycle whose charge is given (`ChargeBalance`; evaporator and condenser with a `ChargeModel` report
their mass on a port `M`).
=#

# evaporator: two-phase zone (inlet quality → 1), superheat zone (vapour at the mean of the dew
# point and the outlet densities), ports (inlet at the inlet quality, outlet vapour)
function _evaporator_charge(c::Evaporator, xs, pe, hei, T_suc, m, void::VoidFraction, ports::PlatePorts)
    r, phx = c.refrigerant, c.plateheatexchanger
    hl, hv = h_bubble(r, pe), h_dew(r, pe)
    x_in = (hei - hl) / (hv - hl)
    V, Vp = channel_volume(phx), port_volume(ports, phx)
    G = channel_mass_flux(phx, m)
    ρ_suc = ρ_pT(r, pe, T_suc; phase = :vapor)
    return (twophase = xs * V * twophase_density(void, r, pe, x_in, one(x_in), G),
            superheat = (1 - xs) * V * (ρ_dew(r, pe) + ρ_suc) / 2,
            ports = Vp * (twophase_density(void, r, pe, x_in, x_in, G) + ρ_suc))
end

# condenser: desuperheating (vapour, mean of discharge and dew densities), condensation (quality
# 1 → x_out), subcooling (liquid), ports (inlet vapour, outlet at x_out: liquid unless flash gas)
function _condenser_charge(c::Condenser, xd, ysub, x_out, pc, h_in, m, void::VoidFraction, ports::PlatePorts)
    r, phx = c.refrigerant, c.plateheatexchanger
    V, Vp = channel_volume(phx), port_volume(ports, phx)
    G = channel_mass_flux(phx, m)
    ρ_dis = ρ_pT(r, pc, vapour_T_ph(r, pc, h_in); phase = :vapor)
    ρ_out = twophase_density(void, r, pc, x_out, x_out, G)
    return (desuperheat = xd * V * (ρ_dis + ρ_dew(r, pc)) / 2,
            condensation = (1 - xd) * (1 - ysub) * V * twophase_density(void, r, pc, one(xd), x_out, G),
            subcooling = (1 - xd) * ysub * V * ρ_bubble(r, pc),
            ports = Vp * (ρ_dis + ρ_out))
end

# lines and compressor from the cycle nodes; the liquid line at the quality of h_liq (flash gas
# with an undercharge, else liquid: positive part smoothed)
function _lines_charge(r, pc, p_suc, T_suc, m, h_dis, h_liq, void::VoidFraction, piping::Piping, compressor::CompressorCharge)
    hb, hd = h_bubble(r, pc), h_dew(r, pc)
    x_liq = _smoothplus((h_liq - hb) / (hd - hb), 1e-4)
    hl_e, hv_e = h_bubble(r, p_suc), h_dew(r, p_suc)
    x_in = (h_liq - hl_e) / (hv_e - hl_e)
    ρ_suc = ρ_pT(r, p_suc, T_suc; phase = :vapor)
    ρ_dis = ρ_pT(r, pc, vapour_T_ph(r, pc, h_dis); phase = :vapor)
    lq, tp = piping.liquid, piping.twophase
    lines = (liquid = (line_volume(lq) + piping.V_extra) * twophase_density(void, r, pc, x_liq, x_liq, line_mass_flux(lq, m)),
             twophase = line_volume(tp) * twophase_density(void, r, p_suc, x_in, x_in, line_mass_flux(tp, m)),
             suction = line_volume(piping.suction) * ρ_suc,
             discharge = line_volume(piping.discharge) * ρ_dis)
    return (lines = lines, compressor = (shell = compressor.V_shell * ρ_suc, oil = dissolved_mass(compressor.oil)))
end

"""
    held_charge(c::Evaporator, x, p, model::ChargeModel)
    held_charge(c::Condenser, x, p, model::ChargeModel)

Refrigerant mass [kg] in the channels and ports of a cycle evaporator or condenser at its internal
unknowns `x` and ports `p` (the inventory of [`refrigerant_charge`](@ref)).
"""
held_charge(c::Evaporator, x, p, model::ChargeModel) =
    sum(_evaporator_charge(c, x.xs, p.p_suc, p.hei, p.T_suc, p.m, model.void, model.ports))
held_charge(c::Condenser, x, p, model::ChargeModel) = held_charge(c, x, p, _condenser_zones(c, x, p), model)
held_charge(c::Condenser, x, p, z, model::ChargeModel) =
    sum(_condenser_charge(c, x.xd, z.ysub, z.x_out, p.pc, p.h_in, p.m, model.void, model.ports))

"""
    ChargeBalance(; refrigerant, M, model = ChargeModel(), piping = Piping(), compressor = CompressorCharge())

The refrigerant charge `M` [kg] as an input of a closed cycle (`heatpump_cycle(…; charge)`): one
residual, `M_e + M_c + lines + compressor − M` (scaled by `M`), with the masses held by the
evaporator and the condenser on the nodes `M_e`, `M_c` (their ports `M`, [`ChargeModel`](@ref)),
and the lines ([`Piping`](@ref)) and compressor ([`CompressorCharge`](@ref)) from the cycle nodes.
The condenser outlet state follows ([`with_charge`](@ref)): subcooling, or flash gas when the
charge is short.
"""
struct ChargeBalance{R <: AbstractRefrigerant, T <: Real, C <: ChargeModel, P <: Piping, K <: CompressorCharge} <: AbstractComponent
    refrigerant::R
    M::T
    model::C
    piping::P
    compressor::K
    cycleports::CyclePorts{T}
end
function ChargeBalance(; refrigerant, M, model::ChargeModel = ChargeModel(), piping::Piping = Piping(),
                       compressor::CompressorCharge = CompressorCharge())
    cp = CyclePorts(refrigerant)
    return ChargeBalance(refrigerant, convert(typeof(cp.pscale), M), model, piping, compressor, cp)
end
unknowns(::ChargeBalance) = (;)
function ports(b::ChargeBalance)
    cp = b.cycleports
    return (M_e = Free(), M_c = Free(), pc = cp.p, p_suc = cp.p, T_suc = Free(), m = cp.m, h_dis = cp.h, h_liq = cp.h)
end
residual_scales(b::ChargeBalance) = (b.M,)
function residuals!(r, b::ChargeBalance, x, p)
    lc = _lines_charge(b.refrigerant, p.pc, p.p_suc, p.T_suc, p.m, p.h_dis, p.h_liq, b.model.void, b.piping, b.compressor)
    r[1] = p.M_e + p.M_c + sum(lc.lines) + sum(lc.compressor) - b.M
    return nothing
end

"""
    refrigerant_charge(S, u; void = RouhaniAxelsson(), ports = PlatePorts(), piping = Piping(),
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
function refrigerant_charge(S, u; void::VoidFraction = RouhaniAxelsson(), ports::PlatePorts = PlatePorts(),
                            piping::Piping = Piping(), compressor::CompressorCharge = CompressorCharge())
    (; evaporator, condenser) = S.components
    r = evaporator.refrigerant
    ph = physical(S, u)
    n = ph.nodes
    ev = _evaporator_charge(evaporator, ph.evaporator.xs, n.p_suc, n.h_liq, n.T_suc, n.m, void, ports)
    z = _condenser_zones(condenser, ph.condenser, port_values(S, u, :condenser))
    cd = _condenser_charge(condenser, ph.condenser.xd, z.ysub, z.x_out, n.pc, n.h_dis, n.m, void, ports)
    lc = _lines_charge(r, n.pc, n.p_suc, n.T_suc, n.m, n.h_dis, n.h_liq, void, piping, compressor)
    total = sum(ev) + sum(cd) + sum(lc.lines) + sum(lc.compressor)
    ephx, cphx = evaporator.plateheatexchanger, condenser.plateheatexchanger
    return (evaporator = (ev..., volume = channel_volume(ephx) + 2port_volume(ports, ephx)),
            condenser = (cd..., volume = channel_volume(cphx) + 2port_volume(ports, cphx)),
            lines = lc.lines, compressor = lc.compressor, total = total)
end
