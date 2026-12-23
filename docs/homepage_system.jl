# The heat pump of the home page (docs/src/index.md), solved: included by the @setup blocks of the other pages.
using OptimalGshpFlow, NonlinearSolve
r290 = ClapeyronRefrigerant("R290")
brine = SecondaryFluid(range(258.15, 303.15, length = 40), "INCOMP::MEA-28%")
water = SecondaryFluid(range(278.15, 343.15, length = 40), "Water")
ev = EvaporatorDesign(Q = 6000.0, Te = 273.15, Tc = 310.15, refrigerant = "R290", secondaryfluid = brine)
cd = CondenserDesign(Q = 7500.0, Tc = 310.15, Tw_in = 303.15, Tw_out = 308.15, secondaryfluid = water, U = 1100.0)
evaporator = Evaporator(refrigerant = r290, secondaryfluid = brine,
    plateheatexchanger = PlateHeatExchanger(A = ev.A, L = 0.5, W = 0.15),
    hei = nothing, hei_nominal = ev.hei, Vs = ev.Vs, Vref = ev.Vref, ΔTsup = 3.5)
compressor = Compressor(refrigerant = r290, ηis = 0.7)
condenser = Condenser(refrigerant = r290, secondaryfluid = water,
    plateheatexchanger = PlateHeatExchanger(A = cd.A, L = 0.5, W = 0.15), Vs = cd.Vs, Qscale = 7500.0)
borehole = BoreholeHX(borehole = SingleUPipeBorehole(H = 200.0, D = 4.0, λg = 3.0,
    pipe_position = ((0.04, 0.0), (-0.04, 0.0))), secondaryfluid = brine, Vs = ev.Vs, λground = 3.0)
system = heatpump_cycle(; evaporator, compressor, condenser, borehole, Tb = 281.15, Tw_in = 303.15)
u0 = heatpump_guess(system; Te = 273.15, Tc = 310.15, T_cold = 275.0, T_warm = 278.0, Tw_out = 308.15)
sol = solve(NonlinearProblem(system, u0), TrustRegion(); abstol = 1e-9)
@assert NonlinearSolve.SciMLBase.successful_retcode(sol) && isempty(validity_issues(system, sol.u))
