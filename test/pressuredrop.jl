# Pipe pressure drop: no jump at the laminar-turbulent transition (it showed up as a 40 % drop of
# the pump power in the optimal-flow study when the borehole Re crossed 2300).
@testset "pressure drop: laminar-turbulent continuity" begin
    δ = 1e-6
    for Rec in (2300., 4000.)
        @test OptimalGshpFlow.fDarcy(Rec - δ) ≈ OptimalGshpFlow.fDarcy(Rec + δ) rtol = 1e-6
    end
    # unchanged regimes: laminar Hagen-Poiseuille and the turbulent smooth-pipe fit
    @test OptimalGshpFlow.fDarcy(1500.) == 64 / 1500
    @test OptimalGshpFlow.fDarcy(2e4) ≈ (1 / (0.838 * OptimalGshpFlow.lambertw(0.629 * 2e4)))^2

    # pressure drop continuous in the flow rate across Re = 2300
    sf = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    H, D, T = 400., 0.04 * (1 - 1/17), 268.15
    V(Re) = Re * sf.μ(T) / sf.ρ(T) * π * D / 4
    @test pressure_drop(H, V(2300. - δ), D, sf, T) ≈ pressure_drop(H, V(2300. + δ), D, sf, T) rtol = 1e-6
    @test pumping_power(0.3, H, V(2300. - δ), D, sf, T) ≈ pumping_power(0.3, H, V(2300. + δ), D, sf, T) rtol = 1e-6

    # ForwardDiff Duals pass through (number-type generic)
    @test OptimalGshpFlow.ForwardDiff.derivative(OptimalGshpFlow.fDarcy, 3000.) ≈
          (OptimalGshpFlow.fDarcy(4000.) - 64 / 2300) / 1700
end

# The original sharp switch is still available, and the choice reaches pressure_drop / pumping_power.
@testset "pressure drop: transition models" begin
    fD = OptimalGshpFlow.fDarcy
    fturb(Re) = (1 / (0.838 * OptimalGshpFlow.lambertw(0.629 * Re)))^2
    for Re in (1500., 2299., 2300., 3000., 3999., 4000., 2e4)
        @test fD(Re, SharpTransition()) == (Re < 2300 ? 64 / Re : fturb(Re))
        @test fD(Re) == fD(Re, GnielinskiTransition()) == fD(Re, SmoothTransition())
        Re ≥ 4000 && @test fD(Re) == fturb(Re)
    end
    @test fD(2300. + 1e-6, SharpTransition()) > 1.6 * fD(2300. - 1e-6, SharpTransition())

    sf = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    H, D, T = 400., 0.04 * (1 - 1/17), 268.15
    V3000 = 3000. * sf.μ(T) / sf.ρ(T) * π * D / 4                 # Re = 3000
    @test pressure_drop(H, V3000, D, sf, T; transition = SharpTransition()) > pressure_drop(H, V3000, D, sf, T)
    @test pumping_power(0.3, H, V3000, D, sf, T; transition = SharpTransition()) ≈
          pressure_drop(H, V3000, D, sf, T; transition = SharpTransition()) * V3000 / 0.3
end

# Pressure drop and pumping power of solved components (secondary-fluid loop)
@testset "pressure drop and pumping power of solutions" begin
    sf  = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    phx = PlateHeatExchanger(1.5, 0.5, 0.15)
    bh  = SingleUPipeBorehole(H = 200., D = 4., rpi = 0.0188)
    V   = 4e-4
    hx(Q, Thh, Thl) = HeatExchangerSolution(Q, Thh, Thl, 270., 268., 1e3, 1e3, V, 1e-4, 1e3, 1e3, 300., 0.6, 1.0)
    es  = OptimalGshpFlow.EvaporatorSolution(phx, 0.9, hx(5e3, 275., 272.), hx(300., 276., 275.))
    bs  = BoreholeSolution(bh, 3., 272., 276., 281.15, V, 1.5e3, 6e3, 0.1)
    Δp_e = pressure_drop_evap(V, phx, sf, (276. + 272.)/2)
    Δp_b = pressure_drop(400., V, 0.0376, sf, 274.; transition = bh.transition)
    @test pressure_drop(es, sf) == Δp_e
    @test pressure_drop(bs, sf) ≈ Δp_b
    @test pumping_power(es, sf, 0.3) ≈ Δp_e * V / 0.3
    @test pumping_power(bs, sf, 0.3) ≈ Δp_b * V / 0.3
    @test (@inferred pumping_power(es, sf, 0.3)) isa Float64
    @test (@inferred pumping_power(bs, sf, 0.3)) isa Float64
    # the borehole's transition model reaches the friction factor
    bs_sharp = BoreholeSolution(SingleUPipeBorehole(H = 200., D = 4., rpi = 0.0188, transition = SharpTransition()),
                                3., 272., 276., 281.15, V, 1.5e3, 6e3, 0.1)
    @test pressure_drop(bs_sharp, sf) ≈ pressure_drop(400., V, 0.0376, sf, 274.; transition = SharpTransition())
end

# Plate evaporator, brine side: the channel cross-section is width × gap (W b per channel), as in
# the heat transfer correlation (V/(H W)); it used the plate length L instead of W.
@testset "plate pressure drop: channel velocity" begin
    sf  = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    phx = PlateHeatExchanger(1.5, 0.5, 0.15)                # L = 0.5 m, W = 0.15 m
    V, T = 4e-4, 274.
    Nc = (phx.np - 1)/2
    dh = 2phx.b/phx.ϕ
    v = V/(phx.W * phx.b * Nc)
    @test v ≈ V/(phx.H * phx.W)                             # same velocity as h_platehex_wanniarachchi
    Re = sf.ρ(T) * v * dh / sf.μ(T)
    Δp_ref = OptimalGshpFlow.f_Martin(Re, phx.β) * phx.L/dh * v^2 * sf.ρ(T)/2
    @test pressure_drop_evap(V, phx, sf, T) ≈ Δp_ref
end

# Plate friction (Martin 1996) and the chevron angle. Martin: 1/√ξ = cos φ/√(0.18 tan φ + 0.36 sin φ
# + ξ₀/cos φ) + (1 − cos φ)/√(3.8 ξ₁), φ from the main flow direction: straight channels (φ = 0) give
# ξ₀, the square root was missing (ξ₀² instead). One convention for `PlateHeatExchanger.β`: from the
# flow direction (Martin, Amalfi, Longo); heat transfer and friction both rise with it. Wanniarachchi
# measures from the perpendicular, and the pressure drop used the same β as the heat transfer read in
# Wanniarachchi's sense (hard plate), as a soft plate.
@testset "plate friction: Martin and the chevron angle" begin
    f_Martin = OptimalGshpFlow.f_Martin
    for Re in (500.0, 1e4)
        ξ0, ξ1 = Re < 2000 ? (64/Re, 597/Re + 3.85) : ((1.8log10(Re) - 1.5)^-2, 39/Re^0.289)
        @test f_Martin(Re, 0.0) ≈ ξ0 rtol = 1e-12                  # straight channels
        @test f_Martin(Re, 90.0) ≈ 3.8ξ1 rtol = 1e-12              # corrugations across the flow
    end
    sf = SecondaryFluid(range(-15. + 273.15, 30 + 273.15, length = 40), "INCOMP::MEA-28%")
    props = (sf.ρ(274.), sf.μ(274.), sf.λ(274.), sf.cp(274.))
    soft, hard = PlateHeatExchanger(1.5, 0.5, 0.15; β = 30.), PlateHeatExchanger(1.5, 0.5, 0.15; β = 60.)
    @test PlateHeatExchanger(1.5, 0.5, 0.15).β == 60.0                # default: hard plate
    @test h_platehex_wanniarachchi(4e-4, hard, props) > h_platehex_wanniarachchi(4e-4, soft, props)
    @test pressure_drop_evap(4e-4, hard, sf, 274.) > pressure_drop_evap(4e-4, soft, sf, 274.)
end

# Secondary-side heat transfer of a plate: one interface, h_plate(model, V, phx, props)
@testset "plate heat transfer models" begin
    water = SecondaryFluid(range(273.15 + 5, 273.15 + 70, length = 40), "Water")
    T = 305.65
    props = (water.ρ(T), water.μ(T), water.λ(T), water.cp(T))
    ρ, μ, λ, cp = props
    Pr = cp * μ / λ
    phx = longo_plate(20)
    @test phx.np == 20 && phx.A ≈ 18 * 0.278 * 0.072 * 1.24 && phx.β == 65.0
    V = 3.7e-4
    Re = plate_reynolds(V, phx, ρ, μ)
    @test Re ≈ ρ * V / (0.072 * 0.002 * 9.5) * 0.004 / μ
    @test h_plate(Wanniarachchi(), V, phx, props) == h_platehex_wanniarachchi(V, phx, props)
    # Longo's calibration, per projected area → per heat-transfer area (÷ ϕ)
    @test h_plate(LongoWater(), V, phx, props) ≈ 0.277 * Re^0.766 * Pr^0.333 * λ / 0.004 / 1.24
    @test LongoWater().Re_range == (200.0, 1200.0)
    # Martin's generalized Lévêque, on d_h = 2b/ϕ with Martin's friction factor
    dh = 0.004 / 1.24
    Rem = Re / 1.24
    ξ = OptimalGshpFlow.f_Martin(Rem, 65.0)
    @test h_plate(MartinLeveque(), V, phx, props) ≈ 0.122 * Pr^(1/3) * (ξ * Rem^2 * sind(130))^0.374 * λ / dh
    @test (@inferred h_plate(MartinLeveque(), V, phx, props)) isa Float64
    @test (@inferred h_plate(LongoWater(), V, phx, props)) isa Float64
    # the evaporator U value takes the model (default unchanged)
    r = SPL_R290
    pe = 4.7e5
    U0, hs0, _ = OptimalGshpFlow.evaporator_uvalue_twophase(T, V, 5e3, pe, 0.8, water, r, phx)
    U1, hs1, _ = OptimalGshpFlow.evaporator_uvalue_twophase(T, V, 5e3, pe, 0.8, water, r, phx, MartinLeveque())
    @test hs0 == h_plate(Wanniarachchi(), V, phx, props) && hs1 == h_plate(MartinLeveque(), V, phx, props) && U1 != U0
end
