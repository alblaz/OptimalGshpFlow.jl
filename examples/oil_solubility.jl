#= Refrigerant solubility in compressor oil: data, models and the charge held in the oil.

    include("examples/oil_solubility.jl")     # repo examples/ env (NonlinearSolve)
    tesser_check()                            # Tesser (1999) R134a/SW32 parameters against their data
    fits = fit_all()                          # Flory–Huggins χ(T) and NRTL (α 0.3) for the R290 sets
    pcsaft_check()                            # Czubinski PC-SAFT (Clapeyron) on R290/POE22 (≈ 2 min compile)
    extrapolation(fits)                       # w(a) at the rest state's a → 1: models against PC-SAFT
    oil_charge()                              # running and at rest, R290/POE22, 0.96 kg oil

Data: examples/data/oil_solubility_*.csv (sources in their headers).
=#
using OptimalGshpFlow, NonlinearSolve, Printf
import OptimalGshpFlow: molar_mass, Clapeyron

const DATA = joinpath(@__DIR__, "data")
function read_solubility(file)
    rows = [parse.(Float64, split(l, ',')) for l in eachline(joinpath(DATA, file)) if !startswith(l, '#') && !startswith(l, 'w')]
    return reduce(vcat, permutedims.(rows))                  # columns w, T [K], p (file unit)
end

const R290 = ClapeyronRefrigerant("R290")
const R290_SETS = (poe22 = (file = "oil_solubility_r290_poe22.csv", pscale = 1e5, oil = POE22, U = 0.2e5),
                   mo3gs = (file = "oil_solubility_r290_mo3gs.csv", pscale = 1e6, oil = MO3GS, U = 2e3),
                   mo4gs = (file = "oil_solubility_r290_mo4gs.csv", pscale = 1e6, oil = MO4GS, U = 2e3))

# relative pressure deviations of a model on a data set (p_model/p_data − 1)
function deviations(m, r, oil, d, pscale)
    rM = oil.M / molar_mass(r)
    return [oil_activity(m, T, w, rM) * p_sat(r, T) / (p * pscale) - 1 for (w, T, p) in eachrow(d)]
end
stats(dev) = (aad = 100sum(abs, dev) / length(dev), max = 100maximum(abs, dev), bias = 100sum(dev) / length(dev))

"Tesser et al. (1999) Table 3 parameters for R134a / Icematic SW32 against their Table 5 data."
function tesser_check()
    d = read_solubility("oil_solubility_r134a_poe_sw32.csv"); d = d[d[:, 1] .< 0.999, :]
    r, oil = ClapeyronRefrigerant("R134a"), Lubricant(name = "Icematic SW32", M = 0.547)
    for (lbl, m, paper) in (("variant 1", FloryHuggins(d0 = 1.94403, d1 = 151.1921, d2 = -0.32833, b1 = 2.47426, b2 = -3.6233), 1.51),
                            ("variant 2", FloryHuggins(b1 = 0.14424, b2 = -1.17894), 1.76),
                            ("variant 3", FloryHuggins(b1 = -0.77156), 2.61))
        s = stats(deviations(m, r, oil, d, 1e5))
        @printf("R134a/SW32 %s: AAD %.2f %% (paper %.2f %%), max %.1f %%\n", lbl, s.aad, paper, s.max)
    end
end

# least squares on the pressure, weighted by max(U, 2 % of p)
function fit(mk, θ0, r, set)
    d = read_solubility(set.file); rM = set.oil.M / molar_mass(r)
    ps = [p_sat(r, T) for T in d[:, 2]]
    f!(res, θ, _) = (m = mk(θ); for (i, (w, T, p)) in enumerate(eachrow(d))
                         P = p * set.pscale
                         res[i] = (oil_activity(m, T, w, rM) * ps[i] - P) / max(set.U, 0.02P)
                     end; nothing)
    prob = NonlinearLeastSquaresProblem(NonlinearFunction(f!; resid_prototype = zeros(size(d, 1))), θ0)
    sol = solve(prob, LevenbergMarquardt(); abstol = 1e-12, maxiters = 5000)
    m = mk(sol.u)
    return (θ = sol.u, model = m, retcode = sol.retcode, stats = stats(deviations(m, r, set.oil, d, set.pscale)))
end

"Fit Flory–Huggins χ = d0 + d1/T and NRTL (α 0.3) to the three R290 sets; the stored constants for comparison."
function fit_all(r = R290)
    fh(θ) = FloryHuggins(d0 = θ[1], d1 = θ[2])
    nrtl(θ) = NRTL(a12 = θ[1], b12 = θ[2], a21 = θ[3], b21 = θ[4])
    stored = (poe22 = R290_POE22_NRTL, mo3gs = R290_MO3GS_NRTL, mo4gs = R290_MO4GS_NRTL)
    out = map(keys(R290_SETS)) do k
        set = R290_SETS[k]; d = read_solubility(set.file)
        a = fit(fh, [0.5, 100.0], r, set)
        # NRTL: local minima; start from every stored set, keep the best
        b = argmin(x -> x.stats.aad, [fit(nrtl, [m.a12, m.b12, m.a21, m.b21], r, set) for m in stored])
        s0 = stats(deviations(FloryHuggins(d0 = 0.0), r, set.oil, d, set.pscale))
        ss = stats(deviations(stored[k], r, set.oil, d, set.pscale))
        @printf("%-6s %2d pts | FH χ(T) AAD %4.1f %% max %4.1f | NRTL AAD %4.1f %% max %4.1f (stored %4.1f) | χ = 0: bias %+5.1f %%\n",
                k, size(d, 1), a.stats.aad, a.stats.max, b.stats.aad, b.stats.max, ss.aad, s0.bias)
        println("        FH θ = ", round.(a.θ; sigdigits = 5), "  NRTL θ = ", round.(b.θ; sigdigits = 5), " ", b.retcode)
        (fh = a, nrtl = b)
    end
    return NamedTuple{keys(R290_SETS)}(out)
end

# PC-SAFT, Czubinski et al. (2020) Table 3 (propane: Gross & Sadowski 2001), k_ij = 0.04
const PCSAFT_R290_POE22 = Clapeyron.PCSAFT(["propane", "POE ISO 22"];
    userlocations = (Mw = [44.10, 540.6], segment = [2.002, 8.3216], sigma = [3.6184, 4.677],
                     epsilon = [208.11, 321.08], k = [0.0 0.04; 0.04 0.0]))
_x1(w, Moil) = (w / 0.04410) / (w / 0.04410 + (1 - w) / Moil)
pcsaft_p(T, w) = Clapeyron.bubble_pressure(PCSAFT_R290_POE22, T, [_x1(w, 0.5406), 1 - _x1(w, 0.5406)])[1]

"PC-SAFT bubble pressures against Czubinski's data (paper: AAD 6.56 %)."
function pcsaft_check()
    set = R290_SETS.poe22; d = read_solubility(set.file)
    dev = [pcsaft_p(T, w) / (p * set.pscale) - 1 for (w, T, p) in eachrow(d)]
    s = stats(dev)
    @printf("PC-SAFT R290/POE22: AAD %.2f %% (paper 6.56 %%), max %.1f %%\n", s.aad, s.max)
    return s
end

"w [wt %] at activities `as` and temperatures `Ts`: fitted models against PC-SAFT (R290/POE22)."
function extrapolation(fits; as = (0.1, 0.3, 0.5, 0.7, 0.85, 0.95), Ts = (263.15, 283.15, 303.15, 333.15))
    ws = [0.005:0.005:0.95;]
    for T in Ts
        aP = [pcsaft_p(T, w) for w in ws] ./ p_sat(R290, T)
        wP = [(k = findfirst(>=(a), aP); k === nothing ? NaN : k == 1 ? ws[1] : ws[k-1] + (a - aP[k-1]) * (ws[k] - ws[k-1]) / (aP[k] - aP[k-1])) for a in as]
        @printf("T %5.1f °C  a = %s\n", T - 273.15, join(as, ", "))
        for (lbl, m) in (("FH χ(T)", fits.poe22.fh.model), ("NRTL", R290_POE22_NRTL), ("PC-SAFT", nothing))
            w = m === nothing ? wP : [dissolved_fraction(m, R290, POE22, a * p_sat(R290, T), T) for a in as]
            println("   ", rpad(lbl, 8), join([@sprintf("%5.1f", 100x) for x in w], " "), " wt %")
        end
    end
end

"""
    oil_charge(; m_oil = 0.96, model = R290_POE22_NRTL, oil = POE22)

Refrigerant dissolved in `m_oil` [kg] of oil: running (suction at Te, sump at Te + superheat + ΔT_sump)
and at rest (oil and refrigerant at one temperature: a = 1 if liquid refrigerant is present, or the
pressure the charge leaves).
"""
function oil_charge(; m_oil = 0.96, model = R290_POE22_NRTL, oil = POE22, ΔT_sh = 5.0)
    println("running: suction p at Te, sump at Te + ΔT_sh + ΔT_sump")
    for Te in (263.15, 268.15, 273.15, 278.15), ΔT_sump in (10.0, 15.0, 25.0)
        w = dissolved_fraction(model, R290, oil, p_sat(R290, Te), Te + ΔT_sh + ΔT_sump)
        @printf("  Te %5.1f °C  sump %5.1f °C  w %5.1f %%  dissolved %4.0f g\n", Te - 273.15, Te + ΔT_sh + ΔT_sump - 273.15, 100w, 1e3m_oil * w / (1 - w))
    end
    println("at rest, oil at T, vapour at p_sat(T_cold) (refrigerant migrated to the coldest point;")
    println("0.5 K: liquid nearby, w → 1 at 0 K: the oil takes all the liquid there is)")
    for T in (278.15, 283.15, 293.15), ΔT in (0.5, 2.0, 5.0, 10.0)
        w = dissolved_fraction(model, R290, oil, p_sat(R290, T - ΔT), T)
        @printf("  oil %5.1f °C  coldest %5.1f °C  w %5.1f %%  dissolved %4.0f g\n", T - 273.15, T - ΔT - 273.15, 100w, 1e3m_oil * w / (1 - w))
    end
end
