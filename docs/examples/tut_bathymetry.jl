# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

# Act 1: Hand-checkable flat-bed Stokes propagation inside VariableBedConformalEuler
bh_d0 = 1.0
bh_p_flat = ConformalEuler(length = 2π, points = 64, depth = bh_d0,
    gravity = 1.0, density = 1.0)
bh_u_ref, bh_c_ref, _ = stokes_wave(bh_p_flat; steepness = 0.10)
bh_p_vb_flat = VariableBedConformalEuler(x -> bh_d0; bed_x = x -> 0.0,
    length = 2π, points = 64, depth = bh_d0, gravity = 1.0,
    density = 1.0, gauge = :mean)
bh_u_vb = (y = copy(bh_u_ref.y), φ = copy(bh_u_ref.φ))
evolve!(bh_u_vb, bh_p_vb_flat, 2 * (2π / bh_c_ref); rtol = 1e-10)
bh_flat_err = maximum(abs,
    surface_elevation(bh_p_vb_flat, bh_u_vb) .-
    surface_elevation(bh_p_flat, bh_u_ref))
@assert bh_flat_err < 1e-8
println("Act 1: Flat-bed Stokes speed   = ", round(bh_c_ref; digits = 6), " m/s")
println("Act 1: 2-period elevation err  = ", round(bh_flat_err; sigdigits = 3), " m")
##
# Act 2: Gauge invariance (:mean vs :anchor) over a submerged mound
bh_mound(x) = 1.0 - 0.25 * exp(-2 * sin((x - π) / 2)^2)
bh_mound_x(x) = 0.25 * exp(-2 * sin((x - π) / 2)^2) * sin(x - π)
bh_p_mean = VariableBedConformalEuler(bh_mound; bed_x = bh_mound_x,
    length = 2π, points = 64, depth = 1.0, gravity = 1.0,
    gauge = :mean, regime_check = :warn)
bh_p_anch = VariableBedConformalEuler(bh_mound; bed_x = bh_mound_x,
    length = 2π, points = 64, depth = 1.0, gravity = 1.0,
    gauge = :anchor, regime_check = :warn)
bh_u_m = conformal_state(bh_p_mean, x -> 0.04 * cos(x), 0.0;
    space = :graph, mean_level = 0.0)
bh_u_a = conformal_state(bh_p_anch, x -> 0.04 * cos(x), 0.0;
    space = :graph, mean_level = 0.0)
bh_e0 = energy(bh_p_mean, bh_u_m)
evolve!(bh_u_m, bh_p_mean, 2.0; rtol = 1e-10)
evolve!(bh_u_a, bh_p_anch, 2.0; rtol = 1e-10)
bh_probes = collect(range(0.0, 2π; length = 33))[1:32]
bh_ym = [r.y for r in probe_values(bh_p_mean, bh_u_m, bh_probes)]
bh_ya = [r.y for r in probe_values(bh_p_anch, bh_u_a, bh_probes)]
bh_gauge_diff = maximum(abs, bh_ym .- bh_ya)
bh_e_drift = abs(energy(bh_p_mean, bh_u_m) - bh_e0) / abs(bh_e0)
@assert bh_gauge_diff < 1e-8
@assert bh_e_drift < 1e-9
println("Act 2: Mound energy drift      = ", round(bh_e_drift; sigdigits = 3))
println("Act 2: Gauge physical diff     = ", round(bh_gauge_diff; sigdigits = 3), " m")
##
# Act 3: Controlled breakdown: omitting bed_t for a moving seabed is caught immediately
bh_caught_moving = try
    VariableBedConformalEuler((x, t) -> 1.0 + 0.05 * sin(t);
        moving = true, points = 32, depth = 1.0)
    false
catch err
    err isa ArgumentError
end
@assert bh_caught_moving
println("Act 3: Missing bed_t guard     = ", bh_caught_moving)
##
# Act 4: Principled recovery: moving seabed uplift and exact mechanical power closure
function bh_moving_work_check()
    env(t) = 0.05 * sin(1.2 * t)^2
    env_t(t) = 0.05 * 2.4 * sin(1.2 * t) * cos(1.2 * t)
    env_tt(t) = 0.05 * 2.88 * cos(2.4 * t)
    sh(x) = cos(x)
    sh_x(x) = -sin(x)
    p = VariableBedConformalEuler(
        (x, t) -> 1.0 - env(t) * sh(x);
        bed_x = (x, t) -> -env(t) * sh_x(x),
        bed_t = (x, t) -> -env_t(t) * sh(x),
        bed_xt = (x, t) -> -env_t(t) * sh_x(x),
        bed_tt = (x, t) -> -env_tt(t) * sh(x),
        moving = true, length = 2π, points = 64, depth = 1.0,
        gravity = 1.0, density = 1.0, regime_check = :warn,
    )
    u = conformal_state(p, x -> 0.02 * sin(x), x -> 0.01 * cos(x); t = 0.0)
    V0 = volume(p, u; t = 0.0)
    E0 = energy(p, u; t = 0.0)
    ts = collect(range(0.0, 1.0; length = 401))
    work = 0.0
    prev_pw = 0.0
    for idx in eachindex(ts)
        tc = ts[idx]
        idx > 1 && evolve!(u, p, (ts[idx - 1], tc); rtol = 1e-11)
        xb, pdyn, _ = bed_pressure(p, u; t = tc, n = 128)
        nb = length(xb)
        dx = [0.5 * (mod(xb[mod1(j + 1, nb)] - xb[j], 2π) +
                     mod(xb[j] - xb[mod1(j - 1, nb)], 2π)) for j in 1:nb]
        pw = sum(pdyn[j] * (env_t(tc) * sh(xb[j])) * dx[j] for j in 1:nb)
        if idx > 1
            work += 0.5 * (prev_pw + pw) * (tc - ts[idx - 1])
        end
        prev_pw = pw
    end
    V1 = volume(p, u; t = ts[end])
    E1 = energy(p, u; t = ts[end])
    rel = abs((E1 - E0) - work) / abs(work)
    return (dV = abs(V1 - V0), dE = E1 - E0, work = work, rel = rel)
end
bh_mv = bh_moving_work_check()
@assert bh_mv.dV < 1e-10
@assert bh_mv.rel < 1e-3
println("Act 4: Moving-bed volume drift = ", round(bh_mv.dV; sigdigits = 3), " m²")
println("Act 4: Energy change Δℋ        = ", round(bh_mv.dE; digits = 6), " J/m")
println("Act 4: Bed work ∫(p_b-ρgb)(-b_t)= ", round(bh_mv.work; digits = 6), " J/m")
println("Act 4: Power balance rel err   = ", round(bh_mv.rel; sigdigits = 3))
##
# Act 5: Boundary exercise: rigid vertical piston exact bed pressure formula
function bh_piston_check()
    d0, a, ω = 1.2, 0.06, 1.5
    p = VariableBedConformalEuler(
        (x, t) -> d0 - a * sin(ω * t);
        bed_x = (x, t) -> 0.0,
        bed_t = (x, t) -> -a * ω * cos(ω * t),
        bed_xt = (x, t) -> 0.0,
        bed_tt = (x, t) -> a * ω^2 * sin(ω * t),
        moving = true, length = 2π, points = 32, depth = d0,
        gravity = 9.81, density = 1000.0,
    )
    u = conformal_state(p, 0.0, 0.0; t = 0.0)
    t_end = 0.8
    evolve!(u, p, (0.0, t_end); rtol = 1e-10)
    _, _, ptot = bed_pressure(p, u; t = t_end)
    pb_exact = 1000.0 * (9.81 - a * ω^2 * sin(ω * t_end)) * d0
    err = maximum(abs, ptot .- pb_exact) / abs(pb_exact)
    return (err = err, pb = ptot[1], exact = pb_exact)
end
bh_pis = bh_piston_check()
@assert bh_pis.err < 1e-8
println("Act 5: Piston pressure num     = ", round(bh_pis.pb; digits = 3), " Pa")
println("Act 5: Piston pressure exact   = ", round(bh_pis.exact; digits = 3), " Pa")
println("Act 5: Piston relative err     = ", round(bh_pis.err; sigdigits = 3))
