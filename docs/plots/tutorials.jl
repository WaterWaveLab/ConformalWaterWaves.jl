# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The panels and the movies use the same samples, in the units of the tutorials.
using ConformalWaterWaves
using LinearAlgebra: norm
using WaterWaveBase: PeriodicBoxDomain

const CWW = ConformalWaterWaves

function record(f, dir, name, columns)
    open(joinpath(dir, name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((args...) -> println(io, join(args, ",")))
    end
end

function steep(dir)
    p = ConformalEuler(length=2π, points=128, depth=Inf, gravity=1.0,
                       density=1.0, project_invariants=true)
    record(dir, "speeds", "steepness,linear,third_order,steady") do row
        for s in 0.025:0.025:0.25
            u, c, stats = stokes_wave(p; steepness=s)
            @assert stats.residual < 1e-12
            row(s, 1.0, 1 + s^2/2, c)
            if s == 0.25
                @assert c > 1 + s^2/2 > 1
                x = range(-π, π; length=257)
                waves = probe_values(p, u, collect(x))
                record(dir, "gravity", "x_m,elevation_m,sinusoid_m") do point
                    for (X, obs) in zip(x, waves)
                        point(X, obs.y, s*cos(X))
                    end
                end
            end
        end
    end

    # Crapper's pure-capillary limit in the same positive-gravity domain as Act 3.
    cap = ConformalEuler(length=2π, points=256, depth=Inf, gravity=1e-30,
                         density=1.0, tension=1.0, regime_check=:warn)
    u, c, stats = crapper_wave(cap; parameter=0.43)
    @assert stats.overturning
    T = 2π/c
    x0, y0 = surface_nodes(cap, u)
    E0 = energy(cap, u)
    record(dir, "fold", "label_m,x_m,z_m,dx_dlabel") do row
        for α in range(-π, π; length=1025)
            x, z, a, _ = CWW.eval_conformal_map(u.y, nothing, cap.k, cap.k, Inf, α, 0.0)
            row(α, x, z, a)
        end
    end
    # Do not repeat the first frame. Evolve to the omitted endpoint to check closure.
    record(dir, "capillary", "time_s,x_m,z_m,dx_dlabel") do row
        for j in 0:47
            t = j*T/48
            x, z = surface_nodes(cap, u; n=512)
            for i in eachindex(x)
                α = 2π*(i-1)/length(x)
                _, _, a, _ = CWW.eval_conformal_map(u.y, nothing, cap.k, cap.k, Inf, α, 0.0)
                row(t, x[i], z[i], a)
            end
            evolve!(u, cap, (t, (j+1)*T/48); rtol=1e-10)
        end
    end
    x1, y1 = surface_nodes(cap, u)
    @assert max(norm(x1-x0, Inf), norm(y1-y0, Inf)) < 1e-7
    @assert abs(energy(cap, u)/E0 - 1) < 1e-9
end

function mound(dir)
    b(x) = 1 - 0.25exp(-2sin((x-π)/2)^2)
    bx(x) = (1-b(x))*sin(x-π)
    p = VariableBedConformalEuler(b; bed_x=bx, length=2π, points=64,
            depth=1.0, gravity=1.0, gauge=:mean, regime_check=:warn)
    elevation(x) = 0.04cos(x)
    standing = conformal_state(p, elevation, 0.0; space=:graph, mean_level=0.0)
    m = CWW.surface_representation_data(p, standing)
    record(dir, "strip", "alpha_m,beta_m,x_m,z_m") do row
        for β in range(-m.D, 0; length=41), α in range(0, 2π; length=241)
            x, z, a, _ = CWW.eval_conformal_map(m.y_modes, m.h_modes, p.k, m.k_bed, m.D, α, β)
            @assert a > 0
            β == -m.D && @assert abs(z + b(x)) < 1e-9
            β == 0 && @assert abs(z - elevation(x)) < 1e-9
            row(α, β, x, z)
        end
    end

    # Add the right-going linear potential for unit depth to the same physical
    # elevation. This travelling comparison is distinct from the standing gauge test.
    ω = sqrt(tanh(1.0))
    u = conformal_state(p, elevation, x -> 0.04sin(x)/ω; space=:graph, mean_level=0.0)
    E0, V0 = energy(p, u), volume(p, u)
    xs = collect(range(0.0, 2π; length=193))
    points = [(2π*(i+0.5)/14, z) for z in (-0.56, -0.26) for i in 0:13]
    record(dir, "mound", "time_s,x_m,elevation_m,bed_m") do row
        record(dir, "flow", "time_s,x_m,z_m,u_m_s,w_m_s") do velocity
            for j in 0:48
                t = 0.15j
                j > 0 && evolve!(u, p, (0.15*(j-1), t); rtol=1e-11)
                @assert abs(energy(p, u)/E0-1) < 1e-8 && abs(volume(p, u)-V0) < 1e-9
                probes = probe_values(p, u, xs)
                if j == 24
                    @assert abs(xs[argmax(getproperty.(probes,:y))] - π) < 0.05
                end
                for (x, obs) in zip(xs, probes)
                    row(t, x, obs.y, -b(x))
                end
                for (xz, v) in zip(points, subsurface_velocity(p, u, points))
                    velocity(t, xz..., v...)
                end
            end
        end
    end
end

function bottom_work(dir)
    # Act 4 uses bottom pressure at moving, nonuniform abscissae.
    A(t) = 0.05sin(1.2t)^2
    At(t) = 0.12sin(1.2t)*cos(1.2t)
    p = VariableBedConformalEuler((x,t) -> 1.0-A(t)*cos(x);
        bed_x=(x,t) -> A(t)*sin(x), bed_t=(x,t) -> -At(t)*cos(x),
        bed_xt=(x,t) -> At(t)*sin(x), bed_tt=(x,t) -> -0.144cos(2.4t)*cos(x),
        moving=true, length=2π, points=64, depth=1.0, gravity=1.0,
        density=1.0, regime_check=:warn)
    u = conformal_state(p, x -> 0.02sin(x), x -> 0.01cos(x); t=0.0)
    E0, V0 = energy(p, u; t=0.0), volume(p, u; t=0.0)
    record(dir, "work", "time_s,power_W_m,work_J_m,energy_change_J_m") do row
        previous = work = 0.0
        for j in 0:400
            t = j/400
            j > 0 && evolve!(u, p, ((j-1)/400, t); rtol=1e-11)
            x, pdyn, _ = bed_pressure(p, u; t, n=128)
            widths = mod.(circshift(x,-1) .- x, 2π)
            dx = (widths .+ circshift(widths,1)) ./ 2
            power = sum(pdyn .* (At(t) .* cos.(x)) .* dx)
            j > 0 && (work += (previous + power)/800)
            previous = power
            row(t, power, work, energy(p, u; t)-E0)
        end
        @assert abs(volume(p, u; t=1.0)-V0) < 1e-10
        @assert abs((energy(p, u; t=1.0)-E0)/work-1) < 1e-3
    end
end

function forcing(dir)
    ω = sqrt(tanh(1.0))
    p = FaradayConformalEuler(length=2π, points=32, depth=1.0, gravity=1.0,
                               amplitude=0.25, frequency=2ω, regime_check=:off)
    fl = faraday_floquet(p, 1.0; steps=512)
    T = fl.period
    u = conformal_state(p, x -> 1e-7cos(x), 0.0)
    amplitude(u) = hypot(abs(u.y[2]), abs(u.φ[2])*tanh(1.0)/ω)
    evolve!(u, p, 10T; rtol=1e-11)
    start = amplitude(u)
    record(dir, "drive", "cycles,time_s,gravity_m_s2,origin_m,mode_m,floquet_m") do trace
        record(dir, "forced", "cycles,x_m,elevation_m") do row
            xs = collect(range(0.0, 2π; length=129))
            for j in 0:192
                cycles = 10 + j/24
                t = cycles*T
                j > 0 && evolve!(u, p, ((10+(j-1)/24)*T, t); rtol=1e-11)
                origin = only(probe_values(p, u, [0.0]; t)).y
                trace(cycles, t, CWW.gravity_at(p,t), origin, amplitude(u),
                      start*exp(fl.growth_rate*(t-10T)))
                if j % 4 == 0
                    for (x, obs) in zip(xs, probe_values(p, u, xs; t))
                        row(cycles, x, obs.y)
                    end
                end
            end
        end
    end
    growth = log(amplitude(u)/start)/(8T)
    @assert isapprox(growth, fl.growth_rate; rtol=1e-2)

    liquid(χ) = ElectrohydrodynamicConformalEuler(length=2π, points=64, depth=Inf,
            gravity=1.0, density=1.0, tension=0.25, permittivity=1.0, chi=χ, regime_check=:off)
    weak, strong = liquid(0.6), liquid(1.25)
    @assert critical_electric_field(weak) ≈ 1 && imag(dispersion_frequency(strong,2)) ≈ 1
    record(dir, "electric", "k_rad_m,threshold_V_m,weak_omega2_s2,strong_omega2_s2") do row
        for k in 0.5:0.025:4.5
            row(k, critical_electric_field(weak,k), real(dispersion_frequency(weak,k)^2),
                real(dispersion_frequency(strong,k)^2))
        end
    end
end

function pressure(dir)
    p = ConformalEuler(length=2π, points=64, depth=1.0, gravity=9.81, density=1000.0)
    amplitude = 1e-4
    scale = 1000*9.81*amplitude
    record(dir, "attenuation", "mode,linear,computed") do row
        for k in 1:7
            u, _ = airy_wave(p; amplitude, mode=k)
            x, pdyn, _ = bed_pressure(p, u; n=256)
            reference = scale .* cos.(k .* x) ./ cosh(k)
            row(k, 1/cosh(k), maximum(abs, pdyn)/scale)
            if k == 2
                @assert norm(pdyn-reference, Inf)/scale < 1e-3
                record(dir, "pressure", "x_m,forcing_Pa,bed_Pa,linear_Pa") do point
                    for i in eachindex(x)
                        point(x[i], scale*cos(k*x[i]), pdyn[i], reference[i])
                    end
                end
            end
        end
    end
end

# Keep the state, perturbation and all arithmetic in the specified precision.
function differences(::Type{T}, steps) where {T}
    box = PeriodicBoxDomain(T(2π), 24; depth=T(1), gravity=T(1), density=T(1))
    p = ConformalEuler(box; tension=T(0.05), regime_check=:off)
    u = conformal_state(p, x -> T(0.04)*cos(x) + T(0.01)*sin(2x),
                        x -> T(0.03)*sin(x) - T(0.008)*cos(2x); mean_level=T(0))
    v = (y=Complex{T}[j == 1 ? 0.01 : 0.02/j^2 for j in eachindex(p.k)],
         φ=Complex{T}[j == 1 ? 0 : -0.015im/j^2 for j in eachindex(p.k)])
    exact = jacobian_action(p, u, v).y
    shift(h) = (y=u.y + h*v.y, φ=u.φ + h*v.φ)
    return map(steps) do step
        h = T(step)
        fd = (residual(p, shift(h)).y - residual(p, shift(-h)).y)/(2h)
        abs.(fd - exact) ./ norm(exact)
    end
end

function operators(dir)
    steps = 10.0 .^ range(0, -10; length=51)
    a, b = differences(Float32, steps), differences(Float64, steps)
    @assert steps[31] ≈ 1e-6 && norm(b[31]) < 1e-7 && norm(a[31]) > 100 * norm(b[31])
    record(dir, "tangent", "h,mode,relative32,relative64") do row
        for i in eachindex(steps), j in eachindex(a[i])
            row(steps[i], j-1, a[i][j], b[i][j])
        end
    end
end

mktempdir() do dir
    steep(dir)
    mound(dir)
    bottom_work(dir)
    forcing(dir)
    pressure(dir)
    operators(dir)
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
