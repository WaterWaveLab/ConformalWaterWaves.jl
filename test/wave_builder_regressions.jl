# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module WaveBuilderRegressions

include("regression_fixtures.jl")

function typed(T; depth=T(Inf), gravity=one(T), points=64, L=2T(π), tension=zero(T))
    dom = WB.PeriodicBoxDomain(L,points; depth,gravity,density=one(T))
    return ConformalEuler(dom; tension,regime_check=:off)
end

@testset "Physical graph shifts and the analytic volume datum" begin
    for n in (63,64,65), level in (nothing,0.,0.2)
        p = ConformalEuler(points=n,depth=1.)
        u = conformal_state(p,x -> 0.1cos(x),x -> 0.05sin(x);space=:graph,mean_level=level)
        x,z = surface_nodes(p,u)
        @test maxabs(z.-0.1cos.(x).-something(level,0.)) < 2e-14
        @test abs(excess_volume(p,u)/(2π)-something(level,0.)) < 2e-14
    end
    p = ConformalEuler(points=64)
    @test_throws ErrorException conformal_state(p,x -> 0.15cos(x);space=:graph,maxiter=1)
    u = conformal_state(p,x -> 0.08cos(x),x -> 0.07sin(x);mean_level=0.2)
    for target in (0.,0.2*2π)
        a = DyachenkoConformalEuler(points=64,excess_volume_target=target)
        v = conformal_state(a,p,u)
        z = conformal_state(p,a,v)
        @test abs(excess_volume(p,z)-target) < 1e-14
        @test abs(energy(p,z)-energy(a,v)) < 1e-14
        @test abs(momentum(p,z)-momentum(a,v)) < 1e-14
        @test maxabs(z.y[2:end]-u.y[2:end]) < 1e-14
        @test maxabs(z.φ-u.φ) < 1e-14
        r = residual(a,v)
        @test iszero(r.R[1]) && iszero(r.V[1])
    end
end

@testset "Small capillary waves in the working precision" begin
    for (T,pow) in ((Float32,5),(Float64,10),(Double64,20),(BigFloat,45))
        s = one(T)/T(10)^pow
        p = typed(T;tension=one(T),gravity=one(T)/T(10)^25)
        ps = T(π)*s
        a = 2ps/(4+sqrt(16+4ps^2))
        u,c,info = crapper_wave(p;steepness=s)
        @test c isa T
        @test eltype(u.y) == Complex{T}
        @test info.parameter ≈ a rtol=8eps(T)
        @test info.steepness ≈ s rtol=8eps(T)
        @test abs(p.k[2]-one(T)) < 8eps(T)
        @test only(p.domain.lengths) == 2T(π)
    end
    p = ConformalEuler(points=8,gravity=1e-30,tension=1.,regime_check=:off)
    u,_,i = crapper_wave(p;parameter=0.43)
    _,z = surface_nodes(p,u;n=256)
    @test i.height ≈ maximum(z)-minimum(z) atol=1e-14
    @test i.analytic_height > i.height
    @test i.truncation_error ≈ i.analytic_height-i.height
    p = ConformalEuler(points=128,gravity=1.,tension=1.)
    @test_logs (:warn,r"pure capillarity") crapper_wave(p;parameter=0.43)
end

@testset "Gravity wave convergence, compatibility and retained heights" begin
    p = ConformalEuler(length=60.,points=256,depth=1.)
    for tol in (0.,-1.,Inf,NaN)
        @test_throws ArgumentError stokes_wave(p;steepness=0.2,tol)
        @test_throws ArgumentError solitary_wave(p;froude=1.1,tol)
    end
    @test_throws ArgumentError stokes_wave(p;steepness=0.2,maxiter=0)
    @test_throws ArgumentError solitary_wave(p;froude=1.1,maxiter=0)
    @test_throws ErrorException stokes_wave(ConformalEuler(points=128);steepness=0.2,maxiter=1)
    @test_throws ErrorException solitary_wave(p;froude=1.1,maxiter=1)
    @test_throws ArgumentError solitary_wave(p;amplitude=0.79)
    for q in (static_bed(0.),static_bed(0.;tension=0.1),moving_bed(0.,:mean),
              ConformalEuler(tension=0.1),ConformalEuler(vorticity=0.1))
        @test_throws ArgumentError stokes_wave(q;steepness=0.12)
    end
    u,_,i = solitary_wave(p;froude=1.1)
    _,z = surface_nodes(p,u)
    @test abs(i.amplitude-(maximum(z)-minimum(z))) < 1e-14
    @test i.residual <= 128eps()
    p = ConformalEuler(points=32)
    u,_,i = stokes_wave(p;steepness=0.2,mode=12)
    _,z = surface_nodes(p,u;n=256)
    @test abs(i.height-(maximum(z)-minimum(z))) < 1e-14
    @test i.truncation_error > 0.001
    @test i.requested_height ≈ 0.4/12
    p = ConformalEuler(points=128,current=0.2)
    for s in (-1,1)
        u,c,i = stokes_wave(p;steepness=0.2,direction=s)
        @test i.lab_speed == 0.2+s*c
        @test translation_error(p,u,i.lab_speed) < 1e-13
    end
    for T in (Float64,Double64,BigFloat)
        p = typed(T;L=T(40),depth=one(T))
        a = one(T)/10
        tol = one(T)/T(10)^(T===Float64 ? 13 : 22)
        u,c,i = solitary_wave(p;amplitude=a,tol)
        @test i.residual <= tol
        @test abs(i.amplitude-a) <= 16tol
        @test abs(4sum(real(u.y[j]) for j in 2:2:length(p.k)) + a) <= 16tol
    end
end

@testset "Group propagation and the envelope time shift" begin
    for d in (Inf,0.25), t in (nothing,0.8)
        p = ConformalEuler(length=8π,points=128,depth=d,regime_check=:off)
        _,i = peregrine_breather(p;amplitude=0.005,carrier_mode=4,focus_distance=0.25,focus_time=t)
        cg = isinf(d) ? 0.5 : 0.5sqrt(tanh(d))*(1+2d/sinh(2d))
        @test i.group_speed ≈ cg atol=1e-15
        @test i.focus_time == something(t,0.)
        @test i.group_travel_time ≈ 0.25/cg
    end
end

@testset "Electrical traction, pressure work and energy conservation" begin
    for d in (Inf,1.)
        p = ElectrohydrodynamicConformalEuler(points=64,depth=d,chi=0.6,tension=0.25)
        a = 1e-6
        u = conformal_state(p,x -> a*cos(x))
        g = CW.evaluate_geometry(p,u)
        σ = isinf(d) ? 1. : coth(d)
        @test g.weld.r_grid[p.M÷4+1]/a ≈ -(1+σ) atol=1e-9
        @test (g.weld.Q_grid[1]^2/g.J[1]-1)/a ≈ 2 atol=2e-6
        @test 2real(residual(p,u).φ[2])/a ≈ -0.65 atol=1e-9
    end
    for U in (0.,0.6), Ω in (0.,0.4), force in (false,true)
        p = ConformalEuler(points=64,current=U,vorticity=Ω,tension=0.1,depth=1.,density=1.5,
                           pressure=force ? ((x,t) -> 0.2sin(x+0.3)) : nothing,pressure_space=:physical)
        u = seed(p)
        r = residual(p,u)
        fd(f) = (f(p,stepu(u,r,1e-5))-f(p,stepu(u,r,-1e-5)))/2e-5
        @test abs(fd(energy)-diagnostics(p,u).pressure_power) < 1e-10
        @test abs(fd(volume)) < 1e-10
    end
    p = ConformalEuler(points=128,project_invariants=true)
    u,c,_ = stokes_wave(p;steepness=0.25)
    @test c ≈ 1.031746184460135 atol=1e-13
    e = energy(p,u)
    evolve!(u,p,20*(2π/c);rtol=1e-12)
    @test abs(energy(p,u)/e-1) < 1e-12
end

@testset "Finite padding and the weak shear branch" begin
    rates = map((2,4,8)) do factor
        p = ConformalEuler(points=32,tension=0.05,padding=factor,regime_check=:off)
        u = conformal_state(p,x -> 0.05cos(8x),x -> 0.04sin(8x))
        residual(p,u).φ[9]
    end
    @test abs(rates[3]-rates[2]) < abs(rates[2]-rates[1])/100
    @test real(rates[3]) ≈ -0.10812676163910023 atol=1e-14
    for Ω in (1e2,1e6,1e9)
        p = ConformalEuler(points=32,vorticity=Ω)
        ω = dispersion_frequency(p,1)
        @test ω ≈ 2/(Ω+hypot(Ω,2)) rtol=2eps()
        @test abs(ω^2+Ω*ω-1) < 2eps()
    end
end
end
