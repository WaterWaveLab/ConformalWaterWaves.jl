# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module ResidualConsistency

include("regression_fixtures.jl")

# Excite both short and long waves and the variation of the mean depth.
function direction(u,k)
    r = map(zero,u)
    a,b = values(r)
    hasproperty(u,:y) && (a[1] = k==1 ? 0.12 : 0.35)
    a[2] = k==1 ? 0.2+0.1im : -0.06+0.12im
    a[3] = k==1 ? -0.11+0.08im : 0.21-0.07im
    a[end] = k==1 ? 0.015+0.01im : 0.3-0.04im
    b[2] = k==1 ? 0.13-0.07im : 0.1-0.05im
    b[3] = k==1 ? -0.08+0.02im : -0.06+0.13im
    b[end] = k==1 ? -0.008+0.006im : -0.07+0.11im
    return r
end

function pair(v,w)
    hasproperty(v,:R) && return real(dot(flat(v),flat(w)))
    return sum(2real(dot(a,b))-real(conj(a[1])*b[1]) for (a,b) in zip(values(v),values(w)))
end

function compare_operators(p)
    t = t0
    u = seed(p)
    first(values(u))[end] = 0.0002+0.0003im
    last(values(u))[end] = 0.0001-0.0002im
    v,w = direction(u,1),direction(u,2)
    F(h) = residual(p,stepu(u,v,h);t)
    r = F(0.)
    j = jacobian_action(p,u,v;t)
    a = adjoint_action(p,u,w;t)
    h = 1e-6
    fd = map((x,y) -> (x.-y)./(2h), F(h), F(-h))
    @test maxabs(flat(j).-flat(fd)) < 1e-10
    @test abs(pair(w,fd)-pair(a,v)) < 1e-10
    @test abs(pair(w,j)-pair(a,v)) < 1e-14
    if p isa VariableBedConformalEuler || (p isa ElectrohydrodynamicConformalEuler && p.nonlinear)
        @test_throws ArgumentError taylor_jet(p,u,v,2;t)
        @test taylor_jet(p,u,v,1;t) == (r,j)
    else
        q = taylor_jet(p,u,v,2;t)
        @test q[1] == r
        @test maxabs(flat(q[2]).-flat(j)) < 1e-13
        h2 = 1e-4
        fd2 = (flat(F(h2)).+flat(F(-h2)).-2flat(r))./(2h2^2)
        @test maxabs(flat(q[3]).-fd2) < 5e-7
    end
end

@testset "Independent differences and Parseval transpose" begin
    fp = (points=64,depth=1.,tension=0.02,regime_check=:off)
    filt = (filter_strength=2.,filter_order=3,filter_cutoff=1.)
    load = (x,t) -> 0.2sin(x+t)
    cases = (
        ConformalEuler(;fp...,current=0.4),
        ConformalEuler(;fp...,current=0.4,damping=0.1),
        FaradayConformalEuler(;fp...,frequency=2.,amplitude=0.4,damping=0.1),
        FaradayConformalEuler(;fp...,frequency=2.,amplitude=0.4,filt...),
        FaradayConformalEuler(;fp...,frequency=2.,amplitude=0.4,filt...,nonlinear=false),
        ElectrohydrodynamicConformalEuler(;fp...,chi=0.3),
        ElectrohydrodynamicConformalEuler(;fp...,chi=0.3,damping=0.1),
        ElectrohydrodynamicConformalEuler(;fp...,chi=0.3,filt...),
        ElectrohydrodynamicConformalEuler(;fp...,chi=0.3,filt...,nonlinear=false),
        ConformalEuler(;fp...,filt...),
        ConformalEuler(;fp...,filt...,nonlinear=false),
        ConformalEuler(;fp...,pressure=load,pressure_space=:physical),
        ConformalEuler(;fp...,pressure=load,pressure_space=:labels),
        ConformalEuler(;fp...,pressure=(k,t) -> k==1 ? 0.1 : 0.),
        DyachenkoConformalEuler(points=64),
        DyachenkoConformalEuler(;points=64,filt...),
        static_bed(0.), static_bed(0.4), static_bed(0.;damping=0.1),
        moving_bed(0.,:mean), moving_bed(0.,:mean;K_bed=8),
        moving_bed(0.,:anchor), moving_bed(0.4,:anchor),
        moving_bed(0.4,:anchor; K_bed=8, pressure=load, pressure_space=:physical,
                   damping=0.1, filt...))
    @testset "Configuration $i with $(nameof(typeof(p)))" for (i,p) in enumerate(cases)
        compare_operators(p)
    end
    for p in (ConformalEuler(;fp...,vorticity=0.5), ConformalEuler(;fp...,project_invariants=true))
        u = seed(p)
        v = direction(u,1)
        @test_throws ArgumentError jacobian_action(p,u,v)
        @test_throws ArgumentError adjoint_action(p,u,v)
        @test_throws ArgumentError taylor_jet(p,u,v,2)
    end
end

@testset "Physical pressure composition on a curved path" begin
    f = (x,t) -> sin(x+t)
    p = ConformalEuler(points=32,pressure=f,pressure_space=:physical)
    p0 = ConformalEuler(points=32)
    u = seed(p)
    v,w = direction(u,1),direction(u,2)
    series = (u,v,w,map(zero,u))
    q = taylor_jet(p,series;t=t0)
    free = taylor_jet(p0,series;t=t0)
    x = CW.evaluate_geometry(p,u).x
    dx = CW.synth_real(-im .* v.y,p.M)
    d2x = CW.synth_real(-im .* w.y,p.M)
    # At infinite depth the horizontal displacement is linear in y.
    c,s = cos.(x .+ t0),sin.(x .+ t0)
    coeff = (s, c.*dx, c.*d2x .- s.*dx.^2 ./ 2, -s.*dx.*d2x .- c.*dx.^3 ./ 6)
    for j in 1:4
        load = CW.analyse_real(coeff[j],length(p.k))
        @test maxabs((q[j].φ .- free[j].φ .+ load)[2:end]) < 1e-10
    end
end

@testset "Continuous loss rates and inviscid pressure guards" begin
    p = ConformalEuler(points=64,depth=1.,filter_strength=2.,filter_order=3,filter_cutoff=1.)
    u = conformal_state(p,0)
    v = map(zero,u)
    v.y[end] = 1
    @test jacobian_action(p,u,v).y[end] == -2
    @test adjoint_action(p,u,v).y[end] == -2
    @test taylor_jet(p,u,v,2)[2].y[end] == -2
    @test_throws ArgumentError bed_pressure(p,u)
    @test_throws ArgumentError surface_acceleration(p,u)
    @test_throws ArgumentError subsurface_kinematics(p,u,[(0.,-0.5)])
    @test iszero(first(first(subsurface_velocity(p,u,[(0.,-0.5)]))))
    p = ConformalEuler(points=64,filter_strength=1.)
    @test CW.modal_loss(p,length(p.k)) ≈ (1/0.6)^15 rtol=32eps()
    p = FaradayConformalEuler(length=10.,points=32,damping=0.05,frequency=2.)
    for q in (p.k[2],nextfloat(p.k[2]),p.k[12],2π*11/10,1.7)
        @test faraday_floquet(p,q;steps=64).growth_rate ≈ -0.05 atol=1e-13
    end
    p = FaradayConformalEuler(points=32,frequency=2.,damping=0.05,nu_hi=2.,k_hi=4.,
                               p_hi=2,nu_lo=0.02,k_lo=2.,p_lo=2)
    @test CW.modal_loss_at(p,8.5) ≈ 0.05 + 2*((8.5-4)/(p.k[end]-4))^2
    @test CW.modal_loss_at(p,0.75) ≈ 0.05 + 0.02*(2/0.75)^2
    @test CW.modal_loss_at(p,p.k[end]) ≈ 2.05
    for phase in (0.,π,2π,π/2)
        p = FaradayConformalEuler(points=32,amplitude=0.2,frequency=2.,phase=phase)
        @test (WB.TimeReversal() in symmetries(p)) == (phase != π/2)
    end
end
end
