# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module BoundaryTraces

include("regression_fixtures.jl")

@testset "Surface transport and the signed shear branches" begin
    for U in (0.,0.6), Ω in (0.,0.4)
        params = (points=64,depth=1.,current=U,vorticity=Ω,tension=0.05,regime_check=:off)
        p = ConformalEuler(;params...)
        pl = ConformalEuler(;params...,nonlinear=false)
        for s in (-1,1)
            ua,ω = airy_wave(pl;amplitude=0.1,mode=2,direction=s)
            ν = ω-2U
            @test abs(ν^2+Ω*tanh(2)*ν-2tanh(2)*1.2) < 2e-15
            @test translation_error(pl,ua,ω/2) < 1e-14
            @test maxabs(normal_velocity(pl,ua) .- 0.1ω .* sin.(2xs)) < 1e-14
            @test dirichlet_neumann(pl,ua) == normal_velocity(pl,ua)
        end
        u = conformal_state(p,x -> 0.1cos(x),0)
        d = 1+real(u.y[1])
        A(a) = 1+0.1coth(d)*cos(a)
        B(a) = -0.1sin(a)
        us,ws = surface_velocity(p,u)
        n = (ws.*A.(xs).-us.*B.(xs))./hypot.(A.(xs),B.(xs))
        D = [z.w-z.u*B(z.α)/A(z.α) for z in probe_values(p,u,xs)]
        @test maxabs(normal_velocity(p,u).-n) < 1e-14
        @test maxabs(dirichlet_neumann(p,u).-D) < 1e-14
    end
end

function check_bed(p)
    t = t0
    u = conformal_state(p,0,0;t)
    x,z = bed_nodes(p,u;t)
    b = p.moving ? bm.(x,t) : bed.(x)
    slope = p.moving ? bmx.(x,t) : bx.(x)
    rate = p.moving ? bmt.(x,t) : zero(x)
    vel = subsurface_velocity(p,u,collect(zip(x,z));t)
    leak(s) = maxabs(last.(s).+slope.*first.(s).+rate)
    @test maxabs(z.+b) < 1e-14
    @test leak(vel) < 1e-14
    pat = 3.14
    bk = subsurface_kinematics(p,u,collect(zip(x,z));t,p_atm=pat)
    _,pd,pt = bed_pressure(p,u;t,p_atm=pat)
    xx,zz = surface_nodes(p,u;t)
    sf = subsurface_kinematics(p,u,collect(zip(xx,zz));t,p_atm=pat)
    @test leak(getproperty.(bk,:velocity)) < 1e-14
    @test maxabs(getproperty.(bk,:pressure).-pd) < 1e-14
    @test maxabs(getproperty.(bk,:total_pressure).-pt) < 1e-14
    @test maxabs(getproperty.(sf,:total_pressure).-pat) < 1e-14
    # Follow the particle to first order in both space and time.
    h = 1e-5
    r = residual(p,u;t)
    point = (0.4,-0.4)
    v = only(subsurface_velocity(p,u,[point];t))
    tr(s) = collect(only(subsurface_velocity(p,stepu(u,r,s),[point.+s.*v];t=t+s)))
    acc = only(subsurface_kinematics(p,u,[point];t)).acceleration
    @test maxabs((tr(h)-tr(-h))/(2h).-acc) < 1e-10
end

@testset "Impermeability and material acceleration" begin
    for U in (0.,0.4), gauge in (:mean,:anchor)
        check_bed(static_bed(U;gauge))
        check_bed(moving_bed(U,gauge))
    end
end

@testset "Pressure datum, Galilean invariance and forcing coordinates" begin
    dat = (points=64,depth=1.,density=2.,gravity=1.5)
    for p in (FaradayConformalEuler(;dat...,amplitude=0.7,frequency=2.),
              ElectrohydrodynamicConformalEuler(;dat...,chi=0.6),ConformalEuler(;dat...,current=0.7))
        u = conformal_state(p,0,0)
        g = p isa FaradayConformalEuler ? 1.5+0.7cos(2t0) : 1.5
        pe = p isa ElectrohydrodynamicConformalEuler ? 0.6 : 0.
        a = only(subsurface_kinematics(p,u,[(0.25,-0.5)];t=t0,p_atm=5))
        _,pd,pt = bed_pressure(p,u;t=t0,p_atm=5)
        @test a.total_pressure ≈ 5-pe+g atol=1e-14
        @test maxabs(pt.-(5-pe+2g)) < 1e-14
        @test iszero(maxabs(pd))
    end
    samples = map((0.,0.7)) do U
        p = ConformalEuler(;dat...,current=U,tension=0.08)
        only(subsurface_kinematics(p,seed(p),[(0.25,-0.5)];p_atm=5))
    end
    @test abs(samples[1].pressure-samples[2].pressure) < 1e-14
    @test maximum(abs,samples[1].acceleration.-samples[2].acceleration) < 1e-14
    for sym in (:labels,:physical,:modes)
        load = (x,t) -> sym==:modes ? (x==1 ? 0.1 : 0.) : 0.2cos(x)+0.25
        p = ConformalEuler(points=64,depth=1.,pressure=load,pressure_space=sym,tension=0.05,current=0.4)
        u = seed(p)
        x,y = surface_nodes(p,u)
        q = subsurface_kinematics(p,u,collect(zip(x,y));p_atm=1.2)
        ps = 0.2cos.(sym==:physical ? x : xs).+(sym==:modes ? 0. : 0.25)
        @test maxabs(getproperty.(q,:total_pressure).-1.2 .-ps.+0.05 .*surface_curvature(p,u)) < 1e-14
        ax,az = surface_acceleration(p,u)
        @test maxabs(first.(getproperty.(q,:acceleration)).-ax) < 1e-14
        @test maxabs(last.(getproperty.(q,:acceleration)).-az) < 1e-14
    end
end

@testset "Linear traces use the reference strip" begin
    for Q in (ConformalEuler,FaradayConformalEuler,ElectrohydrodynamicConformalEuler)
        p = Q(;points=64,depth=1.,nonlinear=false,regime_check=:off)
        u,ω = airy_wave(p;amplitude=0.1)
        x,y = surface_nodes(p,u)
        @test maxabs(x.-xs) < 1e-14
        @test maxabs(surface_elevation(p,u).-0.1cos.(xs)) < 1e-14
        top = collect(zip(x,y))
        su,sw = surface_velocity(p,u)
        vs = subsurface_velocity(p,u,top)
        @test maxabs(first.(vs).-su) < 1e-14
        @test maxabs(last.(vs).-sw) < 1e-14
        @test first(only(subsurface_velocity(p,u,[(0.,-0.5)]))) ≈ 0.1ω*cosh(0.5)/sinh(1.) atol=1e-14
        top_data = subsurface_kinematics(p,u,top)
        ax,az = surface_acceleration(p,u)
        @test maxabs(first.(getproperty.(top_data,:acceleration)).-ax) < 1e-14
        @test maxabs(last.(getproperty.(top_data,:acceleration)).-az) < 1e-14
        xb,zb = bed_nodes(p,u)
        @test xb ≈ xs
        @test all(==(-1.),zb)
        _,pd,_ = bed_pressure(p,u)
        @test maxabs(pd.-0.1cos.(xs)./cosh(1.)) < 1e-14
    end
end

@testset "Travelling wave on a horizontal bed with $n labels" for n in (63,192)
    p = ConformalEuler(points=n,depth=1.,density=1000.,gravity=9.81)
    u,c,_ = stokes_wave(p;steepness=0.14)
    x,z = bed_nodes(p,u)
    _,pd,pt = bed_pressure(p,u)
    # The bed potential is c(X_b − α), so u_b = c(1 − 1/X_b′).
    D = 1+real(u.y[1])
    A = [1+sum(2p.k[j]*real(u.y[j]*cis(p.k[j]*a))/sinh(p.k[j]*D)
               for j in 2:length(p.k)) for a in 2π*(0:p.N-1)/p.N]
    truth = c.*(1 .-1 ./A)
    for h in (0.,1e-8)
        pts = collect(zip(x,z.+h))
        kin = subsurface_kinematics(p,u,pts)
        vel = subsurface_velocity(p,u,pts)
        @test maxabs(first.(vel).-truth) < 1e-13
        @test maxabs(first.(getproperty.(kin,:velocity)).-truth) < 1e-13
        @test maxabs(getproperty.(kin,:pressure).-pd) < 1e-13
        if iszero(h)
            @test maxabs(last.(vel)) < 1e-14
            @test maxabs(getproperty.(kin,:total_pressure).-pt) < 1e-13
        end
    end
end

@testset "The two crossings next to a vertical tangent" begin
    p = ConformalEuler(points=128,gravity=1e-30,tension=1.,regime_check=:off)
    a = 0.43
    u,c,_ = crapper_wave(p;parameter=a)
    z(w) = w-8im*a^2/(1-a^2)^2+4im*(1/(1+a*exp(-im*w))-1)
    θ = acos(-sqrt(2-((1+a^2)/(2a))^2))
    for b in (0.,-1e-9,-1e-7,-1e-5)
        w = θ+im*b
        r = a*exp(-im*w)
        W = c*(1-((1+r)/(1-r))^2)
        q = only(subsurface_velocity(p,u,[reim(z(w))]))
        @test abs(complex(q[1],-q[2])-W) < 2e-14
    end
    @test_throws DomainError subsurface_velocity(p,u,[reim(z(θ+1e-9im))])
end
end
