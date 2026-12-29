# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats: Double64
using GenericFFT

# Real Parseval inner product on normalized half-spectra:
# weight 1 on mode 1 (mean), weight 2 on positive modes j ⩾ 2.
function surface_halfinner(a, b)
    s = real(a.y[1]) * real(b.y[1]) + real(a.φ[1]) * real(b.φ[1])
    for j in 2:length(a.y)
        s += 2 * real(conj(a.y[j]) * b.y[j] + conj(a.φ[j]) * b.φ[j])
    end
    return s
end

function analytic_inner(a, b)
    s = real(conj(a.R[1]) * b.R[1] + conj(a.V[1]) * b.V[1])
    for j in 2:length(a.R)
        s += real(conj(a.R[j]) * b.R[j] + conj(a.V[j]) * b.V[j])
    end
    return s
end

function random_surface_tangent(p, rng; scale = 0.05)
    m = length(p.k)
    dy = ComplexF64[j == 1 ? scale * randn(rng) : scale * ComplexF64(randn(rng), randn(rng)) / j^2 for j in 1:m]
    dφ = ComplexF64[j == 1 ? 0.0 : scale * ComplexF64(randn(rng), randn(rng)) / j^2 for j in 1:m]
    return (y = dy, φ = dφ)
end

function random_analytic_tangent(p, rng; scale = 0.05)
    m = length(p.k)
    dR = ComplexF64[j == 1 ? 0.0 : scale * ComplexF64(randn(rng), randn(rng)) / j^2 for j in 1:m]
    dV = ComplexF64[j == 1 ? 0.0 : scale * ComplexF64(randn(rng), randn(rng)) / j^2 for j in 1:m]
    return (R = dR, V = dV)
end

@testset "Symmetries: Translation1D, SpatialReflection, ShiftReflect, and TimeReversal" begin
    for d in (Inf, 1.2)
        p = ConformalEuler(length = 2π, points = 32, depth = d, gravity = 1.0, tension = 0.05)
        u = conformal_state(p, x -> 0.06 * cos(x) + 0.02 * sin(2x),
                            x -> 0.04 * sin(x) - 0.015 * cos(2x); mean_level = 0.0)
        syms = symmetries(p)
        @test any(s -> s isa BaseW.Translation1D, syms)
        @test any(s -> s isa BaseW.SpatialReflection, syms)
        @test any(s -> s isa BaseW.ShiftReflect, syms)
        @test any(s -> s isa BaseW.TimeReversal, syms)

        # Equivariance of residual under translation, reflection, and shift-reflect
        r_u = residual(p, u)
        su_t = apply_symmetry(p, BaseW.Translation1D(), u, 0.73)
        r_su_t = residual(p, su_t)
        s_ru_t = apply_symmetry(p, BaseW.Translation1D(), r_u, 0.73)
        @test norm(r_su_t.y - s_ru_t.y) < 1e-12
        @test norm(r_su_t.φ - s_ru_t.φ) < 1e-12
        for s in (BaseW.SpatialReflection(), BaseW.ShiftReflect())
            su = apply_symmetry(p, s, u)
            r_su = residual(p, su)
            s_ru = apply_symmetry(p, s, r_u)
            @test norm(r_su.y - s_ru.y) < 1e-12
            @test norm(r_su.φ - s_ru.φ) < 1e-12
        end

        # TimeReversal is a reversing symmetry: F(R u) == -R F(u)
        tr = BaseW.TimeReversal()
        ru = apply_symmetry(p, tr, u)
        r_ru = residual(p, ru)
        tr_ru = apply_symmetry(p, tr, r_u)
        @test norm(r_ru.y + tr_ru.y) < 1e-12
        @test norm(r_ru.φ + tr_ru.φ) < 1e-12

        # Infinitesimal generator of Translation1D matches finite difference and satisfies equivariance
        # J(u) T(u) == T(F(u)).
        Tu = symmetry_generator(p, BaseW.Translation1D(), u)
        J_Tu = jacobian_action(p, u, Tu)
        T_Fu = symmetry_generator(p, BaseW.Translation1D(), r_u)
        @test norm(J_Tu.y - T_Fu.y) < 1e-11
        @test norm(J_Tu.φ - T_Fu.φ) < 1e-11
    end

    # Dyachenko symmetries
    p_rv = DyachenkoConformalEuler(length = 2π, points = 32, gravity = 1.0)
    p_dp = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0)
    u_dp = conformal_state(p_dp, x -> 0.05 * cos(x) + 0.015 * sin(2x),
                           x -> 0.04 * sin(x) - 0.01 * cos(2x); mean_level = 0.0)
    u_rv = conformal_state(p_rv, u_dp)
    r_rv = residual(p_rv, u_rv)
    su_rv_t = apply_symmetry(p_rv, BaseW.Translation1D(), u_rv, 0.41)
    r_su_rv_t = residual(p_rv, su_rv_t)
    s_ru_rv_t = apply_symmetry(p_rv, BaseW.Translation1D(), r_rv, 0.41)
    @test norm(r_su_rv_t.R - s_ru_rv_t.R) < 1e-12
    @test norm(r_su_rv_t.V - s_ru_rv_t.V) < 1e-12
    su_rv_r = apply_symmetry(p_rv, BaseW.SpatialReflection(), u_rv)
    r_su_rv_r = residual(p_rv, su_rv_r)
    s_ru_rv_r = apply_symmetry(p_rv, BaseW.SpatialReflection(), r_rv)
    @test norm(r_su_rv_r.R - s_ru_rv_r.R) < 1e-12
    @test norm(r_su_rv_r.V - s_ru_rv_r.V) < 1e-12
    Tu_rv = symmetry_generator(p_rv, BaseW.Translation1D(), u_rv)
    J_Tu_rv = jacobian_action(p_rv, u_rv, Tu_rv)
    T_Fu_rv = symmetry_generator(p_rv, BaseW.Translation1D(), r_rv)
    @test norm(J_Tu_rv.R - T_Fu_rv.R) < 1e-11
    @test norm(J_Tu_rv.V - T_Fu_rv.V) < 1e-11
end

@testset "Matrix-free tangents (jacobian_action) and discrete adjoints (adjoint_action)" begin
    rng = MersenneTwister(31415)

    # 1. Flat deep and finite depth (with capillarity, current, damping)
    cases = [
        ("flat deep gravity", ConformalEuler(length = 2π, points = 16, depth = Inf, gravity = 1.0, regime_check = :off)),
        ("flat finite cap+current+damp", ConformalEuler(length = 2π, points = 16, depth = 1.1, gravity = 1.0,
            tension = 0.12, current = 0.2, nu_hi = 0.05, k_hi = 3.0, p_hi = 2, regime_check = :off)),
        ("variable bed :mean", VariableBedConformalEuler(x -> 1.0 + 0.12 * cos(x);
            bed_x = x -> -0.12 * sin(x), length = 2π, points = 16, depth = 1.0,
            tension = 0.05, gauge = :mean, regime_check = :off)),
        ("variable bed :anchor", VariableBedConformalEuler(x -> 1.0 + 0.12 * cos(x);
            bed_x = x -> -0.12 * sin(x), length = 2π, points = 16, depth = 1.0,
            gauge = :anchor, regime_check = :off)),
        ("moving bed", VariableBedConformalEuler((x, t) -> 1.0 + 0.08 * cos(x) * cos(t);
            bed_x = (x, t) -> -0.08 * sin(x) * cos(t),
            bed_t = (x, t) -> -0.08 * cos(x) * sin(t),
            moving = true, length = 2π, points = 16, depth = 1.0, regime_check = :off)),
        ("Faraday forced", FaradayConformalEuler(length = 2π, points = 16, depth = 1.0,
            amplitude = 0.3, frequency = 2.0, tension = 0.04, regime_check = :off)),
        ("EHD conformal welding", ElectrohydrodynamicConformalEuler(length = 2π, points = 16, depth = 1.2,
            gravity = 1.0, tension = 0.25, chi = 0.45, regime_check = :off)),
    ]

    for (label, p) in cases
        @testset "$label" begin
            t0 = 0.37
            u = conformal_state(p, x -> 0.04 * cos(x) + 0.01 * sin(2x),
                                x -> 0.03 * sin(x) - 0.01 * cos(2x); t = t0)
            v = random_surface_tangent(p, rng; scale = 0.03)
            w = random_surface_tangent(p, rng; scale = 0.03)

            F(state) = residual(p, state; t = t0)
            dv = jacobian_action(p, u, v; t = t0)
            r_der = check_derivative(F, u, v, dv; steps = [0.01, 0.005, 0.0025, 0.00125], floor = 1e-13)
            @test passed(r_der)

            r_adj = check_adjoint(
                x -> jacobian_action(p, u, x; t = t0),
                y -> adjoint_action(p, u, y; t = t0),
                v, w; inner = surface_halfinner, atol = 1e-11,
            )
            @test passed(r_adj)
        end
    end

    # 2. DyachenkoConformalEuler tangent and adjoint
    @testset "DyachenkoConformalEuler" begin
        p_rv = DyachenkoConformalEuler(length = 2π, points = 16, gravity = 1.0, regime_check = :off)
        p_dp = ConformalEuler(length = 2π, points = 16, depth = Inf, gravity = 1.0, regime_check = :off)
        u_dp = conformal_state(p_dp, x -> 0.04 * cos(x) + 0.01 * sin(2x),
                               x -> 0.03 * sin(x) - 0.01 * cos(2x); mean_level = 0.0)
        u = conformal_state(p_rv, u_dp)
        v = random_analytic_tangent(p_rv, rng; scale = 0.03)
        w = random_analytic_tangent(p_rv, rng; scale = 0.03)

        dv = jacobian_action(p_rv, u, v)
        r_der = check_derivative(s -> residual(p_rv, s), u, v, dv;
                                 steps = [0.01, 0.005, 0.0025, 0.00125], floor = 1e-13)
        @test passed(r_der)

        r_adj = check_adjoint(
            x -> jacobian_action(p_rv, u, x),
            y -> adjoint_action(p_rv, u, y),
            v, w; inner = analytic_inner, atol = 1e-11,
        )
        @test passed(r_adj)
    end
end

@testset "Arbitrary-order Taylor jets (ray and curved jets up to order 4)" begin
    rng = MersenneTwister(271828)

    for (label, p) in (("deep gravity+cap", ConformalEuler(length = 2π, points = 16, depth = Inf,
                            gravity = 1.0, tension = 0.08, regime_check = :off)),
                       ("finite depth", ConformalEuler(length = 2π, points = 16, depth = 1.0,
                            gravity = 1.0, tension = 0.05, regime_check = :off)))
        @testset "$label" begin
            u = conformal_state(p, x -> 0.03 * cos(x) + 0.01 * sin(2x),
                                x -> 0.02 * sin(x) - 0.008 * cos(2x); mean_level = 0.0)
            v1 = random_surface_tangent(p, rng; scale = 0.02)
            v2 = random_surface_tangent(p, rng; scale = 0.01)
            v3 = random_surface_tangent(p, rng; scale = 0.005)
            v4 = random_surface_tangent(p, rng; scale = 0.002)

            # Ray Taylor jet order 4
            jet_ray = taylor_jet(p, u, v1, 4)
            @test length(jet_ray) == 5
            r_ray = check_taylor(s -> residual(p, s), u, v1, jet_ray;
                                 steps = [0.08, 0.04, 0.02, 0.01], atol = 1e-4)
            @test passed(r_ray)

            # Curved Taylor jet order 4
            series = (u, v1, v2, v3, v4)
            jet_curv = taylor_jet(p, series)
            @test length(jet_curv) == 5
            r_curv = check_taylor(s -> residual(p, s), series, jet_curv;
                                  steps = [0.08, 0.04, 0.02, 0.01], atol = 1e-4)
            @test passed(r_curv)
        end
    end

    # Dyachenko polynomial Taylor jet (exact finite degree!)
    @testset "Dyachenko Taylor jet" begin
        p_rv = DyachenkoConformalEuler(length = 2π, points = 16, gravity = 1.0, regime_check = :off)
        p_dp = ConformalEuler(length = 2π, points = 16, depth = Inf, gravity = 1.0, regime_check = :off)
        u_dp = conformal_state(p_dp, x -> 0.03 * cos(x) + 0.01 * sin(2x),
                               x -> 0.02 * sin(x) - 0.008 * cos(2x); mean_level = 0.0)
        u = conformal_state(p_rv, u_dp)
        v = random_analytic_tangent(p_rv, rng; scale = 0.02)
        jet = taylor_jet(p_rv, u, v, 4)
        # Dyachenko RHS is cubic in (R, V): 4th order jet coefficient along a straight ray MUST vanish.
        @test norm(jet[5].R) < 1e-13
        @test norm(jet[5].V) < 1e-13
        r_ray = check_taylor(s -> residual(p_rv, s), u, v, jet;
                             steps = [0.08, 0.04, 0.02, 0.01], atol = 1e-8)
        @test passed(r_ray)
    end
end

# At rest on deep water a cosine elevation displaces x by h sin(θ),
# θ = kα. With unit density and gravity the potential rate becomes
# −h cos(θ) − sin(θ + kh sin(θ)). Its positive harmonics 2m, 3m, 2m
# have coefficients i k/4, i k²/16, −i k³/48 at orders 1, 2, 3.
function check_physical_pressure(L::T,N,m,opaque) where {T}
    k = 2T(π)*m/L
    dom = BaseW.PeriodicBoxDomain(L,N; depth=T(Inf),gravity=one(T),density=one(T))
    pressure = opaque ? ((x::T,t) -> sin(k*x)) : ((x,t) -> sin(k*x))
    p = ConformalEuler(dom; pressure,pressure_space=:physical)
    u = conformal_state(p,0)
    v,w = map(zero,u),map(zero,u)
    j,l = 2m+1,3m+1
    v.y[m+1] = T(0.5)
    w.φ[j] = im
    J = jacobian_action(p,u,v)
    A = adjoint_action(p,u,w)
    jet = taylor_jet(p,u,v,3)
    if T === Float32 && L == T(0.25) && m == 10 && !opaque
        quadratic = taylor_jet(p,u,v,2)
        @test imag(quadratic[2].φ[j]) ≈ k/4 rtol=8eps(T)
        @test imag(quadratic[3].φ[l]) ≈ k^2/16 rtol=8eps(T)
    end
    expected = (im*k/4,im*k^2/16,-im*k^3/48)
    actual = (jet[2].φ[j],jet[3].φ[l],jet[4].φ[j])

    # Differentiate only the primal residual. Scale each step by 1/k and
    # include the inverse factorial in each centred difference.
    R(h) = residual(p,(y=h*v.y,φ=u.φ)).φ
    δ = eps(T)^(one(T)/3)/k
    d1 = (R(δ)-R(-δ))/(2δ)
    h = 2eps(T)^(one(T)/6)/k
    d2 = (16*(R(h)[l]+R(-h)[l])-30*R(zero(T))[l]-R(2h)[l]-R(-2h)[l])/(24h^2)
    s = 2eps(T)^(one(T)/7)/k
    odd(r) = R(r)[j]-R(-r)[j]
    d3 = (8odd(2s)-13odd(s)-odd(3s))/(48s^3)
    centred = (d1[j],d2,d3)

    # The independent centred estimates balance rounding and truncation
    # at O(ε^(2/3)), O(ε^(4/6)) and O(ε^(4/7)), respectively.
    fd = (16eps(T)^(T(2)/3),16eps(T)^(T(2)/3),32eps(T)^(T(4)/7))
    # Allow for phase rounding over m periods and for the successive
    # stages of the padded Fourier transforms, even in the lowest mode.
    stages = ceil(Int,log2(p.M))
    tol = opaque ? (128eps(T)^(T(4)/5),64eps(T)^(T(7)/9),96eps(T)^(T(2)/3)) :
                   ntuple(_ -> 8(m+stages)*eps(T),3)
    @test J.φ[j] ≈ expected[1] rtol=tol[1]
    @test real(A.y[m+1])/2 ≈ k/4 rtol=tol[1]
    @test surface_halfinner(J,w) ≈ surface_halfinner(v,A) rtol=32eps(T)
    @test J.φ[j] ≈ d1[j] rtol=fd[1]+tol[1]
    @test surface_halfinner(v,A) ≈ 2imag(d1[j]) rtol=fd[1]+tol[1]
    for n in 1:3
        @test actual[n] ≈ expected[n] rtol=tol[n]
        @test actual[n] ≈ centred[n] rtol=fd[n]+tol[n]
    end
end

@testset "Physical pressure harmonics in the tangent, adjoint and jets" begin
    check_physical_pressure(0.25f0,64,10,false)
    for T in (Float32,Float64,Double64,BigFloat), opaque in (false,true)
        for L in (T(0.25),2T(π),T(50)), m in (1,10,20)
            @testset "$T, L = $L, mode $m, opaque = $opaque" begin
                check_physical_pressure(L,128,m,opaque)
            end
        end
    end
end

@testset "Smooth scalar pressures and their Taylor coefficients" begin
    for T in (Float32,Float64,Double64,BigFloat)
        P = ConformalWaterWaves.PressureTaylor{T,5}
        s = P(T[0,1,0,0,0,0])
        x = s + T(0.25)
        @test real(float(x)) === x
        @test convert(P,x) === x
        @test one(x).c == T[1,0,0,0,0,0]
        @test zero(P).c == zeros(T,6)
        @test (1/(1-s)).c == ones(T,6)
        @test exp(-s^2).c == T[1,0,-1,0,0.5,0]
        @test ((1+s)^(-2)).c == T[1,-2,3,-4,5,-6]
        @test abs(-x).c == x.c
        @test abs(-s^2).c == (s^(2//1)).c
        @test_throws DomainError abs(s)
        a,b = sincos(s)
        @test a.c ≈ T[0,1,0,-1//6,0,1//120] rtol=8eps(T)
        @test b.c ≈ T[1,0,-1//2,0,1//24,0] rtol=8eps(T)
        for y in (sqrt(x*x),log(exp(x)),atan(tan(x)),asin(sin(x)),acos(cos(x)),
                  (1+x)^T(0.5)*sqrt(1+x)-1,log(2^x)/log(T(2)))
            @test y.c ≈ x.c atol=1024eps(T)
        end
        @test (tanh(x)*cosh(x)).c ≈ sinh(x).c atol=64eps(T)
        @test tanh(1000+x).c ≈ one(x).c atol=eps(T)
        tiny = eps(T)^2
        @test tanh(s+tiny).c[1] ≈ tiny rtol=4eps(T)
        # An explicit return of a real constant is independent of position.
        p = ConformalEuler(BaseW.PeriodicBoxDomain(T(1),16; depth=T(Inf),
            gravity=one(T),density=one(T)); pressure=(x,t) -> t,pressure_space=:physical)
        @test iszero(ConformalWaterWaves.pressure_coefficients(p,T[0,1],one(T),3))
    end
end

@testset "Opaque pressure callbacks and refinement guard" begin
    make(f) = ConformalEuler(points=32,pressure=f,pressure_space=:physical)
    # A type assertion inside the callback raises TypeError for a series.
    typed = make((x,t) -> sin((x::Float64)+t))
    D = ConformalWaterWaves.pressure_coefficients(typed,[0.0],0.25,3)
    @test D[:,1] ≈ [cos(0.25),-sin(0.25)/2,-cos(0.25)/6] rtol=1e-8
    # Local pressure and slope both vanish at some nodes. The step check
    # must allow for cancellation there, even in a concrete float callback.
    function check_pressure_extrema(::Type{T}) where {T}
        L = T(0.25)
        k = 2T(π)*10/L
        dom = BaseW.PeriodicBoxDomain(L,128; depth=T(Inf),gravity=one(T),density=one(T))
        x = T[L*j/256 for j in 0:255]
        for (f,d) in (((x::T,t) -> sin(k*x)^2, k*sin.(2k*x)),
                      ((x::T,t) -> cos(k*x)-1,-k*sin.(k*x)))
            p = ConformalEuler(dom;pressure=f,pressure_space=:physical)
            slope = ConformalWaterWaves.pressure_coefficients(p,x,zero(T),1)
            @test maximum(abs,vec(slope)-d)/k < 512eps(T)^(T(4)/5)
        end
    end
    foreach(check_pressure_extrema,(Float32,Float64,Double64,BigFloat))
    # At x = 0 the two centred slopes sample very different phases.
    h = eps(Float64)^(1/5)/last(typed.k)
    p = make((x::Float64,t) -> sin(3x/h))
    u = conformal_state(p,0)
    v = map(zero,u)
    v.y[2] = 0.5
    w = map(zero,u)
    w.φ[3] = im
    @test_throws "opaque pressure callback" jacobian_action(p,u,v)
    @test_throws "opaque pressure callback" adjoint_action(p,u,w)
    @test_throws "opaque pressure callback" taylor_jet(p,u,v,3)
    # Errors other than unsupported types must be visible to the caller.
    bad = make((x,t) -> x isa AbstractFloat ? x : error("pressure failure"))
    @test_throws ErrorException jacobian_action(bad,u,v)
end

include("residual_consistency.jl")
