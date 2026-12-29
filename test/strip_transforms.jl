# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats
using GenericFFT

@testset "Overflow-free strip kernels across precisions" begin
    CWW = ConformalWaterWaves
    setprecision(BigFloat, 512) do
        for T in (Float32, Float64, Double64, BigFloat)
            # Extreme argument regression: floatmax(T) * 0 must never yield NaN
            kmax = floatmax(T)
            Dhalf = T(0.5)
            for fn in (CWW.strip_sinh_ratio, CWW.strip_cosh_over_sinh,
                       CWW.strip_cosh_ratio, CWW.strip_sinh_over_cosh,
                       CWW.strip_bed_sinh_ratio, CWW.strip_bed_cosh_over_sinh,
                       CWW.strip_bed_cosh_ratio, CWW.strip_bed_sinh_over_cosh)
                for β in (zero(T), -Dhalf, -Dhalf / 2)
                    v = fn(kmax, Dhalf, β)
                    @test isfinite(v)
                    @test !isnan(v)
                end
            end

            # Verify all scalar strip multipliers against 512-bit BigFloat exact formulas
            Ds = T[T(0.125), T(1.0), T(7.5)]
            ks = T[zero(T), sqrt(eps(T)) / 20, sqrt(eps(T)), T(1e-3), T(0.37), T(2.5), T(30.0), T(500.0)]
            tol = T === Float32 ? 64eps(T) : 128eps(T)
            for D in Ds, k in ks
                qB, DB = BigFloat(abs(k)), BigFloat(D)
                sB = qB * DB
                t_ref = iszero(qB) ? BigFloat(0) : tanh(sB)
                c_ref = iszero(qB) ? BigFloat(0) : coth(sB)
                cs_ref = iszero(qB) ? BigFloat(0) : csch(sB)
                se_ref = iszero(qB) ? BigFloat(1) : sech(sB)

                @test isapprox(BigFloat(CWW.strip_tanh(k, D)), t_ref; atol = tol, rtol = tol)
                @test isapprox(BigFloat(CWW.strip_sech(k, D)), se_ref; atol = tol, rtol = tol)
                if isfinite(T(c_ref))
                    @test isapprox(BigFloat(CWW.strip_coth(k, D)), c_ref; atol = tol, rtol = tol)
                end
                if isfinite(T(cs_ref))
                    @test isapprox(BigFloat(CWW.strip_csch(k, D)), cs_ref; atol = tol, rtol = tol)
                end

                # Derivatives wrt D
                if !iszero(qB)
                    dcoth_ref = -qB * csch(sB)^2
                    dcsch_ref = -qB * csch(sB) * coth(sB)
                    dtanh_ref = qB * sech(sB)^2
                    dsech_ref = -qB * sech(sB) * tanh(sB)
                    if isfinite(T(dcoth_ref)) && abs(dcoth_ref) < floatmax(T) / 16
                        @test isapprox(BigFloat(CWW.strip_coth_d(k, D)), dcoth_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_csch_d(k, D)), dcsch_ref; atol = tol, rtol = tol)
                    end
                    @test isapprox(BigFloat(CWW.strip_tanh_d(k, D)), dtanh_ref; atol = tol, rtol = tol)
                    @test isapprox(BigFloat(CWW.strip_sech_d(k, D)), dsech_ref; atol = tol, rtol = tol)
                end

                # Interior transfer ratios at five vertical levels
                for frac in (T(0), T(0.1), T(0.5), T(0.9), T(1))
                    β = -frac * D
                    βB = BigFloat(β)
                    if iszero(qB)
                        @test isapprox(BigFloat(CWW.strip_sinh_ratio(k, D, β)), (DB + βB) / DB; atol = tol)
                        @test isapprox(BigFloat(CWW.strip_bed_sinh_ratio(k, D, β)), (-βB) / DB; atol = tol)
                        @test isapprox(BigFloat(CWW.strip_cosh_ratio(k, D, β)), BigFloat(1); atol = tol)
                    else
                        sr_ref = sinh(qB * (DB + βB)) / sinh(sB)
                        cs_r_ref = cosh(qB * (DB + βB)) / sinh(sB)
                        cr_ref = cosh(qB * (DB + βB)) / cosh(sB)
                        sc_r_ref = sinh(qB * (DB + βB)) / cosh(sB)
                        bsr_ref = sinh(-qB * βB) / sinh(sB)
                        bcs_ref = cosh(-qB * βB) / sinh(sB)
                        bcr_ref = cosh(-qB * βB) / cosh(sB)
                        bsc_ref = sinh(-qB * βB) / cosh(sB)

                        @test isapprox(BigFloat(CWW.strip_sinh_ratio(k, D, β)), sr_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_cosh_ratio(k, D, β)), cr_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_sinh_over_cosh(k, D, β)), sc_r_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_bed_sinh_ratio(k, D, β)), bsr_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_bed_cosh_ratio(k, D, β)), bcr_ref; atol = tol, rtol = tol)
                        @test isapprox(BigFloat(CWW.strip_bed_sinh_over_cosh(k, D, β)), bsc_ref; atol = tol, rtol = tol)
                        if isfinite(T(cs_r_ref)) && abs(cs_r_ref) < floatmax(T) / 16
                            @test isapprox(BigFloat(CWW.strip_cosh_over_sinh(k, D, β)), cs_r_ref; atol = tol, rtol = tol)
                            @test isapprox(BigFloat(CWW.strip_bed_cosh_over_sinh(k, D, β)), bcs_ref; atol = tol, rtol = tol)
                        end
                    end
                end
            end

            # Infinite depth limits
            for k in T[T(0), T(0.5), T(3.0), T(100.0)]
                @test CWW.strip_tanh(k, T(Inf)) == (iszero(k) ? zero(T) : one(T))
                @test CWW.strip_coth(k, T(Inf)) == (iszero(k) ? zero(T) : one(T))
                @test CWW.strip_csch(k, T(Inf)) == zero(T)
                @test CWW.strip_sech(k, T(Inf)) == (iszero(k) ? one(T) : zero(T))
                @test isapprox(CWW.strip_sinh_ratio(k, T(Inf), -T(0.4)), exp(-abs(k) * T(0.4)); rtol = 32eps(T))
                @test CWW.strip_bed_sinh_ratio(k, T(Inf), -T(0.4)) == zero(T)
            end
        end
    end
end

@testset "Transforms, even/odd parity, and exact dealiasing" begin
    CWW = ConformalWaterWaves
    for T in (Float32, Float64, Double64, BigFloat)
        for least in (10, 26, 31, 32, 65, 128)
            M = CWW.enough_points(T, least)
            @test iseven(M)
            @test M >= least
        end
    end

    # Even N=32 and odd N=31 retain the exact same 16 nonnegative modes (0..15)
    for T in (Float32, Float64, Double64, BigFloat)
        rng = MersenneTwister(42)
        for N in (31, 32)
            m = cld(N, 2)
            @test m == 16
            L = 2T(π)
            k = T[(2T(π) / L) * n for n in 0:m-1]
            c = Complex{T}[j == 1 ? T(0.3) : Complex{T}(T(randn(rng)) / j^2, T(randn(rng)) / j^2) for j in 1:m]
            x = CWW.synth_real(c, N)
            c2 = CWW.analyse_real(x, m)
            @test maximum(abs, c2 - c) < 64eps(T)

            # Check eval_half_series_deriv orders 0, 1, 2 against direct Fourier sum
            α = T(1.234567)
            v0 = real(c[1]) + sum(2 * real(c[j] * cis(k[j] * α)) for j in 2:m)
            v1 = sum(2 * real(im * k[j] * c[j] * cis(k[j] * α)) for j in 2:m)
            v2 = sum(2 * real((-k[j]^2) * c[j] * cis(k[j] * α)) for j in 2:m)
            @test isapprox(CWW.eval_half_series(c, k, α), v0; atol = 64eps(T))
            @test isapprox(CWW.eval_half_series_deriv(c, k, α, 1), v1; atol = 256eps(T))
            @test isapprox(CWW.eval_half_series_deriv(c, k, α, 2), v2; atol = 1024eps(T))
        end
    end

    # Direct quadratic convolution check: padding ⩾ 2 eliminates all quadratic aliasing
    N = 31
    m = cld(N, 2) # modes 0..15, highest mode K = 15
    M = CWW.enough_points(Float64, 2 * N) # ⩾ 62 > 3*15 = 45
    fft = CWW.StripFFT(Float64, M, 2π)
    rng = MersenneTwister(123)
    a = ComplexF64[j == 1 ? 0.4 : ComplexF64(randn(rng), randn(rng)) / j for j in 1:m]
    b = ComplexF64[j == 1 ? -0.2 : ComplexF64(randn(rng), randn(rng)) / j for j in 1:m]
    fa, fb = zeros(Float64, M), zeros(Float64, M)
    CWW.synth_real!(fa, fft, a)
    CWW.synth_real!(fb, fft, b)
    prod_fft = zeros(ComplexF64, m)
    CWW.analyse_real!(prod_fft, fft, fa .* fb)
    # Direct exact Fourier convolution on full signed spectrum -15..15
    full_c(v, idx) = idx == 0 ? v[1] : (idx > 0 ? v[idx + 1] : conj(v[-idx + 1]))
    prod_direct = zeros(ComplexF64, m)
    K = m - 1
    for n in 0:K
        s = 0.0 + 0.0im
        for p in -K:K
            q = n - p
            if -K <= q <= K
                s += full_c(a, p) * full_c(b, q)
            end
        end
        prod_direct[n + 1] = s
    end
    @test maximum(abs, prod_fft - prod_direct) < 1e-13
end
