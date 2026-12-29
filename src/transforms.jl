# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import LinearAlgebra: mul!
using LinearAlgebra: dot, norm
import FFTW
using FFTW: plan_rfft, plan_brfft, plan_fft!, plan_bfft!

# Generic real and complex Fourier transform wrappers supporting FFTW for
# Float32/Float64 (strictly single-threaded for deterministic reductions) and
# GenericFFT for Double64, BigFloat, and other AbstractFloat precisions.

enough_points(::Type{T}, least::Integer) where {T} =
    T <: Union{Float32, Float64} ? 2 * nextprod((2, 3, 5), cld(max(Int(least), 2), 2)) :
    nextpow(2, max(Int(least), 2))

struct GenericRealForward{P, C}
    plan::P
    buf::C
end

struct GenericRealBackward{P, C}
    plan::P
    buf::C
end

function make_real_plans(::Type{T}, M::Int) where {T <: Union{Float32, Float64}}
    x = zeros(T, M)
    c = zeros(Complex{T}, M ÷ 2 + 1)
    fwd = plan_rfft(x; flags = FFTW.ESTIMATE, num_threads = 1)
    bwd = plan_brfft(c, M; flags = FFTW.ESTIMATE, num_threads = 1)
    return fwd, bwd
end

function make_real_plans(::Type{T}, M::Int) where {T <: AbstractFloat}
    buf = zeros(Complex{T}, M)
    applicable(plan_fft!, buf, 1:1) || throw(ArgumentError(
        "Load GenericFFT before creating conformal solvers in precision $T."))
    return GenericRealForward(plan_fft!(buf), buf), GenericRealBackward(plan_bfft!(buf), buf)
end

function mul!(half::AbstractVector{Complex{T}}, F::GenericRealForward, x::AbstractVector{T}) where {T}
    buf = F.buf
    @inbounds for i in eachindex(x)
        buf[i] = Complex{T}(x[i])
    end
    F.plan * buf
    buf[1] = Complex{T}(real(buf[1]))
    @inbounds for j in eachindex(half)
        half[j] = buf[j]
    end
    return half
end

function mul!(x::AbstractVector{T}, B::GenericRealBackward, half::AbstractVector{Complex{T}}) where {T}
    buf = B.buf
    M = length(buf)
    nh = length(half)
    if nh < M ÷ 2 + 1
        fill!(buf, zero(Complex{T}))
    end
    @inbounds buf[1] = Complex{T}(real(half[1]))
    nyq = iseven(M) && nh == M ÷ 2 + 1
    top = nyq ? nh - 1 : nh
    @inbounds for j in 2:top
        v = half[j]
        buf[j] = v
        buf[M + 2 - j] = conj(v)
    end
    if nyq
        @inbounds buf[nh] = Complex{T}(real(half[nh]))
    end
    B.plan * buf
    @inbounds for i in eachindex(x)
        x[i] = real(buf[i])
    end
    return x
end

function make_complex_plans(::Type{T}, M::Int) where {T <: Union{Float32, Float64}}
    buf = zeros(Complex{T}, M)
    fwd = plan_fft!(buf; flags = FFTW.ESTIMATE, num_threads = 1)
    bwd = plan_bfft!(buf; flags = FFTW.ESTIMATE, num_threads = 1)
    return fwd, bwd
end

function make_complex_plans(::Type{T}, M::Int) where {T <: AbstractFloat}
    buf = zeros(Complex{T}, M)
    applicable(plan_fft!, buf, 1:1) || throw(ArgumentError(
        "Load GenericFFT before creating conformal solvers in precision $T."))
    return plan_fft!(buf), plan_bfft!(buf)
end

# Synthesis of normalised nonnegative modes (zeroth mode = mean, Nyquist omitted)
# onto an arbitrary grid of length M ⩾ 2 * length(a) (or M > 2*(length(a)-1)).
function synth_real(a::AbstractVector{Complex{T}}, M::Int) where {T <: AbstractFloat}
    nh = M ÷ 2 + 1
    1 <= length(a) <= cld(M,2) || throw(ArgumentError(
        "Grid size $M is too small to represent $(length(a)) nonnegative modes."))
    spec = zeros(Complex{T}, nh)
    @inbounds for j in eachindex(a)
        spec[j] = a[j]
    end
    _, bwd = make_real_plans(T, M)
    out = Vector{T}(undef, M)
    mul!(out, bwd, spec)
    return out
end

function analyse_real(x::AbstractVector{T}, nmodes::Int) where {T <: AbstractFloat}
    M = length(x)
    nh = M ÷ 2 + 1
    1 <= nmodes <= nh || throw(ArgumentError(
        "Cannot extract $nmodes modes from a grid of length $M."))
    fwd, _ = make_real_plans(T, M)
    spec = Vector{Complex{T}}(undef, nh)
    mul!(spec, fwd, x)
    invM = inv(T(M))
    out = Vector{Complex{T}}(undef, nmodes)
    @inbounds for j in 1:nmodes
        out[j] = spec[j] * invM
    end
    out[1] = Complex{T}(real(out[1]))
    return out
end
# Host copies are only necessary for backends without a native plan.
host_array(a::Array) = a
host_array(a::AbstractArray) = Array(a)
host_state(u::NamedTuple) = map(host_array,u)

struct StripFFT{T,F,B}
    M::Int
    k::Vector{T}
    spec::Vector{Complex{T}}
    forward::F
    backward::B
end

function StripFFT(::Type{T}, M, L) where {T}
    f,b = make_real_plans(T,M)
    k = T[(2T(π)/L)*n for n in 0:M÷2]
    return StripFFT(M,k,zeros(Complex{T},length(k)),f,b)
end

@inline unchanged(z,q) = z
@inline first_derivative(z,q) = im*q*z
@inline second_derivative(z,q) = -q*q*z
@inline hilbert_mode(z,q) = iszero(q) ? zero(z) : -im*z

function synth_real!(out, fft::StripFFT, a, op=unchanged)
    length(a) <= cld(fft.M,2) || throw(DimensionMismatch("Too many Fourier modes."))
    @inbounds for j in eachindex(a)
        fft.spec[j] = op(a[j],fft.k[j])
    end
    @inbounds for j in length(a)+1:length(fft.spec)
        fft.spec[j] = 0
    end
    mul!(out,fft.backward,fft.spec)
    return out
end

function analyse_real!(out, fft::StripFFT{T}, x, op=unchanged) where {T}
    length(out) <= length(fft.spec) || throw(DimensionMismatch("Too many Fourier modes."))
    mul!(fft.spec,fft.forward,x)
    scale = inv(T(fft.M))
    @inbounds for j in eachindex(out)
        out[j] = op(fft.spec[j]*scale,fft.k[j])
    end
    out[1] = real(out[1])
    return out
end

function grid_operator!(out,fft::StripFFT{T},x,op,m=cld(fft.M,2)) where {T}
    1 <= m <= cld(fft.M,2) || throw(DimensionMismatch("Invalid projection band."))
    mul!(fft.spec,fft.forward,x)
    scale = inv(T(fft.M))
    @inbounds for j in 1:m
        fft.spec[j] = op(fft.spec[j]*scale,fft.k[j])
    end
    @inbounds for j in m+1:length(fft.spec)
        fft.spec[j] = 0
    end
    mul!(out,fft.backward,fft.spec)
    return out
end

# The negative frequency with index -n occupies slot M+1-n.
function synth_negative!(dest,backward,a,k,derivative=false)
    fill!(dest,zero(eltype(dest)))
    dest[1] = derivative ? zero(eltype(dest)) : a[1]
    @inbounds for j in 2:length(a)
        dest[length(dest)+2-j] = derivative ? -im*k[j]*a[j] : a[j]
    end
    backward * dest
    return dest
end

function analyse_negative!(a,forward,buf)
    forward * buf
    a[1] = buf[1]/length(buf)
    @inbounds for j in 2:length(a)
        a[j] = buf[length(buf)+2-j]/length(buf)
    end
    return a
end

@inline function eval_half_series_deriv(a::AbstractVector{Complex{T}},k::AbstractVector{T},α::Real,order::Integer) where {T}
    order >= 0 || throw(ArgumentError("Derivative order must be nonnegative."))
    length(k) >= length(a) || throw(DimensionMismatch("Missing wavenumbers."))
    v = iszero(order) ? real(a[1]) : zero(T)
    # Sum the typically smallest terms first and avoid a long phase recurrence.
    z = zero(T)
    @inbounds for j in length(a):-1:2
        coeff = iszero(order) ? a[j] : a[j]*(im*k[j])^order
        z += real(coeff*cis(k[j]*T(α)))
    end
    return v+2z
end

@inline eval_half_series(a,k,α) = eval_half_series_deriv(a,k,α,0)
