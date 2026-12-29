# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Li, Hyman and Choi (2004), equations (2) to (7). The signed Hilbert
# multiplier is applied separately. Only nonnegative distances occur here.
@inline function strip_product(q::T, d::T) where {T}
    (iszero(q) || iszero(d)) && return zero(T)
    isinf(d) && return T(Inf)
    # Saturate the exponent before forming an out-of-range product.
    limit = -T(4)*log(floatmin(T))
    q > limit && d > one(T) && return limit
    d > limit && q > one(T) && return limit
    return min(q*d, limit)
end

@inline function strip_argument(k::T, D::T) where {T}
    isfinite(k) && D > 0 || throw(DomainError((k,D), "Use a finite mode and positive depth."))
    return strip_product(abs(k), D)
end

@noinline strip_range() = throw(OverflowError("The strip multiplier exceeds the scalar range. Use a scaled product or wider arithmetic."))

@inline function finite_strip(x)
    isfinite(x) || strip_range()
    return x
end

@inline function strip_inverse(x::T) where {T}
    x > zero(T) || strip_range()
    return finite_strip(inv(x))
end

@inline saturated(x::T) where {T} = x > (log(T(8)) - log(eps(T)))/2
@inline strip_odd(x) = -expm1(-2x)
@inline strip_even(x) = one(x) + exp(-2x)

@inline function strip_tanh(k::T, D::T) where {T<:AbstractFloat}
    x = strip_argument(k,D)
    saturated(x) && return one(T)
    x < sqrt(eps(T)) && return x*(one(T)-x*x/3)
    return strip_odd(x)/strip_even(x)
end

@inline function strip_coth(k::T, D::T) where {T<:AbstractFloat}
    iszero(k) && return zero(T)
    x = strip_argument(k,D)
    saturated(x) && return one(T)
    x < sqrt(eps(T)) && return (one(T)+x*x/3)*strip_inverse(x)
    return strip_even(x)/strip_odd(x)
end

@inline function twice_decay(x::T) where {T}
    isinf(x) && return zero(T)
    if x > -log(floatmin(T))
        h = exp(-x/2)
        return (2h)*h
    end
    return 2exp(-x)
end

@inline function strip_csch(k::T, D::T) where {T<:AbstractFloat}
    iszero(k) && return zero(T)
    x = strip_argument(k,D)
    x < sqrt(eps(T)) && return (one(T)-x*x/6)*strip_inverse(x)
    return twice_decay(x)/strip_odd(x)
end

@inline function strip_sech(k::T, D::T) where {T<:AbstractFloat}
    x = strip_argument(k,D)
    x < sqrt(eps(T)) && return one(T)-x*x/2
    return twice_decay(x)/strip_even(x)
end

@inline strip_csch2(k,D) = finite_strip(strip_csch(k,D)^2)
@inline strip_sech2(k,D) = strip_sech(k,D)^2

# The derivatives are with respect to D at fixed wavenumber. The small
# argument branch evaluates q/s² without materialising 1/s².
@inline function strip_derivative(k::T, D::T, op::Symbol) where {T}
    q = abs(k)
    (iszero(q) || isinf(D)) && return zero(T)
    s = strip_argument(k,D)
    if op === :coth || op === :csch
        if s < sqrt(eps(T))
            correction = op === :coth ? one(T)-s*s/3 : one(T)+s*s/6
            return -scaled_reciprocal(q,D,correction)
        end
    end
    if s > -log(floatmin(T))/2
        # Keep q inside the exponential when a squared transfer underflows.
        a = op === :coth || op === :tanh ? 2 : 1
        v = exp(log(q) + a*(log(T(2))-s))
        return op === :tanh ? v : -v
    end
    op === :coth && return finite_strip(-(q*strip_csch(q,D))*strip_csch(q,D))
    op === :csch && return finite_strip(-(q*strip_csch(q,D))*strip_coth(q,D))
    op === :tanh && return (q*strip_sech(q,D))*strip_sech(q,D)
    return -(q*strip_sech(q,D))*strip_tanh(q,D)
end

function scaled_reciprocal(q::T, d::T, c::T) where {T}
    mq,eq = frexp(q)
    md,ed = frexp(d)
    exponent = -Int128(eq)-2Int128(ed)
    exponent > typemax(Int) && strip_range()
    exponent < typemin(Int) && return zero(T)
    return finite_strip(ldexp(c/(mq*md*md),Int(exponent)))
end

@inline strip_coth_d(k,D) = strip_derivative(k,D,:coth)
@inline strip_csch_d(k,D) = strip_derivative(k,D,:csch)
@inline strip_tanh_d(k,D) = strip_derivative(k,D,:tanh)
@inline strip_sech_d(k,D) = strip_derivative(k,D,:sech)
@inline coth_d(k,D) = strip_coth_d(k,D)
@inline csch_d(k,D) = strip_csch_d(k,D)
@inline tanh_d(k,D) = strip_tanh_d(k,D)
@inline sech_d(k,D) = strip_sech_d(k,D)

@inline function strip_qcoth(q::T,D::T) where {T}
    iszero(q) && return zero(T)
    s = strip_argument(q,D)
    return finite_strip(s < sqrt(eps(T)) ? (one(T)+s*s/3)/D : abs(q)*strip_coth(q,D))
end

@inline function strip_qcsch(q::T,D::T) where {T}
    iszero(q) && return zero(T)
    s = strip_argument(q,D)
    s < sqrt(eps(T)) && return finite_strip((one(T)-s*s/6)/D)
    s > -log(floatmin(T)) && return exp(log(abs(q))+log(T(2))-s)
    return abs(q)*strip_csch(q,D)
end

# Divide the numerator and denominator by exp(qD). Form distances before
# multiplying by q so that even the largest finite q works at either end.
@inline function strip_ratio(k::T,D::T,β::T,odd::Bool,sinhden::Bool,bed::Bool) where {T<:AbstractFloat}
    -D <= β <= 0 || throw(DomainError(β, "The point must lie inside the strip."))
    s = strip_argument(k,D)
    q = abs(k)
    if isinf(D)
        bed && return zero(T)
        iszero(q) && return odd == sinhden ? one(T) : zero(T)
        return exp(-strip_product(q,-β))
    end
    h = bed ? -β : D+β
    gap = bed ? D+β : -β
    if iszero(q)
        return odd ? (sinhden ? h/D : zero(T)) : (sinhden ? zero(T) : one(T))
    end
    if iszero(h)
        odd && return zero(T)
        return sinhden ? strip_csch(k,D) : strip_sech(k,D)
    elseif iszero(gap)
        odd == sinhden && return one(T)
        return odd ? strip_tanh(k,D) : strip_coth(k,D)
    end
    r = strip_product(q,h)
    if s < sqrt(eps(T))
        odd && sinhden && return (h/D)*(one(T)+(r*r-s*s)/6)
        odd && return r*(one(T)+r*r/6-s*s/2)
        return (one(T)+r*r/2)*(sinhden ? (one(T)-s*s/6)*strip_inverse(s) : one(T)-s*s/2)
    end
    t = strip_product(q,gap)
    factor = (odd ? strip_odd(r) : strip_even(r))/(sinhden ? strip_odd(s) : strip_even(s))
    if t > -log(floatmin(T))
        e = exp(-t/2)
        return (factor*e)*e
    end
    return exp(-t)*factor
end

@inline strip_sinh_ratio(k,D,β) = strip_ratio(k,D,β,true,true,false)
@inline strip_cosh_over_sinh(k,D,β) = strip_ratio(k,D,β,false,true,false)
@inline strip_cosh_ratio(k,D,β) = strip_ratio(k,D,β,false,false,false)
@inline strip_sinh_over_cosh(k,D,β) = strip_ratio(k,D,β,true,false,false)
@inline strip_bed_sinh_ratio(k,D,β) = strip_ratio(k,D,β,true,true,true)
@inline strip_bed_cosh_over_sinh(k,D,β) = strip_ratio(k,D,β,false,true,true)
@inline strip_bed_cosh_ratio(k,D,β) = strip_ratio(k,D,β,false,false,true)
@inline strip_bed_sinh_over_cosh(k,D,β) = strip_ratio(k,D,β,true,false,true)
