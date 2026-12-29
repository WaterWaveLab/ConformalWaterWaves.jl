# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Evaluate a smooth scalar pressure on x + s. The coefficient at index n+1
# is the nth spatial derivative divided by n!. Keep the order in the type
# so that even zero(typeof(x)) and promoted constants have the right order.
struct PressureTaylor{T <: AbstractFloat,N} <: Real
    c::Vector{T}
    PressureTaylor{T,N}(c::Vector{T}) where {T <: AbstractFloat,N} = new{T,N}(c)
end

function PressureTaylor{T,N}(x::Real) where {T <: AbstractFloat,N}
    c = zeros(T,N+1)
    c[1] = x
    return PressureTaylor{T,N}(c)
end

Base.convert(::Type{P}, x::P) where {P <: PressureTaylor} = x
Base.convert(::Type{P}, x::Real) where {P <: PressureTaylor} = P(x)
Base.convert(::Type{PressureTaylor{T,N}}, x::PressureTaylor{S,N}) where {T <: AbstractFloat,S <: AbstractFloat,N} =
    PressureTaylor{T,N}(T.(x.c))
Base.promote_rule(::Type{PressureTaylor{T,N}}, ::Type{S}) where {T,N,S <: Real} =
    PressureTaylor{promote_type(T,S),N}
Base.promote_rule(::Type{PressureTaylor{T,N}}, ::Type{PressureTaylor{S,N}}) where {T <: AbstractFloat,S <: AbstractFloat,N} =
    PressureTaylor{promote_type(T,S),N}
# Base promotes BigFloat with other reals to BigFloat in the reverse order.
Base.promote_rule(::Type{BigFloat}, ::Type{P}) where {P <: PressureTaylor} =
    promote_rule(P,BigFloat)
Base.zero(::Type{P}) where {P <: PressureTaylor} = P(0)
Base.one(::Type{P}) where {P <: PressureTaylor} = P(1)
Base.float(x::PressureTaylor) = x
Base.real(x::PressureTaylor) = x
Base.:+(a::PressureTaylor) = a
Base.:-(a::P) where {P <: PressureTaylor} = P(-a.c)
Base.:+(a::P,b::P) where {P <: PressureTaylor} = P(a.c + b.c)
Base.:-(a::P,b::P) where {P <: PressureTaylor} = P(a.c - b.c)
Base.:/(a::P,b::P) where {P <: PressureTaylor} = P(_scalar_jet_div(a.c,b.c))
Base.inv(x::PressureTaylor) = one(x)/x

function Base.:*(a::P,b::P) where {P <: PressureTaylor}
    c = zero(a.c)
    for n in eachindex(c), j in 1:n
        c[n] += a.c[j]*b.c[n+1-j]
    end
    return P(c)
end

function Base.:^(x::PressureTaylor, n::Integer)
    n < 0 && return Base.power_by_squaring(inv(x),unsigned(abs(n)))
    return Base.power_by_squaring(x,n)
end
Base.:^(x::PressureTaylor, a::AbstractFloat) = isinteger(a) ? x^Int(a) : exp(a*log(x))
Base.:^(x::PressureTaylor, a::Rational) = isinteger(a) ? x^numerator(a) : exp(a*log(x))
Base.:^(x::PressureTaylor, a::PressureTaylor) = exp(a*log(x))
Base.:^(x::AbstractFloat, a::PressureTaylor) = exp(a*log(x))
Base.:^(x::Integer, a::PressureTaylor{T}) where {T} = exp(a*log(T(x)))

function Base.abs(x::PressureTaylor)
    # At an even-order zero the first nonzero coefficient fixes the sign
    # on both sides of the expansion point. An odd-order zero gives a cusp.
    j = findfirst(!iszero,x.c)
    isnothing(j) && return x
    iseven(j) && throw(DomainError(x.c[1],"Pressure must be smooth at the evaluation point."))
    return signbit(x.c[j]) ? -x : x
end

function Base.sqrt(x::P) where {P <: PressureTaylor}
    y = zero(x.c)
    y[1] = sqrt(x.c[1])
    all(iszero,x.c) && return zero(x)
    for n in 2:length(y)
        s = x.c[n]
        for j in 2:n-1
            s -= y[j]*y[n+1-j]
        end
        y[n] = s/(2y[1])
    end
    return P(y)
end

# Integrate y′(s) = f′(x(s)) x′(s) coefficient by coefficient.
function _pressure_primitive(x::P,y0,d::P) where {P <: PressureTaylor}
    y = zero(x.c)
    y[1] = y0
    for n in 1:length(y)-1
        for j in 1:n
            y[n+1] += j*x.c[j+1]*d.c[n-j+1]
        end
        y[n+1] /= n
    end
    return P(y)
end
Base.log(x::PressureTaylor) = _pressure_primitive(x,log(x.c[1]),inv(x))
Base.atan(x::PressureTaylor) = _pressure_primitive(x,atan(x.c[1]),inv(1+x*x))
Base.asin(x::PressureTaylor) = _pressure_primitive(x,asin(x.c[1]),inv(sqrt(1-x*x)))
Base.acos(x::PressureTaylor) = _pressure_primitive(x,acos(x.c[1]),-inv(sqrt(1-x*x)))
Base.exp(x::P) where {P <: PressureTaylor} = P(_scalar_jet_exp(x.c,one(eltype(x.c))))

# The sine and cosine recurrences differ from their hyperbolic counterparts
# only by the sign of the cosine derivative.
function _pressure_pair(x::P,hyperbolic) where {P <: PressureTaylor}
    s,c = zero(x.c),zero(x.c)
    a = x.c[1]
    s[1],c[1] = hyperbolic ? (sinh(a),cosh(a)) : sincos(a)
    for n in 1:length(s)-1
        for j in 1:n
            v = j*x.c[j+1]
            s[n+1] += v*c[n-j+1]
            c[n+1] += v*s[n-j+1]
        end
        s[n+1] /= n
        c[n+1] /= hyperbolic ? n : -n
    end
    return P(s),P(c)
end
Base.sincos(x::PressureTaylor) = _pressure_pair(x,false)
Base.sin(x::PressureTaylor) = first(sincos(x))
Base.cos(x::PressureTaylor) = last(sincos(x))
Base.sinh(x::PressureTaylor) = first(_pressure_pair(x,true))
Base.cosh(x::PressureTaylor) = last(_pressure_pair(x,true))
function Base.tan(x::PressureTaylor)
    s,c = sincos(x)
    return s/c
end
function Base.tanh(x::PressureTaylor)
    # Avoid overflow in sinh(x)/cosh(x) for large arguments.
    a = signbit(x.c[1]) ? -1 : 1
    z = (-2a)*x
    e = exp(z)
    num = 1-e
    num.c[1] = -expm1(z.c[1])
    return a*num/(1+e)
end

# Seed the callback with x + s at each physical node. A scalar result
# independent of x contributes only to the residual, already computed.
function _pressure_taylor!(D::Matrix{T},f,x,t,::Val{N}) where {T,N}
    for i in eachindex(x)
        z = PressureTaylor{T,N}(x[i])
        z.c[2] = one(T)
        y = try
            f(z,t)
        catch err
            err isa Union{MethodError,TypeError} || rethrow()
            return false
        end
        if y isa PressureTaylor
            for n in 1:N
                D[n,i] = y.c[n+1]
            end
        else
            T(y)  # Require the same scalar result type as the residual.
        end
    end
    return true
end

function _unresolved_pressure(x)
    throw(ArgumentError("Cannot differentiate the opaque pressure callback reliably at x = $x. " *
        "It may vary faster than the grid resolves. Refine the grid, increase precision " *
        "or accept a generic real argument in pressure(x,t)."))
end

# Compare fourth-order centred slopes at h and h/2. Allow for cancellation
# at extrema and for rounding of both the pressure and the input coordinate.
function _pressure_slope(f,x::T,t,h,k_scale,amplitude) where {T}
    x-h/2 < x < x+h/2 || _unresolved_pressure(x)
    a,b = T(f(x-h/2,t)),T(f(x+h/2,t))
    c,d = T(f(x-h,t)),T(f(x+h,t))
    e,g = T(f(x-2h,t)),T(f(x+2h,t))
    coarse = (8*(d-c)-(g-e))/(12h)
    fine = (8*(b-a)-(d-c))/(6h)
    scale = max(abs(a),abs(b),abs(c),abs(d),abs(e),abs(g))
    # A pressure such as cos(k*x)-1 can vanish together with its slope.
    # Local samples alone then underestimate cancellation in the callback.
    roundoff = 16eps(T)*(amplitude+(1+k_scale*abs(x))*scale)/h
    abs(fine-coarse) <= max(roundoff,max(abs(coarse),abs(fine))/16) ||
        _unresolved_pressure(x)
    return coarse
end

# Interpolate the smooth callback in a symmetric neighbourhood of each
# physical abscissa. Row n of W maps samples to p⁽ⁿ⁾/n!, for n ⩾ 2.
function pressure_weights(::Type{T},order,radius,h) where {T}
    W = zeros(T,order,radius)
    for j in 1:radius
        a = zeros(T,order+1)
        a[1] = one(T)
        for i in -radius:radius
            i == j && continue
            for n in order:-1:1
                a[n+1] = (a[n]-i*a[n+1])/(j-i)
            end
            a[1] *= -T(i)/(j-i)
        end
        for n in 2:order
            W[n,j] = a[n+1]/h^n
        end
    end
    return W
end

function _pressure_stencil!(D::Matrix{T},f,x,t,h,radius,base) where {T}
    order = size(D,1)
    W = pressure_weights(T,order,radius,h)
    fill!(D,zero(T))
    for i in eachindex(x)
        for j in 1:radius
            a,b = T(f(x[i]-j*h,t)),T(f(x[i]+j*h,t))
            for n in 2:order
                D[n,i] += W[n,j]*(isodd(n) ? b-a : (b-base[i])+(a-base[i]))
            end
        end
    end
end

function _pressure_differences!(D::Matrix{T},p,x,t) where {T}
    order = size(D,1)
    k_scale = max(one(T),p.k[end])
    base = T[p.pressure(xi,t) for xi in x]
    amplitude = maximum(abs,base)
    h1 = eps(T)^(one(T)/5)/k_scale
    for i in eachindex(x)
        D[1,i] = _pressure_slope(p.pressure,x[i],t,h1,k_scale,amplitude)
    end
    order == 1 && return

    # At low frequencies roundoff grows like h⁻ⁿ, especially in Float32.
    # Start at the grid scale. Widen only while successive stencils agree
    # better across the grid, keeping the finer estimate of the best pair.
    radius = max(4,order+1)
    step = eps(T)^(one(T)/(2radius+1))
    h = step/k_scale
    fine,coarse = similar(D),similar(D)
    _pressure_stencil!(fine,p.pressure,x,t,h,radius,base)
    best = fill(T(Inf),order)
    while h <= 4step/p.k[2]
        h *= 2
        _pressure_stencil!(coarse,p.pressure,x,t,h,radius,base)
        improved = false
        for n in 2:order
            gap = maximum(i -> abs(coarse[n,i]-fine[n,i]),eachindex(x))
            isfinite(gap) || throw(ArgumentError("Nonfinite spatial pressure differences."))
            if gap < best[n]
                best[n] = gap
                @views D[n,:] .= fine[n,:]
                improved = true
            end
        end
        improved || break
        fine,coarse = coarse,fine
    end
end

function pressure_coefficients(p,x::Vector{T},t,order) where {T}
    D = zeros(T,order,length(x))
    if !_pressure_taylor!(D,p.pressure,x,t,Val(order))
        fill!(D,zero(T))
        _pressure_differences!(D,p,x,t)
    end
    all(isfinite,D) || throw(ArgumentError("The spatial pressure derivatives must be finite."))
    return D
end
