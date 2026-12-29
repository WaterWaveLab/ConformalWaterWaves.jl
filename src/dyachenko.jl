# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Zakharov, Dyachenko and Vasilyev (2002), equations (2.11) to (2.13).
# For analytic series a reciprocal is triangular. Each retained coefficient
# is independent of every omitted higher mode, even after division.
# At frequency -q the derivative Xα + iYα has coefficient 2q conj(ŷ).
function surface_to_rv(p::DyachenkoConformalEuler{T},y,φ) where {T}
    m = length(p.k)
    length(y) == length(φ) == m || throw(DimensionMismatch("Mismatched surface spectra."))
    R = zeros(Complex{T},m)
    V = similar(R)
    R[1],V[1] = 1,0
    for j in 2:m
        r = v = zero(Complex{T})
        for l in 2:j
            q = 2p.k[l]
            r -= (q*conj(y[l]))*R[j+1-l]
            v += (q*conj(φ[l]))*R[j+1-l]
        end
        R[j],V[j] = r,v
    end
    return check_state(p,(;R,V))
end

function surface_modes_from_rv(p::DyachenkoConformalEuler{T},u) where {T}
    check_state(p,u)
    R,V = values(host_state(u))
    z = zero(R)
    y,φ = zero(R),zero(R)
    z[1] = 1
    y[1] = p.excess_volume_target/only(p.domain.lengths)
    for j in 2:length(R)
        f = zero(Complex{T})
        for l in 2:j
            z[j] -= R[l]*z[j+1-l]
            f += V[l]*z[j+1-l]
        end
        y[j] = conj(z[j]/(2p.k[j]))
        φ[j] = conj(f/(2p.k[j]))
        y[1] -= 2p.k[j]*abs2(y[j])
    end
    all(isfinite,y) && all(isfinite,φ) || throw(DomainError(y[1],"Singular reciprocal series."))
    return (;y,φ)
end

function reconstruct_surface_from_rv(p::DyachenkoConformalEuler{T},u;n=p.M) where {T}
    y_modes,φ_modes = values(surface_modes_from_rv(p,u))
    n >= 2length(y_modes)-1 || throw(DimensionMismatch("Insufficient surface sampling."))
    L = only(p.domain.lengths)
    fft = StripFFT(T,Int(n),L)
    x,y,A,B,P,G = ntuple(_ -> zeros(T,n),6)
    synth_real!(x,fft,y_modes,hilbert_mode)
    synth_real!(y,fft,y_modes)
    synth_real!(A,fft,y_modes,(v,q) -> q*v)
    synth_real!(B,fft,y_modes,first_derivative)
    synth_real!(P,fft,φ_modes,first_derivative)
    synth_real!(G,fft,φ_modes,(v,q) -> q*v)
    for j in eachindex(x)
        x[j] += L*(j-1)/n
        A[j] += one(T)
    end
    return (;y_modes,φ_modes,x,y,A,B,P,G)
end

function evaluate_geometry(p::DyachenkoConformalEuler{T},u;t=0) where {T}
    r = reconstruct_surface_from_rv(p,u)
    return (;r...,D=T(Inf),J=r.A.^2 .+ r.B.^2,x_b=nothing,h=nothing,A_b=nothing,
            B_b=nothing,J_b=nothing,f=nothing,h_modes=nothing,bed_stats=nothing,weld=nothing)
end

function conformal_state(p::DyachenkoConformalEuler{T},y,φ=0;space=:labels,t=0,kwargs...) where {T}
    if space === :coefficients
        R = Complex{T}.(Array(y))
        V = φ isa Number && iszero(φ) ? zero(R) : Complex{T}.(Array(φ))
        u = (;R,V)
    else
        base = ConformalEuler(p.domain;padding=p.padding,regime_check=:off)
        s = conformal_state(base,y,φ;space=space === :surface_coefficients ? :coefficients : space,t,kwargs...)
        u = surface_to_rv(p,s.y,s.φ)
    end
    check_state(p,u)
    check_conformal_regime(p,u;t)
    return u
end

function conformal_state(p::DyachenkoConformalEuler,u::SurfaceState;kwargs...)
    s = host_state(u)
    return conformal_state(p,s.y,s.φ;space=:surface_coefficients,kwargs...)
end
conformal_state(p::DyachenkoConformalEuler,u::AnalyticState;kwargs...) =
    conformal_state(p,u.R,u.V;space=:coefficients,kwargs...)

function conformal_state(p::ConformalEuler,u::AnalyticState;mean_level=0,kwargs...)
    isinf(p.domain.depth) || throw(ArgumentError("The analytic variables require deep water."))
    model = DyachenkoConformalEuler(p.domain;excess_volume_target=mean_level*only(p.domain.lengths))
    return conformal_state(p,surface_modes_from_rv(model,u);kwargs...)
end

function convert_conformal_state(p,source,u;kwargs...)
    p.domain.lengths == source.domain.lengths && p.k == source.k ||
        throw(DimensionMismatch("Use matching Fourier grids for conversion."))
    isinf(source.domain.depth) && isinf(p.domain.depth) ||
        throw(ArgumentError("Conversion requires deep water."))
    check_state(source,u)
    if source isa DyachenkoConformalEuler
        return conformal_state(p,surface_modes_from_rv(source,u);kwargs...)
    end
    return conformal_state(p,u;kwargs...)
end

conformal_state(p::ConformalEuler,source::DyachenkoConformalEuler,u::AnalyticState;kwargs...) =
    convert_conformal_state(p,source,u;kwargs...)
conformal_state(p::DyachenkoConformalEuler,source::ConformalEuler,u::SurfaceState;kwargs...) =
    convert_conformal_state(p,source,u;kwargs...)

@inline function linear_block(p::DyachenkoConformalEuler{T},j) where {T}
    loss = -modal_loss(p,j)
    return loss,-p.k[j],j == 1 ? zero(T) : p.domain.gravity,loss
end

function polynomial_rate!(du,p,u,w,split)
    M,g = p.M,p.domain.gravity
    R,V,U = w.R,w.V,w.U
    synth_negative!(R,w.backward,u.R,p.k)
    synth_negative!(V,w.backward,u.V,p.k)
    synth_negative!(w.Rα,w.backward,u.R,p.k,true)
    synth_negative!(w.Vα,w.backward,u.V,p.k,true)
    @inbounds for i in eachindex(R)
        U[i] = 2real(R[i]*conj(V[i]))
        w.Bα[i] = abs2(V[i])
    end
    w.forward * U
    w.forward * w.Bα
    U[1] /= 2M
    w.Uα[1] = w.Bα[1] = 0
    @inbounds for i in 2:M+1-length(p.k)
        U[i] = w.Uα[i] = w.Bα[i] = 0
    end
    @inbounds for j in 2:length(p.k)
        i = M+2-j
        U[i] /= M
        w.Uα[i] = -im*p.k[j]*U[i]
        w.Bα[i] *= -im*p.k[j]/M
    end
    w.backward * U
    w.backward * w.Uα
    w.backward * w.Bα
    @inbounds for i in eachindex(R)
        w.Rα[i] = im*(U[i]*w.Rα[i]-w.Uα[i]*R[i])
        w.Vα[i] = im*(U[i]*w.Vα[i]-R[i]*w.Bα[i])
    end
    analyse_negative!(du.R,w.forward,w.Rα)
    analyse_negative!(du.V,w.forward,w.Vα)
    du.R[1] = du.V[1] = 0
    @inbounds for j in 2:length(p.k)
        if split
            du.R[j] += p.k[j]*u.V[j]
        else
            γ = modal_loss(p,j)
            du.R[j] -= γ*u.R[j]
            du.V[j] += g*u.R[j]-γ*u.V[j]
        end
    end
    return nothing
end

function compute_dyachenko_full_rhs!(du,p::DyachenkoConformalEuler,u,t;ws=nothing)
    polynomial_rate!(du,p,u,isnothing(ws) ? workspace(p) : ws,false)
    return du
end
compute_full_rhs!(du,p::DyachenkoConformalEuler,u,t;ws=nothing) =
    compute_dyachenko_full_rhs!(du,p,u,t;ws)
