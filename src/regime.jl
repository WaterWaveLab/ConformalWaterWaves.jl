# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Resolution and physical validity are independent. A wide band of
# permissible depths does not exempt a conformal map from regularity.
function regime_indicators(p,u,g,t)
    T = eltype(p.k)
    k = p.k
    v = host_state(u)
    a,b = values(v)
    va,vb = abs2.(a),abs2.(b)
    # Suppress transform roundoff on uniform piston translations.
    if maximum(abs,@view(a[2:end])) <= 32eps(T)*abs(a[1])
        fill!(va,zero(T))
    end
    va[1] = vb[1] = zero(T)
    band = 0:length(k)-1
    tail = max(spectral_tail_ratio(band,va),spectral_tail_ratio(band,vb))
    if p isa VariableBedConformalEuler
        h = g.h_modes
        if maximum(abs,@view(h[2:end])) > 32eps(T)*abs(h[1])
            tail = max(tail,spectral_tail_ratio(0:p.K_bed,abs2.(h)))
        end
    elseif !isnothing(g.weld)
        r = analyse_real(g.weld.r_grid,cld(p.M,2))
        tail = max(tail,spectral_tail_ratio(0:length(r)-1,abs2.(r)))
    end
    d = p.domain.depth
    clearance = T(Inf)
    if isfinite(d)
        for i in eachindex(g.y)
            clearance = min(clearance,g.y[i]+bathymetry(p,g.x[i];t))
        end
    end
    stretch = sqrt(minimum(g.J)/(sum(g.J)/length(g.J)))
    if isfinite(d)
        stretch = min(stretch,sqrt(minimum(g.J_b)/(sum(g.J_b)/p.M)))
    end
    amax = maximum(abs,g.y)
    slope = minimum(g.A) > 0 ? maximum(abs,g.B ./ g.A) : T(Inf)
    # Modal energy of the linear reference wave sets the occupied scales.
    power = p isa DyachenkoConformalEuler ? abs2.(g.y_modes) : copy(va)
    power[1] = 0
    if !(p isa DyachenkoConformalEuler)
        for j in 2:length(k)
            power[j] += vb[j]*k[j]*strip_tanh(k[j],d)/p.domain.gravity
        end
    end
    total = sum(power)
    kp = iszero(total) ? zero(T) : k[argmax(power)]
    k95 = zero(T)
    accumulated = zero(T)
    for j in eachindex(k)
        accumulated += power[j]
        if accumulated >= T(19//20)*total
            k95 = k[j]
            break
        end
    end
    return (clearance=clearance,stretch_ratio=stretch,spectral_tail=tail,
        max_slope=slope,amplitude_ratio=amax/d,k_peak=kp,k95=k95,
        regime=wave_regime(kp,d;amplitude=amax))
end

function regime_limit(mode,name,value,warn_bound,stop_bound,lower,remedy)
    mode === :off && return
    bad = lower ? value < stop_bound : value > stop_bound
    caution = lower ? value < warn_bound : value > warn_bound
    (bad || caution) || return
    level = bad ? stop_bound : warn_bound
    message = "The $name is $value, beyond the limit $level. $remedy " *
              "For a deliberate test on valid geometry use regime_check=:warn or :off."
    bad && mode === :strict && throw(RegimeValidityError(message))
    @warn message
end

function check_conformal_regime(p,u;t=0,regime_check=p.regime_check)
    regime_check in (:strict,:warn,:off) || throw(ArgumentError("Use :strict, :warn or :off."))
    check_state(p,u)
    T = eltype(p.k)
    L = only(p.domain.lengths)
    geom = try
        evaluate_geometry(p,u;t)
    catch err
        err isa DomainError || rethrow()
        throw(RegimeValidityError("Invalid conformal geometry. "*sprint(showerror,err)))
    end
    r = regime_indicators(p,u,geom,t)
    r.clearance > 0 || throw(RegimeValidityError("Nonpositive bed clearance $(r.clearance) m. Stop before contact."))
    if nonlinear_model(p)
        try
            check_stretch(geom.A,geom.B,L)
            if isfinite(geom.D)
                first(certify_positive(geom.A_b,L)) || throw(DomainError(minimum(geom.A_b),"Lost bed orientation."))
            end
        catch err
            err isa DomainError || rethrow()
            throw(RegimeValidityError("Loss of conformality. "*sprint(showerror,err)))
        end
    else
        r = merge(r,(max_slope=maximum(abs,geom.B),))
    end
    if isfinite(geom.D)
        width = min(geom.D,r.clearance)/p.domain.depth
        regime_limit(regime_check,"strip width or clearance relative to depth",width,T(1//20),T(1//100),true,
            "Refine the geometry or use a boundary-element solver for near-contact motion.")
    end
    nonlinear_model(p) && regime_limit(regime_check,"minimum relative stretch",r.stretch_ratio,T(1//20),T(1//100),true,
        "The map is ill-conditioned. Increase resolution or use a boundary-element solver.")
    if length(p.k) >= 5
        regime_limit(regime_check,"upper-third spectral power fraction",r.spectral_tail,T(1//10000),T(1//100),false,
            "The Fourier tail is unresolved. Increase points and check padding.")
    end
    if !nonlinear_model(p)
        regime_limit(regime_check,"linear steepness or relative elevation",max(r.max_slope,r.amplitude_ratio),
            T(1//20),T(1//10),false,"Finite-amplitude effects matter. Use ConformalEuler with nonlinear=true.")
    end
    return (;regime_check,r...)
end

regime_check(p::AbstractConformalProblem,u;kwargs...) = check_conformal_regime(p,u;kwargs...)
check_regime(p::AbstractConformalProblem,u;kwargs...) = check_conformal_regime(p,u;kwargs...)
