# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Fluid-domain membership, periodic 1D physical-abscissa inversion
# (safeguarded Newton-bisection), and 2D complex damped Newton inversion of the
# holomorphic conformal map Z(α + i β) = x + i z for interior kinematics and
# pressure recovery in generic floating-point precision T.

# Evaluate Z(α + i β) = X + i Y and Z'(α + i β) = X_α + i Y_α inside the strip
# −D ⩽ β ⩽ 0 (or lower half-plane β ⩽ 0 when D = Inf), using overflow-free
# strip Green's kernels. Includes variable-bed modes h_modes when finite.
function eval_conformal_map(
    y_modes::AbstractVector{Complex{T}},
    h_modes::Union{Nothing, AbstractVector{Complex{T}}},
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    D::T,
    α::T,
    β::T,
) where {T <: AbstractFloat}
    X = α
    Y = β + real(y_modes[1])
    X_α = one(T)
    Y_α = zero(T)
    # Surface contribution:
    #   X += ∑_{j⩾2} 2 Re( (-i) * cosh(k(D+β))/sinh(kD) * y_j e^{i k α} )
    #      = ∑_{j⩾2} 2 cosh(k(D+β))/sinh(kD) * Im(y_j e^{i k α})
    #   Y += ∑_{j⩾2} 2 sinh(k(D+β))/sinh(kD) * Re(y_j e^{i k α})
    # Derivatives wrt α:
    #   X_α += ∑_{j⩾2} 2 k cosh(k(D+β))/sinh(kD) * Re(y_j e^{i k α})
    #   Y_α += ∑_{j⩾2} (-2 k) sinh(k(D+β))/sinh(kD) * Im(y_j e^{i k α})
    @inbounds for j in 2:length(y_modes)
        kj = k[j]
        yj = y_modes[j]
        iszero(yj) && continue
        z = yj * cis(kj * α)
        zr, zi = real(z), imag(z)
        cs = strip_cosh_over_sinh(kj, D, β)
        ss = strip_sinh_ratio(kj, D, β)
        X += 2 * cs * zi
        Y += 2 * ss * zr
        X_α += 2 * kj * cs * zr
        Y_α -= 2 * kj * ss * zi
    end
    # Variable-bed contribution (positive depth h(α) => bed elevation −h(α)):
    #   X += ∑_{j⩾2} 2 Re( (-i) * cosh(−k β)/sinh(k D) * h_j e^{i k α} )
    #      = ∑_{j⩾2} 2 cosh(−k β)/sinh(k D) * Im(h_j e^{i k α})
    #   Y -= ∑_{j⩾2} 2 sinh(−k β)/sinh(k D) * Re(h_j e^{i k α})
    # Check at β = 0: cosh(0)/sinh(k D) = csch(k D) -> X += S h; sinh(0) = 0 -> Y unchanged.
    # Check at β = −D: cosh(k D)/sinh(k D) = coth(k D) -> X_b += C h;
    #   sinh(k D)/sinh(k D) = 1 -> Y_b = -D + y_0 - h_osc = -(h_0) - h_osc = -h(α).
    if !isnothing(h_modes) && isfinite(D)
        @inbounds for j in 2:length(h_modes)
            kj = k_bed[j]
            hj = h_modes[j]
            iszero(hj) && continue
            z = hj * cis(kj * α)
            zr, zi = real(z), imag(z)
            bc = strip_bed_cosh_over_sinh(kj, D, β)
            bs = strip_bed_sinh_ratio(kj, D, β)
            X += 2 * bc * zi
            Y -= 2 * bs * zr
            X_α += 2 * kj * bc * zr
            Y_α += 2 * kj * bs * zi
        end
    end
    return X, Y, X_α, Y_α
end

# Evaluate Z''(α + i β) = X_{αα} + i Y_{αα} inside the strip for material acceleration.
function eval_conformal_map_d2(
    y_modes::AbstractVector{Complex{T}},
    h_modes::Union{Nothing, AbstractVector{Complex{T}}},
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    D::T,
    α::T,
    β::T,
) where {T <: AbstractFloat}
    X_αα = zero(T)
    Y_αα = zero(T)
    @inbounds for j in 2:length(y_modes)
        kj = k[j]
        yj = y_modes[j]
        iszero(yj) && continue
        z = yj * cis(kj * α)
        zr, zi = real(z), imag(z)
        cs = strip_cosh_over_sinh(kj, D, β)
        ss = strip_sinh_ratio(kj, D, β)
        k2 = kj * kj
        X_αα -= 2 * k2 * cs * zi
        Y_αα -= 2 * k2 * ss * zr
    end
    if !isnothing(h_modes) && isfinite(D)
        @inbounds for j in 2:length(h_modes)
            kj = k_bed[j]
            hj = h_modes[j]
            iszero(hj) && continue
            z = hj * cis(kj * α)
            zr, zi = real(z), imag(z)
            bc = strip_bed_cosh_over_sinh(kj, D, β)
            bs = strip_bed_sinh_ratio(kj, D, β)
            k2 = kj * kj
            X_αα -= 2 * k2 * bc * zi
            Y_αα += 2 * k2 * bs * zr
        end
    end
    return X_αα, Y_αα
end

# Evaluate Φ(α, β), Φ_α, Φ_β, Φ_{αα}, Φ_{αβ} inside the strip:
#   Φ = φ₀ + β f₀ + ∑_{j⩾2} 2 Re( [cosh(k(D+β))/cosh(k D) φ_j
#                                    − sinh(−k β)/(k cosh(k D)) f_j] e^{i k α} )
# Check at β = 0: cosh(k D)/cosh(k D) = 1 -> Φ = φ; sinh(0) = 0;
#   Φ_β|top = f₀ + ∑_{j⩾2} 2 Re( [k tanh(k D) φ_j + sech(k D) f_j] e^{i k α} ) = G.
# Check at β = −D: Φ_β|bed = f₀ + ∑_{j⩾2} 2 Re( [0 + cosh(k D)/cosh(k D) f_j] e^{i k α} ) = f.
function eval_potential_derivatives(
    φ_modes::AbstractVector{Complex{T}},
    f_modes::Union{Nothing, AbstractVector{Complex{T}}},
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    D::T,
    α::T,
    β::T,
) where {T <: AbstractFloat}
    f0 = isnothing(f_modes) ? zero(T) : real(f_modes[1])
    Φ = real(φ_modes[1]) + β * f0
    Φ_α = zero(T)
    Φ_β = f0
    Φ_αα = zero(T)
    Φ_αβ = zero(T)
    @inbounds for j in 2:length(φ_modes)
        kj = k[j]
        φj = φ_modes[j]
        iszero(φj) && continue
        z = φj * cis(kj * α)
        zr, zi = real(z), imag(z)
        cr = strip_cosh_ratio(kj, D, β)
        sr = strip_sinh_over_cosh(kj, D, β)
        k2 = kj * kj
        Φ += 2 * cr * zr
        Φ_α -= 2 * kj * cr * zi
        Φ_β += 2 * kj * sr * zr
        Φ_αα -= 2 * k2 * cr * zr
        Φ_αβ -= 2 * k2 * sr * zi
    end
    if !isnothing(f_modes) && isfinite(D)
        @inbounds for j in 2:length(f_modes)
            kj = k_bed[j]
            fj = f_modes[j]
            iszero(fj) && continue
            z = fj * cis(kj * α)
            zr, zi = real(z), imag(z)
            # Bed mixed-Neumann transfer:
            #   sinh(−k β) / (k cosh(k D)) = (1/k) * exp(−k(D+β)) * (−expm1(2kβ)) / (1 + exp(−2kD))
            #   ∂_β [−sinh(−k β)/(k cosh(k D))] = +cosh(−k β) / cosh(k D)
            #     = exp(−k(D+β)) * (1 + exp(2kβ)) / (1 + exp(−2kD))
            hb = max(D + β, zero(T))
            ehb = exp(-kj * hb)
            e2b = exp(2 * kj * β)
            denom = one(T) + exp(-2 * kj * D)
            s_term = (ehb * (-expm1(2 * kj * β))) / (kj * denom)
            c_term = (ehb * (one(T) + e2b)) / denom
            Φ -= 2 * s_term * zr
            Φ_α += 2 * kj * s_term * zi
            Φ_β += 2 * c_term * zr
            Φ_αα += 2 * kj * kj * s_term * zr
            Φ_αβ -= 2 * kj * c_term * zi
        end
    end
    return Φ, Φ_α, Φ_β, Φ_αα, Φ_αβ
end

# Periodic safeguarded Newton-bisection inversion of x(α) = x_target on a
# monotone strip boundary, either the surface or the bed.
function invert_surface_abscissa(
    x_grid::AbstractVector{T},
    L::T,
    y_modes::AbstractVector{Complex{T}},
    h_modes::Union{Nothing, AbstractVector{Complex{T}}},
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    D::T,
    x_target::T,
    β::T = zero(T),
    label_count::Int = length(x_grid),
) where {T <: AbstractFloat}
    isfinite(x_target) || throw(ArgumentError("Nonfinite horizontal probe position $x_target."))
    M = length(x_grid)
    x0 = x_grid[1]
    x_wrap = x0 <= x_target < x0 + L ? x_target : x0 + mod(x_target - x0, L)
    # Locate monotone bracket on the padded conformal grid α_i = (i - 1) L / M.
    i = searchsortedlast(x_grid, x_wrap)
    i = clamp(i, 1, M)
    lo = (i - 1) * L / M
    hi = i == M ? L : i * L / M
    x_lo = x_grid[i]
    x_hi = i == M ? x0 + L : x_grid[i + 1]
    α = lo + (hi - lo) * (x_wrap - x_lo) / max(x_hi - x_lo, eps(T) * L)
    tol = 2eps(T)*max(L, one(T))
    # Recover an exact node before interpolation when the query was
    # generated from this same boundary on the uniform label grid.
    if abs(x_wrap - x_lo) <= 8tol
        α = lo
    elseif abs(x_wrap - x_hi) <= 8tol
        α = hi
    end
    for _ in 1:(precision(T) + 16)
        X, _, X_α, _ = eval_conformal_map(y_modes, h_modes, k, k_bed, D, α, β)
        res = X - x_wrap
        if abs(res) <= tol
            # Padding may skip original nodes, especially on odd grids.
            # Recover the original rounding only if its mapped abscissa
            # also solves this boundary equation to working precision.
            j = round(Int,α*label_count/L)
            node = j*L/label_count
            if node != α && abs(node-α)*abs(X_α) <= 8tol
                Xn, _, An, _ = eval_conformal_map(y_modes,h_modes,k,k_bed,D,node,β)
                abs(Xn-x_wrap) <= tol && return node,Xn,An
            end
            return α, X, X_α
        end
        if res < zero(T)
            lo = α
        else
            hi = α
        end
        if X_α > zero(T)
            cand = α - res / X_α
            α = (lo < cand < hi) ? cand : (lo + hi) / 2
        else
            α = (lo + hi) / 2
        end
        abs(hi - lo) <= tol && break
    end
    X, _, X_α, _ = eval_conformal_map(y_modes, h_modes, k, k_bed, D, α, β)
    abs(X - x_wrap) <= 16 * tol || error(
        "Physical abscissa inversion failed to converge at x = $x_target (residual $(X - x_wrap)).")
    return α, X, X_α
end

# Split the horizontal map at turning points before counting crossings.
# The Fourier coefficients bound |x'''|. Taylor's inequality then rules
# out a zero of A = x' or proves monotonicity of A on each subinterval.
function surface_turns(y, h, k, kb, L::T, D) where {T}
    bound = sum(2k[j]^3 * strip_coth(k[j], D) * abs(y[j]) for j in 2:length(y))
    if !isnothing(h)
        bound += sum(2kb[j]^3 * strip_csch(kb[j], D) * abs(h[j]) for j in 2:length(h))
    end
    top(a) = eval_conformal_map(y, h, k, kb, D, a, zero(T))
    cuts = T[0]
    pending = [(zero(T), L)]
    while !isempty(pending)
        lo, hi = pop!(pending)
        mid = (lo + hi)/2
        r = (hi - lo)/2
        A = top(mid)[3]
        dA = first(eval_conformal_map_d2(y, h, k, kb, D, mid, zero(T)))
        spread = r * (abs(dA) + r * bound/2)
        abs(A) > spread && continue
        if abs(dA) > r*bound
            left, right = top(lo)[3], top(hi)[3]
            if iszero(left)
                push!(cuts, lo)
            elseif iszero(right)
                push!(cuts, hi)
            elseif signbit(left) != signbit(right)
                for _ in 1:(precision(T) + 16)
                    m = (lo + hi)/2
                    (m == lo || m == hi) && break
                    if signbit(top(m)[3]) == signbit(left)
                        lo = m
                    else
                        hi = m
                    end
                end
                push!(cuts, (lo + hi)/2)
            end
        elseif mid == lo || mid == hi || r*(abs(A) + spread) <= eps(T)*L
            # At a multiple zero no horizontal excursion in this
            # interval can be resolved in the working precision.
            push!(cuts, lo, mid, hi)
        else
            push!(pending, (mid, hi), (lo, mid))
        end
    end
    push!(cuts, L)
    return unique!(sort!(cuts))
end

# Count oriented crossings of the upward ray, including periodic copies.
function classify_point_membership(y, h, k, kb, L::T, D, xp, zp, single, xs, xb, label_count=length(xs)) where {T}
    isfinite(xp) && isfinite(zp) || throw(DomainError((xp, zp), "Interior query coordinates must be finite."))
    tol = 64eps(T)*max(L, abs(zp), one(T))
    # Even a horizontal bed has a nonuniform parametrisation through S_D y.
    if isfinite(D)
        ab, _, _ = invert_surface_abscissa(xb, L, y, h, k, kb, D, xp, -D, label_count)
        zb = eval_conformal_map(y, h, k, kb, D, ab, -D)[2]
        abs(zp - zb) <= tol && return :bed, ab, -D
        zp < zb && return :exterior, ab, -D
    end
    if single
        a, _, _ = invert_surface_abscissa(xs, L, y, h, k, kb, D, xp, zero(T), label_count)
        z = eval_conformal_map(y, h, k, kb, D, a, zero(T))[2]
        abs(zp - z) <= tol && return :surface, a, zero(T)
        zp > z && return :exterior, a, zero(T)
        isinf(D) && return :interior, a, zp - z
        f = (z - zp)/(z - zb)
        return :interior, a + f*rem(ab - a, L, RoundNearest), -D*f
    end

    top(a) = eval_conformal_map(y, h, k, kb, D, a, zero(T))
    cuts = surface_turns(y, h, k, kb, L, D)
    x = [first(top(a)) for a in cuts]
    x[end] = x[1] + L
    winding = 0
    nearest, seed = T(Inf), zero(T)
    for i in eachindex(cuts)
        if abs(rem(x[i] - xp, L, RoundNearest)) <= tol
            abs(top(cuts[i])[2] - zp) <= tol && return :surface, cuts[i], zero(T)
        end
    end
    for i in 1:length(cuts)-1
        x1, x2 = x[i], x[i+1]
        xmin, xmax = minmax(x1, x2)
        # Half-open intervals cancel both contributions at a tangency.
        for m in ceil(Int, (xmin-xp)/L):floor(Int, (xmax-xp)/L)
            target = xp + m*L
            xmin <= target < xmax || continue
            lo, hi = cuts[i], cuts[i+1]
            for _ in 1:(precision(T) + 16)
                a = (lo + hi)/2
                (a == lo || a == hi) && break
                if (first(top(a)) < target) == (x1 < x2)
                    lo = a
                else
                    hi = a
                end
            end
            a = (lo + hi)/2
            dz = top(a)[2] - zp
            abs(dz) <= tol && return :surface, a, zero(T)
            if abs(dz) < nearest
                nearest, seed = abs(dz), a
            end
            dz > 0 && (winding += x1 < x2 ? 1 : -1)
        end
    end
    winding == 1 || return :exterior, seed, zero(T)
    return :interior, seed, -min(D/2, nearest)
end

# Invert Z(α + i β) = x_target + i z_target (modulo L in x) by damped 2D
# complex Newton iteration inside the conformal strip −D ⩽ β ⩽ 0.
function invert_conformal_point(
    y_modes::AbstractVector{Complex{T}},
    h_modes::Union{Nothing, AbstractVector{Complex{T}}},
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    L::T,
    D::T,
    x_pt::T,
    z_pt::T,
    single_valued::Bool,
    x_surf_grid::AbstractVector{T},
    x_bed_grid::Union{Nothing, AbstractVector{T}},
    point_index::Int = 1,
    label_count::Int = length(x_surf_grid),
) where {T <: AbstractFloat}
    status, α0, β0 = classify_point_membership(
        y_modes, h_modes, k, k_bed, L, D, x_pt, z_pt,
        single_valued, x_surf_grid, x_bed_grid, label_count)
    status === :exterior && throw(DomainError(
        (x_pt, z_pt),
        "Query point $point_index at ($x_pt, $z_pt) lies outside the fluid domain."))
    if status === :surface
        return α0, zero(T), :surface
    elseif status === :bed
        return α0, -D, :bed
    end

    tol = 2eps(T)*max(L, abs(z_pt), one(T))

    function run_newton(α_init::T, β_init::T)
        α, β = α_init, β_init
        X, Y, X_α, Y_α = eval_conformal_map(y_modes, h_modes, k, k_bed, D, α, β)
        # Re-align periodic lift once at start:
        m_s = round(Int, (X - x_pt) / L)
        xl = x_pt + m_s * L
        rx, ry = X - xl, Y - z_pt
        err = hypot(rx, ry)
        for _ in 1:(precision(T) + 16)
            err <= tol && return true, α, β, err
            J = X_α * X_α + Y_α * Y_α
            (isfinite(J) && J > eps(T)^2) || return false, α, β, err
            # Complex Newton step: (Δα + i Δβ) = -(rx + i ry) / (X_α + i Y_α)
            dα = -(rx * X_α + ry * Y_α) / J
            dβ = -(ry * X_α - rx * Y_α) / J
            λ = one(T)
            accepted = false
            for _ in 1:25
                α_t = α + λ * dα
                β_t = β + λ * dβ
                # Enforce strip bounds −D ⩽ β_t ⩽ 0:
                if β_t > zero(T) || (isfinite(D) && β_t < -D)
                    λ /= 2
                    continue
                end
                Xt, Yt, Xαt, Yαt = eval_conformal_map(y_modes, h_modes, k, k_bed, D, α_t, β_t)
                rxt, ryt = Xt - xl, Yt - z_pt
                et = hypot(rxt, ryt)
                if et < err || et <= tol
                    α, β = α_t, β_t
                    X, Y, X_α, Y_α = Xt, Yt, Xαt, Yαt
                    rx, ry, err = rxt, ryt, et
                    accepted = true
                    break
                end
                λ /= 2
            end
            accepted || return err <= 16tol, α, β, err
        end
        return err <= 16 * tol, α, β, err
    end

    ok, α, β, err = run_newton(α0, β0)
    if ok
        return mod(α, L), β, :interior
    end

    # Fallback: coarse strip-mesh search for the nearest mapped cell, then retry Newton.
    nα = 32
    nβ = 12
    β_min = isinf(D) ? min(z_pt - real(y_modes[1]) - L / 4, -L / 2) : -D * T(49)/50
    best_e = T(Inf)
    best_a, best_b = α0, β0
    for ia in 1:nα
        aa = (ia - 1) * L / nα
        for ib in 1:nβ
            bb = β_min * ib / (nβ + 1)
            Xm, Ym, _, _ = eval_conformal_map(y_modes, h_modes, k, k_bed, D, aa, bb)
            dx = mod(Xm - x_pt + L / 2, L) - L / 2
            em = hypot(dx, Ym - z_pt)
            if em < best_e
                best_e = em
                best_a, best_b = aa, bb
            end
        end
    end
    ok2, α2, β2, err2 = run_newton(best_a, best_b)
    ok2 && return mod(α2, L), β2, :interior
    error("Conformal map inversion did not converge for point $point_index at ($x_pt, $z_pt) (residual $err2).")
end
