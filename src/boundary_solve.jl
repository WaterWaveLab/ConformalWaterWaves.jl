# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Real residuals are measured on the working grid. The Krylov basis uses
# the Euclidean norm. A separate infinity norm controls physical accuracy.
@inline boundary_norm(x) = maximum(abs,x)
@inline boundary_dot(x,y) = dot(x,y)
@inline boundary_length(x) = norm(x)

function subtract_multiple!(x,a,y)
    @inbounds for j in eachindex(x,y)
        x[j] -= a*y[j]
    end
    return x
end

# Walker and Ni (2011), Algorithm AA. Pivot and reorthogonalize the columns
# of ΔR, carrying the corresponding Δ(x-R) through identical operations.
function anderson_step!(b::BoundaryWork{T},x,n) where {T}
    r = b.residual
    @. b.step = -r
    for j in 1:n
        v,d = b.basis[j],b.directions[j]
        rx,xx = b.history_r[j],b.history_x[j]
        @. v = rx-r
        @. d = xx-x-v
    end
    leading = zero(T)
    for j in 1:n
        pivot,largest = j,zero(T)
        for i in j:n
            s = boundary_length(b.basis[i])
            if s > largest
                pivot,largest = i,s
            end
        end
        j == 1 && (leading = largest)
        largest > 32eps(T)*leading || break
        for cols in (b.basis,b.directions)
            cols[j],cols[pivot] = cols[pivot],cols[j]
        end
        v,d = b.basis[j],b.directions[j]
        v ./= largest
        d ./= largest
        subtract_multiple!(b.step,boundary_dot(v,r),d)
        for i in j+1:n, _ in 1:2
            a = boundary_dot(v,b.basis[i])
            subtract_multiple!(b.basis[i],a,v)
            subtract_multiple!(b.directions[i],a,d)
        end
    end
    return b.step
end

function triangular_solve!(b,n)
    for i in n:-1:1
        v = b.z[i]
        for j in i+1:n
            v -= b.H[i,j]*b.z[j]
        end
        iszero(b.H[i,i]) && return false
        b.z[i] = v/b.H[i,i]
    end
    return true
end

# Restarted GMRES of Saad and Schultz (1986), Algorithms 3 and 4.
# Each right-preconditioned direction is retained for the final update.
function boundary_gmres!(x,A!,rhs,b::BoundaryWork{T},tol; precondition! = copyto!,cycles=6) where {T}
    fill!(x,zero(T))
    m = length(b.cs)
    H,c,s,z = b.H,b.cs,b.sn,b.z
    V,Z = b.basis,b.directions
    copyto!(V[1],rhs)
    for _ in 1:cycles
        β = boundary_length(V[1])
        β <= tol && return true
        V[1] ./= β
        fill!(z,zero(T))
        z[1] = β
        used = m
        for j in 1:m
            precondition!(Z[j],V[j])
            v = V[j+1]
            A!(v,Z[j])
            for i in 1:j
                H[i,j] = boundary_dot(v,V[i])
                subtract_multiple!(v,H[i,j],V[i])
            end
            for i in 1:j
                h = boundary_dot(v,V[i])
                H[i,j] += h
                subtract_multiple!(v,h,V[i])
            end
            h = boundary_length(v)
            H[j+1,j] = h
            iszero(h) || (v ./= h)
            for i in 1:j-1
                a,d = H[i,j],H[i+1,j]
                H[i,j] = c[i]*a+s[i]*d
                H[i+1,j] = -s[i]*a+c[i]*d
            end
            a = H[j,j]
            r = hypot(a,h)
            iszero(r) && return false
            c[j],s[j] = a/r,h/r
            H[j,j],H[j+1,j] = r,zero(T)
            z[j],z[j+1] = c[j]*z[j],-s[j]*z[j]
            if abs(z[j+1]) <= tol || iszero(h)
                used = j
                break
            end
        end
        triangular_solve!(b,used) || return false
        for j in 1:used
            subtract_multiple!(x,-z[j],Z[j])
        end
        A!(V[1],x)
        @. V[1] = rhs-V[1]
    end
    return boundary_length(V[1]) <= tol
end

function boundary_search!(x,R!,b::BoundaryWork{T},tol) where {T}
    λ = one(T)
    norm0 = boundary_length(b.residual)
    for _ in 0:12
        @. b.trial = x+λ*b.step
        if R!(b.candidate,b.trial)
            err = boundary_norm(b.candidate)
            if err <= tol || boundary_length(b.candidate) < (one(T)-λ/10000)*norm0
                copyto!(x,b.trial)
                copyto!(b.residual,b.candidate)
                return λ
            end
        end
        λ /= 2
    end
    # Restore the geometry at the last accepted point for the next action.
    R!(b.residual,x)
    return zero(T)
end

# Use a damped Newton correction (Kelley 2018) on stagnation. The upper
# conformal map supplies a fast inverse approximation in place of mixing.
function solve_boundary!(x,R!::F,J!::G,b::BoundaryWork{T},tol,maxiter;inverse! = nothing) where {T,F,G}
    R!(b.residual,x) || throw(DomainError(tol,"Invalid initial boundary geometry."))
    n,slot,slow,newton,resets = 0,1,0,0,0
    smallest = one(T)
    for it in 0:maxiter
        err = boundary_norm(b.residual)
        err <= tol && return (iterations=it,residual=err,newton_steps=newton,
                              resets=resets,min_step=smallest,converged=true)
        it == maxiter && break
        λ = zero(T)
        if slow < 3
            if isnothing(inverse!)
                anderson_step!(b,x,n)
                copyto!(b.history_x[slot],x)
                copyto!(b.history_r[slot],b.residual)
                slot = mod1(slot+1,length(b.history_x))
                n = min(n+1,length(b.history_x))
            else
                inverse!(b.step,b.residual)
                b.step .*= -one(T)
            end
            λ = boundary_search!(x,R!,b,tol)
            if iszero(λ) && isnothing(inverse!)
                n,slot = 0,1
                resets += 1
                @. b.step = -b.residual
                λ = boundary_search!(x,R!,b,tol)
            end
        end
        if iszero(λ)
            newton += 1
            @. b.rhs = -b.residual
            pre = isnothing(inverse!) ? copyto! : inverse!
            δ = max(tol/4, min(T(1//10),sqrt(err))*boundary_length(b.rhs))
            boundary_gmres!(b.step,J!,b.rhs,b,δ;precondition! = pre) ||
                throw(ErrorException("The boundary Jacobian solve failed to reach its tolerance."))
            λ = boundary_search!(x,R!,b,tol)
            iszero(λ) && throw(ErrorException("The damped Newton step did not reduce the boundary residual."))
            n,slot,slow = 0,1,0
        end
        smallest = min(smallest,λ)
        slow = boundary_norm(b.residual) > 9err/10 ? slow+1 : 0
    end
    throw(ErrorException("Boundary residual $(boundary_norm(b.residual)) exceeds $tol after $maxiter iterations."))
end
