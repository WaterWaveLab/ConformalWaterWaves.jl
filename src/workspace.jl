# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A Krylov basis and a short history of residual differences are reused
# throughout a boundary solve. All vectors live on the same real grid.
struct BoundaryWork{T}
    residual::Vector{T}
    trial::Vector{T}
    candidate::Vector{T}
    step::Vector{T}
    rhs::Vector{T}
    history_x::Vector{Vector{T}}
    history_r::Vector{Vector{T}}
    basis::Vector{Vector{T}}
    directions::Vector{Vector{T}}
    H::Matrix{T}
    cs::Vector{T}
    sn::Vector{T}
    z::Vector{T}
end

function BoundaryWork(T,M)
    m = min(24,M)
    vec() = zeros(T,M)
    cols(n) = [vec() for _ in 1:n]
    return BoundaryWork(vec(),vec(),vec(),vec(),vec(),cols(6),cols(6),cols(m+1),
        cols(m),zeros(T,m+1,m),zeros(T,m),zeros(T,m),zeros(T,m+1))
end

struct AnalyticWorkspace{T,F,B}
    forward::F
    backward::B
    R::Vector{Complex{T}}
    V::Vector{Complex{T}}
    Rα::Vector{Complex{T}}
    Vα::Vector{Complex{T}}
    U::Vector{Complex{T}}
    Uα::Vector{Complex{T}}
    Bα::Vector{Complex{T}}
end

function workspace(p::DyachenkoConformalEuler{T}) where {T}
    f,b = make_complex_plans(T,p.M)
    return AnalyticWorkspace(f,b,ntuple(_ -> zeros(Complex{T},p.M),7)...)
end

struct StripWorkspace{T,F,S,H,W}
    fft::F
    α::Vector{T}
    x::Vector{T}
    y::Vector{T}
    A::Vector{T}
    B::Vector{T}
    J::Vector{T}
    P::Vector{T}
    G::Vector{T}
    x_b::Vector{T}
    h::Vector{T}
    A_b::Vector{T}
    B_b::Vector{T}
    J_b::Vector{T}
    f::Vector{T}
    ν::Vector{T}
    m_b::Vector{T}
    U::Vector{T}
    U_b::Vector{T}
    xdot_b::Vector{T}
    hdot::Vector{T}
    ydot::Vector{T}
    rφ::Vector{T}
    load::Vector{T}
    φ::Vector{T}
    tmp::Vector{T}
    aux::Vector{T}
    h_modes::Vector{Complex{T}}
    x_modes::Vector{Complex{T}}
    xb_modes::Vector{Complex{T}}
    modes::Vector{Complex{T}}
    pressure_modes::Vector{Complex{T}}
    normals::S
    bed::H
    weld::W
end

function workspace(p::SurfaceProblem)
    T = eltype(p.k)
    M,m,L = p.M,length(p.k),only(p.domain.lengths)
    mb = p isa VariableBedConformalEuler ? p.K_bed+1 : 1
    n = max(m,mb)
    fft = StripFFT(T,M,L)
    α = T[L*j/M for j in 0:M-1]
    realbuf() = zeros(T,M)
    buf(l=m) = zeros(Complex{T},l)
    bed = p isa VariableBedConformalEuler ?
        (solver=BoundaryWork(T,M),h=realbuf(),bx=realbuf(),dD=realbuf(),v=buf(mb),
         mode=buf(n),f=buf(mb),guess=realbuf()) : nothing
    weld = p isa ElectrohydrodynamicConformalEuler ?
        (solver=BoundaryWork(T,M),r=realbuf(),a=realbuf(),b=realbuf(),j=realbuf(),
         w=realbuf(),Q=realbuf(),S=realbuf(),upper=realbuf(),work=realbuf(),rhat=buf(cld(M,2))) : nothing
    normals = p isa ConformalEuler && p.project_invariants ?
        ntuple(_ -> (y=buf(),φ=buf()),3) : nothing
    return StripWorkspace(fft,α,ntuple(_ -> realbuf(),25)...,buf(mb),buf(n),buf(n),
        buf(n),buf(),normals,bed,weld)
end

ConformalWorkspace(p::AbstractConformalProblem) = workspace(p)
