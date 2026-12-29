# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, ConformalWaterWaves, LinearAlgebra, GenericFFT
using DoubleFloats: Double64
import WaterWaveBase as WB

const CW = ConformalWaterWaves
const t0 = 0.37
const xs = collect(2π*(0:63)/64)
maxabs(a) = maximum(abs,a)
flat(u) = vcat(values(u)...)
stepu(u,v,h) = map((a,b) -> a .+ h .* b, u, v)

function translation_error(p,u,c)
    r = residual(p,u)
    return max(maxabs(r.y .+ (im*c).*p.k.*u.y), maxabs(r.φ .+ (im*c).*p.k.*u.φ))
end

bed(x) = 1 + 0.1cos(x)
bx(x) = -0.1sin(x)
bm(x,t) = 1 + 0.06cos(x-0.7t)
bmx(x,t) = -0.06sin(x-0.7t)
bmt(x,t) = 0.042sin(x-0.7t)
bmxt(x,t) = 0.042cos(x-0.7t)
bmtt(x,t) = -0.0294cos(x-0.7t)

static_bed(U; kw...) = VariableBedConformalEuler(bed; bed_x=bx, points=64, depth=1., current=U, kw...)
moving_bed(U,g; kw...) = VariableBedConformalEuler(bm; bed_x=bmx, bed_t=bmt,
    bed_xt=bmxt, bed_tt=bmtt, moving=true, gauge=g, points=64, depth=1., current=U, kw...)
seed(p) = conformal_state(p, x -> 0.04cos(x)+0.008sin(2x), x -> 0.032sin(x)+0.005cos(3x); t=t0)
