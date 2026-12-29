# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
using LinearAlgebra: norm
using WaterWaveBase: PeriodicBoxDomain, Translation1D, RegimeValidityError

# Act 1: Hand-checkable subsurface pressure attenuation and irrotationality
po_d = 1.0
po_p = ConformalEuler(length = 2π, points = 64, depth = po_d,
    gravity = 9.81, density = 1000.0)
po_a = 1e-4
po_u_lin, _ = airy_wave(po_p; amplitude = po_a, mode = 2)
po_xb, po_pdyn, _ = bed_pressure(po_p, po_u_lin)
po_pb_airy = [1000.0 * 9.81 * (po_a * cos(2x) / cosh(2 * po_d)) for x in po_xb]
po_pb_rel = maximum(abs, po_pdyn .- po_pb_airy) / (1000.0 * 9.81 * po_a)
@assert po_pb_rel < 1e-3
println("Act 1: Bed pressure vs 1/cosh(kd)    = ", round(po_pb_rel; sigdigits = 3))
##
# Act 2: Subsurface kinematics under a steep wave and Dyachenko (R, V) equivalence
po_p_deep = ConformalEuler(length = 2π, points = 128, depth = Inf,
    gravity = 1.0, density = 1.0)
po_p_rv = DyachenkoConformalEuler(length = 2π, points = 128,
    gravity = 1.0, density = 1.0)
po_u_st, po_c_st, _ = stokes_wave(po_p_deep; steepness = 0.20)
po_u_rv = conformal_state(po_p_rv, po_u_st)
po_ux, po_wx, po_uz, po_wz = surface_velocity_gradients(po_p_deep, po_u_st)
po_div_err = maximum(abs, po_ux .+ po_wz)
po_curl_err = maximum(abs, po_wx .- po_uz)
@assert po_div_err < 1e-12 && po_curl_err < 1e-12
evolve!(po_u_st, po_p_deep, 2π / po_c_st; rtol = 1e-11)
evolve!(po_u_rv, po_p_rv, 2π / po_c_st; rtol = 1e-11)
po_u_back = conformal_state(po_p_deep, po_p_rv, po_u_rv)
po_rv_diff = norm(po_u_back.y - po_u_st.y) / norm(po_u_st.y)
@assert po_rv_diff < 1e-9
println("Act 2: Surface div(u) residual       = ", round(po_div_err; sigdigits = 3))
println("Act 2: Surface curl(u) residual      = ", round(po_curl_err; sigdigits = 3))
println("Act 2: ConformalEuler vs Dyachenko   = ", round(po_rv_diff; sigdigits = 3))
##
# Act 3: Controlled breakdown: exterior interior-inversion query and unresolved tail
po_xs, po_ys = surface_nodes(po_p_deep, po_u_st)
po_caught_ext = try
    subsurface_velocity(po_p_deep, po_u_st, [(po_xs[1], po_ys[1] + 0.1)])
    false
catch err
    err isa DomainError
end
po_p_coarse = ConformalEuler(length = 2π, points = 32, depth = Inf,
    gravity = 1.0, regime_check = :strict)
po_caught_tail = try
    conformal_state(po_p_coarse, x -> 0.01 * cos(14x), 0.0)
    false
catch err
    err isa RegimeValidityError
end
@assert po_caught_ext && po_caught_tail
println("Act 3: Exterior query caught guard   = ", po_caught_ext)
println("Act 3: Unresolved tail caught guard  = ", po_caught_tail)
##
# Act 4: Principled recovery: exact tangent, Parseval adjoint, and Taylor jet
function po_operator_checks()
    p = ConformalEuler(length = 2π, points = 24, depth = 1.0, gravity = 1.0,
                       tension = 0.05, regime_check = :off)
    u = conformal_state(p, x -> 0.04 * cos(x) + 0.01 * sin(2x),
                        x -> 0.03 * sin(x) - 0.008 * cos(2x); mean_level = 0.0)
    v = (y = ComplexF64[j == 1 ? 0.01 : 0.02 / j^2 for j in 1:length(p.k)],
         φ = ComplexF64[j == 1 ? 0.0 : -0.015im / j^2 for j in 1:length(p.k)])
    w = (y = ComplexF64[j == 1 ? -0.02 : (0.01 + 0.015im) / j^2 for j in 1:length(p.k)],
         φ = ComplexF64[j == 1 ? 0.0 : (0.012 - 0.01im) / j^2 for j in 1:length(p.k)])
    halfin(a, b) = real(a.y[1]) * real(b.y[1]) +
        2 * sum(real(conj(a.y[j]) * b.y[j] + conj(a.φ[j]) * b.φ[j])
                for j in 2:length(a.y))
    jv = jacobian_action(p, u, v)
    aw = adjoint_action(p, u, w)
    adj_err = abs(halfin(jv, w) - halfin(v, aw))
    # Centered finite-difference check of directional derivative
    h = 1e-6
    up = (y = u.y .+ h .* v.y, φ = u.φ .+ h .* v.φ)
    um = (y = u.y .- h .* v.y, φ = u.φ .- h .* v.φ)
    rp, rm = residual(p, up), residual(p, um)
    fd_y = norm((rp.y .- rm.y) ./ (2h) .- jv.y)
    fd_φ = norm((rp.φ .- rm.φ) ./ (2h) .- jv.φ)
    fd_err = max(fd_y, fd_φ)
    # Order-3 Taylor jet error at step s = 0.02 scales as O(s^4)
    jet = taylor_jet(p, u, v, 3)
    s = 0.02
    us = (y = u.y .+ s .* v.y, φ = u.φ .+ s .* v.φ)
    rs = residual(p, us)
    pred_y = jet[1].y .+ s .* jet[2].y .+ s^2 .* jet[3].y .+ s^3 .* jet[4].y
    jet_err = norm(rs.y .- pred_y)
    return (adj = adj_err, fd = fd_err, jet = jet_err)
end
po_ops = po_operator_checks()
@assert po_ops.adj < 1e-13
@assert po_ops.fd < 1e-9
@assert po_ops.jet < 1e-9
println("Act 4: Parseval adjoint identity err = ", round(po_ops.adj; sigdigits = 3))
println("Act 4: Tangent vs finite diff err    = ", round(po_ops.fd; sigdigits = 3))
println("Act 4: Order-3 Taylor jet residual   = ", round(po_ops.jet; sigdigits = 3))
##
# Act 5: Boundary exercise: precision comparison between Float32 and Float64
function po_precision_pair()
    errs = Float64[]
    for T in (Float32, Float64)
        dom = PeriodicBoxDomain(T(2π), 48; depth = T(Inf),
            gravity = T(1), density = T(1))
        p = ConformalEuler(dom; regime_check = :off)
        u, c, _ = stokes_wave(p; steepness = T(0.10))
        u_ref = apply_symmetry(p, Translation1D(), u, c * T(0.5))
        evolve!(u, p, T(0.5); rtol = T === Float32 ? T(1e-5) : T(1e-12))
        push!(errs, Float64(norm(u.y - u_ref.y) / norm(u_ref.y)))
    end
    return (err32 = errs[1], err64 = errs[2])
end
po_prec = po_precision_pair()
@assert po_prec.err32 < 1e-4
@assert po_prec.err64 < 1e-12
@assert po_prec.err64 < 1e-7 * po_prec.err32
println("Act 5: Float32 Stokes wave error     = ", round(po_prec.err32; sigdigits = 3))
println("Act 5: Float64 Stokes wave error     = ", round(po_prec.err64; sigdigits = 3))
