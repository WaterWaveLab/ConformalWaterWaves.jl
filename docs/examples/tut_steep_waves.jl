# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
using WaterWaveBase: OverturningSurfaceError, PeriodicBoxDomain

# Act 1: Hand-checkable linear gravity prediction and exact baseline
sw_dom = PeriodicBoxDomain(2π, 128; depth = Inf, gravity = 9.81, density = 1000.0)
sw_prob = ConformalEuler(sw_dom)
sw_k = 1.0
sw_omega_hand = sqrt(9.81 * sw_k)
sw_u_lin, sw_omega = airy_wave(sw_prob; amplitude = 1e-4, mode = 1)
@assert isapprox(sw_omega, sw_omega_hand; rtol = 1e-14)
sw_q_lin = conserved_quantities(sw_prob, sw_u_lin)
println("Act 1: Linear frequency ω      = ", round(sw_omega; digits = 6), " rad/s")
println("Act 1: Hand prediction √(g k)  = ", round(sw_omega_hand; digits = 6), " rad/s")
println("Act 1: Linear energy           = ", round(sw_q_lin.energy; sigdigits = 6), " J/m")
##
# Act 2: Confronting linear Airy theory with an exact steep Stokes wave
sw_p_unit = ConformalEuler(length = 2π, points = 128, depth = Inf,
    gravity = 1.0, density = 1.0, project_invariants = true)
sw_steep = 0.25
sw_u_st, sw_c_st, sw_info_st = stokes_wave(sw_p_unit; steepness = sw_steep)
sw_c_airy = 1.0
sw_c_stokes3 = 1.0 + sw_steep^2 / 2
@assert sw_info_st.residual < 1e-13
@assert sw_c_st > sw_c_stokes3 > sw_c_airy
sw_u_st0 = (y = copy(sw_u_st.y), φ = copy(sw_u_st.φ))
sw_q0 = conserved_quantities(sw_p_unit, sw_u_st)
sw_T_per = 2π / sw_c_st
evolve!(sw_u_st, sw_p_unit, 10 * sw_T_per; rtol = 1e-11)
sw_q1 = conserved_quantities(sw_p_unit, sw_u_st)
sw_drift_E = abs(sw_q1.energy - sw_q0.energy) / abs(sw_q0.energy)
sw_shape_err = maximum(abs,
    surface_elevation(sw_p_unit, sw_u_st) .-
    surface_elevation(sw_p_unit, sw_u_st0))
@assert sw_drift_E < 1e-10
@assert sw_shape_err < 1e-8
println("Act 2: Airy speed c_0          = ", sw_c_airy)
println("Act 2: Third-order speed       = ", round(sw_c_stokes3; digits = 6))
println("Act 2: Exact Stokes speed      = ", round(sw_c_st; digits = 6))
println("Act 2: 10-period energy drift  = ", round(sw_drift_E; sigdigits = 3))
##
# Act 3: Controlled breakdown: overhanging capillary trough rejects graph elevation
sw_dom_cap = PeriodicBoxDomain(2π, 256; depth = Inf, gravity = 1e-30, density = 1.0)
sw_p_cap = ConformalEuler(sw_dom_cap; tension = 1.0, regime_check = :warn)
sw_u_ov, sw_c_ov, sw_info_ov = crapper_wave(sw_p_cap; parameter = 0.43)
@assert sw_info_ov.overturning
@assert sw_info_ov.min_x_alpha < 0
sw_caught_graph = try
    surface_elevation(sw_p_cap, sw_u_ov)
    false
catch err
    err isa OverturningSurfaceError
end
@assert sw_caught_graph
println("Act 3: Crapper steepness H_w/λ = ", round(sw_info_ov.steepness; digits = 6))
println("Act 3: Minimum stretch x_α     = ", round(sw_info_ov.min_x_alpha; digits = 6))
println("Act 3: Graph guard caught      = ", sw_caught_graph)
##
# Act 4: Principled recovery: parametric coordinates and steady overhanging propagation
sw_x_ov, sw_y_ov = surface_nodes(sw_p_cap, sw_u_ov)
sw_diag_ov = diagnostics(sw_p_cap, sw_u_ov)
@assert !sw_diag_ov.single_valued && sw_diag_ov.overturning
@assert length(sw_x_ov) == 256 && length(sw_y_ov) == 256
sw_q_ov0 = conserved_quantities(sw_p_cap, sw_u_ov)
sw_u_ov_init = (y = copy(sw_u_ov.y), φ = copy(sw_u_ov.φ))
evolve!(sw_u_ov, sw_p_cap, 2π / sw_c_ov; rtol = 1e-10)
sw_q_ov1 = conserved_quantities(sw_p_cap, sw_u_ov)
sw_x_ov1, sw_y_ov1 = surface_nodes(sw_p_cap, sw_u_ov)
sw_x_ov0, sw_y_ov0 = surface_nodes(sw_p_cap, sw_u_ov_init)
sw_ov_drift = abs(sw_q_ov1.energy - sw_q_ov0.energy) / abs(sw_q_ov0.energy)
sw_ov_pos_err = max(maximum(abs, sw_x_ov1 .- sw_x_ov0),
    maximum(abs, sw_y_ov1 .- sw_y_ov0))
@assert sw_ov_drift < 1e-9
@assert sw_ov_pos_err < 1e-7
println("Act 4: Overturning speed c     = ", round(sw_c_ov; digits = 6))
println("Act 4: 1-period energy drift   = ", round(sw_ov_drift; sigdigits = 3))
println("Act 4: 1-period node error     = ", round(sw_ov_pos_err; sigdigits = 3))
##
# Act 5: Boundary exercise: steep finite-depth wave and full diagnostic checklist
function sw_boundary_check()
    p_fd = ConformalEuler(length = 2π, points = 192, depth = 0.6,
        gravity = 9.81, density = 1000.0)
    u_fd, c_fd, info_fd = stokes_wave(p_fd; steepness = 0.14)
    d_fd = diagnostics(p_fd, u_fd)
    @assert info_fd.residual < 1e-12
    @assert d_fd.single_valued && d_fd.clearance > 0
    @assert d_fd.spectral_tail < 1e-12
    return (c = c_fd, D = d_fd.strip_depth,
        clearance = d_fd.clearance, tail = d_fd.spectral_tail)
end
sw_rec = sw_boundary_check()
println("Act 5: Finite-depth speed c    = ", round(sw_rec.c; digits = 6), " m/s")
println("Act 5: Conformal strip depth D = ", round(sw_rec.D; digits = 6), " m")
println("Act 5: Minimum bed clearance   = ", round(sw_rec.clearance; digits = 6), " m")
println("Act 5: Spectral tail ratio     = ", round(sw_rec.tail; sigdigits = 3))
