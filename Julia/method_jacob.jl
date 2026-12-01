using QuadGK
using Roots
using LinearAlgebra

# Probability distribution
pdist(z, z0, sigma) = (1 / sqrt(2π * sigma)) * exp(-(z - z0)^2 / (2sigma))

# Attack rate
attack(z, a_max, theta_a, tau) = a_max * exp(-(z - theta_a)^2 / (2tau^2))

# Handling rate
handling(z, h_min, h_max, theta_h, nu) = h_max - (h_max - h_min) * exp(-(z - theta_h)^2 / (2nu^2))

# Parameter values (translated from Mathematica `params_gen`)
params_gen = (
    r       = 0.3,
    a_max   = 2,
    h_max   = 2,
    h_min   = 1,
    epsilon = 0.5,
    tau     = 1,
    nu      = 1,
    K       = 1,
    m       = 0.1,
    z0      = 3,
    theta_a = 2.5,
    theta_h = 2.5,
    sigma   = sqrt(3)
)

# Integral 1 (equivalent to Int1)
function int_1(R, a_max, theta_a, tau, h_min, h_max, theta_h, nu, z0, sigma)
    f(z) = (attack(z, a_max, theta_a, tau) /
           (1 + attack(z, a_max, theta_a, tau) * handling(z, h_min, h_max, theta_h, nu) * R)) *
           pdist(z, z0, sigma)
    val, _ = quadgk(f, -Inf, Inf) # This evaluates the integral of the function f(z) from -Inf to +Inf
    return val
end

# Integral 2 (equivalent to Int2)
function int_2(R, a_max, theta_a, tau, h_min, h_max, theta_h, nu, z0, sigma)
    f(z) = begin
        atk = attack(z, a_max, theta_a, tau)
        hnd = handling(z, h_min, h_max, theta_h, nu)
        denom = 1 + atk * hnd * R
        pd = pdist(z, z0, sigma)
        term = 1 - (atk * hnd * R) / denom
        (atk / denom) * pd * term # This is the value of f(z) at the given z
    end
    val, _ = quadgk(f, -Inf, Inf)
    return val
end


# Function whose root we solve for (FNum)
function f_num(R, a_max, theta_a, tau, h_min, h_max, theta_h, nu, z0, sigma, m, epsilon)
    R * int_1(R, a_max, theta_a, tau, h_min, h_max, theta_h, nu, z0, sigma) - m / epsilon
end

# # Solve for R (equivalent to FindRoot)
# R_sol = find_zero(
#     R -> f_num(R,
#                params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                params_gen.z0, params_gen.sigma,
#                params_gen.m, params_gen.epsilon),
#     0.5
# )

# # Compute C_sol (equivalent to C_sol)
# C_sol = (params_gen.r * R_sol * (1 - R_sol / params_gen.K)) /
#        (R_sol * int_1(R_sol,
#                      params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                      params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                      params_gen.z0, params_gen.sigma)
#        )

# println("R_sol = ", R_sol)
# println("C_sol = ", C_sol)

# j11 = params_gen.r * (1 - (2 * R_sol) / params_gen.K) -
#        C_sol * int_2(R_sol, params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                     params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                     params_gen.z0, params_gen.sigma)

# j12 = -R_sol * int_1(R_sol, params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                     params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                     params_gen.z0, params_gen.sigma)

# j21 = params_gen.epsilon * C_sol * int_2(R_sol, params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                                         params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                                         params_gen.z0, params_gen.sigma)

# j22 = params_gen.epsilon * R_sol * int_1(R_sol, params_gen.a_max, params_gen.theta_a, params_gen.tau,
#                                         params_gen.h_min, params_gen.h_max, params_gen.theta_h, params_gen.nu,
#                                         params_gen.z0, params_gen.sigma) - params_gen.m

# jacobian_at_eq = [
#     j11  j12;
#     j21  j22
# ]

# println("Jacobian at equilibrium:")
# println(jacobian_at_eq)

# det_val = det(jacobian_at_eq)
# tr_val = tr(jacobian_at_eq)

# println("det = ", det_val)
# println("tr  = ", tr_val)
# println("Delta = ", tr_val^2 - 4*det_val)

# Function finding the numerical equilibrium (EqSol):
function eq_sol(d_val, sigma_val)
    params_spec = merge(
        params_gen,
        (
            theta_a = params_gen.z0 - d_val,
            theta_h = params_gen.z0 - d_val,
            sigma = sigma_val
        )
    )
    f_num_val(R) = f_num(
        R,
        params_spec.a_max,
        params_spec.theta_a,
        params_spec.tau,
        params_spec.h_min,
        params_spec.h_max,
        params_spec.theta_h,
        params_spec.nu,
        params_spec.z0,
        params_spec.sigma,
        params_spec.m,
        params_spec.epsilon
    )
    R_sol = find_zero(f_num_val, 0.5)
    C_sol = (
        params_spec.r * R_sol * (1 - R_sol / params_spec.K)) / (
            R_sol * int_1(
                R_sol,
                params_spec.a_max, params_spec.theta_a, params_spec.tau,
                params_spec.h_min, params_spec.h_max, params_spec.theta_h, params_spec.nu,
                params_spec.z0, params_spec.sigma
            )
        )
    return R_sol, C_sol
end

# test_sol = eq_sol(0.5,sqrt(3))
# println("test_sol = ", test_sol)

# Function computing the det and tr from the equilibrium (DetTr)
function det_tr(d_val, sigma_val, sol)
    R_sol, C_sol = sol
    params_spec = merge(
        params_gen,
        (
            theta_a = params_gen.z0 - d_val,
            theta_h = params_gen.z0 - d_val,
            sigma = sigma_val
        )
    )
    j11 = params_spec.r * (1 - (2 * R_sol) / params_spec.K) -
        C_sol * int_2(
            R_sol, params_spec.a_max, params_spec.theta_a, params_spec.tau,
            params_spec.h_min, params_spec.h_max, params_spec.theta_h, params_spec.nu,
            params_spec.z0, params_spec.sigma
        )
    j12 = -R_sol * int_1(
        R_sol, params_spec.a_max, params_spec.theta_a, params_spec.tau,
        params_spec.h_min, params_spec.h_max, params_spec.theta_h, params_spec.nu,
        params_spec.z0, params_spec.sigma
    )
    j21 = params_spec.epsilon * C_sol * int_2(
        R_sol, params_spec.a_max, params_spec.theta_a, params_spec.tau,
        params_spec.h_min, params_spec.h_max, params_spec.theta_h, params_spec.nu,
        params_spec.z0, params_spec.sigma
    )
    j22 = params_spec.epsilon * R_sol * int_1(
        R_sol, params_spec.a_max, params_spec.theta_a, params_spec.tau,
        params_spec.h_min, params_spec.h_max, params_spec.theta_h, params_spec.nu,
        params_spec.z0, params_spec.sigma
    ) - params_spec.m
    jacobian_at_eq = [
        j11  j12;
        j21  j22
    ]
    det_val = det(jacobian_at_eq)
    tr_val = tr(jacobian_at_eq)
    return det_val, tr_val
end

# test_jacob = det_tr(0.5, sqrt(3), test_sol)
# println("test_jacob = ", test_jacob)

# Function classifying the stability class (Classifying)
function classifying(d_val, sigma_val)
    sol = eq_sol(d_val, sigma_val)  # returns (R, c)
    R_sol, c_sol = sol       # unpack tuple

    if R_sol > 0 && c_sol > 0
        # True: coexistence
        coeffs = det_tr(d_val, sigma_val, sol)  # returns (det, tr)
        det_val, tr_val = coeffs         # unpack

        if det_val > 0 && tr_val < 0
            # True: no limit cycles
            if tr_val^2 - 4 * det_val >= 0
                # True: nonoscillatory
                return 1
            else
                # False: damped oscillations
                return 2
            end
        else
            # False: limit cycles
            return 3
        end
    else
        # False: no coexistence
        return 0
    end
end

# test_class = classifying(0.5, sqrt(3))
# println("stability class: ", test_class)