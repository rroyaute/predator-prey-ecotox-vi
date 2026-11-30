using DifferentialEquations
using QuadGK
using Plots

# Probability distribution
pdist(z, z0, sigma) = (1 / sqrt(2π * sigma)) * exp(-(z - z0)^2 / (2sigma))

# Attack rate
attack(z, a_max, theta_a, tau) = a_max * exp(-(z - theta_a)^2 / (2tau^2))

# Handling rate
handling(z, h_min, h_max, theta_h, nu) = h_max - (h_max - h_min) * exp(-(z - theta_h)^2 / (2nu^2))

function f(R, C, p)
    (; a_max, theta_a, tau, h_min, h_max, theta_h, nu, z0, sigma) = p
    integrand(z) = (attack(z, a_max, theta_a, tau) /
           (1 + attack(z, a_max, theta_a, tau) * handling(z, h_min, h_max, theta_h, nu) * R)) *
           pdist(z, z0, sigma)
    val, _ = quadgk(integrand, -Inf, Inf) # This evaluates the integral of the function integrand(y) from -Inf to +Inf
    return val * R * C
end

function model!(du, u, p, t)
    R, C = u
    (; r, K, epsilon, m) = p # Only relevant parameters unpacking; rest is done inside f()

    f_eval = f(R, C, p) # Cached once per timestep
    du[1] = r * R * (1 - R/K) - f_eval
    du[2] = epsilon * f_eval - m * C

end

# Parameters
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
    sigma   = sqrt(3),
    R0      = 0.5,
    C0      = 0.5
)

# Initial conditions
(; R0, C0) = params_gen
u0 = [R0, C0]

# Time interval
tspan = (0.0, 2500.0)

# Define and solve the problem
prob = ODEProblem(model!, u0, tspan, params_gen)
sol  = solve(prob, Tsit5(), dtmax=0.01)

# Plot population dynamics
plot(sol,
     xlabel = "Time",
     ylabel = "Population",
     label = ["Prey" "Predator"],
     linewidth = 2)
savefig(joinpath(@__DIR__, "dynamic.png"))

# Plot phase portrait
plot(sol[1, :], sol[2, :],
     xlabel = "Prey",
     ylabel = "Predator",
     label = "Trajectory",
     linewidth = 2)
savefig(joinpath(@__DIR__, "phase.png"))