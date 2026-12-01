using Distributions
using DataFrames
using LinearAlgebra
using Random
using Statistics
using CSV

"""
Generates the populations and computes the average dose-response from individual dose-response relationships.
"""


# --- DOSE RESPONSE FUNCTIONS ---
function dr_log_rn_fun(x, z0, b, e) # Threshold dose-response for trait z along dose gradient x
    logyhat = z0 * exp(-exp(b) * (x - e) * (x > e)) # z is defined by a maximum trait value z0 and is strictly positive
    return exp(logyhat)
end

function dr_fun_log(x, z0, b, e)
    if x < e
        return log(z0)
    else
        return log(z0) - exp(b) * (x - e)
    end
end

dr_fun_log_exp(x, z0, b, e) = exp(dr_fun_log(x, z0, b, e))


# --- RANDOM POPULATION GENERATION ---
function generate_individuals(z0, e, sigma_z0, sigma_e, rho, nID; rng = Random.default_rng())
    mu = [z0, e]
    sigmas = [sigma_z0, sigma_e]
    rho_mat = [1.0 rho; rho 1.0]
    sigma_mat = Diagonal(sigmas) * rho_mat * Diagonal(sigmas)
    dist = MvNormal(mu, sigma_mat)
    samples = permutedims(rand(rng, dist, nID))

    return [
        Dict("z0" => sample[1], "e" => sample[2], "ID" => i)
        for (i, sample) in enumerate(eachrow(samples))
    ]
end

# --- PARAMETERS DEFINITION ---
x = range(0, 100)
params = (
    z0       = 10, # trait value for dose = 0
    b        = -3.5,
    e        = 25, # NEC
    n_id     = 10_000,
    sigma_z0 = 0.1,
    sigma_e  = 0.1,
    rho      = 0.8,
    sigma    = 0.08
)
params.sigma *= params.z0
Random.seed!(42)

(; z0, e, sigma_z0, sigma_e, rho, n_id, sigma) = params
individuals_pos  = generate_individuals(z0, e, sigma_z0, sigma_e,  rho, n_id)
individuals_neg  = generate_individuals(z0, e, sigma_z0, sigma_e, -rho, n_id)
individuals_null = generate_individuals(z0, e, sigma_z0, sigma_e,  0,   n_id)
println(individuals_pos)


# --- DOSE RESPONSE SIMULATION FUNCTION ---
function simulate_dose_response(individuals, x_values, b, sigma; rng=Random.default_rng())
    records = Vector{Dict{String, Float64}}()

    for ind in individuals
        z0 = ind["z0"]
        e  = ind["e"]
        id = ind["ID"]
        for x in x_values
            log_zhat = dr_fun_log(x, z0, b, e)
            zhat = exp(log_zhat)
            z = rand(rng, LogNormal(log_zhat, sigma))
            push!(records, Dict("ID" => id, "x" => float(x), "log_zhat" => log_zhat, "zhat" => zhat, "z" => z))
        end
    end

    by_x = Dict{Float64, Vector{Dict{String, Float64}}}()
    for record in records
        push!(get!(by_x, record["x"], Vector{Dict{String, Float64}}()), record)
    end

    summary = Vector{Dict{String, Float64}}()
    for (x, vals) in by_x
        zhat_values = [v["zhat"] for v in vals]
        push!(summary, Dict( # This is what is returned: 3 columns (dose, mean and std)
            "x" => x,
            "zhat_mean" => mean(zhat_values),
            "zhat_SD" => std(zhat_values),
        ))
    end

    sort!(summary, by = d -> d["x"])
    return DataFrame(summary)
end


# --- WARMING UP FUNCTIONS ---
println("Warming up functions...")
individuals = generate_individuals(z0, e, sigma_z0, sigma_e, rho, 10)
summary     = simulate_dose_response(individuals, x, b, sigma)
println("Warm up complete.")

# --- MAIN COMPUTATION ---
println("Starting computation.")
individuals_pos  = generate_individuals(z0, e, sigma_z0, sigma_e,  rho, n_id) # Positive covariance between z0 and e
individuals_neg  = generate_individuals(z0, e, sigma_z0, sigma_e, -rho, n_id) # Negative covariance between z0 and e
individuals_null = generate_individuals(z0, e, sigma_z0, sigma_e,  0,   n_id) # z0 and e independent

summary_pos  = simulate_dose_response(individuals_pos,  x, b, sigma)
summary_neg  = simulate_dose_response(individuals_neg,  x, b, sigma)
summary_null = simulate_dose_response(individuals_null, x, b, sigma)

# --- ADDING D VALUES ---
"""
d is either computed as the difference between zhat_mean and z_max which is common to
all 3 populations, or as the difference between zhat_mean and zhat_mean[1] (value of x=0),
which is different within the 3 populations (due to random population generation).
"""
function adding_d(summary, z0)
    summary[!, "d"] = abs.(summary.zhat_mean .- z0)
    # summary[!, "d"] = abs.(summary.zhat_mean .- summary.zhat_mean[1])
    return summary
end
summary_pos  = adding_d(summary_pos,  z0)
summary_neg  = adding_d(summary_neg,  z0)
summary_null = adding_d(summary_null, z0)

println("Computation done.")

# --- SAVING TO CSV ---
datadir   = "../outputs/data"
endings   = ["pos", "neg", "null"]
filenames = [joinpath(datadir, "dose-response_" * ending * ".csv") for ending in endings]
filename_pos, filename_neg, filename_null = filenames
CSV.write(filename_pos, summary_pos)
CSV.write(filename_neg, summary_neg)
CSV.write(filename_null, summary_null)
println("CSV files saved:")
println("    -> $filename_pos")
println("    -> $filename_neg")
println("    -> $filename_null")
