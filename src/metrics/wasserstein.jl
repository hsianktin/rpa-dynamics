# Squared Wasserstein distance by exact linear programming
# Reads: two sample sets. Writes: nothing.
#
# Shared manuscript OT functions, extracted without changing default arithmetic.
using ExactOptimalTransport, Tulip, Distances
"""
    wasserstein2_squared(X, Y)

Compute the squared 2-Wasserstein distance between two empirical distributions
represented by point clouds X (n₁×d) and Y (n₂×d).
"""
function W₂²(X::Matrix{<:Real}, Y::Matrix{<:Real}; weights=nothing)
    n₁, d₁ = size(X)
    n₂, d₂ = size(Y)
    @assert d₁ == d₂ "Dimensions must match"

    # Uniform weights
    μ, ν = weights === nothing ? (fill(1/n₁,n₁),fill(1/n₂,n₂)) : weights

    # Cost matrix: pairwise squared Euclidean distances
    C = pairwise(SqEuclidean(), X', Y'; dims=2)

    # Compute the optimal transport cost
    W₂² = emd2(μ, ν, C, Tulip.Optimizer())

    return W₂²  # This is the squared 2-Wasserstein distance
end

function W₂²_array(X::Vector, Y::Vector)
    n₁ = length(X)
    n₂ = length(Y)

    # Ensure all vectors have the same dimension
    d = length(X[1])
    @assert all(length(x) == d for x in X) "All vectors in X must have the same dimension"
    @assert all(length(y) == d for y in Y) "All vectors in Y must have the same dimension"

    # Uniform weights
    μ = fill(1/n₁, n₁)
    ν = fill(1/n₂, n₂)

    # Cost matrix: pairwise squared Euclidean distances
    C = [sum((X[i] .- Y[j]).^2) for i in 1:n₁, j in 1:n₂]

    # Compute the optimal transport cost
    W₂² = emd2(μ, ν, C, Tulip.Optimizer())

    return W₂²  # This is the squared 2-Wasserstein distance
end

