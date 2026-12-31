module REGIME

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Utilities

export regime, REGIMEResult, REGIMEMethod


struct REGIMEMethod <: MCDMMethod end

struct REGIMEResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    regimes::Array{Int64,3}
    guideIndices::Matrix{Float64}
    dominanceMatrix::Matrix{Float64}
    scores::Vector{Float64}
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        regime(decisionMat, weights, fns)

Apply REGIME method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria. 
   Only the order of the values in each column is used, so the values can be ordinal.
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.

# Description 
The regime of the alternatives i and k is the vector of the signs 1, 0, and -1 for the criteria in which i is 
better than, equal to, and worse than k, respectively. The guide index of the pair is the weighted sum of its regime. 
Since the weights are known, i dominates k if the guide index is positive. The score of an alternative is the 
average of its dominances over the other alternatives, where a dominance is 1, 0.5, or 0 if the guide index is 
positive, zero, or negative. The alternative with the highest score is the best.

In the original method the weights can also be ordinal, and the dominances are the probabilities of the
positive guide indices. The ordinal weights are not implemented.

# Output 
- `::REGIMEResult`: REGIMEResult object that holds multiple outputs including scores, ranking, and best index.
  `regimes[i, k, j]` is the sign of the criterion j in the comparison of the alternatives i and k.

# Examples
```julia-repl
julia> decmat = [3 2 1 1; 2 1 2 3; 1 3 3 2];

julia> weights = [0.4, 0.3, 0.2, 0.1];

julia> fns = [maximum, maximum, maximum, maximum];

julia> result = regime(decmat, weights, fns);

julia> result.scores
3-element Vector{Float64}:
 0.5
 0.25
 0.75

julia> result.bestIndex
3
```

# References
Hinloopen, Edwin, and Peter Nijkamp. "Qualitative multiple criteria choice analysis: The dominant 
regime method." Quality and Quantity 24.1 (1990): 37-56. https://doi.org/10.1007/BF00221383

Hinloopen, Edwin, and Peter Nijkamp. "Regime-methode voor ordinale multicriteria-analyses." 
Kwantitatieve Methoden 22 (1986): 61-78.
"""
function regime(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1},
)::REGIMEResult where {F<:Function}

    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))

    n, m = size(decisionMat)

    n > 1 || throw(ArgumentError("REGIME requires at least two alternatives"))

    w = Utilities.unitize(weights)

    regimes = zeros(Int64, n, n, m)
    for i = 1:n, k = 1:n, j = 1:m
        direction = fns[j] == maximum ? 1 : -1
        regimes[i, k, j] = direction * cmp(decisionMat[i, j], decisionMat[k, j])
    end

    guides = [sum(regimes[i, k, :] .* w) for i = 1:n, k = 1:n]

    # The weights sum up to 1. The tolerance is for the rounding errors, e.g. in 0.4 - 0.3 - 0.2 + 0.1
    dominance = map(s -> abs(s) < 1e-10 ? 0.5 : (s > 0 ? 1.0 : 0.0), guides)
    for i = 1:n
        dominance[i, i] = 0.0
    end

    scores = vec(sum(dominance, dims = 2)) ./ (n - 1)

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return REGIMEResult(decisionMat, w, regimes, guides, dominance, scores, ranking, bestIndex)
end


"""
        regime(setting)

Apply REGIME method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 

# Output 
- `::REGIMEResult`: REGIMEResult object that holds multiple outputs including scores, ranking, and best index.
"""
regime(setting::MCDMSetting)::REGIMEResult = regime(setting.df, setting.weights, setting.fns)


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, ::REGIMEMethod) where {F<:Function} =
    regime(df, w, fns)

end # end of module REGIME
