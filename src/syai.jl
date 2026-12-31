module SYAI

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..Utilities

export syai, SYAIResult, SYAIMethod


struct SYAIMethod <: MCDMMethod
    beta::Float64
    normalization::G where {G<:Function}
end

SYAIMethod() = SYAIMethod(0.5)

SYAIMethod(beta::Real) = SYAIMethod(beta, Normalizations.targetrangenormalization)

struct SYAIResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    idealSolution::Vector
    antiIdealSolution::Vector
    idealDistances::Vector
    antiIdealDistances::Vector
    beta::Float64
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        syai(decisionMat, weights, fns; beta, normalization)

Apply SYAI (Simplified Yielded Aggregation Index) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that return the ideal value of a column, such as maximum or minimum.
   For a criterion with a target value, a function such as `x -> 60` can be used.
 - `beta::Real`: Optional importance of the distance to the ideal solution, between 0 and 1. The importance of
   the distance to the anti-ideal solution is `1 - beta`. The default is 0.5.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.targetrangenormalization`. Target criteria require a
   normalization that supports them, as the default does.

# Description 
The values are normalized by their distances to the ideal values. The ideal and anti-ideal solutions are the
largest and the smallest weighted normalized values of the criteria. The score of an alternative is calculated
using its city block distances to these two solutions. The alternative with the highest score is the best.

# Output 
- `::SYAIResult`: SYAIResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [200 8 4 30; 250 7 5 60; 300 9 6 85];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [minimum, maximum, minimum, x -> 60];

julia> result = syai(decmat, weights, fns);

julia> result.scores
3-element Vector{Float64}:
 0.7051282051282051
 0.43589743589743596
 0.30769230769230765

julia> result.bestIndex
1
```

# References
Wan Abdul Rahman, Wan Syaidatul Izzati, et al. "A novel simplified yielded aggregation index (SYAI) 
method for enhancing multi-criteria decision-making." European Journal of Pure and Applied 
Mathematics 18.4 (2025): 6560.
"""
function syai(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    beta::Real = 0.5,
    normalization::G = Normalizations.targetrangenormalization,
)::SYAIResult where {F<:Function,G<:Function}

    0 < beta < 1 || error("beta must be between 0 and 1")

    w = Utilities.unitize(weights)

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedMat = normalization(data, fns)

    weightednormalizedMat = normalizedMat .* w'

    ideal = vec(maximum(weightednormalizedMat, dims = 1))

    antiideal = vec(minimum(weightednormalizedMat, dims = 1))

    idealdistances = vec(sum(abs.(weightednormalizedMat .- ideal'), dims = 2))

    antiidealdistances = vec(sum(abs.(weightednormalizedMat .- antiideal'), dims = 2))

    # Both distances are zero only if all of the alternatives are the same
    scores = map(idealdistances, antiidealdistances) do dplus, dminus
        denominator = beta * dplus + (1 - beta) * dminus
        iszero(denominator) ? zero(denominator) : (1 - beta) * dminus / denominator
    end

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return SYAIResult(
        decisionMat,
        normalizedMat,
        weightednormalizedMat,
        w,
        ideal,
        antiideal,
        idealdistances,
        antiidealdistances,
        beta,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        syai(setting; beta, normalization)

Apply SYAI (Simplified Yielded Aggregation Index) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `beta::Real`: Optional importance of the distance to the ideal solution. The default is 0.5.
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::SYAIResult`: SYAIResult object that holds multiple outputs including scores, ranking, and best index.
"""
function syai(
    setting::MCDMSetting;
    beta::Real = 0.5,
    normalization::G = Normalizations.targetrangenormalization,
)::SYAIResult where {G<:Function}
    syai(setting.df, setting.weights, setting.fns, beta = beta, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::SYAIMethod) where {F<:Function} =
    syai(df, w, fns, beta = method.beta, normalization = method.normalization)

end # end of module SYAI
