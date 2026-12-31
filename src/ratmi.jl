module RATMI

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..MCRAT: mcrat
import ..RAMS: rams

export ratmi, RATMIResult, RATMIMethod


struct RATMIMethod <: MCDMMethod
    v::Float64
    normalization::G where {G<:Function}
end

RATMIMethod(v::Real = 0.5) = RATMIMethod(v, Normalizations.dividebycolumnmaxminnormalization)

struct RATMIResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    traces::Vector
    medianSimilarities::Vector
    v::Float64
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        ratmi(decisionMat, weights, fns; v, normalization)

Apply RATMI (Ranking the Alternatives based on the Trace to Median Index) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `v::Real`: Optional weight of the MCRAT strategy, between 0 and 1. The weight of the RAMS strategy is 1 - v.
   The default is 0.5.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
RATMI combines the MCRAT and RAMS methods using a majority index. The traces of MCRAT and the median
similarities of RAMS are rescaled into [0, 1] and their weighted average is the score of an alternative.
A strategy that does not distinguish the alternatives contributes zero. The alternative with the highest
score is the best.

# Output 
- `::RATMIResult`: RATMIResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = ratmi(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Abdulaal, Reda M. S., and Omer A. Bafail. "Two new approaches (RAMS-RATMI) in multi-criteria 
decision-making tactics." Journal of Mathematics 2022 (2022): 6725318.
"""
function ratmi(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    v::Real = 0.5,
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RATMIResult where {F<:Function,G<:Function}

    0 <= v <= 1 || error("v must be between 0 and 1")

    mcratresult = mcrat(decisionMat, weights, fns, normalization = normalization)

    ramsresult = rams(decisionMat, weights, fns, normalization = normalization)

    function rescale(x)
        low, high = extrema(x)
        return high == low ? zero(x) : (x .- low) ./ (high - low)
    end

    scores = v .* rescale(mcratresult.scores) .+ (1 - v) .* rescale(ramsresult.scores)

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return RATMIResult(
        decisionMat,
        ramsresult.normalizedDecisionMatrix,
        ramsresult.weightedNormalizedDecisionMatrix,
        ramsresult.weights,
        mcratresult.scores,
        ramsresult.scores,
        v,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        ratmi(setting; v, normalization)

Apply RATMI (Ranking the Alternatives based on the Trace to Median Index) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `v::Real`: Optional weight of the MCRAT strategy.
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::RATMIResult`: RATMIResult object that holds multiple outputs including scores, ranking, and best index.
"""
function ratmi(
    setting::MCDMSetting;
    v::Real = 0.5,
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RATMIResult where {G<:Function}
    ratmi(setting.df, setting.weights, setting.fns, v = v, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::RATMIMethod) where {F<:Function} =
    ratmi(df, w, fns, v = method.v, normalization = method.normalization)

end # end of module RATMI
