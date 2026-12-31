module RAWEC

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..Utilities

export rawec, RAWECResult, RAWECMethod


struct RAWECMethod <: MCDMMethod
    normalization::G where {G<:Function}
    inversenormalization::H where {H<:Function}
end

RAWECMethod(normalization::Function = Normalizations.dividebycolumnmaxminnormalization) =
    RAWECMethod(normalization, Normalizations.inversedividebycolumnmaxminnormalization)

struct RAWECResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    inverseNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    deviations::Vector
    inverseDeviations::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        rawec(decisionMat, weights, fns; normalization, inversenormalization)

Apply RAWEC (Ranking Alternatives with Weights of Criterion) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.
 - `inversenormalization{<:Function}`: Optional normalization function. It should transform all of the criteria
   into non-beneficial ones. The default is `Normalizations.inversedividebycolumnmaxminnormalization`.

# Description 
The decision matrix is normalized twice. The weighted deviations from 1 are summed up for each alternative,
v using the first and v' using the second normalization. The score of an alternative is (v' - v) / (v' + v),
which is between -1 and 1 for normalized values not greater than 1. The score is 0 if both of the 
deviations are zero. The alternative with the highest score is the best.

# Output 
- `::RAWECResult`: RAWECResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = rawec(decmat, weights, fns);

julia> result.bestIndex
5
```

# References
Puška, Adis, et al. "Introducing a novel multi-criteria Ranking of Alternatives with Weights of 
Criterion (RAWEC) model." MethodsX 12 (2024): 102628.
"""
function rawec(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
    inversenormalization::H = Normalizations.inversedividebycolumnmaxminnormalization,
)::RAWECResult where {F<:Function,G<:Function,H<:Function}

    w = Utilities.unitize(weights)

    # The default normalizations keep the element type of the input
    mat = float.(decisionMat)

    normalizedMat = normalization(mat, fns)

    inverseNormalizedMat = inversenormalization(mat, fns)

    deviations = (1 .- normalizedMat) * w

    inverseDeviations = (1 .- inverseNormalizedMat) * w

    scores = map(deviations, inverseDeviations) do v, u
        iszero(u + v) ? zero(u + v) : (u - v) / (u + v)
    end

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return RAWECResult(
        decisionMat,
        normalizedMat,
        inverseNormalizedMat,
        w,
        deviations,
        inverseDeviations,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        rawec(setting; normalization, inversenormalization)

Apply RAWEC (Ranking Alternatives with Weights of Criterion) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.
 - `inversenormalization{<:Function}`: Optional second normalization function.

# Output 
- `::RAWECResult`: RAWECResult object that holds multiple outputs including scores, ranking, and best index.
"""
function rawec(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
    inversenormalization::H = Normalizations.inversedividebycolumnmaxminnormalization,
)::RAWECResult where {G<:Function,H<:Function}
    rawec(
        setting.df,
        setting.weights,
        setting.fns,
        normalization = normalization,
        inversenormalization = inversenormalization,
    )
end


function mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::RAWECMethod) where {F<:Function}
    rawec(df, w, fns, normalization = method.normalization, inversenormalization = method.inversenormalization)
end

end # end of module RAWEC
