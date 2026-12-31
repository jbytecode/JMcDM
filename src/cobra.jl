module COBRA

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..lowerisbetter
import ..Normalizations
import ..Utilities

export cobra, COBRAResult, COBRAMethod


struct COBRAMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

COBRAMethod() = COBRAMethod(Normalizations.dividebycolumnmaxnormalization)

struct COBRAResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    positiveIdeal::Vector
    negativeIdeal::Vector
    averageSolution::Vector
    positiveIdealDistances::Vector
    negativeIdealDistances::Vector
    positiveAverageDistances::Vector
    negativeAverageDistances::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


# Euclidean distances corrected by the Taxicab distances, only the masked entries are considered
function correcteddistances(solution::Vector, mat::Matrix, mask = trues(size(mat)))::Vector
    differences = (solution' .- mat) .* mask
    euclidean = vec(sqrt.(sum(abs2, differences, dims = 2)))
    taxicab = vec(sum(abs, differences, dims = 2))
    sigma = maximum(euclidean) - minimum(euclidean)
    return euclidean .+ sigma .* euclidean .* taxicab
end


"""
        cobra(decisionMat, weights, fns; normalization)

Apply COBRA (COmprehensive Distance Based RAnking) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnmaxnormalization`. The directions of the criteria are taken into 
   account while determining the ideal solutions, so the normalization should not transform
   the cost criteria into beneficial ones.

# Description 
The positive ideal, negative ideal, and average solutions are determined using the weighted normalized
decision matrix. The distance of an alternative to a solution is dE + σ × dE × dT, where dE and dT are
the Euclidean and Taxicab distances and σ is the range of the Euclidean distances. The positive and
negative distances to the average solution only consider the values above and below the average, 
respectively. The alternative with the lowest score is the best.

# Output 
- `::COBRAResult`: COBRAResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = cobra(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Krstić, Mladen, et al. "Applicability of industry 4.0 technologies in the reverse logistics: 
A circular economy approach based on comprehensive distance based ranking (COBRA) method." 
Sustainability 14.9 (2022): 5632.
"""
function cobra(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxnormalization,
)::COBRAResult where {F<:Function,G<:Function}

    w = Utilities.unitize(weights)

    normalizedMat = normalization(decisionMat, fns)

    weightedMat = normalizedMat .* w'

    columns = eachcol(weightedMat)

    positiveIdeal = [fns[i](column) for (i, column) in enumerate(columns)]

    negativeIdeal = [(fns[i] == maximum ? minimum : maximum)(column) for (i, column) in enumerate(columns)]

    averageSolution = [sum(column) / length(column) for column in columns]

    positiveIdealDistances = correcteddistances(positiveIdeal, weightedMat)

    negativeIdealDistances = correcteddistances(negativeIdeal, weightedMat)

    positiveAverageDistances =
        correcteddistances(averageSolution, weightedMat, weightedMat .> averageSolution')

    negativeAverageDistances =
        correcteddistances(averageSolution, weightedMat, weightedMat .< averageSolution')

    scores =
        (
            positiveIdealDistances .- negativeIdealDistances .- positiveAverageDistances .+
            negativeAverageDistances
        ) ./ 4

    ranking = sortperm(scores)

    bestIndex = ranking |> first

    return COBRAResult(
        decisionMat,
        normalizedMat,
        weightedMat,
        w,
        positiveIdeal,
        negativeIdeal,
        averageSolution,
        positiveIdealDistances,
        negativeIdealDistances,
        positiveAverageDistances,
        negativeAverageDistances,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        cobra(setting; normalization)

Apply COBRA (COmprehensive Distance Based RAnking) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::COBRAResult`: COBRAResult object that holds multiple outputs including scores, ranking, and best index.
"""
function cobra(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxnormalization,
)::COBRAResult where {G<:Function}
    cobra(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::COBRAMethod) where {F<:Function} =
    cobra(df, w, fns, normalization = method.normalization)

lowerisbetter(::COBRAMethod) = true

end # end of module COBRA
