module RAPS

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations

using ..Utilities

export raps, RAPSResult, RAPSMethod


struct RAPSMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

RAPSMethod() = RAPSMethod(Normalizations.dividebycolumnmaxminnormalization)

struct RAPSResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    optimalAlternative::Vector
    optimalMaxComponent::Real
    optimalMinComponent::Real
    maxComponents::Vector
    minComponents::Vector
    optimalPerimeter::Real
    perimeters::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        raps(decisionMat, weights, fns; normalization)

Apply RAPS (Ranking Alternatives by Perimeter Similarity) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should transform all of the criteria into
   beneficial ones. The default is `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
The optimal alternative consists of the column maximums of the weighted normalized decision matrix. 
The optimal alternative and each alternative are decomposed into their beneficial and non-beneficial parts,
and the Euclidean norms of these parts are taken as the two legs of a right triangle. The score of an 
alternative is the ratio of the perimeter of its triangle to the perimeter of the optimal one. 
The alternative with the highest score is the best.

# Output 
- `::RAPSResult`: RAPSResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = raps(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Urošević, Katarina, et al. "Novel methods in multiple criteria decision-making process 
(MCRAT and RAPS)—application in the mining industry." Mathematics 9.16 (2021): 1980.
"""
function raps(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RAPSResult where {F<:Function,G<:Function}

    w = unitize(weights)
    nalternatives, ncriteria = size(decisionMat)

    all(f -> f == maximum || f == minimum, fns) || error("fns must be either maximum or minimum")

    # Some of the normalizations write into a matrix with the same element type as the input
    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedDecisionMat = normalization(data, fns)

    weightedNormalizedDecisionMat = Utilities.weightise(normalizedDecisionMat, w)

    optimal = colmaxs(weightedNormalizedDecisionMat)

    beneficial = findall(f -> f == maximum, fns)
    nonbeneficial = findall(f -> f == minimum, fns)

    component(v, indices) = sqrt(sum(abs2, v[indices]; init = 0.0))
    perimeter(a, b) = a + b + sqrt(a^2 + b^2)

    optimalMax = component(optimal, beneficial)
    optimalMin = component(optimal, nonbeneficial)

    maxComponents = [component(weightedNormalizedDecisionMat[i, :], beneficial) for i = 1:nalternatives]
    minComponents = [component(weightedNormalizedDecisionMat[i, :], nonbeneficial) for i = 1:nalternatives]

    optimalPerimeter = perimeter(optimalMax, optimalMin)
    perimeters = perimeter.(maxComponents, minComponents)

    scores = perimeters ./ optimalPerimeter

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return RAPSResult(
        decisionMat,
        normalizedDecisionMat,
        weightedNormalizedDecisionMat,
        w,
        optimal,
        optimalMax,
        optimalMin,
        maxComponents,
        minComponents,
        optimalPerimeter,
        perimeters,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        raps(setting; normalization)

Apply RAPS (Ranking Alternatives by Perimeter Similarity) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::RAPSResult`: RAPSResult object that holds multiple outputs including scores, ranking, and best index.
"""
function raps(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::RAPSResult where {G<:Function}
    raps(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::RAPSMethod) where {F<:Function} =
    raps(df, w, fns, normalization = method.normalization)

end # end of module RAPS
