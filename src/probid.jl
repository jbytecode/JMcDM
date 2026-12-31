module PROBID

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..Utilities

export probid, PROBIDResult, PROBIDMethod


struct PROBIDMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

PROBIDMethod() = PROBIDMethod(Normalizations.vectornormnormalization)

struct PROBIDResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    idealSolutions::Matrix
    averageSolution::Vector
    idealDistances::Matrix
    averageDistances::Vector
    positiveIdealDistances::Vector
    negativeIdealDistances::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        probid(decisionMat, weights, fns; normalization)

Apply PROBID (Preference Ranking On the Basis of Ideal-average Distance) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should preserve the directions of the
   criteria as `fns` are used to determine the ideal solutions. The default is `Normalizations.vectornormnormalization`.

# Description 
The k-th ideal solution consists of the k-th best weighted normalized values of the criteria, so the first one
is the positive ideal solution and the last one is the negative ideal solution. The distances of an alternative
to the first half of these solutions form its positive ideal distance, and the distances to the second half form
its negative ideal distance. The score of an alternative is calculated using the ratio of these two and its
distance to the average solution. The alternative with the highest score is the best.

# Output 
- `::PROBIDResult`: PROBIDResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = probid(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Wang, Zhiyuan, Gade Pandu Rangaiah, and Xiaonan Wang. "Preference ranking on the basis of 
ideal-average distance method for multi-criteria decision-making." Industrial & Engineering 
Chemistry Research 60.30 (2021): 11216-11230.
"""
function probid(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.vectornormnormalization,
)::PROBIDResult where {F<:Function,G<:Function}

    all(f -> f == maximum || f == minimum, fns) || error("fns must be either maximum or minimum")

    w = Utilities.unitize(weights)

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedMat = normalization(data, fns)

    weightedMat = normalizedMat .* w'

    m, n = size(weightedMat)

    idealSolutions = similar(weightedMat)

    for j = 1:n
        idealSolutions[:, j] = sort(weightedMat[:, j], rev = fns[j] == maximum)
    end

    averageSolution = vec(sum(weightedMat, dims = 1)) ./ m

    euclidean(a, b) = sqrt(sum(abs2, a .- b))

    idealDistances = [euclidean(a, ideal) for a in eachrow(weightedMat), ideal in eachrow(idealSolutions)]

    averageDistances = [euclidean(a, averageSolution) for a in eachrow(weightedMat)]

    # The middle solution belongs to both of the halves if the number of alternatives is odd
    positiveIdealDistances = [sum(idealDistances[i, k] / k for k = 1:div(m + 1, 2)) for i = 1:m]

    negativeIdealDistances =
        [sum(idealDistances[i, k] / (m - k + 1) for k = (div(m, 2)+1):m) for i = 1:m]

    # 1 / (1 + (positive / negative)^2). Both distances are zero only if all of the alternatives are the same
    closeness = map(positiveIdealDistances, negativeIdealDistances) do positive, negative
        denominator = positive^2 + negative^2
        iszero(denominator) ? one(denominator) / 2 : negative^2 / denominator
    end

    scores = closeness .+ averageDistances

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return PROBIDResult(
        decisionMat,
        normalizedMat,
        weightedMat,
        w,
        idealSolutions,
        averageSolution,
        idealDistances,
        averageDistances,
        positiveIdealDistances,
        negativeIdealDistances,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        probid(setting; normalization)

Apply PROBID (Preference Ranking On the Basis of Ideal-average Distance) method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::PROBIDResult`: PROBIDResult object that holds multiple outputs including scores, ranking, and best index.
"""
function probid(
    setting::MCDMSetting;
    normalization::G = Normalizations.vectornormnormalization,
)::PROBIDResult where {G<:Function}
    probid(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::PROBIDMethod) where {F<:Function} =
    probid(df, w, fns, normalization = method.normalization)

end # end of module PROBID
