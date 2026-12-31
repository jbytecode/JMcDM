module SPROBID

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm
import ..Normalizations
import ..PROBID: probid

export sprobid, SPROBIDResult, SPROBIDMethod


struct SPROBIDMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

SPROBIDMethod() = SPROBIDMethod(Normalizations.vectornormnormalization)

struct SPROBIDResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    weightedNormalizedDecisionMatrix::Matrix
    weights::Array{Float64,1}
    idealSolutions::Matrix
    idealDistances::Matrix
    positiveIdealDistances::Vector
    negativeIdealDistances::Vector
    scores::Vector
    ranking::Array{Int64,1}
    bestIndex::Int64
end


"""
        sprobid(decisionMat, weights, fns; normalization)

Apply sPROBID (simplified Preference Ranking On the Basis of Ideal-average Distance) method for a given
matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n candidate (or strategy) and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. It should preserve the directions of the
   criteria as `fns` are used to determine the ideal solutions. The default is `Normalizations.vectornormnormalization`.

# Description 
The ideal solutions are those of `probid`. Only the top and the bottom quarters of them are used: with 
q = max(1, div(n, 4)), the distances to the first q ideal solutions form the positive ideal distance of an 
alternative and the distances to the last q ideal solutions form its negative ideal distance. The score is 
the ratio of the negative ideal distance to the positive one and the alternative with the highest score is 
the best. The average solution is not used. The score of an alternative that coincides with the positive 
ideal solution is `Inf` if q = 1.

Note that q = 1 if there are less than 8 alternatives, so the method gives the same ranking as TOPSIS.

# Output 
- `::SPROBIDResult`: SPROBIDResult object that holds multiple outputs including scores, ranking, and best index.

# Examples
```julia-repl
julia> decmat = [1.0 5 1 3; 5 1 4 4; 4 2 4 3; 5 1 1 5; 3 2 1 2];

julia> weights = [0.25, 0.25, 0.25, 0.25];

julia> fns = [maximum, maximum, minimum, minimum];

julia> result = sprobid(decmat, weights, fns);

julia> result.bestIndex
1
```

# References
Wang, Zhiyuan, Gade Pandu Rangaiah, and Xiaonan Wang. "Preference ranking on the basis of 
ideal-average distance method for multi-criteria decision-making." Industrial & Engineering 
Chemistry Research 60.30 (2021): 11216-11230.
"""
function sprobid(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.vectornormnormalization,
)::SPROBIDResult where {F<:Function,G<:Function}

    result = probid(decisionMat, weights, fns, normalization = normalization)

    distances = result.idealDistances

    m = size(distances, 1)

    q = max(1, div(m, 4))

    positiveIdealDistances = [sum(distances[i, k] / k for k = 1:q) for i = 1:m]

    negativeIdealDistances = [sum(distances[i, k] / (m - k + 1) for k = (m-q+1):m) for i = 1:m]

    # Both distances are zero only if all of the alternatives are the same
    scores = map(positiveIdealDistances, negativeIdealDistances) do positive, negative
        iszero(positive) && iszero(negative) ? one(positive) : negative / positive
    end

    ranking = sortperm(scores, rev = true)

    bestIndex = ranking |> first

    return SPROBIDResult(
        decisionMat,
        result.normalizedDecisionMatrix,
        result.weightedNormalizedDecisionMatrix,
        result.weights,
        result.idealSolutions,
        distances,
        positiveIdealDistances,
        negativeIdealDistances,
        scores,
        ranking,
        bestIndex,
    )
end


"""
        sprobid(setting; normalization)

Apply sPROBID (simplified Preference Ranking On the Basis of Ideal-average Distance) method for a given
matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::SPROBIDResult`: SPROBIDResult object that holds multiple outputs including scores, ranking, and best index.
"""
function sprobid(
    setting::MCDMSetting;
    normalization::G = Normalizations.vectornormnormalization,
)::SPROBIDResult where {G<:Function}
    sprobid(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::SPROBIDMethod) where {F<:Function} =
    sprobid(df, w, fns, normalization = method.normalization)

end # end of module SPROBID
