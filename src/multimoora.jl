module MULTIMOORA

export multimoora, MULTIMOORAResult, MULTIMOORAMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..mcdm, ..alternativeranks
import ..Normalizations
import ..Utilities
import ..MOORA: moora_ratio, moora_ref


struct MULTIMOORAMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

MULTIMOORAMethod() = MULTIMOORAMethod(Normalizations.vectornormnormalization)

struct MULTIMOORAResult <: MCDMResult
    decisionMatrix::Matrix
    weights::Array{Float64,1}
    ratioScores::Vector
    referenceScores::Vector
    multiplicativeScores::Vector
    ranks::Matrix{Int64}
    scores::Vector{Int64}
    ranking::Array{Int64,1}
    bestIndex::Int64
end


# Equal values share the same rank, the smallest value has the rank of 1
competitionrank(v::AbstractVector) = [1 + count(u -> isless(u, x), v) for x in v]


"""
    multimoora(decisionMat, weights, fns; normalization)

Apply MULTIMOORA (MOORA plus the full multiplicative form) method for a given matrix and weights.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `weights::Array{Float64, 1}`: m-vector of weights that sum up to 1.0. If the sum of weights is not 1.0, it is automatically normalized.
 - `fns::Array{<:Function, 1}`: m-vector of functions that are either maximum or minimum.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.vectornormnormalization`.

# Description 
multimoora() ranks the alternatives using three methods on the same normalized decision matrix:

 - The ratio system: the weighted sum of benefit criteria minus that of cost criteria (larger is better).
 - The reference point approach: the largest weighted deviation from the best values (smaller is better).
 - The full multiplicative form: the product of benefit criteria divided by that of cost criteria,
   where the weights are the exponents (larger is better). The normalized values must be positive.

The three rankings are combined by pairwise majority comparisons, which is a formalization of the 
dominance theory: an alternative dominates another one if it is ranked better in more of the rankings 
than it is ranked worse. The score of an alternative is the number of alternatives it dominates minus 
the number of alternatives that dominate it. Equal scores are ordered by the sums of the three ranks.

# Output 
- `::MULTIMOORAResult`: MULTIMOORAResult object that holds the three scores, their ranks (`ranks`, 
  columns in the order above), dominance scores, final ranking, and the best index.

# Examples
```julia-repl
julia> decisionMat = [4.0 6 2; 3 5 1; 5 7 4];

julia> w = [0.4, 0.3, 0.3];

julia> fns = [maximum, maximum, minimum];

julia> result = multimoora(decisionMat, w, fns);

julia> result.ranks
3×3 Matrix{Int64}:
 1  1  2
 2  2  1
 3  3  3

julia> result.bestIndex
1
```

# References
Brauers, Willem Karel M., and Edmundas Kazimieras Zavadskas. "Project management by MULTIMOORA 
as an instrument for transition economies." Technological and Economic Development of Economy 16.1 
(2010): 5-24. https://doi.org/10.3846/tede.2010.01
"""
function multimoora(
    decisionMat::Matrix,
    weights::Array{Float64,1},
    fns::Array{F,1};
    normalization::G = Normalizations.vectornormnormalization,
)::MULTIMOORAResult where {F<:Function,G<:Function}

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    w = Utilities.unitize(weights)

    ratio = moora_ratio(data, w, fns, normalization = normalization)
    reference = moora_ref(data, w, fns, normalization = normalization)

    normalizedMat = normalization(data, fns)

    nalternatives, ncriteria = size(data)

    multiplicative = map(1:nalternatives) do i
        prod(
            normalizedMat[i, j]^(fns[j] == maximum ? w[j] : -w[j]) for j = 1:ncriteria
        )
    end

    ranks = hcat(
        competitionrank(-ratio.scores),
        competitionrank(reference.scores),
        competitionrank(-multiplicative),
    )

    # +1 if i dominates k, -1 if k dominates i
    dominance(i, k) = sign(sum(sign.(ranks[k, :] .- ranks[i, :])))

    scores = [sum(dominance(i, k) for k = 1:nalternatives) for i = 1:nalternatives]

    ranksums = vec(sum(ranks, dims = 2))

    ranking = competitionrank(collect(zip(-scores, ranksums)))

    return MULTIMOORAResult(
        decisionMat,
        w,
        ratio.scores,
        reference.scores,
        multiplicative,
        ranks,
        scores,
        ranking,
        argmin(ranking),
    )
end


"""
    multimoora(setting; normalization)

Apply MULTIMOORA method for a given matrix and weights.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::MULTIMOORAResult`: MULTIMOORAResult object that holds multiple outputs including ranking and best index.
"""
function multimoora(
    setting::MCDMSetting;
    normalization::G = Normalizations.vectornormnormalization,
)::MULTIMOORAResult where {G<:Function}
    multimoora(setting.df, setting.weights, setting.fns, normalization = normalization)
end


mcdm(df::Matrix, w::Array{Float64,1}, fns::Array{F,1}, method::MULTIMOORAMethod) where {F<:Function} =
    multimoora(df, w, fns, normalization = method.normalization)

# The ranking of MULTIMOORA already holds the ranks of the alternatives
alternativeranks(::MULTIMOORAMethod, result::MULTIMOORAResult) = result.ranking

end # end of module MULTIMOORA
