module OPA

export opa, OPAResult

import ..MCDMResult


struct OPAResult <: MCDMResult
    expertRanks::Vector
    criteriaRanks::Matrix
    alternativeRanks::Vector{Matrix}
    expertWeights::Vector{Float64}
    w::Vector{Float64}
    scores::Vector{Float64}
    ranking::Vector{Int64}
    bestIndex::Int64
end


"""
    opa(expertRanks, criteriaRanks, alternativeRanks)

Apply OPA (Ordinal Priority Approach) for determining the weights of the experts, the criteria, and the alternatives together using 
only ranks.

# Arguments:
 - `expertRanks::Vector`: e-vector of the ranks of the experts. The rank of the most important expert is 1.
 - `criteriaRanks::Matrix`: e × m matrix of the ranks of the criteria. Each row is for an expert. The rank of the most important 
   criterion is 1.
 - `alternativeRanks::Vector{<:Matrix}`: e-vector of n × m matrices of the ranks of the alternatives. Each matrix is for an expert and
   each column is for a criterion. The rank of the best alternative is 1.

The ranks are positive integers and they can be equal. An expert can skip a criterion or an alternative using `missing`.


# Description 
OPA does not require a decision matrix, normalization, or pairwise comparisons. It maximizes the smallest weighted difference between 
the alternatives that have consecutive ranks for the same expert and criterion. 

The solution of this linear programming problem is known, so opa() does not use a solver. The weight of an alternative with the rank r
is proportional to the sum of `1 / h` over the distinct ranks h of the column with h >= r, divided by the ranks of the expert and the 
criterion. The weights of the experts, the criteria, and the alternatives are the sums of these values.

The numbers of the ranks are used in the calculations. Leaving gaps between them, e.g. 1, 2, 4 instead of 1, 2, 3, changes the 
results.


# Output 
- `::OPAResult`: OPAResult object that holds multiple outputs. `expertWeights` has the weights of the experts, `w` has the weights of
  the criteria, and `scores` has the weights of the alternatives. `ranking` has the indices of the alternatives from the best to the 
  worst.

# Examples
```julia-repl
julia> experts = [1, 2];

julia> criteria = [1 2; 2 1];

julia> alternatives = [[1 2; 3 1; 2 3], [1 3; 2 1; 3 2]];

julia> result = opa(experts, criteria, alternatives);

julia> round.(result.w, digits = 4)
2-element Vector{Float64}:
 0.5556
 0.4444

julia> round.(result.scores, digits = 4)
3-element Vector{Float64}:
 0.4259
 0.3519
 0.2222

julia> result.bestIndex
1
```

# References
Ataei, Younes, et al. "Ordinal Priority Approach (OPA) in Multiple Attribute Decision-Making." Applied Soft Computing 86 (2020): 
105893. https://doi.org/10.1016/j.asoc.2019.105893

Wang, Renlong. "Generalized Ordinal Priority Approach for Multi-Attribute Decision-Making under Incomplete Preference Information." 
arXiv:2407.17099 (2024). https://arxiv.org/abs/2407.17099
"""
function opa(expertRanks::Vector, criteriaRanks::Matrix, alternativeRanks::Vector{<:Matrix})::OPAResult

    e, m = size(criteriaRanks)
    e == length(expertRanks) == length(alternativeRanks) ||
        throw(ArgumentError("the ranks of the criteria and the alternatives are required for each expert"))
    e > 0 && m > 0 || throw(ArgumentError("the ranks are empty"))

    n = size(first(alternativeRanks), 1)
    all(ranks -> size(ranks) == (n, m), alternativeRanks) ||
        throw(ArgumentError("the ranks of the alternatives must have a row for each alternative and a column for each criterion"))

    isrank(r) = r isa Real && isinteger(r) && r >= 1
    all(isrank, expertRanks) || throw(ArgumentError("the ranks of the experts must be positive integers"))
    all(r -> ismissing(r) || isrank(r), criteriaRanks) && all(x -> all(r -> ismissing(r) || isrank(r), x), alternativeRanks) ||
        throw(ArgumentError("the ranks must be positive integers or missing"))

    weights = zeros(e, m, n)
    for i = 1:e, j = 1:m
        ismissing(criteriaRanks[i, j]) && continue
        column = alternativeRanks[i][:, j]
        distinct = unique(skipmissing(column))
        for k = 1:n
            ismissing(column[k]) && continue
            weights[i, j, k] = sum(1 / h for h in distinct if h >= column[k]) / (expertRanks[i] * criteriaRanks[i, j])
        end
    end

    total = sum(weights)
    iszero(total) && throw(ArgumentError("all of the ranks are missing"))
    weights ./= total

    scores = vec(sum(weights, dims = (1, 2)))
    ranking = scores |> sortperm |> reverse

    return OPAResult(
        expertRanks,
        criteriaRanks,
        Vector{Matrix}(alternativeRanks),
        vec(sum(weights, dims = (2, 3))),
        vec(sum(weights, dims = (1, 3))),
        scores,
        ranking,
        first(ranking),
    )
end


"""
    opa(criteriaRanks, alternativeRanks)

Apply OPA (Ordinal Priority Approach) for a single expert.

# Arguments:
 - `criteriaRanks::Vector`: m-vector of the ranks of the criteria. The rank of the most important criterion is 1.
 - `alternativeRanks::Matrix`: n × m matrix of the ranks of the alternatives. Each column is for a criterion. The rank of the best 
   alternative is 1.

# Output 
- `::OPAResult`: OPAResult object that holds multiple outputs including the weights of the criteria and the alternatives.
"""
# permutedims() does not return a Matrix for a vector with missing values before Julia 1.12
opa(criteriaRanks::Vector, alternativeRanks::Matrix)::OPAResult =
    opa([1], Matrix(permutedims(criteriaRanks)), [alternativeRanks])

end # end of module OPA
