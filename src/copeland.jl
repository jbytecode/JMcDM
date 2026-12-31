module Copeland

export copeland


import ..MCDMMethod
import ..mcdm, ..alternativeranks




function level_of_dominance(v1::Array{Int,1}, v2::Array{Int,1})::Int64
    lod = zero(Int64)
    n = length(v1)
    for i = 1:n
        if v1[i] < v2[i]
            lod += 1
        end
    end
    return lod
end

function dominance_scores(ordering_mat::Array{Int,2})::Array{Int,2}
    n, _ = size(ordering_mat)
    lev_dom = zeros(Int64, n, n)
    for i = 1:n
        for j = 1:n
            lev_dom[i, j] = level_of_dominance(ordering_mat[i, :], ordering_mat[j, :])
        end
    end
    return lev_dom
end

function winloss_scores(dommat::Array{Int,2})::Array{Int,2}
    n, _ = size(dommat)
    winlossmat = zeros(Int64, n, n)
    for i = 1:n
        for j = 1:n
            winlossmat[i, j] = Int(sign(dommat[i, j] - dommat[j, i]))
        end
    end
    return winlossmat
end



"""
        copeland(ordering_mat)

# Arguments
 - `ordering_mat`::Array{Int, 2}`: Matrix of ranks, one column per method; rank 1 is the best.

# Description 
The function takes a matrix of ranks as input. Each column holds the ranks of the alternatives
under one method, with rank 1 for the best alternative. For every pair of alternatives, the
methods that rank one above the other are counted, and the function returns the Copeland score
of each alternative (number of pairwise wins minus number of pairwise losses). The alternative 
with the highest score is the winner. 

# Output 
- `::Array{Int, 1}`: Vector of Copeland scores.
"""
function copeland(ordering_mat::Array{Int,2})::Array{Int,1}
    winlosses = ordering_mat |> dominance_scores |> winloss_scores
    n, _ = size(winlosses)
    scores = map(i -> Int(sum(winlosses[i, :])), 1:n)
    return scores
end

"""
# Example 

```julia-repl
julia> using JMcDM

julia> df = DataFrame(
    :c1 => [1.0, 2, 3, 4],
    :c2 => [5.0, 6, 7, 8],
    :c3 => [10.0, 11, 12, 13],
    :c4 => [20.0, 30, 40, 360],
)

julia> weights = [0.25, 0.25, 0.25, 0.25]
julia> fns = [maximum, maximum, maximum, maximum]

julia> met = [
    PIVMethod(),
    PSIMethod(),
    ROVMethod(),
    SawMethod(),
    VikorMethod(),
    WaspasMethod(),
    WPMMethod(),
]

julia> result = copeland(Matrix(df), weights, fns, met);

julia> result["Saw"]
4-element Vector{Int64}:
 4
 3
 2
 1

julia> result["Copeland"]
4-element Vector{Int64}:
 -3
 -1
  1
  3
```

The result holds the ranks given by each method (rank 1 is the best) and the Copeland scores;
the fourth alternative, which has the largest value on every criterion, gets the highest score.

The options of the methods, e.g. the normalization functions, are used in the calculations. If a method is used more 
than once with different options, the keys are numbered, e.g. "Topsis" and "Topsis2". The ranking methods that are 
accepted by `mcdm` can be used, except `ElectreMethod` and `Electre1Method`, which do not give a single score for each 
alternative.

"""
function copeland(
    df::Matrix,
    w::Vector,
    fns::Vector,
    methods::Vector{T},
) where {T<:MCDMMethod}
    scoresmat = zeros(Int64, (size(df, 1), length(methods)))
    resultdict = Dict()

    for (i, method) in enumerate(methods)
        ranks = alternativeranks(method, mcdm(df, w, fns, method))
        scoresmat[:, i] = ranks

        # For example, Topsis for TopsisMethod. The same method can be used more than once with different options.
        name = replace(string(nameof(typeof(method))), "Method" => "") |> lowercase |> uppercasefirst
        key = name
        repeated = 1
        while haskey(resultdict, key)
            repeated += 1
            key = "$name$repeated"
        end
        resultdict[key] = ranks
    end

    resultdict["Copeland"] = copeland(scoresmat)

    return resultdict
end

end # end of module
