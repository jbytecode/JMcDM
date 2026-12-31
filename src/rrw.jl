module RRW

export rrw, RRWResult

import ..MCDMResult
import ..Utilities


struct RRWResult <: MCDMResult
    ranks::Vector
    w::Vector{Float64}
end


"""
    rrw(ranks)

Apply RRW (Rank Reciprocal Weighting) method for determining the weights of the criteria using their ranks.

# Arguments:
 - `ranks::Vector`: m-vector of the ranks of the criteria. The most important criterion has the lowest rank. The criteria with the 
   same importance have the same rank.


# Description 
rrw() applies the RRW method to calculate subjective weights. The weight of the ith most important one of m criteria is 
(1/i) / (1 + 1/2 + ... + 1/m). 
The criteria with the same rank share the total weight of their positions equally. Only the order of the ranks is used, 
so `[1, 2, 2, 4]` and `[1, 2, 2, 3]` give the same weights.


# Output 
- `::RRWResult`: RRWResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = rrw([2, 1, 4, 3]);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.24
 0.48
 0.12
 0.16
```

# References
Stillwell, William G., David A. Seaver, and Ward Edwards. "A comparison of weight approximation techniques in multiattribute 
utility decision making." Organizational Behavior and Human Performance 28.1 (1981): 62-77. 
https://doi.org/10.1016/0030-5073(81)90015-5
"""
function rrw(ranks::Vector{<:Real})::RRWResult

    isempty(ranks) && throw(ArgumentError("the ranks are empty"))
    any(isnan, ranks) && throw(ArgumentError("the ranks must not be NaN"))

    m = length(ranks)

    positionweights = Utilities.scorestoweights([1 / i for i = 1:m])

    return RRWResult(ranks, Utilities.rankstoweights(ranks, positionweights))
end

end # end of module RRW
