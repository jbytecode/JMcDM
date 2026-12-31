module RSW

export rsw, RSWResult

import ..MCDMResult
import ..Utilities


struct RSWResult <: MCDMResult
    ranks::Vector
    w::Vector{Float64}
end


"""
    rsw(ranks)

Apply RSW (Rank Sum Weighting) method for determining the weights of the criteria using their ranks.

# Arguments:
 - `ranks::Vector`: m-vector of the ranks of the criteria. The most important criterion has the lowest rank. The criteria with the 
   same importance have the same rank.


# Description 
rsw() applies the RSW method to calculate subjective weights. The weight of the ith most important one of m criteria is 
2(m + 1 - i) / (m(m + 1)). 
The criteria with the same rank share the total weight of their positions equally. Only the order of the ranks is used, 
so `[1, 2, 2, 4]` and `[1, 2, 2, 3]` give the same weights.


# Output 
- `::RSWResult`: RSWResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = rsw([2, 1, 4, 3]);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.3
 0.4
 0.1
 0.2
```

# References
Stillwell, William G., David A. Seaver, and Ward Edwards. "A comparison of weight approximation techniques in multiattribute 
utility decision making." Organizational Behavior and Human Performance 28.1 (1981): 62-77. 
https://doi.org/10.1016/0030-5073(81)90015-5
"""
function rsw(ranks::Vector{<:Real})::RSWResult

    isempty(ranks) && throw(ArgumentError("the ranks are empty"))
    any(isnan, ranks) && throw(ArgumentError("the ranks must not be NaN"))

    m = length(ranks)

    positionweights = [2 * (m + 1 - i) / (m * (m + 1)) for i = 1:m]

    return RSWResult(ranks, Utilities.rankstoweights(ranks, positionweights))
end

end # end of module RSW
