module ROC

export roc, ROCResult

import ..MCDMResult
import ..Utilities


struct ROCResult <: MCDMResult
    ranks::Vector
    w::Vector{Float64}
end


"""
    roc(ranks)

Apply ROC (Rank Order Centroid) method for determining the weights of the criteria using their ranks.

# Arguments:
 - `ranks::Vector`: m-vector of the ranks of the criteria. The most important criterion has the lowest rank. The criteria with the 
   same importance have the same rank.


# Description 
roc() applies the ROC method to calculate subjective weights. The weight of the ith most important one of m criteria is 
(1/i + 1/(i+1) + ... + 1/m) / m. 
The criteria with the same rank share the total weight of their positions equally. Only the order of the ranks is used, 
so `[1, 2, 2, 4]` and `[1, 2, 2, 3]` give the same weights.


# Output 
- `::ROCResult`: ROCResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = roc([2, 1, 4, 3]);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.2708
 0.5208
 0.0625
 0.1458
```

# References
Barron, F. Hutton, and Bruce E. Barrett. "Decision Quality Using Ranked Attribute Weights." Management Science 42.11 
(1996): 1515-1523. https://doi.org/10.1287/mnsc.42.11.1515
"""
function roc(ranks::Vector{<:Real})::ROCResult

    isempty(ranks) && throw(ArgumentError("the ranks are empty"))
    any(isnan, ranks) && throw(ArgumentError("the ranks must not be NaN"))

    m = length(ranks)

    positionweights = [sum(1 / j for j = i:m) / m for i = 1:m]

    return ROCResult(ranks, Utilities.rankstoweights(ranks, positionweights))
end

end # end of module ROC
