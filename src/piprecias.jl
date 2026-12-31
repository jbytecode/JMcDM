module PIPRECIAS

export piprecias, PIPRECIASResult

import ..MCDMResult
import ..Utilities


struct PIPRECIASResult <: MCDMResult
    s::Vector
    w::Vector
end


"""
    piprecias(s)

Apply PIPRECIA-S (Simplified Pivot Pairwise Relative Criteria Importance Assessment) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `s::Vector`: m-vector of the relative importance of the criteria with respect to the first criterion. The value is 1 for the 
   first criterion and the criteria with the same importance, in the interval of (1, 1.9] for the more important criteria, and in the 
   interval of [0.1, 1) for the less important criteria. 


# Description 
piprecias() applies the PIPRECIA-S method to calculate subjective weights. The weights are proportional to 1 / (2 - s[j]). The 
criteria are not required to be sorted by importance. 


# Output 
- `::PIPRECIASResult`: PIPRECIASResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = piprecias([1, 0.9, 0.8, 0.65, 0.6]);

julia> round.(result.w, digits = 2)
5-element Vector{Float64}:
 0.24
 0.22
 0.2
 0.18
 0.17
```

# References
Stanujkic, Dragisa, et al. "Simplified Pivot Pairwise Relative Criteria Importance Assessment (PIPRECIA-S) method." 
Romanian Journal of Economic Forecasting 24.4 (2021): 141-154.
"""
function piprecias(s::Vector{<:Real})::PIPRECIASResult

    isempty(s) && throw(ArgumentError("the relative importance vector is empty"))
    s[1] == 1 || throw(ArgumentError("the first element of s must be 1"))
    all(x -> 0.1 <= x <= 1.9, s) || throw(ArgumentError("the elements of s must be between 0.1 and 1.9"))

    w = Utilities.scorestoweights(1 ./ (2 .- s))

    return PIPRECIASResult(s, w)
end

end # end of module PIPRECIAS
