module SIWEC

export siwec, SIWECResult

import ..MCDMResult
import ..Utilities


struct SIWECResult <: MCDMResult
    ratings::Matrix
    normalizedRatings::Matrix
    deviations::Vector
    w::Vector
end


"""
    siwec(ratings)

Apply SIWEC (Simple Weight Calculation) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `ratings::Matrix`: k × m matrix of the ratings of k decision makers for m criteria. The higher ratings are more important.


# Description 
siwec() applies the SIWEC method to calculate subjective weights. The ratings are divided by the largest one and multiplied by 
the standard deviation of the ratings of the decision maker. The weights are proportional to the sums over the decision makers. 
A decision maker that gives the same rating to all of the criteria has no effect. The weights are equal if all of 
the decision makers do so.


# Output 
- `::SIWECResult`: SIWECResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> ratings = [
           8 10 7 9 9 5 7 9 7 4 4
           9 9 7 8 9 6 7 9 6 4 4
           9 8 7 9 9 5 7 10 5 4 4
           10 8 7 8 9 6 7 8 5 3 4
           9 9 9 8 9 7 7 8 5 5 4
           9 10 8 8 8 7 6 8 4 5 5
           9 10 7 8 9 7 8 8 5 5 3
       ];

julia> result = siwec(ratings);

julia> round.(result.w, digits = 3)
11-element Vector{Float64}:
 0.116
 0.117
 0.095
 0.107
 0.114
 0.078
 0.09
 0.11
 0.068
 0.055
 0.051
```

# References
Puška, Adis, et al. "Application of the new simple weight calculation (SIWEC) method in the case study in the sales channels of 
agricultural products." MethodsX 13 (2024): 102930. https://doi.org/10.1016/j.mex.2024.102930
"""
function siwec(ratings::Matrix{<:Real})::SIWECResult

    isempty(ratings) && throw(ArgumentError("the ratings are empty"))
    all(>=(0), ratings) && any(>(0), ratings) ||
        throw(ArgumentError("the ratings must not be negative and at least one of them must be positive"))

    normalizedRatings = ratings ./ maximum(ratings)

    deviations = map(1:size(ratings, 1)) do i
        row = normalizedRatings[i, :]
        # The standard deviation of the equal values can be different from zero because of the rounding errors
        all(==(row[1]), row) ? 0.0 : Utilities.std(row)
    end

    scores = vec(sum(normalizedRatings .* deviations, dims = 1))

    w = Utilities.scorestoweights(scores)

    return SIWECResult(ratings, normalizedRatings, deviations, w)
end

end # end of module SIWEC
