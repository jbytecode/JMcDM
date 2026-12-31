module RANCOM

export rancom, RANCOMResult

import ..MCDMResult
import ..Utilities


struct RANCOMResult <: MCDMResult
    comparisonMatrix::Matrix
    w::Vector
end


"""
    rancom(ranks)

Apply RANCOM (RANking COMparison) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `ranks::Vector`: m-vector of the ranks of the criteria. The most important criterion has the lowest rank. The criteria with the 
   same importance have the same rank.


# Description 
rancom() applies the RANCOM method to calculate subjective weights. The matrix of ranking comparison is constructed using the 
ranks. An element is 1 if the criterion in the row is more important than the criterion in the column, 0.5 if they are equally 
important, and 0 otherwise. The weights are proportional to the row sums.


# Output 
- `::RANCOMResult`: RANCOMResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = rancom([1, 2, 4, 3]);

julia> result.w
4-element Vector{Float64}:
 0.4375
 0.3125
 0.0625
 0.1875
```

# References
Więckowski, Jakub, et al. "RANCOM: A novel approach to identifying criteria relevance based on inaccuracy expert 
judgments." Engineering Applications of Artificial Intelligence 122 (2023): 106114. 
https://doi.org/10.1016/j.engappai.2023.106114
"""
function rancom(ranks::Vector{<:Real})::RANCOMResult
    return rancom([a < b ? 1.0 : a == b ? 0.5 : 0.0 for a in ranks, b in ranks])
end


"""
    rancom(comparisonMatrix)

Apply RANCOM (RANking COMparison) method for a given matrix of ranking comparison. 

# Arguments:
 - `comparisonMatrix::Matrix`: m × m matrix. The element in the row i and the column j is 1 if the criterion i is more important than 
   the criterion j, 0.5 if they are equally important, and 0 otherwise. The comparisons are not required to be transitive.

# Output 
- `::RANCOMResult`: RANCOMResult object that holds multiple outputs including weights.
"""
function rancom(comparisonMatrix::Matrix{<:Real})::RANCOMResult

    n, m = size(comparisonMatrix)

    n == m && n > 0 || throw(ArgumentError("the comparison matrix must be square"))
    all(x -> x in (0, 0.5, 1), comparisonMatrix) || throw(ArgumentError("the comparisons must be 0, 0.5, or 1"))
    all(==(1), comparisonMatrix .+ transpose(comparisonMatrix)) ||
        throw(ArgumentError("the sum of the two comparisons of the same criteria must be 1"))

    w = Utilities.scorestoweights(vec(sum(comparisonMatrix, dims = 2)))

    return RANCOMResult(comparisonMatrix, w)
end

end # end of module RANCOM
