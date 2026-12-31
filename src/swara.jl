module SWARA

export swara, SWARAResult

import ..MCDMResult
import ..Utilities


struct SWARAResult <: MCDMResult
    s::Vector
    order::Vector{Int}
    w::Vector
end


"""
    swara(s; order)

Apply SWARA (Step-wise Weight Assessment Ratio Analysis) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `s::Vector`: m-vector of the comparative importance of the average value. The criteria are sorted from the most important 
   to the least important, and `s[j]` is how much the criterion j - 1 is more important than the criterion j, e.g. 0.35 for 35%. The 
   first element is 0, since the first criterion is not compared.
 - `order::Vector{Int}`: Optional indices of the sorted criteria. `order[1]` is the index of the most important criterion. The 
   default is `1:m`, that is, the criteria of the problem are already sorted.


# Description 
swara() applies the SWARA method to calculate subjective weights. The weight of the criterion j is the weight of the previous 
criterion divided by 1 + s[j], and the weights are divided by their sum. The weights are returned in the original order 
of the criteria, not in the sorted order.


# Output 
- `::SWARAResult`: SWARAResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> result = swara([0, 0, 0.35, 0.2, 0.3, 0, 0.4]);

julia> round.(result.w, digits = 3)
7-element Vector{Float64}:
 0.215
 0.215
 0.159
 0.133
 0.102
 0.102
 0.073
```

# References
Keršulienė, Violeta, Edmundas Kazimieras Zavadskas, and Zenonas Turskis. "Selection of rational dispute resolution method 
by applying new step‐wise weight assessment ratio analysis (SWARA)." Journal of Business Economics and Management 
11.2 (2010): 243-258. https://doi.org/10.3846/jbem.2010.12
"""
function swara(s::Vector{<:Real}; order::AbstractVector{Int} = 1:length(s))::SWARAResult

    isempty(s) && throw(ArgumentError("the comparative importance vector is empty"))
    iszero(s[1]) || throw(ArgumentError("the first element of s must be 0"))
    all(>=(0), s) || throw(ArgumentError("the elements of s must not be negative, the criteria must be sorted by importance"))
    sort(order) == 1:length(s) || throw(ArgumentError("order must be a permutation of 1:$(length(s))"))

    q = 1 ./ cumprod(1 .+ s)

    w = Utilities.scorestoweights(q)[invperm(order)]

    return SWARAResult(s, order, w)
end

end # end of module SWARA
