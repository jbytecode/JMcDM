module LBWA

export lbwa, LBWAResult

import ..MCDMResult
import ..Utilities


struct LBWAResult <: MCDMResult
    levels::Vector
    values::Vector
    elasticity::Real
    w::Vector
end


"""
    lbwa(levels, values; elasticity)

Apply LBWA (Level Based Weight Assessment) method for determining the weights of the criteria using the judgments of a decision maker.

# Arguments:
 - `levels::Vector{Int}`: m-vector of the levels of the criteria. The level of a criterion is i if the most important criterion 
   is at least i times and less than i + 1 times more important than it.
 - `values::Vector`: m-vector of the values that compare the criteria in the same level. The lower values are more important. The 
   most important criterion has the level 1 and the value 0.
 - `elasticity::Real`: Optional elasticity coefficient (r₀). It must be greater than the number of criteria in the largest level (r). 
   The default is r + 1.


# Description 
lbwa() applies the LBWA method to calculate subjective weights. The influence of a criterion in the level i with the value I is 
r₀ / (i r₀ + I) and the weights are proportional to the influences. The values must be smaller than r₀, so a 
criterion in a level is always more important than the criteria in the next levels.


# Output 
- `::LBWAResult`: LBWAResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> levels = [1, 1, 1, 2, 1, 1, 1, 2];

julia> values = [4, 0, 5, 2, 2, 4, 3, 1];

julia> result = lbwa(levels, values);

julia> round.(result.w, digits = 3)
8-element Vector{Float64}:
 0.121
 0.191
 0.111
 0.084
 0.148
 0.121
 0.134
 0.089
```

# References
Žižović, Mališa, and Dragan Pamučar. "New model for determining criteria weights: Level Based Weight Assessment (LBWA) 
model." Decision Making: Applications in Management and Engineering 2.2 (2019): 126-137. 
https://doi.org/10.31181/dmame1902102z
"""
function lbwa(
    levels::Vector{Int},
    values::Vector{<:Real};
    elasticity::Union{Nothing,Real} = nothing,
)::LBWAResult

    isempty(levels) && throw(ArgumentError("the levels are empty"))
    length(levels) == length(values) || throw(ArgumentError("the lengths of the levels and the values must be equal"))
    all(>=(1), levels) || throw(ArgumentError("the levels must be positive"))
    all(>=(0), values) || throw(ArgumentError("the values must not be negative"))
    any((levels .== 1) .& iszero.(values)) ||
        throw(ArgumentError("the most important criterion must have the level 1 and the value 0"))

    r = maximum(count(==(level), levels) for level in levels)
    r0 = elasticity === nothing ? r + 1 : elasticity

    r0 > r || throw(ArgumentError("the elasticity coefficient must be greater than $r, the number of criteria in the largest level"))
    all(<(r0), values) || throw(ArgumentError("the values must be smaller than the elasticity coefficient, $r0"))

    influences = r0 ./ (levels .* r0 .+ values)

    w = Utilities.scorestoweights(influences)

    return LBWAResult(levels, values, r0, w)
end

end # end of module LBWA
