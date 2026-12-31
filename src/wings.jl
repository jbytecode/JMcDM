module WINGS

export wings, WINGSResult

import ..MCDMResult
import ..Utilities


struct WINGSResult <: MCDMResult
    matrix::Matrix
    scaledMatrix::Matrix{Float64}
    totalMatrix::Matrix{Float64}
    impact::Vector{Float64}
    receptivity::Vector{Float64}
    involvement::Vector{Float64}
    role::Vector{Float64}
    w::Vector{Float64}
end


"""
    wings(matrix)

Apply WINGS (Weighted Influence Non-linear Gauge System) for determining the weights of the criteria that influence each other.

# Arguments:
 - `matrix::Matrix`: m × m direct strength-influence matrix. The diagonal elements are the strengths (importances) of the criteria. 
   The element in the ith row and the jth column is the influence of the ith criterion on the jth one. The same scale must be used 
   for the strengths and the influences, e.g. integers between 0 and 4 or 0 and 9, where 0 is for no strength or influence.


# Description 
wings() is similar to `dematel`, but it also uses the strengths of the criteria. The matrix is divided by the sum of its elements. 
The total matrix `T = S * inv(I - S)` includes the direct and the indirect influences, where `S` is the scaled matrix.

 - `impact` has the row sums of `T`, which are the total influences of the criteria on the system.
 - `receptivity` has the column sums of `T`, which are the total influences of the system on the criteria.
 - `involvement` is `impact` plus `receptivity`. The weights are proportional to the involvement.
 - `role` is `impact` minus `receptivity`. It is positive for the criteria that mostly influence the others (causes) and negative for 
   the criteria that are mostly influenced (effects).

If the criteria do not influence each other, the order of the weights is the same as the order of the strengths.

The influences can be negative as in the extended WINGS method. The matrix is divided by the sum of the absolute values, and 
`involvement` and `role` are calculated using the absolute values of `impact` and `receptivity` in this case.


# Output 
- `::WINGSResult`: WINGSResult object that holds multiple outputs including weights, involvement, and role.

# Examples
```julia-repl
julia> result = wings([3 2 0; 0 2 1; 1 0 1]);

julia> round.(result.w, digits = 3)
3-element Vector{Float64}:
 0.463
 0.342
 0.195

julia> round.(result.role, digits = 3)
3-element Vector{Float64}:
  0.219
 -0.239
  0.02
```

# References
Michnik, Jerzy. "Weighted Influence Non-linear Gauge System (WINGS) – An analysis method for the systems of interrelated 
components." European Journal of Operational Research 228.3 (2013): 536-544. https://doi.org/10.1016/j.ejor.2013.02.007

Banaś, Dariusz, and Jerzy Michnik. "Evaluation of the Impact of Strategic Offers on the Financial and Strategic Health of the 
Company—A Soft System Dynamics Approach." Mathematics 7.2 (2019): 208. https://doi.org/10.3390/math7020208
"""
function wings(matrix::Matrix{<:Real})::WINGSResult

    m, n = size(matrix)
    m == n || throw(ArgumentError("the matrix must be square"))
    all(isfinite, matrix) || throw(ArgumentError("the matrix must have finite values"))
    all(matrix[i, i] >= 0 for i = 1:m) || throw(ArgumentError("the strengths must not be negative"))

    # The powers of the scaled matrix do not converge to zero if the only nonzero element is a strength
    any(!iszero(matrix[i, j]) for i = 1:m, j = 1:m if i != j) || count(!iszero, matrix) > 1 ||
        throw(ArgumentError("the matrix must have at least one influence or two strengths"))

    scaled = matrix ./ sum(abs, matrix)
    total = scaled * inv(Utilities.I(m) - scaled)

    impact = vec(sum(total, dims = 2))
    receptivity = vec(sum(total, dims = 1))
    involvement = abs.(impact) .+ abs.(receptivity)
    role = abs.(impact) .- abs.(receptivity)

    return WINGSResult(
        matrix,
        scaled,
        total,
        impact,
        receptivity,
        involvement,
        role,
        Utilities.scorestoweights(involvement),
    )
end

end # end of module WINGS
