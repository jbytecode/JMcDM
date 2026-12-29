module LODECI

export lodeci, LODECIResult, LODECIMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations


struct LODECIMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

LODECIMethod() = LODECIMethod(Normalizations.dividebycolumnmaxminnormalization)

struct LODECIResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    lodeci(decisionMat, fns; normalization)

Apply LODECI (LOgarithmic DEcomposition of Criteria Importance) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
lodeci() applies the LODECI method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
For each criterion, the largest absolute difference between a normalized value and the others is calculated
for every alternative. The weight is proportional to the logarithm of one plus the mean of these differences.
The weights are equal if none of the criteria varies.

# Output 
- `::LODECIResult`: LODECIResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           6 105 45 0.20 450 306 5.4
           6 106 50 0.14 460 320 5.2
           7  88 52 0.22 470 330 6.8
           6 130 45 0.23 420 300 4.3
           3  98 66 0.25 450 286 6.2
           3 140 52 0.41 490 320 5.8
           4 120 48 0.32 512 346 5.4
       ];

julia> fns = fill(minimum, 7);

julia> result = lodeci(decisionMat, fns);

julia> round.(result.w, digits = 4)
7-element Vector{Float64}:
 0.2299
 0.1421
 0.1284
 0.2244
 0.07
 0.07
 0.1352
```

# References
Pala, Osman. "Assessment of the social progress on European Union by logarithmic decomposition 
of criteria importance." Expert Systems with Applications 238 (2024): 121846. 
https://doi.org/10.1016/j.eswa.2023.121846
"""
function lodeci(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::LODECIResult where {F<:Function,G<:Function}

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedMat = normalization(data, fns)

    LDV = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        lower, upper = extrema(column)
        # The largest absolute difference is the distance to one of the extreme values
        DV = max.(column .- lower, upper .- column)
        log(1 + sum(DV) / length(DV))
    end

    total = sum(LDV)

    w = iszero(total) ? fill(1 / length(LDV), length(LDV)) : LDV ./ total

    return LODECIResult(decisionMat, w)
end


"""
    lodeci(setting; normalization)

Apply LODECI (LOgarithmic DEcomposition of Criteria Importance) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::LODECIResult`: LODECIResult object that holds multiple outputs including weights.
"""
function lodeci(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::LODECIResult where {G<:Function}
    lodeci(setting.df, setting.fns, normalization = normalization)
end

end # end of module LODECI
