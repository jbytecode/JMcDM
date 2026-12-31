module SCIV

export sciv, SCIVResult, SCIVMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct SCIVMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

SCIVMethod() = SCIVMethod(Normalizations.maxminrangenormalization)

struct SCIVResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


# Ranks of the values, where the tied values have the mean of their ranks. The values are rounded because the 
# rounding errors can break the ties.
function midranks(x::Vector)
    values = round.(x, digits = 12)
    return [count(<(v), values) + (count(==(v), values) + 1) / 2 for v in values]
end


"""
    sciv(decisionMat, fns; normalization)

Apply SCIV-Weight (Spearman Correlation and Importance Vector-based Weighting) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.maxminrangenormalization`.

# Description 
sciv() applies the SCIV-Weight method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The weight of a criterion is proportional to the absolute Spearman correlation between its normalized values and the 
means of the normalized values of the other criteria. The method requires at least three alternatives and three criteria. 
A constant criterion has no weight. The weights are equal if all of the correlations are zero.

# Output 
- `::SCIVResult`: SCIVResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           464 73.6  7 6.4
           400 89.4 18 5.1
           213 65.1  6 6.5
           279 78.2  9 6.5
           400 55.2 13 6.0
           161 82.7  3 5.3
       ];

julia> fns = [minimum, maximum, minimum, maximum];

julia> result = sciv(decisionMat, fns);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.0505
 0.224
 0.4729
 0.2525
```

# References
Akoğul, Serkan. "SCIV-Weight: A novel rank-correlation-based objective weighting method using importance vectors 
for MCDM." Mathematics 14.22 (2026): 4281. https://doi.org/10.3390/math14224281
"""
function sciv(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.maxminrangenormalization,
)::SCIVResult where {F<:Function,G<:Function}

    all(>=(3), size(decisionMat)) ||
        throw(ArgumentError("SCIV-Weight requires at least three alternatives and three criteria"))

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))
    n, m = size(normalizedMat)

    scores = map(1:m) do j
        importance = [sum(normalizedMat[i, 1:m .!= j]) / (m - 1) for i = 1:n]
        abs(Utilities.corzeroifconstant(midranks(normalizedMat[:, j]), midranks(importance)))
    end

    w = Utilities.scorestoweights(scores)

    return SCIVResult(decisionMat, w)
end


"""
    sciv(setting; normalization)

Apply SCIV-Weight (Spearman Correlation and Importance Vector-based Weighting) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::SCIVResult`: SCIVResult object that holds multiple outputs including weights.
"""
function sciv(
    setting::MCDMSetting;
    normalization::G = Normalizations.maxminrangenormalization,
)::SCIVResult where {G<:Function}
    sciv(setting.df, setting.fns, normalization = normalization)
end

end # end of module SCIV
