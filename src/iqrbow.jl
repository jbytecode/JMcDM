module IQRBOW

export iqrbow, IQRBOWResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct IQRBOWResult <: MCDMResult
    decisionMatrix::Matrix
    normalizedDecisionMatrix::Matrix
    iqr::Vector
    w::Vector
end


# Quantile with the linear interpolation between the observations
function quantile(x::AbstractVector, p::Real)
    s = sort(x)
    position = 1 + (length(s) - 1) * p
    k = floor(Int, position)
    k == length(s) && return s[k]
    return s[k] + (position - k) * (s[k+1] - s[k])
end


"""
    iqrbow(decisionMat, fns; normalization)

Apply IQRBOW (InterQuartile Range-Based Objective Weighting) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions to be applied on the columns.
 - `normalization{<:Function}`: Optional normalization function. The default is `Normalizations.reversedividebycolumnmaxnormalization`.

# Description 
iqrbow() applies the IQRBOW method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized. 
The weights are proportional to the interquartile ranges of the normalized criteria, so they are not sensitive to 
the outliers. The quartiles are calculated using the linear interpolation between the values.

The interquartile range of a criterion is zero if it is constant or if at least the middle half of its values are the same. Such a 
criterion has no weight. The weights are equal if all of the interquartile ranges are zero.

# Output 
- `::IQRBOWResult`: IQRBOWResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [1 10 5; 2 8 5; 3 6 5; 4 4 5; 100 2 9];

julia> fns = [maximum, minimum, maximum];

julia> result = iqrbow(decisionMat, fns);

julia> round.(result.w, digits = 3)
3-element Vector{Float64}:
 0.048
 0.952
 0.0
```

# References
Fidan, Üzeyir. "Basic statistical methods in determining criteria weights." International Journal of Information Technology & 
Decision Making 24.04 (2025): 1103-1124. https://doi.org/10.1142/S0219622024500093

Erbey, A. "Multi-criteria investment decision making for proof-of-work coins: IQRBOW-based VIKOR approach." Journal of 
Economics, Business and Organization Research 6.2 (2024): 117-136.
"""
function iqrbow(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.reversedividebycolumnmaxnormalization,
)::IQRBOWResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))

    all(isfinite, normalizedMat) || throw(
        ArgumentError("the normalized values must be finite. The default normalization is not defined if the maximum of a criterion is zero"),
    )

    m = size(normalizedMat, 2)

    iqr = [quantile(normalizedMat[:, j], 0.75) - quantile(normalizedMat[:, j], 0.25) for j = 1:m]

    w = Utilities.scorestoweights(iqr)

    return IQRBOWResult(decisionMat, normalizedMat, iqr, w)
end


"""
    iqrbow(setting; normalization)

Apply IQRBOW (InterQuartile Range-Based Objective Weighting) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function. The default is `Normalizations.reversedividebycolumnmaxnormalization`.

# Output 
- `::IQRBOWResult`: IQRBOWResult object that holds multiple outputs including weights.
"""
function iqrbow(
    setting::MCDMSetting;
    normalization::G = Normalizations.reversedividebycolumnmaxnormalization,
)::IQRBOWResult where {G<:Function}
    iqrbow(setting.df, setting.fns, normalization = normalization)
end

end # end of module IQRBOW
