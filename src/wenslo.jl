module WENSLO

export wenslo, WENSLOResult, WENSLOMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct WENSLOMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

WENSLOMethod() = WENSLOMethod(Normalizations.dividebycolumnsumnormalization)

struct WENSLOResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    wenslo(decisionMat, fns; normalization)

Apply WENSLO (Weights by ENvelope and SLOpe) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnsumnormalization`.

# Description 
wenslo() applies the WENSLO method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The weight of a criterion is proportional to the ratio of its envelope, which is 
the length of the line that passes through its consecutive normalized values, to its slope. The class intervals are 
calculated using the Sturges' rule. Since the envelope uses the consecutive values, the weights depend on the order 
of the alternatives. A constant criterion has no weight. The weights are equal if none of the criteria varies.

# Output 
- `::WENSLOResult`: WENSLOResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
            660 1000 1600 18 1200
            800 1000 1600 24 900
            980 1000 2500 24 900
            920 1500 1600 24 900
           1380 1500 1500 24 1150
           1230 1000 1600 24 1150
            680 1500 1600 18 1100
            960 2000 1600 12 1150
       ];

julia> fns = [minimum, maximum, maximum, maximum, maximum];

julia> result = wenslo(decisionMat, fns);

julia> round.(result.w, digits = 4)
5-element Vector{Float64}:
 0.3171
 0.2988
 0.1883
 0.1507
 0.0452
```

# References
Pamucar, Dragan, et al. "A novel WENSLO and ALWAS multicriteria methodology and its application to green growth 
performance evaluation." IEEE Transactions on Engineering Management 71 (2024): 9510-9525. 
https://doi.org/10.1109/TEM.2023.3321697
"""
function wenslo(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::WENSLOResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)
    n = size(normalizedMat, 1)

    scores = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        interval = (maximum(column) - minimum(column)) / (1 + 3.322 * log10(n))
        envelope = sum(sqrt.(diff(column) .^ 2 .+ interval^2))
        # The slope is sum(column) / ((n - 1) * interval)
        envelope * (n - 1) * interval / sum(column)
    end

    w = Utilities.scorestoweights(scores)

    return WENSLOResult(decisionMat, w)
end


"""
    wenslo(setting; normalization)

Apply WENSLO (Weights by ENvelope and SLOpe) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::WENSLOResult`: WENSLOResult object that holds multiple outputs including weights.
"""
function wenslo(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::WENSLOResult where {G<:Function}
    wenslo(setting.df, setting.fns, normalization = normalization)
end

end # end of module WENSLO
