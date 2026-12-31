module CRITICM

export criticm, CRITICMResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct CRITICMResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
    normalizedDecisionMatrix::Matrix
    scores::Vector
end


"""
    criticm(decisionMat, fns; normalization, correlation)

Apply CRITIC-M (Modified CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria. The values must not be negative 
   for the default normalization.
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The normalized values must be between 0 and 1. The default is 
   `Normalizations.reversedividebycolumnmaxnormalization`.
 - `correlation::Bool`: Optional. If it is true (default), the standard deviations and the correlations of the criteria are used as in 
   CRITIC (Equation 13 of the paper). If it is false, only the standard deviations are used (Equation 14 of the paper). 

# Description 
criticm() applies the CRITIC-M method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The method modifies CRITIC in two ways. The values are divided by the maximum 
of the criterion, so the deviations are smaller. The information of a criterion is multiplied by β / (1 - β), where β is the mean of 
the normalized values, so the criteria with the values closer to the ideal value get higher weights.

A constant criterion has no weight and does not affect the others. The weights are equal if none of the criteria varies.

# Output 
- `::CRITICMResult`: CRITICMResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [8 4 10 2; 7 6 4 6; 5 5 6 7; 6 6 7 8; 5 7 6 6];

julia> fns = [maximum, maximum, maximum, maximum];

julia> result = criticm(decisionMat, fns);

julia> round.(result.w, digits = 3)
4-element Vector{Float64}:
 0.24
 0.263
 0.182
 0.314
```

# References
Žižović, Mališa, Boža Miljković, and Dragan Marinković. "Objective methods for determining criteria weight coefficients: 
A modification of the CRITIC method." Decision Making: Applications in Management and Engineering 3.2 (2020): 149-161. 
https://doi.org/10.31181/dmame2003149z
"""
function criticm(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.reversedividebycolumnmaxnormalization,
    correlation::Bool = true,
)::CRITICMResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))

    all(x -> 0 <= x <= 1, normalizedMat) ||
        throw(ArgumentError("the normalized values must be between 0 and 1, the criteria must not have negative values"))

    m = size(normalizedMat, 2)

    means = map(j -> Utilities.mean(normalizedMat[:, j]), 1:m)
    sds = map(j -> Utilities.std(normalizedMat[:, j]), 1:m)

    information = map(1:m) do j
        (iszero(sds[j]) || !correlation) && return sds[j]
        # The correlations of the constant criteria are not defined, so they are excluded from the sum
        others = filter(k -> k != j && !iszero(sds[k]), 1:m)
        conflicts = [1 - Utilities.cor(normalizedMat[:, j], normalizedMat[:, k]) for k in others]
        return isempty(conflicts) ? zero(sds[j]) : sds[j] * sum(conflicts)
    end

    scores = means ./ (1 .- means) .* information

    w = Utilities.scorestoweights(scores, sds)

    return CRITICMResult(decisionMat, w, normalizedMat, scores)
end


"""
    criticm(setting; normalization, correlation)

Apply CRITIC-M (Modified CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.
 - `correlation::Bool`: Optional. The correlations of the criteria are used if it is true (default).

# Output 
- `::CRITICMResult`: CRITICMResult object that holds multiple outputs including weights.
"""
function criticm(
    setting::MCDMSetting;
    normalization::G = Normalizations.reversedividebycolumnmaxnormalization,
    correlation::Bool = true,
)::CRITICMResult where {G<:Function}
    criticm(setting.df, setting.fns, normalization = normalization, correlation = correlation)
end

end # end of module CRITICM
