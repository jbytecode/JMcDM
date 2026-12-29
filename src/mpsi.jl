module MPSI

export mpsi, MPSIResult, MPSIMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations


struct MPSIMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

MPSIMethod() = MPSIMethod(Normalizations.dividebycolumnmaxminnormalization)

struct MPSIResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    mpsi(decisionMat, fns; normalization)

Apply MPSI (Modified Preference Selection Index) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnmaxminnormalization`.

# Description 
mpsi() applies the MPSI method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The weight of a criterion is proportional to the sum of the squared deviations of its normalized values
from their mean. The weights are equal if none of the criteria varies.

# Output 
- `::MPSIResult`: MPSIResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [500 300 1.85 70; 700 750 1.95 120; 800 200 1.75 80; 900 600 2.00 60];

julia> fns = [minimum, maximum, maximum, minimum];

julia> result = mpsi(decisionMat, fns);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.1885
 0.5763
 0.0152
 0.22
```

# References
Gligorić, Miloš, et al. "Novel hybrid MPSI-MARA decision-making model for support system selection 
in an underground mine." Systems 10.6 (2022): 248. https://doi.org/10.3390/systems10060248
"""
function mpsi(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MPSIResult where {F<:Function,G<:Function}

    data = eltype(decisionMat) <: Integer ? float(decisionMat) : decisionMat

    normalizedMat = normalization(data, fns)

    # The mean of a constant column can differ from its values because of the rounding errors
    PV = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        mu = sum(column) / length(column)
        all(==(first(column)), column) ? zero(mu) : sum(abs2, column .- mu)
    end

    total = sum(PV)

    w = iszero(total) ? fill(1 / length(PV), length(PV)) : PV ./ total

    return MPSIResult(decisionMat, w)
end


"""
    mpsi(setting; normalization)

Apply MPSI (Modified Preference Selection Index) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::MPSIResult`: MPSIResult object that holds multiple outputs including weights.
"""
function mpsi(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnmaxminnormalization,
)::MPSIResult where {G<:Function}
    mpsi(setting.df, setting.fns, normalization = normalization)
end

end # end of module MPSI
