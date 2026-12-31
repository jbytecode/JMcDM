module DCRITIC

export dcritic, DCRITICResult, DCRITICMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct DCRITICMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

DCRITICMethod() = DCRITICMethod(Normalizations.maxminrangenormalization)

struct DCRITICResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


# Pairwise absolute differences with zero row and column means
function centereddistances(x::Vector)
    n = length(x)
    distances = [abs(a - b) for a in x, b in x]
    means = [sum(distances[:, j]) / n for j = 1:n]
    return distances .- means .- means' .+ sum(means) / n
end

# Distance correlation of two vectors using their centered distances. It is zero if one of the vectors is constant.
function distancecorrelation(A::Matrix, B::Matrix)
    variances = sum(abs2, A) * sum(abs2, B)
    iszero(variances) && return zero(variances)
    return sqrt(max(sum(A .* B), 0) / sqrt(variances))
end


"""
    dcritic(decisionMat, fns; normalization)

Apply D-CRITIC (Distance Correlation-based CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.maxminrangenormalization`.

# Description 
dcritic() applies the D-CRITIC method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The method replaces the Pearson correlation of the CRITIC method with the distance correlation, which also 
measures the nonlinear relations between the criteria. A constant criterion has no weight and does not affect the 
others. The weights are equal if none of the criteria varies.

# Output 
- `::DCRITICResult`: DCRITICResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           649 4.7 326  7.1 143
           749 5.5 401  7.3 192
           740 5.7 520  7.6 171
           400 5.7 520 11.1 179
           600 5.5 538  8.9 152
       ];

julia> fns = [minimum, maximum, maximum, minimum, minimum];

julia> result = dcritic(decisionMat, fns);

julia> round.(result.w, digits = 4)
5-element Vector{Float64}:
 0.2021
 0.1956
 0.2032
 0.1874
 0.2118
```

# References
Krishnan, Anath Rau, et al. "A modified CRITIC method to estimate the objective weights of decision criteria." 
Symmetry 13.6 (2021): 973. https://doi.org/10.3390/sym13060973
"""
function dcritic(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.maxminrangenormalization,
)::DCRITICResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))
    m = size(normalizedMat, 2)

    centered = map(j -> centereddistances(normalizedMat[:, j]), 1:m)

    sds = map(j -> Utilities.std(normalizedMat[:, j]), 1:m)

    scores = map(1:m) do j
        conflict = sum(1:m) do k
            # The distance correlation with a constant criterion is not informative
            iszero(sds[k]) && return zero(sds[k])
            distance = 1 - distancecorrelation(centered[j], centered[k])
            # A perfect correlation can be slightly different from one because of the rounding errors
            distance < 1e-12 ? zero(distance) : distance
        end
        sds[j] * conflict
    end

    w = Utilities.scorestoweights(scores, sds)

    return DCRITICResult(decisionMat, w)
end


"""
    dcritic(setting; normalization)

Apply D-CRITIC (Distance Correlation-based CRITIC) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::DCRITICResult`: DCRITICResult object that holds multiple outputs including weights.
"""
function dcritic(
    setting::MCDMSetting;
    normalization::G = Normalizations.maxminrangenormalization,
)::DCRITICResult where {G<:Function}
    dcritic(setting.df, setting.fns, normalization = normalization)
end

end # end of module DCRITIC
