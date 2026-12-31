module CRISUS

export crisus, CRISUSResult, CRISUSMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct CRISUSMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

CRISUSMethod() = CRISUSMethod(Normalizations.complementvectornormnormalization)

struct CRISUSResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    crisus(decisionMat, fns; normalization)

Apply CRISUS (CRiterion Importance based on SUm of Squares) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.complementvectornormnormalization`.

# Description 
crisus() applies the CRISUS method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria which are supposed to be either maximized or minimized.
The weight of a criterion is proportional to the standard deviation of its normalized values multiplied by the sum of 
the squares of the same values divided by their sum. A constant criterion has no weight. The weights are equal if none 
of the criteria varies.

# Output 
- `::CRISUSResult`: CRISUSResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           59.34 86.04 59.04   93.71  8.79 52.62 22.53
           42.13 68.35 70.56  482.65 21.63 74.08 20.71
           85.74 89.43 42.93  172.53 16.09 53.88 25.26
           92.50 94.78 62.34 1260.45 11.88 96.99 32.07
           51.72 59.54 45.62 1553.92 18.60 94.78 25.80
           47.41 72.84 56.29  183.75 13.16 45.32 30.91
           88.25 89.76 41.60  199.59  3.71 83.36 23.89
       ];

julia> fns = [maximum, maximum, maximum, maximum, maximum, minimum, minimum];

julia> result = crisus(decisionMat, fns);

julia> round.(result.w, digits = 4)
7-element Vector{Float64}:
 0.107
 0.0533
 0.066
 0.4719
 0.1564
 0.0936
 0.0518
```

# References
Adalar, İbrahim, and Özcan Işık. "CRiterion Importance Based on SUm of Squares (CRISUS): A novel objective weighting 
method and its implementation in multidimensional sustainability performance measurement." Economic Computation and 
Economic Cybernetics Studies and Research 59.2 (2025): 203-219. https://doi.org/10.24818/18423264/59.2.25.13
"""
function crisus(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.complementvectornormnormalization,
)::CRISUSResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)

    # The standard deviations of the constant criteria are exactly zero
    deviations = Utilities.zeroconstantcolumns(normalizedMat)

    scores = map(1:size(normalizedMat, 2)) do j
        shares = normalizedMat[:, j] ./ sum(normalizedMat[:, j])
        Utilities.std(deviations[:, j]) * sum(abs2, shares)
    end

    w = Utilities.scorestoweights(scores)

    return CRISUSResult(decisionMat, w)
end


"""
    crisus(setting; normalization)

Apply CRISUS (CRiterion Importance based on SUm of Squares) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::CRISUSResult`: CRISUSResult object that holds multiple outputs including weights.
"""
function crisus(
    setting::MCDMSetting;
    normalization::G = Normalizations.complementvectornormnormalization,
)::CRISUSResult where {G<:Function}
    crisus(setting.df, setting.fns, normalization = normalization)
end

end # end of module CRISUS
