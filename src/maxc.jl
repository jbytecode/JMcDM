module MAXC

export maxc, MAXCResult, MAXCMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct MAXCMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

MAXCMethod() = MAXCMethod(Normalizations.dividebycolumnsumnormalization)

struct MAXCResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    maxc(decisionMat, fns; normalization)

Apply MAXC (MAXimum of Criterion) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnsumnormalization`.

# Description 
maxc() applies the MAXC method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The weight of a criterion is proportional to the mean distance of its normalized 
values from their maximum. The MAXC2 method is the same method with `Normalizations.vectornormnormalization`, which 
can also be used when the sum of a criterion is zero. A constant criterion has no weight. The weights are equal if none 
of the criteria varies.

# Output 
- `::MAXCResult`: MAXCResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           0.15 600 8.47 14.5   1.98  870
           0.20 800 6.76 14.3   1.82 1290
           0.13 550 6.58 13.8   1.66  985
           0.17 695 7.45 14.89  1.90 1311
           0.16 750 6.96 13.095 2.04 1288
       ];

julia> fns = fill(maximum, 6);

julia> result = maxc(decisionMat, fns);

julia> round.(result.w, digits = 4)
6-element Vector{Float64}:
 0.2718
 0.2065
 0.1961
 0.0634
 0.0986
 0.1636

julia> # MAXC2
julia> result = maxc(decisionMat, fns, normalization = Normalizations.vectornormnormalization);

julia> round.(result.w, digits = 4)
6-element Vector{Float64}:
 0.2712
 0.2062
 0.1968
 0.0639
 0.0991
 0.1628
```

# References
Gligorić, Zoran, et al. "Evaluating the deep learning software tools for large-scale enterprises using a novel 
TODIFFA-MCDM framework." Journal of King Saud University - Computer and Information Sciences 36.5 (2024): 102079. 
https://doi.org/10.1016/j.jksuci.2024.102079

Trung, Do Duc, et al. "MAXC2: An enhanced iteration of the MAXC method for criterion weight determination." 
Decision Making Advances 4.1 (2026): 101-114. https://doi.org/10.31181/dma412026166
"""
function maxc(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::MAXCResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)

    scores = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        Utilities.mean(maximum(column) .- column)
    end

    w = Utilities.scorestoweights(scores)

    return MAXCResult(decisionMat, w)
end


"""
    maxc(setting; normalization)

Apply MAXC (MAXimum of Criterion) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::MAXCResult`: MAXCResult object that holds multiple outputs including weights.
"""
function maxc(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::MAXCResult where {G<:Function}
    maxc(setting.df, setting.fns, normalization = normalization)
end

end # end of module MAXC
