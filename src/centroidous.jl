module CENTROIDOUS

export centroidous, CENTROIDOUSResult, CENTROIDOUSMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct CENTROIDOUSMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

CENTROIDOUSMethod() = CENTROIDOUSMethod(Normalizations.dividebycolumnsumnormalization)

struct CENTROIDOUSResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    centroidous(decisionMat, fns; normalization)

Apply Centroidous method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnsumnormalization`.

# Description 
centroidous() applies the Centroidous method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The center of the criteria is the mean of the normalized columns. The weight of 
a criterion is inversely proportional to its Euclidean distance from the center. Unlike many objective methods, 
a criterion that is similar to the others gets a higher weight, and a constant criterion has a nonzero weight. 
If some of the criteria coincide with the center, the weights are shared equally by these criteria.

# Output 
- `::CENTROIDOUSResult`: CENTROIDOUSResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           1498.84 512 12 5000 11.59 12 200 50
           1099.00 256 12 4900 10.65 12  50 10
            698.92 128  8 4500  7.10 10  50 12
            718.84 128  8 3900  8.16 12  50 10
            529.00 256  8 5000  4.75 32  50 12
            368.92 128  8 5000  4.40 32  50 12
            158.92  64  4 5000  4.30 13  50  2
       ];

julia> fns = [minimum, maximum, maximum, maximum, maximum, maximum, maximum, maximum];

julia> result = centroidous(decisionMat, fns);

julia> round.(result.w, digits = 4)
8-element Vector{Float64}:
 0.1525
 0.1542
 0.1811
 0.1107
 0.1534
 0.0623
 0.1087
 0.0771
```

# References
Vinogradova-Zinkevič, Irina. "Centroidous method for determining objective weights." Mathematics 12.14 (2024): 2269. 
https://doi.org/10.3390/math12142269
"""
function centroidous(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::CENTROIDOUSResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)
    n, m = size(normalizedMat)

    center = [sum(normalizedMat[i, :]) / m for i = 1:n]

    distances = map(j -> sqrt(sum(abs2, normalizedMat[:, j] .- center)), 1:m)

    # The distance of a criterion in the center can differ from zero because of the rounding errors
    incenter = distances .< 1e-12

    scores = any(incenter) ? float(incenter) : minimum(distances) ./ distances

    w = Utilities.scorestoweights(scores)

    return CENTROIDOUSResult(decisionMat, w)
end


"""
    centroidous(setting; normalization)

Apply Centroidous method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::CENTROIDOUSResult`: CENTROIDOUSResult object that holds multiple outputs including weights.
"""
function centroidous(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::CENTROIDOUSResult where {G<:Function}
    centroidous(setting.df, setting.fns, normalization = normalization)
end

end # end of module CENTROIDOUS
