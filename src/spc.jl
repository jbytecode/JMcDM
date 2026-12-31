module SPC

export spc, SPCResult, SPCMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct SPCMethod <: MCDMMethod
    normalization::G where {G<:Function}
end

SPCMethod() = SPCMethod(Normalizations.nullnormalization)

struct SPCResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    spc(decisionMat, fns; normalization)

Apply SPC (Symmetry Point of Criterion) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions, either maximum or minimum for the default normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.nullnormalization`.

# Description 
spc() applies the SPC method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The symmetry point of a criterion is the middle of its range. The weight is 
proportional to the mean of the ratios of the mean absolute distance from the symmetry point to the values of the criterion.
An `ArgumentError` is thrown if the matrix has values that are not positive. A constant criterion has no weight. 
The weights are equal if none of the criteria varies.

# Output 
- `::SPCResult`: SPCResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [
           169601 39.13 0.325 1.198
           170241 30.72 0.292 0.418
           172156 29.39 0.381 0.820
           172859 62.78 0.169 0.928
           177388 48.16 0.267 1.262
       ];

julia> fns = [maximum, maximum, maximum, maximum];

julia> result = spc(decisionMat, fns);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.0176
 0.3464
 0.2509
 0.3851
```

# References
Gligorić, Zoran, et al. "Assessing criteria weights by the symmetry point of criterion (Novel SPC method)-Application 
in the efficiency evaluation of the mineral deposit multi-criteria partitioning algorithm." Computer Modeling in 
Engineering & Sciences 136.1 (2023): 955-979. https://doi.org/10.32604/cmes.2023.025021
"""
function spc(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.nullnormalization,
)::SPCResult where {F<:Function,G<:Function}

    normalizedMat = normalization(decisionMat, fns)

    all(>(0), normalizedMat) || throw(ArgumentError("the values of the criteria must be positive"))

    scores = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        lower, upper = extrema(column)
        # x - (lower + upper) / 2, which is exactly zero for the constant criteria
        distances = abs.((column .- lower) .- (upper .- column)) ./ 2
        Utilities.mean(distances) * Utilities.mean(1 ./ column)
    end

    w = Utilities.scorestoweights(scores)

    return SPCResult(decisionMat, w)
end


"""
    spc(setting; normalization)

Apply SPC (Symmetry Point of Criterion) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::SPCResult`: SPCResult object that holds multiple outputs including weights.
"""
function spc(
    setting::MCDMSetting;
    normalization::G = Normalizations.nullnormalization,
)::SPCResult where {G<:Function}
    spc(setting.df, setting.fns, normalization = normalization)
end

end # end of module SPC
