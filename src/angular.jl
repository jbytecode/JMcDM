module ANGULAR

export angular, AngularResult

import ..MCDMResult, ..MCDMSetting
import ..Normalizations
import ..Utilities


struct AngularResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    angular(decisionMat, fns; normalization)

Apply Angular (Angle) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions. The weights do not depend on the directions for the default 
   normalization.
 - `normalization{<:Function}`: Optional normalization function. The default is 
   `Normalizations.dividebycolumnsumnormalization`.

# Description 
angular() applies the Angular method to calculate objective weights using a decision matrix with  
n alternatives subject to m criteria. The weight of a criterion is proportional to the angle between the vector of its 
normalized values and a reference vector with equal values. The angle is the arc tangent of the coefficient of variation, 
so a criterion with a higher relative dispersion gets a higher weight. A constant criterion has no weight. The weights 
are equal if none of the criteria varies.

The function is not named as `angle`, since Julia has a function with the same name for the complex numbers.

# Output 
- `::AngularResult`: AngularResult object that holds multiple outputs including weights.

# Examples
```julia-repl
julia> decisionMat = [30 30 38 29; 19 54 86 29; 19 15 85 28.9; 68 70 60 29];

julia> fns = [maximum, maximum, maximum, maximum];

julia> result = angular(decisionMat, fns);

julia> round.(result.w, digits = 4)
4-element Vector{Float64}:
 0.415
 0.3612
 0.2227
 0.0012
```

# References
Shuai, Dong, et al. "A new angular method to determine the objective weights." 2012 24th Chinese Control and 
Decision Conference (CCDC). IEEE, 2012. 3889-3892. https://doi.org/10.1109/CCDC.2012.6244621
"""
function angular(
    decisionMat::Matrix,
    fns::Array{F,1};
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::AngularResult where {F<:Function,G<:Function}

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))

    angles = map(1:size(normalizedMat, 2)) do j
        column = normalizedMat[:, j]
        mu = Utilities.mean(column)
        # The same angle can be calculated by the arc cosine, which is not accurate for the small angles
        atan(sqrt(Utilities.mean((column .- mu) .^ 2)), mu)
    end

    w = Utilities.scorestoweights(angles)

    return AngularResult(decisionMat, w)
end


"""
    angular(setting; normalization)

Apply Angular (Angle) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `normalization{<:Function}`: Optional normalization function.

# Output 
- `::AngularResult`: AngularResult object that holds multiple outputs including weights.
"""
function angular(
    setting::MCDMSetting;
    normalization::G = Normalizations.dividebycolumnsumnormalization,
)::AngularResult where {G<:Function}
    angular(setting.df, setting.fns, normalization = normalization)
end

end # end of module ANGULAR
