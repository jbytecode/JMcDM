module ITARA

export itara, ITARAResult, ITARAMethod

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Utilities


struct ITARAMethod <: MCDMMethod
    thresholds::Union{Nothing,Vector}
    p::Real
end

ITARAMethod() = ITARAMethod(nothing, 2)

struct ITARAResult <: MCDMResult
    decisionMatrix::Matrix
    w::Vector
end


"""
    itara(decisionMat, fns; thresholds, p)

Apply ITARA (Indifference Threshold-based Attribute Ratio Analysis) method for a given matrix and criteria types.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions. The weights do not depend on the directions.
 - `thresholds`: m-vector of the indifference thresholds in the units of the criteria. They are determined by the 
   decision maker. The default is `nothing`, which sets all of the thresholds to zero.
 - `p`: Order of the norm. The default is 2.

# Description 
itara() applies the ITARA method to calculate semi-objective weights using a decision matrix with  
n alternatives subject to m criteria. The values are divided by the column sums and sorted. The weight of a criterion 
is proportional to the p-norm of the parts of the consecutive differences that exceed the indifference threshold.
The weights are equal if none of the differences exceeds the thresholds.

# Output 
- `::ITARAResult`: ITARAResult object that holds multiple outputs including weights.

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

julia> result = itara(decisionMat, fns, thresholds = [120, 100, 100, 4, 100]);

julia> round.(result.w, digits = 4)
5-element Vector{Float64}:
 0.1103
 0.339
 0.3702
 0.106
 0.0745
```

# References
Hatefi, Mohammad Ali. "Indifference threshold-based attribute ratio analysis: A method for assigning the weights to 
the attributes in multiple attribute decision making." Applied Soft Computing 74 (2019): 643-651. 
https://doi.org/10.1016/j.asoc.2018.10.050

Ulutaş, Alptekin, et al. "Development of a novel integrated CCSD-ITARA-MARCOS decision-making approach for 
stackers selection in a logistics system." Mathematics 8.10 (2020): 1672. https://doi.org/10.3390/math8101672
"""
function itara(
    decisionMat::Matrix,
    fns::Array{F,1};
    thresholds = nothing,
    p = 2,
)::ITARAResult where {F<:Function}

    m = size(decisionMat, 2)
    limits = thresholds === nothing ? zeros(m) : thresholds

    length(limits) == m || throw(ArgumentError("the number of thresholds must be equal to the number of criteria"))
    all(>=(0), limits) || throw(ArgumentError("the thresholds must not be negative"))

    scores = map(1:m) do j
        # The differences are compared in the original units, so equal values and thresholds are compared exactly
        exceeding = max.(diff(sort(decisionMat[:, j])) .- limits[j], 0) ./ abs(sum(decisionMat[:, j]))
        sum(exceeding .^ p)^(1 / p)
    end

    w = Utilities.scorestoweights(scores)

    return ITARAResult(decisionMat, w)
end


"""
    itara(setting; thresholds, p)

Apply ITARA (Indifference Threshold-based Attribute Ratio Analysis) method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
 - `thresholds`: m-vector of the indifference thresholds in the units of the criteria. They are determined by the 
   decision maker. The default is `nothing`, which sets all of the thresholds to zero.
 - `p`: Order of the norm. The default is 2.

# Output 
- `::ITARAResult`: ITARAResult object that holds multiple outputs including weights.
"""
function itara(
    setting::MCDMSetting;
    thresholds = nothing,
    p = 2,
)::ITARAResult
    itara(setting.df, setting.fns, thresholds = thresholds, p = p)
end

end # end of module ITARA
