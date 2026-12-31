module SD

import ..MCDMMethod, ..MCDMResult, ..MCDMSetting
import ..Normalizations

using ..Utilities



export SDResult


struct SDResult <: MCDMResult
    weights::Array{Float64,1}
end





"""
        sd(decisionMat, fns; normalization)

Apply SD method for a given matrix and directions of optimization.

# Arguments:
 - `decisionMat::Matrix`: n × m matrix of objective values for n alternatives and m criteria 
 - `fns::Array{<:Function, 1}`: m-vector of functions to be applied on the columns.
 - `normalization{<:Function}`: Optional normalization function.

# Description 
sd() applies the SD method to calculate weights for a set of given criteria.
A constant criterion has no weight and does not affect the others. The weights are equal if none of the criteria varies.

# Output 
- `::SDResult`: SDResult object that holds weights.

# References
AYDIN, Yüksel. "A hybrid multi-criteria decision making (MCDM) model consisting of SD and 
COPRAS methods in performance evaluation of foreign deposit banks." Equinox Journal of 
Economics Business and Political Studies 7.2 (2020): 160-176.

Diakoulaki, Danae, George Mavrotas, and Lefteris Papayannakis. "Determining objective weights 
in multiple criteria problems: The critic method." Computers & Operations Research 22.7 
(1995): 763-770.
"""
function sd(
    decisionMat::Matrix, 
    fns::Array{F,1};
    normalization::G = Normalizations.maxminrangenormalization
    )::SDResult where {F<:Function, G<:Function}

    decisionMat = Utilities.floatifinteger(decisionMat)

    _, p = size(decisionMat)

    normalizedMat = Utilities.zeroconstantcolumns(normalization(decisionMat, fns))

    sds = map(ccol -> std(normalizedMat[:, ccol]), 1:p)

    return SDResult(Utilities.scorestoweights(sds))
end


"""
        sd(setting)

Apply SD method for a given matrix and criteria types.

# Arguments:
 - `setting::MCDMSetting`: MCDMSetting object. 
"""
function sd(setting::MCDMSetting)::SDResult
    sd(setting.df, setting.fns)
end



end # end module SD
