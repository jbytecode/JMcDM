module Utilities

export I, mean, var, std
export geomean, cor, euclidean
export normalize, apply_columns
export colmaxs, colmins, unitize
export reverseminmax
export rowmins, rowmaxs, rowmeans, rowsums
export colmins, colmaxs, colmeans, colsums
export makegrey



import ..GreyNumbers: GreyNumber

function I(n)
    mat = zeros(n, n)
    for i = 1:n
        mat[i, i] = 1.0
    end
    return mat
end

mean(x) = sum(x) / length(x)

function var(x)
    e = eltype(x)
    onee = one(e)
    m = mean(x)
    xm = x .- m
    return sum((xm .* xm) ./ (length(x) * onee - onee))
end

std(x) = var(x) |> sqrt

geomean(x::Vector) = exp(sum(log.(x)) / length(x))

function cor(x, y)
    xmd = x .- mean(x)
    ymd = y .- mean(y)
    return (sum(xmd .* ymd) / sqrt(var(x) * var(y))) / (length(x) - one(eltype(x)))
end

function cor(x::Matrix)
    _, p = size(x)
    cormat = ones(p, p)
    for i = 1:p
        for j = i:p
            if i != j
                cr = cor(x[:, i], x[:, j])
                cormat[i, j] = cr
                cormat[j, i] = cr
            end
        end
    end
    return cormat
end

function euclidean(v1::Vector, v2::Vector)
    (v1 .- v2) .^ 2.0 |> sum |> sqrt
end

function euclidean(v1::Vector)
    v2 = zeros(Float64, length(v1))
    return euclidean(v1, v2)
end


"""
    floatifinteger(data)

Convert an integer matrix to a floating point matrix so that fractional results can be
stored in arrays derived from it. Other matrices, including grey number matrices, are
returned unchanged.
"""
floatifinteger(data::Matrix) = eltype(data) <: Integer ? float(data) : data

"""
    zeroconstantcolumns(mat)

Return a copy of a matrix in which the columns with equal values are replaced by zeros. 
A constant column can be normalized to NaN values, and its mean can differ from its values because of the 
rounding errors. The standard deviation of the replaced column is exactly zero.
"""
function zeroconstantcolumns(mat::Matrix)::Matrix
    result = copy(mat)
    for j = 1:size(mat, 2)
        column = mat[:, j]
        if all(x -> x == first(column) || isequal(x, first(column)), column)
            result[:, j] .= zero(eltype(mat))
        end
    end
    return result
end

"""
    corzeroifconstant(x, y)

Pearson correlation coefficient of two vectors. The coefficient is defined as zero if one of the vectors is constant.
"""
function corzeroifconstant(x, y)
    (all(==(first(x)), x) || all(==(first(y)), y)) && return zero(eltype(x))
    return cor(x, y)
end

"""
    scorestoweights(scores)

Divide the scores of the criteria by their sum. The weights are equal if all of the scores are zero.
"""
function scorestoweights(scores::Vector)::Vector
    total = sum(scores)
    return iszero(total) ? fill(1 / length(scores), length(scores)) : scores ./ total
end

"""
    scorestoweights(scores, deviations)

Divide the scores of the criteria by their sum. If all of the scores are zero, the weights are shared equally by the 
criteria that have nonzero deviations.
"""
scorestoweights(scores::Vector, deviations::Vector)::Vector =
    iszero(sum(scores)) ? scorestoweights(float(.!iszero.(deviations))) : scorestoweights(scores)

"""
    rankstoweights(ranks, positionweights)

Return the weights of the criteria for the given weights of the positions in the ranking. The criterion with the lowest 
rank has the first position. The criteria with the same rank share the total weight of their positions equally.
"""
function rankstoweights(ranks::Vector{<:Real}, positionweights::Vector{Float64})::Vector{Float64}
    order = sortperm(ranks)
    w = zeros(Float64, length(ranks))
    for rank in unique(ranks)
        positions = findall(==(rank), ranks[order])
        w[order[positions]] .= sum(positionweights[positions]) / length(positions)
    end
    return w
end

function normalize(v1::Vector)::Vector
    return v1 ./ euclidean(v1)
end

function normalize(data::Matrix)::Matrix 
    df = similar(data)
    _, p = size(df)
    for i = 1:p
        df[:, i] = normalize(data[:, i])
    end
    return df
end 


function apply_columns(fs::Array{F,1}, data) where {F<:Function}
    _, m = size(data)
    return [fs[i](data[:, i]) for i = 1:m]
end

function apply_columns(f::F, data) where {F<:Function}
    return [f(c) for c in eachcol(data)]
end

function colmins(data)
    return apply_columns(minimum, data)
end

function colmaxs(data)
    return apply_columns(maximum, data)
end

function colsums(data)::Array{Number,1}
    return apply_columns(sum, data)
end

function colmeans(data)::Array{Number,1}
    return apply_columns(mean, data)
end

function apply_rows(f::F, data) where {F<:Function}
    return [f(c) for c in eachrow(data)]
end

function rowmins(data)::Vector
    return apply_rows(minimum, data)
end

function rowmaxs(data)::Vector
    return apply_rows(maximum, data)
end

function rowsums(data)::Vector
    return apply_rows(sum, data)
end

function rowmeans(data)::Vector
    return apply_rows(mean, data)
end

function unitize(v::Vector)::Vector
    return v ./ sum(v)
end




function reverseminmax(fns::Array{F,1})::Array{Function,1} where {F<:Function}
    newfs = map(x -> if x == minimum
        maximum
    else
        minimum
    end, fns)
    return newfs
end


function makegrey(m::Matrix)::Matrix
    n, p = size(m)
    greymatrix = Array{GreyNumber,2}(undef, n, p)
    for i = 1:n
        for j = 1:p
            greymatrix[i, j] = GreyNumber(Float64(m[i, j]))
        end
    end
    return greymatrix
end

function weightise(mat::Matrix, w::Vector)
    newmat = similar(mat)
    _, p = size(mat)
    for i = 1:p
        newmat[:, i] = mat[:, i] .* w[i]
    end
    return newmat
end

# Check the reference profiles of the sorting methods, which are in the rows
function checkprofiles(profiles::Matrix, fns, ncriteria::Int)
    all(f -> f == maximum || f == minimum, fns) ||
        throw(ArgumentError("The elements of fns must be either maximum or minimum"))
    size(profiles, 2) == ncriteria || throw(ArgumentError("The profiles must have a value for each criterion"))
    size(profiles, 1) > 0 || throw(ArgumentError("At least one profile is required"))

    signs = map(f -> f == maximum ? 1 : -1, fns)
    for h = 1:size(profiles, 1)-1
        differences = signs .* (profiles[h, :] .- profiles[h+1, :])
        all(>=(0), differences) && any(>(0), differences) ||
            throw(ArgumentError("The profiles must be ordered from the best to the worst in all of the criteria"))
    end
end

end # End of module Utilities
