using Printf

mutable struct MinMutualInfo
    MMI::Float64
    Π::Float64
end
Base.zero(::Type{MinMutualInfo}) = MinMutualInfo(0.0, 0.0)

function Base.isequal(p::MinMutualInfo, q::MinMutualInfo)
    isequal(p.MMI, q.MMI) && isequal(p.Π, q.Π)
end

Base.:(==)(p::MinMutualInfo, q::MinMutualInfo) = p.MMI == q.MMI && p.Π == q.Π

Base.:≈(p::MinMutualInfo, q::MinMutualInfo) = p.MMI ≈ q.MMI && p.Π ≈ q.Π

Base.iszero(p::MinMutualInfo) = p.Π == zero(p.Π)

function Base.show(io::IO, ::MIME"text/dot", p::MinMutualInfo)
    @printf io "Π = %0.3f\\nMMI = %0.3f" p.Π p.MMI
end

function pid!(h::Hasse{<:AbstractVertex{MinMutualInfo}},
             stimulus::AbstractVector{Int},
             responses::AbstractMatrix{Int};
             zero=true)
    if zero
        zero!(h)
    end

    bs = maximum(stimulus)

    L = size(responses, 1)
    ss = subsets(L)
    si = Vector{Vector{Float64}}(undef, length(ss))
    for i in eachindex(ss)
        si[i] = specificinfo(Approximate, stimulus, responses, ss[i])
    end

    sdist = observe!(Entropy(maximum(stimulus)), stimulus)

    for i in eachindex(h)
        α = h[i]
        payload(α).MMI = minimum(sum(sdist[s] * si[α[k]][s] for s in 1:bs) for k in eachindex(α)) / sdist.N
    end

    for i in eachindex(h)
        α = h[i]
        payload(α).Π = if isempty(below(α))
            payload(α).MMI
        else
            payload(α).MMI - maximum(payload(β).MMI for β in below(α))
        end
    end

    h
end

mutable struct ExactMinMutualInfo
    MMI::ExactResult
    Π::ExactResult
end
Base.zero(::Type{ExactMinMutualInfo}) = ExactMinMutualInfo(zero(ExactResult), zero(ExactResult))

function Base.isequal(p::ExactMinMutualInfo, q::ExactMinMutualInfo)
    isequal(p.MMI, q.MMI) && isequal(p.Π, q.Π)
end

Base.:(==)(p::ExactMinMutualInfo, q::ExactMinMutualInfo) = p.MMI == q.MMI && p.Π == q.Π

Base.:≈(p::ExactMinMutualInfo, q::ExactMinMutualInfo) = p.MMI ≈ q.MMI && p.Π ≈ q.Π

Base.iszero(p::ExactMinMutualInfo) = p.Π == zero(p.Π)

function Base.show(io::IO, ::MIME"text/dot", p::ExactMinMutualInfo)
    @printf io "Π = %s\\nMMI = %s" p.Π p.MMI
end

function pid!(h::Hasse{<:AbstractVertex{ExactMinMutualInfo}},
             stimulus::AbstractVector{Int},
             responses::AbstractMatrix{Int};
             zero=true)
    if zero
        zero!(h)
    end

    bs = maximum(stimulus)

    L = size(responses, 1)
    ss = subsets(L)
    si = Vector{Vector{ExactResult}}(undef, length(ss))
    for i in eachindex(ss)
        si[i] = specificinfo(Exact, stimulus, responses, ss[i])
    end

    sdist = observe!(Entropy(maximum(stimulus)), stimulus)

    for i in eachindex(h)
        α = h[i]
        payload(α).MMI = minimum(sum(sdist[s] * si[α[k]][s] for s in 1:bs) for k in eachindex(α)) / sdist.N
    end

    for i in eachindex(h)
        α = h[i]
        payload(α).Π = if isempty(below(α))
            payload(α).MMI
        else
            payload(α).MMI - maximum(payload(β).MMI for β in below(α))
        end
    end

    h
end

