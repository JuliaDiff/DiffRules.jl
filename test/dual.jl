# A minimal nestable forward-mode dual number, built from the rules in DiffRules.
#
# Higher-order derivatives computed by nested forward-mode AD (e.g., ForwardDiff) differentiate
# the derivative *expressions* defined in DiffRules. Hence these expressions must be numerically
# stable not only when evaluated but also when differentiated. This module mimics ForwardDiff's
# arithmetic (which can't be used here since it depends on DiffRules) to test this property.
module TestDual

using DiffRules
import SpecialFunctions, NaNMath, LogExpFunctions

export derivatives

# WARNING: `Dual`s are not tagged, the nesting level of a perturbation is defined by the nesting
# depth of the `Dual` type. Hence nested derivatives are only correct if every new perturbation
# is at a higher level than all `Dual`s in scope; otherwise perturbations are confused, e.g.,
# in `derivative(x -> derivative(y -> x * y, 1.0), 2.0)`. Only `derivatives` guarantees this
# (by promoting all arguments before perturbing one of them), so use it instead of `derivative`
# and only with functions that do not capture `Dual`s.
struct Dual{T<:Real} <: Real
    value::T
    partial::T
end
Dual(value::Real, partial::Real) = Dual(promote(value, partial)...)

value(x::Dual) = x.value
value(x::Real) = x

# Lower-level duals (and other reals) are constants w.r.t. the perturbation of higher-level duals
Base.promote_rule(::Type{Dual{T}}, ::Type{S}) where {T<:Real,S<:Real} = Dual{promote_type(T, S)}
Base.promote_rule(::Type{Dual{T}}, ::Type{Dual{S}}) where {T<:Real,S<:Real} = Dual{promote_type(T, S)}
# Resolve the conflict with `promote_rule(::Type{BigFloat}, ::Type{<:Real})`
Base.promote_rule(::Type{BigFloat}, ::Type{Dual{T}}) where {T<:Real} = Dual{promote_type(T, BigFloat)}
Base.convert(::Type{Dual{T}}, x::Dual{T}) where {T<:Real} = x
Base.convert(::Type{Dual{T}}, x::Real) where {T<:Real} = Dual{T}(convert(T, x), zero(T))

Base.zero(::Type{Dual{T}}) where {T<:Real} = Dual(zero(T), zero(T))
Base.one(::Type{Dual{T}}) where {T<:Real} = Dual(one(T), zero(T))
Base.float(x::Dual) = x

# Non-differentiable functions
for f in (:isnan, :isinf, :isfinite, :iszero, :isinteger, :signbit)
    @eval Base.$f(x::Dual) = $f(value(x))
end
for f in (:<, :>, :<=, :>=, :(==), :isless)
    @eval Base.$f(x::Dual, y::Dual) = $f(value(x), value(y))
    @eval Base.$f(x::Dual, y::Real) = $f(value(x), y)
    @eval Base.$f(x::Real, y::Dual) = $f(x, value(y))
end

# Arithmetic that mirrors ForwardDiff instead of DiffRules
Base.abs(x::Dual) = signbit(x) ? -x : x
Base.:/(x::Dual{T}, y::Dual{T}) where {T<:Real} =
    (invy = inv(y.value); Dual(x.value * invy, x.partial * invy + y.partial * (-x.value * invy^2)))
Base.:/(x::Dual{Dual{T}}, y::Dual{T}) where {T<:Real} = x / convert(Dual{Dual{T}}, y)
Base.:/(x::Dual{T}, y::Dual{Dual{T}}) where {T<:Real} = convert(Dual{Dual{T}}, x) / y
Base.:/(x::Dual, y::Real) = Dual(x.value / y, x.partial / y)
Base.:/(x::Real, y::Dual) = (z = x / y.value; Dual(z, -(z / y.value) * y.partial))
Base.:^(x::Dual, n::Integer) =
    Dual(x.value^n, n == 2 ? 2 * x.value * x.partial : n * x.value^(n - 1) * x.partial)

# Rules in DiffRules
const SKIP = Set([:/, :^, :abs, :fma, :muladd, :ifelse, :max, :min, :rem2pi, :ldexp, :mod, :rem, :mod2pi])
for (M, f, arity) in DiffRules.diffrules(; filter_modules=nothing)
    f in SKIP && continue
    if arity == 1
        dx = DiffRules.diffrule(M, f, :(x.value))
        @eval $M.$f(x::Dual) = Dual($M.$f(x.value), $dx * x.partial)
    elseif arity == 2
        dx, dy = DiffRules.diffrule(M, f, :(x.value), :(y.value))
        if dx !== :NaN && dy !== :NaN
            @eval begin
                $M.$f(x::Dual{T}, y::Dual{T}) where {T<:Real} =
                    Dual($M.$f(x.value, y.value), $dx * x.partial + $dy * y.partial)
                $M.$f(x::Dual{Dual{T}}, y::Dual{T}) where {T<:Real} = $M.$f(x, convert(Dual{Dual{T}}, y))
                $M.$f(x::Dual{T}, y::Dual{Dual{T}}) where {T<:Real} = $M.$f(convert(Dual{Dual{T}}, x), y)
            end
        end
        if dx !== :NaN
            dx = first(DiffRules.diffrule(M, f, :(x.value), :y))
            @eval $M.$f(x::Dual, y::Real) = Dual($M.$f(x.value, y), $dx * x.partial)
        end
        if dy !== :NaN
            dy = last(DiffRules.diffrule(M, f, :x, :(y.value)))
            @eval $M.$f(x::Real, y::Dual) = Dual($M.$f(x, y.value), $dy * y.partial)
        end
    elseif arity == 3
        # Mixed arguments are promoted by the fallbacks in Base
        dx, dy, dz = DiffRules.diffrule(M, f, :(x.value), :(y.value), :(z.value))
        @eval $M.$f(x::Dual{T}, y::Dual{T}, z::Dual{T}) where {T<:Real} =
            Dual($M.$f(x.value, y.value, z.value), $dx * x.partial + $dy * y.partial + $dz * z.partial)
    end
end

"""
    derivative(f, x::Real)

Derivative of `f` at `x`.

Internal: Does not ensure that the perturbation of `x` is at a higher level than any `Dual`s
captured by `f` (see the warning above).
"""
derivative(f, x::Real) = partial(f(Dual(x, one(x))))
partial(x::Dual) = x.partial
partial(x::Real) = zero(x) # `x` does not depend on the perturbation

"""
    derivatives(f, xs::Tuple, dims)

Partial derivative of `f(xs...)` w.r.t. arguments `dims` (e.g. `(1, 1, 2)` for `∂³f/∂x₁²∂x₂`),
computed with nested dual numbers.
"""
function derivatives(f, xs::Tuple, dims)
    isempty(dims) && return f(xs...)
    # Make sure that the new perturbation is at a higher level than all other arguments
    xs = promote(xs...)
    i = last(dims)
    g(t) = derivatives(f, ntuple(j -> j == i ? t : xs[j], length(xs)), dims[begin:(end - 1)])
    return derivative(g, xs[i])
end

end # module
