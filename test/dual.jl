# A minimal nestable forward-mode dual number, built from the rules in DiffRules.
#
# Higher-order derivatives computed by nested forward-mode AD (e.g., ForwardDiff) differentiate
# the derivative *expressions* defined in DiffRules. Hence these expressions must be numerically
# stable not only when evaluated but also when differentiated. To test this property, all
# differentiable functions (including arithmetic) of the dual numbers in this module are defined
# by the rules in DiffRules (ForwardDiff can't be used here since it depends on DiffRules).
# Predicates and comparisons are defined as in ForwardDiff, and zero partials are strong zeros as
# in ForwardDiff with `nansafe_mode` enabled.
module TestDual

using DiffRules
import SpecialFunctions, NaNMath, LogExpFunctions

export derivatives

# Dual numbers are not tagged: the nesting level of a perturbation is the nesting depth of the
# `Dual` type. `derivatives` perturbs all arguments at every level (with zero partials for the
# arguments that are not differentiated), so all arguments of the differentiated function are
# of the same type. Methods are only defined for `Dual`s of the same type, and for `Dual`s and
# other reals that are constants w.r.t. all perturbations.
struct Dual{T<:Real} <: Real
    value::T
    partial::T
end

Base.zero(::Type{Dual{T}}) where {T<:Real} = Dual(zero(T), zero(T))
Base.zero(x::Dual) = zero(typeof(x)) # the fallback is `oftype(x, 0)`
Base.one(::Type{Dual{T}}) where {T<:Real} = Dual(one(T), zero(T))

# Predicates and comparisons, as in ForwardDiff
# Some fallbacks in Base are incorrect for `Dual`s of floating point numbers (e.g.,
# `isnan(::Number) = false` and `isequal(x, y) = x == y`) or not defined for `Dual`s. Others are
# correct given the methods below (e.g., `isinf(x::Real) = !isnan(x) & !isfinite(x)`,
# `signbit(x::Real) = x < 0`, `iszero(x) = x == zero(x)`, and `>(x, y) = y < x`).
for f in (:isnan, :isfinite, :issubnormal, :isinteger)
    @eval Base.$f(x::Dual) = $f(x.value)
end
# Methods for `Dual`s and other reals are required since Base does not promote them; therefore
# also methods for `Dual`s of the same type are required, even if the fallback in Base would be
# correct (e.g., `<=(x::T, y::T) where {T<:Real} = (x == y) | (x < y)`), to resolve ambiguities.
# Other subtypes of `Real` resolve ambiguities with methods in Base.
for (f, xy, x, y, Rs) in (
    (:<, :(x.value < y.value || (x.value == y.value && x.partial < y.partial)),
         :(x.value < y || (x.value == y && x.partial < zero(x.partial))),
         :(x < y.value || (x == y.value && zero(y.partial) < y.partial)),
         (:Real,)),
    (:<=, :(x.value < y.value || (x.value == y.value && x.partial <= y.partial)),
          :(x.value < y || (x.value == y && x.partial <= zero(x.partial))),
          :(x < y.value || (x == y.value && zero(y.partial) <= y.partial)),
          (:Real,)),
    (:(==), :(x.value == y.value && x.partial == y.partial),
            :(x.value == y && iszero(x.partial)),
            :(x == y.value && iszero(y.partial)),
            (:Real, :AbstractIrrational)),
    (:isequal, :(isequal(x.value, y.value) && isequal(x.partial, y.partial)),
               :(isequal(x.value, y) && iszero(x.partial)),
               :(isequal(x, y.value) && iszero(y.partial)),
               (:Real, :AbstractFloat)),
    (:isless, :(isless(x.value, y.value) || (isequal(x.value, y.value) && isless(x.partial, y.partial))),
              :(isless(x.value, y) || (isequal(x.value, y) && isless(x.partial, zero(x.partial)))),
              :(isless(x, y.value) || (isequal(x, y.value) && isless(zero(y.partial), y.partial))),
              (:Real, :AbstractFloat)),
)
    @eval Base.$f(x::Dual{T}, y::Dual{T}) where {T<:Real} = $xy
    for R in Rs
        @eval begin
            Base.$f(x::Dual, y::$R) = $x
            Base.$f(x::$R, y::Dual) = $y
        end
    end
end

# Zero partials are strong zeros: a `Dual` with zero partial is a constant, and so is the result
# of any computation with it, even if the derivative of the computation is not finite
_mul_partial(p::Real, x::Real) = (y = p * x; iszero(p) ? zero(y) : y)

# All differentiable functions, including arithmetic, are defined by the rules in DiffRules
for (M, f, arity) in DiffRules.diffrules(; filter_modules=nothing)
    if arity == 1
        dx = DiffRules.diffrule(M, f, :(x.value))
        @eval $M.$f(x::Dual) = Dual($M.$f(x.value), _mul_partial(x.partial, $dx))
    elseif arity == 2
        dx, dy = DiffRules.diffrule(M, f, :(x.value), :(y.value))
        if dx !== :NaN && dy !== :NaN
            @eval $M.$f(x::Dual{T}, y::Dual{T}) where {T<:Real} = Dual(
                $M.$f(x.value, y.value), _mul_partial(x.partial, $dx) + _mul_partial(y.partial, $dy)
            )
        end
        dx_const_y = first(DiffRules.diffrule(M, f, :(x.value), :y))
        dy_const_x = last(DiffRules.diffrule(M, f, :x, :(y.value)))
        # `Integer` resolves ambiguities with methods such as `^(::Number, ::Integer)` in Base
        for R in (:Real, :Integer)
            if dx !== :NaN
                @eval $M.$f(x::Dual, y::$R) = Dual($M.$f(x.value, y), _mul_partial(x.partial, $dx_const_y))
            end
            if dy !== :NaN
                @eval $M.$f(x::$R, y::Dual) = Dual($M.$f(x, y.value), _mul_partial(y.partial, $dy_const_x))
            end
        end
    elseif arity == 3
        dx, dy, dz = DiffRules.diffrule(M, f, :(x.value), :(y.value), :(z.value))
        @eval $M.$f(x::Dual{T}, y::Dual{T}, z::Dual{T}) where {T<:Real} = Dual(
            $M.$f(x.value, y.value, z.value),
            _mul_partial(x.partial, $dx) + _mul_partial(y.partial, $dy) + _mul_partial(z.partial, $dz),
        )
    end
end

"""
    derivatives(f, xs::Tuple, dims)

Partial derivative of `f(xs...)` w.r.t. arguments `dims` (e.g. `(1, 1, 2)` for `∂³f/∂x₁²∂x₂`),
computed with nested dual numbers.
"""
function derivatives(f, xs::Tuple, dims)
    isempty(dims) && return f(xs...)
    xs = promote(xs...)
    i = last(dims)
    duals = ntuple(j -> Dual(xs[j], j == i ? one(xs[j]) : zero(xs[j])), length(xs))
    return derivatives(f, duals, dims[begin:(end - 1)]).partial
end

end # module
