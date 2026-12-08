using DiffRules
using Test
using FiniteDifferences

using IrrationalConstants: fourπ

import SpecialFunctions, NaNMath, LogExpFunctions
import Random
Random.seed!(1)

include("dual.jl")
using .TestDual: derivatives

# Set `max_range` to avoid domain errors.
const finitediff = central_fdm(5, 1, max_range=1e-3)

@testset "DiffRules" begin
@testset "check rules" begin

non_diffeable_arg_functions = [(:Base, :rem2pi, 2), (:Base, :ldexp, 2), (:Base, :ifelse, 3)]

@testset "($M, $f, $arity)" for (M, f, arity) in DiffRules.diffrules(; filter_modules=nothing)
    for T in [Float32, Float64]
        (M, f, arity) ∈ non_diffeable_arg_functions && continue
        if arity == 1
            @test DiffRules.hasdiffrule(M, f, 1)
            deriv = DiffRules.diffrule(M, f, :goo)
            @eval begin
                let
                    goo = if $(f in (:asec, :acsc, :asecd, :acscd, :acosh, :acoth))
                        # avoid singularities with finite differencing
                        rand($T) + $T(1.5)
                    elseif $(f in (:log, :airyaix, :airyaiprimex, :logmxp1, :logabssinh, :logabstanh))
                        # avoid singularities with finite differencing
                        rand($T) + $T(0.5)
                    elseif $(f === :log1mexp)
                        rand($T) - one($T)
                    elseif $(f in (:logitexp, :logit1mexp))
                        # avoid singularities with finite differencing
                        rand($T) - $T(1.5)
                    elseif $(f in (:log2mexp, :erfinv))
                        rand($T) - $T(0.5)
                    else
                        rand($T)
                    end
                    # We're happy with types with the correct promotion behavior, e.g.
                    # it's fine to return `1` as a derivative despite input being `Float64`.
                    @test promote_type(typeof($deriv), $T) === $T
                    @test $deriv ≈ finitediff($M.$f, goo) rtol=1e-2 atol=1e-3
                    # test for 2pi functions
                    if $(f === :mod2pi)
                        goo = 4 * pi
                        @test NaN === $deriv
                    end
                end
            end
        elseif arity == 2
            @test DiffRules.hasdiffrule(M, f, 2)
            derivs = DiffRules.diffrule(M, f, :foo, :bar)
            @eval begin
                let
                    foo, bar = if $(f === :mod)
                        rand($T) + 13, rand($T) + 5 # make sure x/y is not integer
                    elseif $(f === :polygamma)
                        rand(1:10), rand($T) # only supports integers as first arguments
                    elseif $(f in (:bessely, :besselyx))
                        # avoid singularities with finite differencing
                        rand($T), rand($T) + $T(0.5)
                    elseif $(f === :log)
                        # avoid singularities with finite differencing
                        rand($T) + $T(1.5), rand($T)
                    elseif $(f === :^)
                        # avoid singularities with finite differencing
                        rand($T) + $T(0.5), rand($T)
                    else
                        rand($T), rand($T)
                    end
                    dx, dy = $(derivs[1]), $(derivs[2])
                    if !(isnan(dx))
                        @test dx ≈ finitediff(z -> $M.$f(z, bar), foo) rtol=1e-2 atol=1e-3

                        # Check type, if applicable.
                        @test promote_type(typeof(real(dx)), $T) === $T
                    end
                    if !(isnan(dy))
                        @test dy ≈ finitediff(z -> $M.$f(foo, z), bar) rtol=1e-2 atol=1e-3

                        # Check type, if applicable.
                        @test promote_type(typeof(real(dy)), $T) === $T
                    end
                end
            end
        elseif arity == 3
            @test DiffRules.hasdiffrule(M, f, 3)
            derivs = DiffRules.diffrule(M, f, :foo, :bar, :goo)
            @eval begin
                let
                    foo, bar, goo = rand($T), rand($T), rand($T)
                    dx, dy, dz = $(derivs[1]), $(derivs[2]), $(derivs[3])
                    if !(isnan(dx))
                        @test dx ≈ finitediff(z -> $M.$f(z, bar, goo), foo) rtol=1e-2

                        # Check type, if applicable.
                        @test promote_type(typeof(real(dx)), $T) === $T
                    end
                    if !(isnan(dy))
                        @test dy ≈ finitediff(z -> $M.$f(foo, z, goo), bar) rtol=1e-2

                        # Check type, if applicable.
                        @test promote_type(typeof(real(dy)), $T) === $T
                    end
                    if !(isnan(dz))
                        @test dz ≈ finitediff(z -> $M.$f(foo, bar, z), goo) rtol=1e-2

                        # Check type, if applicable.
                        @test promote_type(typeof(real(dz)), $T) === $T
                    end
                end
            end
        end
    end
end

# Treat rem2pi separately because of its non-numeric second argument:
derivs = DiffRules.diffrule(:Base, :rem2pi, :x, :y)
for xtype in [:Float64, :BigFloat, :Int64]
    for mode in [:RoundUp, :RoundDown, :RoundToZero, :RoundNearest]
        @eval begin
            let
                x = $xtype(rand(1 : 10))
                y = $mode
                dx, dy = $(derivs[1]), $(derivs[2])
                @test dx ≈ finitediff(z -> rem2pi(z, y), float(x)) rtol=1e-9 atol=1e-9
                @test isnan(dy)
            end
        end
    end
end

# Treat ldexp separately because of its integer second argument:
derivs = DiffRules.diffrule(:Base, :ldexp, :x, :y)
for xtype in [:Float64, :BigFloat]
    for ytype in [:Integer, :UInt64, :Int64]
        @eval begin
            let
                x = rand($xtype)
                y = $ytype(rand(1 : 10))
                dx, dy = $(derivs[1]), $(derivs[2])
                @test dx ≈ finitediff(z -> ldexp(z, y), x) rtol=1e-9 atol=1e-9
                @test isnan(dy)
            end
        end
    end
end

# Check negative branch for `airybix` and `airybiprimex`
for f in (:airybix, :airybiprimex)
    deriv = DiffRules.diffrule(:SpecialFunctions, f, :goo)
    @eval begin
        let
            goo = -rand()
            @test $deriv ≈ finitediff(SpecialFunctions.$f, goo) rtol=1e-9 atol=1e-9
        end
    end
end

# Test `iszero(x)` branch of `xlogy`
derivs = DiffRules.diffrule(:LogExpFunctions, :xlogy, :x, :y)
for xytype in [:Float32, :Float64, :BigFloat]
    @eval begin
        let
            x = zero($xytype)
            y = rand($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test iszero(dy)

            y = one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test iszero(dy)
        end
    end
end

# Test `iszero(x)` branch of `xlog1py`
derivs = DiffRules.diffrule(:LogExpFunctions, :xlog1py, :x, :y)
for xytype in [:Float32, :Float64, :BigFloat]
    @eval begin
        let
            x = zero($xytype)
            y = rand($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test iszero(dy)

            y = -one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test iszero(dy)
        end
    end
end

# Rules must not suffer from catastrophic cancellation, e.g., `1 - x^2` near `|x| = 1` or
# `1 - tanh(x)^2` for large `|x|` (#102): compare with the rule evaluated in high precision
below_one(T) = (1 - 4 * eps(T), -(1 - 64 * eps(T)))   # 1 ± x for |x| < 1 near 1
above_one(T) = (1 + 4 * eps(T), -(1 + 64 * eps(T)))   # x ± 1 for |x| > 1 near 1
acosh_xs(T) = (abs.(above_one(T))..., 2 * sqrt(floatmax(T)))  # x^2 overflows for the last
@testset "accuracy: ($M, $f)" for (M, f, xs) in [
    (:Base, :asin, below_one),
    (:Base, :acos, below_one),
    (:Base, :asind, below_one),
    (:Base, :acosd, below_one),
    (:Base, :atanh, below_one),
    (:Base, :asech, T -> abs.(below_one(T))),
    (:Base, :acoth, above_one),
    (:Base, :acosh, acosh_xs),
    (:Base, :asec, above_one),
    (:Base, :acsc, above_one),
    (:Base, :asecd, above_one),
    (:Base, :acscd, above_one),
    (:Base, :tanh, T -> T.((0.5, -5, 10, -20, 30, 300))),
    (:NaNMath, :asin, below_one),
    (:NaNMath, :acos, below_one),
    (:NaNMath, :atanh, below_one),
    (:NaNMath, :acosh, acosh_xs),
    (:LogExpFunctions, :logistic, T -> T.((-40, 40))),
    (:LogExpFunctions, :log1psq, T -> (-2 * sqrt(floatmax(T)), 2 * sqrt(floatmax(T)))),
    (:LogExpFunctions, :log1mexp, T -> T.((-2e-30, -1e-12))),
    (:LogExpFunctions, :logexpm1, T -> T.((2e-30, 6.039463507942533e-8))),
]
    deriv = DiffRules.diffrule(M, f, :x)
    @eval let
        for T in (Float32, Float64), x in $xs(T)
            # `x` is exact in `BigFloat`, so this is the derivative at `x` up to ~1e-70
            expected = setprecision(BigFloat, 256) do
                let x = big(x)
                    T($deriv)
                end
            end
            @test $deriv isa T
            @test $deriv ≈ expected rtol = 8 * eps(T)
        end
    end
end

# Test `Inf` arguments of `log1mexp` and `logexpm1`
for (f, x, dx) in ((:log1mexp, -Inf, -0.0), (:logexpm1, Inf, 1.0))
    deriv = DiffRules.diffrule(:LogExpFunctions, f, :x)
    @eval begin
        let
            x = $x
            @test $deriv === $dx
        end
    end
end

# Test `Inf` and `NaN` arguments of `logaddexp` (JuliaStats/LogExpFunctions.jl#61)
derivs = DiffRules.diffrule(:LogExpFunctions, :logaddexp, :x, :y)
for xytype in [:Float32, :Float64]
    @eval begin
        let
            x = y = $xytype(-Inf)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === dy === $xytype(0.5)

            x = y = $xytype(Inf)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === dy === $xytype(0.5)

            x, y = $xytype(Inf), one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === one($xytype)
            @test dy === zero($xytype)

            x, y = $xytype(-Inf), one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === zero($xytype)
            @test dy === one($xytype)

            x, y = $xytype(NaN), one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test isnan(dx)
            @test isnan(dy)
        end
    end
end

# Test accuracy of `logaddexp` for arguments of large magnitude
@eval begin
    let
        x, y = 300.0, 301.0
        dx, dy = $(derivs[1]), $(derivs[2])
        @test dx ≈ LogExpFunctions.logistic(big(x) - big(y)) rtol=4*eps()
        @test dy ≈ LogExpFunctions.logistic(big(y) - big(x)) rtol=4*eps()
    end
end

# Test equal and infinite arguments of `logsubexp`
derivs = DiffRules.diffrule(:LogExpFunctions, :logsubexp, :x, :y)
for xytype in [:Float32, :Float64]
    @eval begin
        let
            x = y = one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === $xytype(Inf)
            @test dy === $xytype(-Inf)

            x = y = $xytype(-Inf)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === $xytype(Inf)
            @test dy === $xytype(-Inf)

            x = y = $xytype(Inf)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test isnan(dx)
            @test isnan(dy)

            x, y = $xytype(Inf), one($xytype)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === one($xytype)
            @test dy === -zero($xytype)

            x, y = one($xytype), $xytype(Inf)
            dx, dy = $(derivs[1]), $(derivs[2])
            @test dx === -zero($xytype)
            @test dy === one($xytype)
        end
    end
end

# Test accuracy of `logsubexp` for nearly equal arguments
@eval begin
    let
        for (x, y) in ((1.0, 1.0 + 1e-6), (1.0 + 1e-6, 1.0))
            dx, dy = $(derivs[1]), $(derivs[2])
            d = big(x) - big(y)
            @test dx ≈ -inv(expm1(-d)) rtol=4*eps()
            @test dy ≈ -inv(expm1(d)) rtol=4*eps()
        end
    end
end

# Test accuracy of rules that suffered from cancellation or intermediate over- or underflow
for (M, f, xs) in [
    (:Base, :asinh, (1e200, -1e300)),
    (:LogExpFunctions, :log2mexp, (-620.3223479011435,)),
]
    deriv = DiffRules.diffrule(M, f, :x)
    @eval for x in $xs
        expected = setprecision(BigFloat, 256) do
            let x = big(x)
                Float64($deriv)
            end
        end
        @test $deriv ≈ expected rtol = 8 * eps()
    end
end
derivs = DiffRules.diffrule(:Base, :atan, :x, :y)
@eval let x = 1e200, y = 2e200
    @test $(derivs[1]) ≈ 0.4e-200 rtol = 8 * eps()
    @test $(derivs[2]) ≈ -0.2e-200 rtol = 8 * eps()
end
derivs = DiffRules.diffrule(:Base, :hypot, :x, :y)
@eval let x = Inf, y = 1.0
    @test $(derivs[1]) === 1.0
    @test $(derivs[2]) === 0.0
end

end

# Higher-order derivatives (e.g., computed with nested `ForwardDiff.Dual`s) differentiate the
# expressions of the rules: they must not suffer from catastrophic cancellation or intermediate
# over- and underflow either
@testset "TestDual" begin
    for T in (Float32, Float64, BigFloat)
        x, y = T(0.7), T(1.3)
        @test derivatives(exp, (x,), (1, 1, 1)) ≈ exp(x)
        @test derivatives(sin, (x,), (1, 1)) ≈ -sin(x)
        @test derivatives(z -> z^3 - 2z, (x,), (1, 1)) ≈ 6x
        @test derivatives(z -> z^3 - 2z, (x,), (1, 1, 1)) ≈ 6
        @test derivatives((a, b) -> a * b + b / a, (x, y), (1, 2)) ≈ 1 - 1 / x^2
        @test derivatives((a, b) -> a * b + b / a, (x, y), (1, 1)) ≈ 2y / x^3
        @test derivatives(hypot, (x, y, T(2)), (1, 3)) ≈ -2x / hypot(x, y, 2)^3
    end

    # Predicates and comparisons as in ForwardDiff
    Dual = TestDual.Dual
    @test signbit(Dual(0.0, -1.0))
    @test !signbit(Dual(-0.0, 0.0))
    @test Dual(1.0, 1.0) != 1.0
    @test Dual(1.0, 0.0) == 1.0
    @test Dual(1.0, 1.0) > 1.0
    @test Dual(1.0, 1.0) >= Dual(1.0, 0.0)
    @test !iszero(Dual(0.0, 1.0))
    @test isnan(Dual(NaN, 0.0))
    @test !isinf(Dual(NaN, 0.0))
    @test isequal(Dual(NaN, 0.0), Dual(NaN, 0.0))
    @test !isequal(Dual(-0.0, 0.0), Dual(0.0, 0.0))
    @test isless(Dual(-0.0, 0.0), Dual(0.0, 0.0))
    @test isless(Dual(-0.0, 0.0), 0.0)
    @test isless(0.0, Dual(0.0, 1.0))

    # Zero partials are strong zeros (as in ForwardDiff's NaN-safe mode)
    @test isequal(sqrt(Dual(0.0, 0.0)), Dual(0.0, 0.0))
    @test isequal(Dual(Inf, 1.0) * Dual(2.0, 0.0), Dual(Inf, 2.0))
    @test isequal(Dual(1.0, 0.0) / Dual(0.0, 0.0), Dual(Inf, 0.0))
    @test derivatives((a, b) -> a * b, (Inf, 2.0), (1,)) === 2.0
end

# Points at which the evaluation of the (higher-order) derivatives with nested dual numbers
# failed previously
@testset "higher-order accuracy: ($M, $f)" for (M, f, ps) in [
    (:LogExpFunctions, :log1mexp, [(-400.0,), (-700.0,), (-800.0,), (-1e-10,)]),
    (:LogExpFunctions, :log2mexp, [(-400.0,), (-700.0,)]),
    (:LogExpFunctions, :logabstanh, [(-200.0,), (200.0,), (40.0,)]),
    (:LogExpFunctions, :logistic, [(1e-10,), (-1e-5,), (30.0,)]),
    (:LogExpFunctions, :log1pexp, [(1e-10,), (-1e-5,)]),
    (:LogExpFunctions, :log1pmx, [(700.0,), (1e10,), (-0.5,)]),
    (:LogExpFunctions, :logmxp1, [(700.0,), (1e10,), (0.5,)]),
    (:LogExpFunctions, :logsubexp, [(0.0, -400.0), (-400.0, 0.0), (0.0, 800.0), (800.0, 0.0), (1.0, 1.0 + 1e-10)]),
    (:Base, :asin, [(1e-10,), (-1e-5,), (0.5,), (1 - 1e-6,)]),
    (:Base, :acos, [(1e-10,), (-1e-5,)]),
    (:Base, :asind, [(1e-10,)]),
    (:Base, :acosd, [(1e-10,)]),
    (:Base, :atanh, [(1e-10,), (-1e-5,)]),
    (:NaNMath, :asin, [(1e-10,)]),
    (:NaNMath, :acos, [(1e-10,)]),
    (:NaNMath, :atanh, [(1e-10,)]),
    (:Base, :asec, [(1e90,), (-1e80,), (1 + 1e-6,), (-1 - 1e-9,)]),
    (:Base, :acsc, [(1e90,)]),
    (:Base, :asecd, [(1e90,)]),
    (:Base, :acscd, [(1e90,)]),
    (:Base, :acoth, [(1e90,), (-1e80,), (1 + 1e-6,)]),
    (:Base, :atan, [(1e90,), (-1e80,), (1e-10,)]),
    (:Base, :acot, [(1e90,)]),
    (:Base, :atand, [(1e90,)]),
    (:Base, :acotd, [(1e90,)]),
    (:Base, :acsch, [(1e90,), (1e-10,)]),
    (:Base, :asinh, [(1e90,), (1e200,), (1e-10,)]),
    (:Base, :hypot, [(1.0, 1e-8), (1e-8, 1.0), (-1.0, 1e-8), (1e200, 1e200), (1e-200, 2e-200)]),
    (:Base, :hypot, [(1.0, 1e-8, 2e-8), (1e-8, -1.0, 1e-9), (1e200, 1e200, 1e200)]),
    (:Base, :atan, [(1e200, 1e200), (-1e100, 1.0), (1.0, 1e100)]),
]
    n = length(first(ps))
    args = ntuple(i -> Symbol(:x, i), n)
    exs = n == 1 ? (DiffRules.diffrule(M, f, args...),) : DiffRules.diffrule(M, f, args...)
    for ex in exs
        @eval let g = ($(args...),) -> $ex
            for T in (Float32, Float64), p in $ps, order in 1:3, dims in Iterators.product(ntuple(_ -> 1:$n, order - 1)...)
                issorted(dims) || continue
                all(isfinite, T.(p)) || continue
                # `p` is exact in `BigFloat`, so this is the derivative at `p` up to ~1e-140
                expected = setprecision(BigFloat, 512) do
                    T(derivatives(g, big.(T.(p)), dims))
                end
                # Skip results that are not representable as normal numbers in `T`
                (isfinite(expected) && !iszero(expected) && !issubnormal(expected)) || continue
                @test derivatives(g, T.(p), dims) ≈ expected rtol = 64 * eps(T)
            end
        end
    end
end

    @testset "diffrules" begin
        rules = @test_deprecated(DiffRules.diffrules())
        @test Set(M for (M, _, _) in rules) == Set((:Base, :SpecialFunctions, :NaNMath))

        rules = DiffRules.diffrules(; filter_modules=nothing)
        @test Set(M for (M, _, _) in rules) == Set((:Base, :SpecialFunctions, :NaNMath, :LogExpFunctions))

        rules = DiffRules.diffrules(; filter_modules=(:Base, :LogExpFunctions))
        @test Set(M for (M, _, _) in rules) == Set((:Base, :LogExpFunctions))
    end
end

# Test ifelse separately as first argument is boolean
#=
@test DiffRules.hasdiffrule(:Base, :ifelse, 3)
derivs = DiffRules.diffrule(:Base, :ifelse, :foo, :bar, :goo)
for cond in [true, false]
    @eval begin
        foo = $cond
        bar, gee = randn(2)
        dx, dy, dz = $(derivs[1]), $(derivs[2]), $(derivs[3])
        @test isapprox(dy, finitediff(y -> ifelse(foo, y, goo), bar), rtol=0.05)
        @test isapprox(dz, finitediff(z -> ifelse(foo, bar, z), goo), rtol=0.05)
    end
end
=#
