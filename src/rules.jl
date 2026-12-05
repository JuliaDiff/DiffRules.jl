################
# General Math #
################

# unary #
#-------#

@define_diffrule Base.:+(x)                   = :(   1                                 )
@define_diffrule Base.:-(x)                   = :(  -1                                 )
@define_diffrule Base.sqrt(x)                 = :(  inv(2 * sqrt($x))                  )
@define_diffrule Base.cbrt(x)                 = :(  inv(3 * cbrt($x)^2)                )
@define_diffrule Base.abs2(x)                 = :(  $x + $x                            )
@define_diffrule Base.inv(x)                  = :( -abs2(inv($x))                      )
@define_diffrule Base.log(x)                  = :(  inv($x)                            )
@define_diffrule Base.log10(x)                = :(  inv($logten * $x)      )
@define_diffrule Base.log2(x)                 = :(  inv($logtwo * $x)      )
@define_diffrule Base.log1p(x)                = :(  inv($x + 1)                        )
@define_diffrule Base.exp(x)                  = :(  exp($x)                            )
@define_diffrule Base.exp2(x)                 = :(  exp2($x) * $logtwo     )
@define_diffrule Base.exp10(x)                = :(  exp10($x) * $logten    )
@define_diffrule Base.expm1(x)                = :(  exp($x)                            )
@define_diffrule Base.sin(x)                  = :(  cos($x)                            )
@define_diffrule Base.cos(x)                  = :( -sin($x)                            )
@define_diffrule Base.tan(x)                  = :(  1 + tan($x)^2                      )
@define_diffrule Base.sec(x)                  = :(  sec($x) * tan($x)                  )
@define_diffrule Base.csc(x)                  = :( -csc($x) * cot($x)                  )
@define_diffrule Base.cot(x)                  = :( -(1 + cot($x)^2)                    )
@define_diffrule Base.sind(x)                 = :(  deg2rad(cosd($x))  )
@define_diffrule Base.cosd(x)                 = :( - deg2rad(sind($x))   )
@define_diffrule Base.tand(x)                 = :(  deg2rad(1 + tand($x)^2)  )
@define_diffrule Base.secd(x)                 = :(  deg2rad(secd($x) * tand($x))  )
@define_diffrule Base.cscd(x)                 = :( - deg2rad(cscd($x) * cotd($x))  )
@define_diffrule Base.cotd(x)                 = :( - deg2rad(1 + cotd($x)^2)  )
@define_diffrule Base.sinpi(x)                = :(  π * cospi($x)                      )
@define_diffrule Base.cospi(x)                = :( -(π * sinpi($x))                    )
@define_diffrule Base.asin(x)                 = :(  inv(sqrt($(_1mx²(x))))              )
@define_diffrule Base.acos(x)                 = :( -inv(sqrt($(_1mx²(x))))              )
# `one(x)` instead of `1`: `hypot(1, 1f0) isa Float64` on Julia < 1.12
@define_diffrule Base.atan(x)                 = :(  abs2(inv(hypot(one($x), $x))) )
@define_diffrule Base.asec(x)                 = :(  $(_inv_x_sqrt_x²m1(x))             )
@define_diffrule Base.acsc(x)                 = :( -$(_inv_x_sqrt_x²m1(x))             )
@define_diffrule Base.acot(x)                 = :( -abs2(inv(hypot(one($x), $x))) )
@define_diffrule Base.asind(x)                = :(  inv(deg2rad(sqrt($(_1mx²(x)))))  )
@define_diffrule Base.acosd(x)                = :(  -inv(deg2rad(sqrt($(_1mx²(x)))))  )
@define_diffrule Base.atand(x)                = :(  rad2deg(abs2(inv(hypot(one($x), $x)))) )
@define_diffrule Base.asecd(x)                = :(  rad2deg($(_inv_x_sqrt_x²m1(x)))  )
@define_diffrule Base.acscd(x)                = :(  -rad2deg($(_inv_x_sqrt_x²m1(x)))  )
@define_diffrule Base.acotd(x)                = :(  -rad2deg(abs2(inv(hypot(one($x), $x)))) )
@define_diffrule Base.sinh(x)                 = :(  cosh($x)                           )
@define_diffrule Base.cosh(x)                 = :(  sinh($x)                           )
@define_diffrule Base.tanh(x)                 = :(  sech($x)^2                         )
@define_diffrule Base.sech(x)                 = :( -tanh($x) * sech($x)                )
@define_diffrule Base.csch(x)                 = :( -coth($x) * csch($x)                )
@define_diffrule Base.coth(x)                 = :( -(csch($x)^2)                       )
@define_diffrule Base.asinh(x)                = :(  inv(hypot($x, one($x))) )
@define_diffrule Base.acosh(x)                = :(  inv(sqrt($x - 1) * sqrt($x + 1))     )
@define_diffrule Base.atanh(x)                = :(  inv($(_1mx²(x)))                    )
@define_diffrule Base.asech(x)                = :( -inv($x * sqrt($(_1mx²(x))))         )
@define_diffrule Base.acsch(x)                = :( -inv(abs($x)) * inv(hypot(one($x), $x)) )
# `|x| > 1`: avoid underflow of `inv((1 - x) * (1 + x))^2` in higher-order derivatives
@define_diffrule Base.acoth(x)                = :(  inv(1 - $x) * inv(1 + $x)          )
@define_diffrule Base.sinc(x)                 = :(  cosc($x)                           )
@define_diffrule Base.deg2rad(x)              = :(   deg2rad(one($x))  )
@define_diffrule Base.mod2pi(x)               = :(  isinteger($x / $twoπ) ? oftype(float($x), NaN) : one(float($x)) )
@define_diffrule Base.rad2deg(x)              = :(  rad2deg(one($x))  )
@define_diffrule SpecialFunctions.gamma(x) =
    :(  SpecialFunctions.digamma($x) * SpecialFunctions.gamma($x)  )
@define_diffrule SpecialFunctions.loggamma(x) =
    :(  SpecialFunctions.digamma($x)  )

@define_diffrule Base.abs(x)                  = :( $(_abs_deriv)($x)            )

# We provide this hook for special number types like `Interval`
# that need their own special definition of `abs`.
_abs_deriv(x) = signbit(x) ? -one(x) : one(x)

# Higher-order derivatives (e.g., computed with nested forward-mode AD) differentiate the
# expressions of the rules. The following helpers construct expressions that are numerically
# stable when evaluated *and* differentiated.
# They branch with `ifelse` instead of `?:` and `&&` to support symbolic arguments (e.g.,
# Symbolics.jl), for which comparisons do not return a `Bool`.

# `1 - x^2`, avoiding catastrophic cancellation near `|x| = 1` in `1 - x^2` and near `x = 0` in
# the derivative of `(1 - x) * (1 + x)`, i.e., `(1 - x) - (1 + x)`
# (`fma(-x, x, 1)` would be exact but `fma` is not defined for all `Real`s)
_1mx²(x) = :(ifelse(abs($x) < 0.5, 1 - $x^2, (1 - $x) * (1 + $x)))

# `inv(abs(x) * sqrt(x^2 - 1))` for `|x| > 1`, avoiding over- and underflow of intermediate
# values of the order of `x^2` and `inv(x^4)` in higher-order derivatives
_inv_x_sqrt_x²m1(x) = :(inv(abs($x)) * inv(sqrt(abs($x) - 1) * sqrt(abs($x) + 1)))

# `xs[i] / hypot(xs...)`, computed by rescaling with the argument of largest magnitude to avoid
# over- and underflow and catastrophic cancellation in its derivatives
function _hypot_partial(xs::Tuple, i::Int)
    n = length(xs)
    xi = xs[i]
    ex = nothing
    for j in n:-1:1
        xj = xs[j]
        scaled = ntuple(k -> k == j ? :(one($xj)) : :($(xs[k]) / $xj), n)
        ex_j = if j == i
            # avoid differentiating `sign(xi)`
            :(ifelse($xi > 0, inv(hypot($(scaled...))), -inv(hypot($(scaled...)))))
        else
            :(($xi / abs($xj)) / hypot($(scaled...)))
        end
        ex = if ex === nothing
            ex_j
        else
            # `xs[j]` is of largest magnitude if it is not smaller than all subsequent arguments
            # (all previous arguments are smaller than at least one subsequent argument)
            cond = foldr((a, b) -> :($a & $b), ntuple(k -> :(abs($xj) >= abs($(xs[j + k]))), n - j))
            :(ifelse($cond, $ex_j, $ex))
        end
    end
    return ex
end

# binary #
#--------#

@define_diffrule Base.:+(x, y) = :( one($x)            ), :(  one($y)           )
@define_diffrule Base.:-(x, y) = :( one($x)            ), :( -one($y)           )
@define_diffrule Base.:*(x, y) = :( $y                 ), :(  $x                )
@define_diffrule Base.:/(x, y) = :( one($x) / $y       ), :( -($x / $y / $y)    )
@define_diffrule Base.:\(x, y) = :( -($y / $x / $x)    ), :( one($y) / ($x)     )
@define_diffrule Base.:^(x, y) = :( $y * ($x^($y - 1)) ), :( ($x isa Real && $x<=0) ? Base.oftype(float($x), NaN) : ($x^$y)*log($x) )

@define_diffrule Base.atan(x, y)    = :( $y / hypot($x, $y) / hypot($x, $y)                     ), :( -($x / hypot($x, $y) / hypot($x, $y))                                   )
@define_diffrule Base.hypot(x, y)  = _hypot_partial((x, y), 1), _hypot_partial((x, y), 2)
@define_diffrule Base.log(b, x)    = :( log($x) * inv(-log($b)^2 * $b)                          ), :( inv($x) / log($b)                                                       )
@define_diffrule Base.ldexp(x, y)  = :( oftype($x, exp2($y))                                                ), :NaN

@define_diffrule Base.mod(x, y)    = :( z = $x / $y; ifelse(isinteger(z), oftype(float(z), NaN), one(float(z))) ), :(  z = $x / $y; ifelse(isinteger(z), oftype(float(z), NaN), -floor(float(z))) )
@define_diffrule Base.rem(x, y)    = :( z = $x / $y; ifelse(isinteger(z), oftype(float(z), NaN), one(float(z))) ), :(  z = $x / $y; ifelse(isinteger(z), oftype(float(z), NaN), -trunc(float(z))) )
@define_diffrule Base.rem2pi(x, r) = :( 1                                                       ), :NaN
@define_diffrule Base.max(x, y)    = :( $x > $y ), :( !($x > $y) )
@define_diffrule Base.min(x, y)    = :( !($x > $y) ), :( $x > $y )

# trinary #
#---------#

@define_diffrule Base.hypot(x, y, z) = _hypot_partial((x, y, z), 1), _hypot_partial((x, y, z), 2), _hypot_partial((x, y, z), 3)

#=

@define_diffrule Base.muladd(x, y, z) = :($y), :($x), :(one($z))
@define_diffrule Base.fma(x, y, z)    = :($y), :($x), :(one($z))

@define_diffrule Base.ifelse(p, x, y) = false, :($p), :(!$p)

=#

####################
# SpecialFunctions #
####################

# unary #
#-------#

@define_diffrule SpecialFunctions.erf(x)         = :(  2 * ($invsqrtπ * exp(-$x^2))       )
@define_diffrule SpecialFunctions.erfinv(x)      =
    :(  ($sqrtπ * exp(SpecialFunctions.erfinv($x)^2)) / 2  )
@define_diffrule SpecialFunctions.erfc(x)        = :( -($invsqrtπ * exp(-$x^2) * 2)       )
@define_diffrule SpecialFunctions.logerfc(x)     =
    :( - 2 * ($invsqrtπ * exp(- $x^2 - SpecialFunctions.logerfc($x))) )

@define_diffrule SpecialFunctions.erfcinv(x)     =
    :( -($sqrtπ * exp(SpecialFunctions.erfcinv($x)^2)) / 2  )
@define_diffrule SpecialFunctions.erfi(x)        = :(  $invsqrtπ * exp($x^2) * 2        )
@define_diffrule SpecialFunctions.erfcx(x)       =
    :(  2 * (($x * SpecialFunctions.erfcx($x)) - $invsqrtπ)  )
@define_diffrule SpecialFunctions.logerfcx(x) =
    :(  2 * ($x - inv(SpecialFunctions.erfcx($x) * $sqrtπ))  )

@define_diffrule SpecialFunctions.dawson(x)      =
    :(  1 - (2 * $x * SpecialFunctions.dawson($x))  )
@define_diffrule SpecialFunctions.digamma(x) =
    :(  SpecialFunctions.trigamma($x)  )
@define_diffrule SpecialFunctions.invdigamma(x)  =
    :(  inv(SpecialFunctions.trigamma(SpecialFunctions.invdigamma($x)))  )
@define_diffrule SpecialFunctions.trigamma(x)    =
    :(  SpecialFunctions.polygamma(2, $x)  )

# derivatives for `airybix` and `airybiprimex` are only correct for real inputs
# `airyaix` and `airyaiprimex` are only defined for positive real inputs
# `airybix` and `airybiprimex` are unscaled for negative real inputs
@define_diffrule SpecialFunctions.airyai(x)      =
    :(  SpecialFunctions.airyaiprime($x)  )
@define_diffrule SpecialFunctions.airyaiprime(x) =
    :(  $x * SpecialFunctions.airyai($x)  )
@define_diffrule SpecialFunctions.airyaix(x)     =
    :(  SpecialFunctions.airyaiprimex($x) + sqrt($x) * SpecialFunctions.airyaix($x)  )
@define_diffrule SpecialFunctions.airyaiprimex(x) =
    :(  $x * SpecialFunctions.airyaix($x) + sqrt($x) * SpecialFunctions.airyaiprimex($x)  )
@define_diffrule SpecialFunctions.airybi(x)      =
    :(  SpecialFunctions.airybiprime($x)  )
@define_diffrule SpecialFunctions.airybiprime(x) =
    :(  $x * SpecialFunctions.airybi($x)  )
@define_diffrule SpecialFunctions.airybix(x)     =
    :(  if $x > zero($x)
            SpecialFunctions.airybiprimex($x) - sqrt($x) * SpecialFunctions.airybix($x)
        else
            SpecialFunctions.airybiprimex($x)
        end  )
@define_diffrule SpecialFunctions.airybiprimex(x) =
    :(  if $x > zero($x)
            $x * SpecialFunctions.airybix($x) - sqrt($x) * SpecialFunctions.airybiprimex($x)
        else
            $x * SpecialFunctions.airybix($x)
        end  )

@define_diffrule SpecialFunctions.besselj0(x)    =
    :( -SpecialFunctions.besselj1($x)  )
@define_diffrule SpecialFunctions.besselj1(x)    =
    :(  (SpecialFunctions.besselj0($x) - SpecialFunctions.besselj(2, $x)) / 2  )
@define_diffrule SpecialFunctions.bessely0(x)    =
    :( -SpecialFunctions.bessely1($x)  )
@define_diffrule SpecialFunctions.bessely1(x)    =
    :(  (SpecialFunctions.bessely0($x) - SpecialFunctions.bessely(2, $x)) / 2 )

@define_diffrule SpecialFunctions.sinint(x) = :( sinc($x / π) )
@define_diffrule SpecialFunctions.cosint(x) = :( cos($x) / $x )

@define_diffrule SpecialFunctions.ellipk(m) =
    :( (SpecialFunctions.ellipe($m) / (1 - $m) - SpecialFunctions.ellipk($m)) / (2 * $m) )
@define_diffrule SpecialFunctions.ellipe(m) =
    :( (SpecialFunctions.ellipe($m) - SpecialFunctions.ellipk($m)) / (2 * $m) )

@define_diffrule SpecialFunctions.expint(x)    = :( -exp(-$x) / $x )

# TODO:
#
# eta
# zeta

# binary #
#--------#

@define_diffrule SpecialFunctions.erf(x, y) =
    :(  -2 * ($invsqrtπ * exp(-$x^2))  ), :(  2 * ($invsqrtπ * exp(-$y^2))  )

# derivatives with respect to the order `ν` exist but are not implemented
# (analogously to the ChainRules definitions in SpecialFunctions)

# derivatives for `besselix`, `besseljx` and `besselyx` are only correct for real inputs
# see https://github.com/JuliaMath/SpecialFunctions.jl/blob/master/src/chainrules.jl
# for forward-mode and reverse-mode derivatives for complex inputs

@define_diffrule SpecialFunctions.besselj(ν, x)   =
    :NaN, :(  (SpecialFunctions.besselj($ν - 1, $x) - SpecialFunctions.besselj($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besseljx(ν, x)  =
    :NaN, :(  (SpecialFunctions.besseljx($ν - 1, $x) - SpecialFunctions.besseljx($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besseli(ν, x)   =
    :NaN, :(  (SpecialFunctions.besseli($ν - 1, $x) + SpecialFunctions.besseli($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besselix(ν, x)  =
    :NaN, :(  (SpecialFunctions.besselix($ν - 1, $x) + SpecialFunctions.besselix($ν + 1, $x)) / 2 - sign($x) * SpecialFunctions.besselix($ν, $x)  )
@define_diffrule SpecialFunctions.bessely(ν, x)   =
    :NaN, :(  (SpecialFunctions.bessely($ν - 1, $x) - SpecialFunctions.bessely($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besselyx(ν, x)  =
    :NaN, :(  (SpecialFunctions.besselyx($ν - 1, $x) - SpecialFunctions.besselyx($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besselk(ν, x)   =
    :NaN, :( -(SpecialFunctions.besselk($ν - 1, $x) + SpecialFunctions.besselk($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besselkx(ν, x)  =
    :NaN, :( -(SpecialFunctions.besselkx($ν - 1, $x) + SpecialFunctions.besselkx($ν + 1, $x)) / 2 + SpecialFunctions.besselkx($ν, $x)  )
@define_diffrule SpecialFunctions.besselh(ν, x)   =
    :NaN, :(  (SpecialFunctions.besselh($ν - 1, $x) - SpecialFunctions.besselh($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.besselhx(ν, x) =
    :NaN, :(  (SpecialFunctions.besselhx($ν - 1, $x) - SpecialFunctions.besselhx($ν + 1, $x)) / 2 - im * SpecialFunctions.besselhx($ν, $x)  )
@define_diffrule SpecialFunctions.hankelh1(ν, x)  =
    :NaN, :(  (SpecialFunctions.hankelh1($ν - 1, $x) - SpecialFunctions.hankelh1($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.hankelh1x(ν, x) =
    :NaN, :(  (SpecialFunctions.hankelh1x($ν - 1, $x) - SpecialFunctions.hankelh1x($ν + 1, $x)) / 2 - im * SpecialFunctions.hankelh1x($ν, $x)  )
@define_diffrule SpecialFunctions.hankelh2(ν, x)  =
    :NaN, :(  (SpecialFunctions.hankelh2($ν - 1, $x) - SpecialFunctions.hankelh2($ν + 1, $x)) / 2  )
@define_diffrule SpecialFunctions.hankelh2x(ν, x) =
    :NaN, :(  (SpecialFunctions.hankelh2x($ν - 1, $x) - SpecialFunctions.hankelh2x($ν + 1, $x)) / 2 + im * SpecialFunctions.hankelh2x($ν, $x)  )

@define_diffrule SpecialFunctions.polygamma(m, x) =
    :NaN, :(  SpecialFunctions.polygamma($m + 1, $x)  )

@define_diffrule SpecialFunctions.beta(a, b)      =
    :( SpecialFunctions.beta($a, $b)*(SpecialFunctions.digamma($a) - SpecialFunctions.digamma($a + $b)) ), :(  SpecialFunctions.beta($a, $b)*(SpecialFunctions.digamma($b) - SpecialFunctions.digamma($a + $b))     )
@define_diffrule SpecialFunctions.logbeta(a, b)   =
    :( SpecialFunctions.digamma($a) - SpecialFunctions.digamma($a + $b)  ), :(  SpecialFunctions.digamma($b) - SpecialFunctions.digamma($a + $b)  )

# derivative wrt to `ν` is not implemented
@define_diffrule SpecialFunctions.expint(ν, x)    = 
    :NaN, :( -SpecialFunctions.expint($ν - 1, $x) )

# derivative wrt to `s` is not implemented
@define_diffrule SpecialFunctions.zeta(s, z)      =
    :NaN, :( - $s * SpecialFunctions.zeta($s + 1, $z)  )

# ternary #
#---------#

# TODO:
#
# besselh
# besselhx

###########
# NaNMath #
###########

# unary #
#-------#

@define_diffrule NaNMath.sqrt(x)   = :(  inv(2 * NaNMath.sqrt($x))                  )
@define_diffrule NaNMath.sin(x)    = :(  NaNMath.cos($x)                            )
@define_diffrule NaNMath.cos(x)    = :( -NaNMath.sin($x)                            )
@define_diffrule NaNMath.tan(x)    = :(  1 + NaNMath.pow(NaNMath.tan($x), 2)        )
@define_diffrule NaNMath.asin(x)   = :(  inv(NaNMath.sqrt($(_1mx²(x))))  )
@define_diffrule NaNMath.acos(x)   = :(  -inv(NaNMath.sqrt($(_1mx²(x)))) )
@define_diffrule NaNMath.acosh(x)  = :(  inv(NaNMath.sqrt($x - 1) * NaNMath.sqrt($x + 1)) )
@define_diffrule NaNMath.atanh(x)  = :(  inv($(_1mx²(x)))                        )
@define_diffrule NaNMath.log(x)    = :(  inv($x)                                    )
@define_diffrule NaNMath.log2(x)   = :(  inv($logtwo * $x)                          )
@define_diffrule NaNMath.log10(x)  = :(  inv($logten * $x)                          )
@define_diffrule NaNMath.log1p(x)  = :(  inv($x + 1)                                )
@define_diffrule NaNMath.lgamma(x) = :(  SpecialFunctions.digamma($x)               )


# binary #
#--------#

@define_diffrule NaNMath.pow(x, y) = :( $y * NaNMath.pow($x, ($y - 1)) ), :( NaNMath.pow($x, $y) * NaNMath.log($x) )
@define_diffrule NaNMath.max(x, y) = :(ifelse(($y > $x) | (signbit($y) < signbit($x)), ifelse(isnan($y), one($x), zero($x)), ifelse(isnan($x), zero($x), one($x)))),
                                     :(ifelse(($y > $x) | (signbit($y) < signbit($x)), ifelse(isnan($y), zero($y), one($y)), ifelse(isnan($x), one($y), zero($y))))
@define_diffrule NaNMath.min(x, y) = :(ifelse(($y < $x) | (signbit($y) > signbit($x)), ifelse(isnan($y), one($x), zero($x)), ifelse(isnan($x), zero($x), one($x)))),
                                     :(ifelse(($y < $x) | (signbit($y) > signbit($x)), ifelse(isnan($y), zero($y), one($y)), ifelse(isnan($x), one($x), zero($x))))

###################
# LogExpFunctions #
###################

# unary
@define_diffrule LogExpFunctions.xlogx(x) = :(1 + log($x))
# logistic(x) * logistic(-x), avoiding cancellation in `1 - logistic(x)` and, in the
# derivative of `e / (1 + e)^2` with `e = exp(-|x|)`, near `x = 0`
@define_diffrule LogExpFunctions.logistic(x) = :(abs2(sech($x / 2)) / 4)
@define_diffrule LogExpFunctions.logit(x) = :(inv($x * (1 - $x)))
# avoid overflow of `x^2`
@define_diffrule LogExpFunctions.log1psq(x) = :(abs($x) < 1 ? 2 * $x / (1 + $x^2) : 2 / ($x + inv($x)))
@define_diffrule LogExpFunctions.log1pexp(x) = :(LogExpFunctions.logistic($x))
# avoid over- and underflow of `inv(expm1(-x))^2` in higher-order derivatives
@define_diffrule LogExpFunctions.log1mexp(x) = :(exp($x) / expm1($x))
@define_diffrule LogExpFunctions.log2mexp(x) = :(-exp($x) / (1 - expm1($x)))
@define_diffrule LogExpFunctions.logexpm1(x) = :(-inv(expm1(-$x)))
# avoid catastrophic cancellation in the derivatives for large `x`
@define_diffrule LogExpFunctions.log1pmx(x) = :($x < 1 ? -$x / (1 + $x) : inv(1 + $x) - 1)
@define_diffrule LogExpFunctions.logmxp1(x) = :($x < 2 ? (1 - $x) / $x : inv($x) - 1)
@define_diffrule LogExpFunctions.logcosh(x) = :(tanh($x))
@define_diffrule LogExpFunctions.logabssinh(x) = :(coth($x))
@define_diffrule LogExpFunctions.logabstanh(x) = :(2 * csch(2 * $x))
@define_diffrule LogExpFunctions.loglogistic(x) = :(LogExpFunctions.logistic(-$x))
@define_diffrule LogExpFunctions.log1mlogistic(x) = :(-LogExpFunctions.logistic($x))
@define_diffrule LogExpFunctions.logitexp(x) = :(-inv(expm1($x)))
@define_diffrule LogExpFunctions.logit1mexp(x) = :(inv(expm1($x)))

# binary
@define_diffrule LogExpFunctions.xlogy(x, y) =
    :(log($y)),
    :(z = $x / $y; iszero($x) && !isnan($y) ? zero(z) : z)
# `x - y` is `NaN` if `x == y == ±Inf`
@define_diffrule LogExpFunctions.logaddexp(x, y) =
    :(LogExpFunctions.logistic($x == $y && isinf($x) ? zero($x - $y) : $x - $y)),
    :(LogExpFunctions.logistic($x == $y && isinf($x) ? zero($x - $y) : $y - $x))
# `x - y` is `NaN` if `x == y == -Inf`
# Use `-inv(expm1(-z)) = exp(z) / expm1(z)` where it avoids over- and underflow of `inv(expm1(-z))^2`
# in higher-order derivatives
@define_diffrule LogExpFunctions.logsubexp(x, y) =
    :(let z = $x == $y == -Inf ? zero($x - $y) : $x - $y; z > 0 ? -inv(expm1(-z)) : exp(z) / expm1(z) end),
    :(let z = $x == $y == -Inf ? zero($x - $y) : $x - $y; z < 0 ? -inv(expm1(z)) : exp(-z) / expm1(-z) end)
@define_diffrule LogExpFunctions.xlog1py(x, y) =
    :(log1p($y)),
    :(z = $x / (1 + $y); iszero($x) && !isnan($y) ? zero(z) : z)
