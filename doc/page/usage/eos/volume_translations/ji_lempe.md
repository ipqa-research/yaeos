---
title: Ji–Lempe temperature-dependent translation
---

[TOC]

## Purpose and inputs

[[JiLempeVolumeTranslation]] applies equations (9)–(10) of Ji and Lempe [1]
to a configured [[CubicEoS]]. The correlation was fitted to SRK; using another
cubic evaluates that cubic's own alpha function, rather than reproducing
the original SRK fit.

The constructor is `JiLempeVolumeTranslation(base, vc, eta, gamma)`.
Each array has one entry per component, in the base model's component order:

* `vc`: experimental critical **molar** volumes [L/mol].
* `eta`: nonnegative dimensionless parameters.
* `gamma`: positive dimensionless exponents.

The caller supplies an initialized cubic and matching, valid arrays. The
constructor copies the base model and evaluates its volume for one mole of
each pure component at its stored \(T_{c,i},P_{c,i}\), using the stable root:

\[
c_{c,i}=v_{\mathrm{base},i}(T_{c,i},P_{c,i})-v_{c,i}.
\]

This uses the actual base volume solver, not a fixed SRK critical
compressibility factor. Identifying this state with the base critical point
assumes the cubic is calibrated to its stored critical properties.

## Calling the model

The following fragment assumes `base`, `vc`, `eta`, `gamma`, `n` and `T`
have already been defined. Parameters should be fitted for the chosen EOS.

```fortran
use yaeos, only: pr, JiLempeVolumeTranslation

type(JiLempeVolumeTranslation) :: model
real(pr) :: C
real(pr) :: CT
real(pr) :: CT2

model = JiLempeVolumeTranslation(base, vc, eta, gamma)
call model%translation(n, T, C, CT=CT, CT2=CT2)
```

`C`, `CT` and `CT2` are extensive quantities in L, L/K and L/K².
Positive `C` reduces the physical volume relative to the base EOS.

## Isotherm crossover and physical consistency

As with the [linear temperature-dependent translation](linear.html),
temperature dependence can lead to crossing pressure–volume isotherms.
For a pure fluid at fixed pressure,

\[
\left(\frac{\partial v_{\rm tr}}{\partial T}\right)_P
=\left(\frac{\partial v_{\rm base}}{\partial T}\right)_P-\frac{dc}{dT}.
\]

The no-crossover criterion discussed by Shi and Li [2] requires this
derivative to remain positive in the single-phase range of interest.
Ji–Lempe's slope varies with temperature, so it must be compared with the
base EOS over that range; fitting densities alone does not establish this
condition. Positive base and translated volumes are also required.

This pure-fluid criterion is not a guarantee of all physical properties,
nor does it establish mixture behavior. Near a cusp, the derivative may
not exist; the following analysis identifies the relevant gamma ranges.

## Equations and temperature derivatives

### The pure-component correlation

We first consider one pure component and omit its component index.
Following equations (9) and (10) of the paper:

\[
c(T)=c_c\,\beta(T_r).
\]

\[
\beta(T_r)=
\frac{0.35}{0.35+\eta|\alpha(T_r)-T_r|^\gamma}.
\]

Here the reduced temperature is

\[
T_r=\frac{T}{T_c}.
\]

The parameters \(c_c\), \(\eta\), \(\gamma\) and \(T_c\) are constant
when differentiating with respect to temperature. The function \(\alpha\)
is the alpha function of the base cubic.

### First derivative

We start by differentiating with respect to **reduced temperature**.
In the following expressions, \(\alpha'\) and \(\alpha''\) denote
derivatives with respect to \(T_r\).

Away from a point where \(\alpha(T_r)=T_r\), the derivative of the
absolute value is

\[
\frac{d|\alpha(T_r)-T_r|}{dT_r}
=\operatorname{sgn}[\alpha(T_r)-T_r]\,(\alpha'(T_r)-1).
\]

The sign function is +1 for a positive argument and -1 for a negative
argument. It accounts for the change of slope introduced by the absolute
value. Applying the power rule gives

\[
\frac{d|\alpha(T_r)-T_r|^\gamma}{dT_r}
=\gamma|\alpha(T_r)-T_r|^{\gamma-1}
\operatorname{sgn}[\alpha(T_r)-T_r]\,(\alpha'(T_r)-1).
\]

The numerator of \(\beta\) is constant. Differentiating its reciprocal
denominator therefore gives a minus sign and a squared denominator:

\[
\frac{d\beta}{dT_r}
=-\frac{
0.35\,\eta\gamma|\alpha(T_r)-T_r|^{\gamma-1}
\operatorname{sgn}[\alpha(T_r)-T_r]\,(\alpha'(T_r)-1)}
{\left[0.35+\eta|\alpha(T_r)-T_r|^\gamma\right]^2}.
\]

To obtain the derivative with respect to temperature in kelvin, use

\[
\frac{dT_r}{dT}=\frac{1}{T_c}.
\]

Thus the first derivative of the molar shift is

\[
\boxed{\frac{dc}{dT}=\frac{c_c}{T_c}\frac{d\beta}{dT_r}}.
\]

### Second derivative

First differentiate the absolute-value power a second time. On either
side of its zero the sign is constant, and its square is one. There are
two contributions: differentiating the power, and differentiating
\(\alpha'-1\):

\[
\begin{aligned}
\frac{d^2|\alpha(T_r)-T_r|^\gamma}{dT_r^2}
={}&\gamma(\gamma-1)|\alpha(T_r)-T_r|^{\gamma-2}
       (\alpha'(T_r)-1)^2\\
&+\gamma|\alpha(T_r)-T_r|^{\gamma-1}
       \operatorname{sgn}[\alpha(T_r)-T_r]\,\alpha''(T_r).
\end{aligned}
\]

Now differentiate the expression for \(d\beta/dT_r\). Differentiating
the squared reciprocal denominator gives the positive term below;
differentiating the numerator gives the two negative terms:

\[
\begin{aligned}
\frac{d^2\beta}{dT_r^2}
={}&
\frac{0.70\,\eta^2\gamma^2
|\alpha(T_r)-T_r|^{2\gamma-2}(\alpha'(T_r)-1)^2}
{\left[0.35+\eta|\alpha(T_r)-T_r|^\gamma\right]^3}\\[1ex]
&-\frac{0.35\,\eta\gamma(\gamma-1)
|\alpha(T_r)-T_r|^{\gamma-2}(\alpha'(T_r)-1)^2}
{\left[0.35+\eta|\alpha(T_r)-T_r|^\gamma\right]^2}\\[1ex]
&-\frac{0.35\,\eta\gamma
|\alpha(T_r)-T_r|^{\gamma-1}
\operatorname{sgn}[\alpha(T_r)-T_r]\,\alpha''(T_r)}
{\left[0.35+\eta|\alpha(T_r)-T_r|^\gamma\right]^2}.
\end{aligned}
\]

The factor 0.70 is \(2\times0.35\). Since \(T_c\) is constant, converting
the second derivative to kelvin introduces a second factor \(1/T_c\):

\[
\boxed{\frac{d^2c}{dT^2}=\frac{c_c}{T_c^2}\frac{d^2\beta}{dT_r^2}}.
\]

### From the pure-component shifts to the mixture displacement

Restore the component index. Each component has its own \(T_{c,i}\),
alpha function and translation parameters. The total displacement is

\[
C(\mathbf n,T)=\sum_i n_i c_i(T).
\]

At fixed amounts, differentiation passes through the sum:

\[
C_T=\sum_i n_i\frac{dc_i}{dT}.
\]

\[
C_{TT}=\sum_i n_i\frac{d^2c_i}{dT^2}.
\]

At fixed temperature, the molar shifts do not depend on the amounts.
The amount derivative is therefore simply the component shift:

\[
C_{n_i}=c_i(T).
\]

Differentiating that result with respect to temperature gives

\[
C_{Tn_i}=\frac{dc_i}{dT}.
\]

Differentiating instead with respect to another amount gives zero:

\[
C_{n_in_j}=0.
\]

## What happens at the critical temperature?

For a normalized alpha function, \(\alpha(1)=1\). At \(T=T_c\),
the argument of the absolute value is therefore zero. The shift itself
has an unambiguous value:

\[
\beta(1)=\frac{0.35}{0.35}=1.
\]

\[
c(T_c)=c_c.
\]

To decide whether its derivatives exist, we must examine how the function
approaches that point from **both** lower and higher temperatures. A
derivative is a common limiting slope from the two sides, not merely a
value obtained by substituting \(T=T_c\) into an off-critical formula.

### 1. Describe the function very close to the critical point

Let the small temperature departure, in kelvin, be

\[
h=T-T_c.
\]

Assume the alpha function is smooth and its slope at \(T_r=1\) is not 1.
The first-order Taylor approximation is

\[
\alpha\left(1+\frac{h}{T_c}\right)
\simeq 1+\alpha'(1)\frac{h}{T_c}.
\]

Subtract the reduced temperature \(1+h/T_c\):

\[
\alpha(T_r)-T_r
\simeq \frac{\alpha'(1)-1}{T_c}\,h.
\]

For this local analysis only, denote the constant slope by \(k\):

\[
k=\frac{\alpha'(1)-1}{T_c}.
\]

The assumption \(k\ne0\) means the argument crosses zero with nonzero
slope; this is what is meant by a **simple zero**. Taking the absolute
value and then the power gives

\[
|\alpha(T_r)-T_r|^\gamma\simeq |k|^\gamma|h|^\gamma.
\]

Substitute this leading behavior into the correlation:

\[
c(T_c+h)\simeq
\frac{0.35c_c}{0.35+\eta|k|^\gamma|h|^\gamma}.
\]

Divide numerator and denominator by 0.35:

\[
c(T_c+h)\simeq
\frac{c_c}{1+(\eta/0.35)|k|^\gamma|h|^\gamma}.
\]

As \(h\) approaches zero, the second term in the denominator becomes
small because \(\gamma>0\). Using \(1/(1+x)\simeq1-x\) for small \(x\):

\[
c(T_c+h)\simeq
c_c-\frac{c_c\eta}{0.35}|k|^\gamma|h|^\gamma.
\]

Thus the local shape is governed by the power \(|h|^\gamma\).
The symbol \(\simeq\) here means the leading small-departure behavior:
the omitted terms are smaller than the displayed correction. We assume
\(c_c\eta\ne0\); otherwise the shift is constant.

### 2. Check the first derivative using the slope of a secant

The derivative at the critical point is defined by

\[
c_T(T_c)=\lim_{h\to0}\frac{c(T_c+h)-c(T_c)}{h}.
\]

Subtract \(c(T_c)=c_c\) from the approximation above and divide by \(h\):

\[
\frac{c(T_c+h)-c_c}{h}
\simeq
-\frac{c_c\eta}{0.35}|k|^\gamma\frac{|h|^\gamma}{h}.
\]

The denominator has the sign of \(h\), whereas the numerator is positive.
Therefore

\[
\frac{|h|^\gamma}{h}
=\operatorname{sgn}(h)|h|^{\gamma-1}.
\]

The secant slope behaves as

\[
\frac{c(T_c+h)-c_c}{h}
\simeq
-\frac{c_c\eta}{0.35}|k|^\gamma
\operatorname{sgn}(h)|h|^{\gamma-1}.
\]

We can now inspect the exponent:

* **\(0<\gamma<1\):** the power is negative, so the slope grows without
  bound as \(|h|\) decreases. The two sides have opposite signs.
* **\(\gamma=1\):** the power is zero. The slopes remain finite but have
  opposite signs: the curve has a corner.
* **\(\gamma>1\):** the power is positive, so both slopes tend to zero.
  The first derivative exists and is zero.

### 3. Check the second derivative as the rate of change of the slope

We only need to continue for \(\gamma>1\), since otherwise the first
derivative already fails to exist. In that case \(c_T(T_c)=0\).

Using the off-critical first-derivative formula with the same Taylor
approximation gives, on either side of the critical point,

\[
c_T(T_c+h)\simeq
-\frac{c_c\eta\gamma}{0.35}|k|^\gamma
\operatorname{sgn}(h)|h|^{\gamma-1}.
\]

The second derivative is the limiting change of this slope per kelvin:

\[
c_{TT}(T_c)=
\lim_{h\to0}\frac{c_T(T_c+h)-c_T(T_c)}{h}.
\]

Since the slope at the critical point is zero,

\[
\frac{c_T(T_c+h)-c_T(T_c)}{h}
\simeq
-\frac{c_c\eta\gamma}{0.35}|k|^\gamma
\frac{\operatorname{sgn}(h)|h|^{\gamma-1}}{h}.
\]

Here \(h=\operatorname{sgn}(h)|h|\). The two sign factors cancel,
and dividing by \(|h|\) reduces the exponent by one:

\[
\frac{c_T(T_c+h)-c_T(T_c)}{h}
\simeq
-\frac{c_c\eta\gamma}{0.35}|k|^\gamma|h|^{\gamma-2}.
\]

Now the deciding exponent is \(\gamma-2\):

* **\(1<\gamma<2\):** the power is negative. The second derivative has
  no finite value, even though the first derivative exists.
* **\(\gamma=2\):** the power is zero, giving the finite value
  \(-2c_c\eta k^2/0.35\).
* **\(\gamma>2\):** the power is positive, giving a second derivative
  of zero.

### Summary and assumptions

| Exponent | First derivative at \(T_c\) | Second derivative at \(T_c\) |
|---|---|---|
| \(0<\gamma\le1\) | Does not exist | Does not exist |
| \(1<\gamma<2\) | Zero | No finite derivative |
| \(\gamma=2\) | Zero | \(-2c_c\eta k^2/0.35\) |
| \(\gamma>2\) | Zero | Zero |

This table assumes a smooth alpha, a simple zero, and \(c_c\eta\ne0\).
If \(c_c=0\) or \(\eta=0\), the shift is constant. If
\(\alpha'(1)=1\), the linear Taylor term vanishes and higher-order terms
must be examined instead; this table cannot be applied directly.

For the Soave function,

\[
\alpha(T_r)=[1+\kappa(1-\sqrt{T_r})]^2,
\]

its reduced-temperature slope at the critical point is

\[
\alpha'(1)=-\kappa.
\]

Consequently,

\[
k=-\frac{1+\kappa}{T_c}.
\]

The simple-zero assumption therefore holds unless \(\kappa=-1\).
The same argument applies to any other smooth simple zero of
\(\alpha(T_r)-T_r\), replacing the critical temperature by that zero's
temperature.

## References

1. W.-R. Ji and D.A. Lempe, Fluid Phase Equilibria **130** (1997), 49–63,
   equations (9)–(10).

2. J. Shi and H. A. Li, “Criterion for determining crossover phenomenon in
   volume-translated equation of states,” *Fluid Phase Equilibria* (2016),
   [doi:10.1016/j.fluid.2016.09.017](https://doi.org/10.1016/j.fluid.2016.09.017).

See also the [general volume-translation equations](index.html).
