"""Volume translations for residual Helmholtz models."""

import re

import numpy as np

from yaeos.constants import R
from yaeos.core import ArModel
from yaeos.lib import yaeos_c
from yaeos.models.residual_helmholtz.cubic_eos.cubic_eos import CubicEoS


def _critical_properties(
    critical_temperatures, critical_pressures, critical_volumes
):
    """Validate and convert pure-component critical properties."""
    arrays = tuple(
        np.asarray(values, dtype=float)
        for values in (
            critical_temperatures,
            critical_pressures,
            critical_volumes,
        )
    )
    if any(a.ndim != 1 or a.size == 0 for a in arrays):
        raise ValueError("critical properties must be nonempty vectors")
    if any(a.shape != arrays[0].shape for a in arrays):
        raise ValueError("critical property vectors must have the same length")
    if any(not np.all(np.isfinite(a) & (a > 0)) for a in arrays):
        raise ValueError("critical properties must be positive and finite")
    return arrays


class ConstantVolumeTranslation(ArModel):
    r"""Apply constant component volume shifts to a residual Helmholtz model.

    The extensive shift is :math:`C=\sum_i n_i c_i`. The base EOS is
    evaluated at :math:`W=V+C`, where ``V`` is the physical total volume.
    Positive shifts therefore reduce the volume at fixed pressure and
    temperature. The base EOS is copied when this model is constructed;
    subsequent changes to the original model do not change the copy.

    Parameters
    ----------
    base : ArModel
        Initialized residual Helmholtz model to translate.
    c : array_like
        One constant molar shift per component, in base-model order [L/mol].

    Examples
    --------
    >>> from yaeos import PengRobinson76, ConstantVolumeTranslation
    >>> base = PengRobinson76([190.564], [45.99], [0.01142])
    >>> model = ConstantVolumeTranslation(base, [0.01])
    >>> volume = model.volume([1.0], 1.0, 300.0, root="vapor")
    """

    def __init__(self, base: ArModel, c):
        if not isinstance(base, ArModel):
            raise TypeError("base must be an ArModel")

        coefficients = np.asarray(c, dtype=np.float64)
        if coefficients.ndim != 1 or coefficients.size != base.size():
            raise ValueError("c must contain one shift per base component")
        if not np.all(np.isfinite(coefficients)):
            raise ValueError("c must contain finite shifts")

        self.c = coefficients.copy()
        self.c.flags.writeable = False
        self._nc = base.size()
        # Keep the comparison-test representation consistent with the copy
        # taken by Fortran, even if the original model is later reconfigured.
        self._base_declaration = base._model_params_declaration_as_str()
        self._base_setup = base._model_params_as_str()
        self._base_name = "base_model"
        while re.search(
            rf"\b{self._base_name}\b", self._base_declaration
        ) or re.search(rf"\b{self._base_name}\b", self._base_setup):
            self._base_name += "_base"
        self.id = yaeos_c.constant_volume_translation(base.id, self.c)

    def size(self) -> int:
        """Return the number of components."""
        return self._nc

    @classmethod
    def psrk_correlation(
        cls, critical_temperatures, critical_pressures, critical_volumes
    ):
        r"""Calculate SRK shifts using the PSRK correlation.

        The obtained parameters are intended for use with the
        Soave-Redlich-Kwong EOS.

        Horstmann et al. (2005), Fluid Phase Equilibria 227, 157–164,
        equations 8–9. The experimental critical compressibility is
        :math:`Z_c=P_c v_c/(RT_c)`, and
        :math:`c=0.40768(RT_c/P_c)(0.29441-Z_c)`.

        Parameters
        ----------
        critical_temperatures : array_like
            Pure-component critical temperatures [K].
        critical_pressures : array_like
            Pure-component critical pressures [bar].
        critical_volumes : array_like
            Experimental critical molar volumes [L/mol].

        Returns
        -------
        numpy.ndarray
            Component shifts [L/mol], in input order.
        """
        tc, pc, vc = _critical_properties(
            critical_temperatures, critical_pressures, critical_volumes
        )
        zc = pc * vc / (R * tc)
        return 0.40768 * R * tc / pc * (0.29441 - zc)

    @classmethod
    def vtpr_correlation(
        cls, critical_temperatures, critical_pressures, critical_volumes
    ):
        r"""Calculate PR76 shifts using the Ahlers–Gmehling VTPR correlation.

        The obtained parameters are intended for use with the PengRobinson76
        EOS.

        Ahlers and Gmehling (2001), Fluid Phase Equilibria 191, 177–188,
        equations 4 and 12–13. The experimental critical compressibility is
        :math:`Z_c=P_c v_c/(RT_c)`, and
        :math:`c=0.252(RT_c/P_c)(1.5448Z_c-0.4024)`. These shifts alone do not
        construct a VTPR model.

        Parameters
        ----------
        critical_temperatures : array_like
            Pure-component critical temperatures [K].
        critical_pressures : array_like
            Pure-component critical pressures [bar].
        critical_volumes : array_like
            Experimental critical molar volumes [L/mol].

        Returns
        -------
        numpy.ndarray
            Component shifts [L/mol], in input order.
        """
        tc, pc, vc = _critical_properties(
            critical_temperatures, critical_pressures, critical_volumes
        )
        zc = pc * vc / (R * tc)
        return 0.252 * R * tc / pc * (1.5448 * zc - 0.4024)

    def _model_params_declaration_as_str(self) -> str:
        """Return Fortran declarations for the translated model."""
        declaration = re.sub(
            r"\bar_model\b", self._base_name, self._base_declaration
        )
        return declaration + "\ntype(ConstantVolumeTranslation) :: ar_model\n"

    def _model_params_as_str(self) -> str:
        """Return Fortran setup code for the copied EOS and its translation."""
        setup = re.sub(r"\bar_model\b", self._base_name, self._base_setup)
        shifts = ", ".join(f"{value}_pr" for value in self.c)
        return (
            f"{setup}\n"
            f"ar_model = ConstantVolumeTranslation({self._base_name}, "
            f"[{shifts}])\n"
        )

    def __del__(self):
        """Release the registry slot if construction succeeded."""
        if hasattr(self, "id"):
            yaeos_c.make_available_ar_models_list(self.id)


class LinearVolumeTranslation(ArModel):
    r"""Apply linear temperature-dependent component volume shifts.

    Each shift is :math:`c_i(T)=a_i+b_iT`, and the base EOS is evaluated
    at :math:`W=V+\sum_i n_i c_i(T)`. Positive shifts reduce the physical
    volume at fixed pressure and temperature. The configured base model is
    copied on construction; later changes to the original do not affect it.

    Parameters
    ----------
    base : ArModel
        Initialized residual Helmholtz model to translate.
    a : array_like
        Component shift intercepts in base-model order [L/mol].
    b : array_like
        Component shift slopes in base-model order [L/(mol K)].

    Examples
    --------
    >>> from yaeos import PengRobinson76, LinearVolumeTranslation
    >>> base = PengRobinson76([190.564], [45.99], [0.01142])
    >>> model = LinearVolumeTranslation(base, [0.01], [-1e-5])
    >>> volume = model.volume([1.0], 1.0, 300.0, root="vapor")
    """

    def __init__(self, base: ArModel, a, b):
        if not isinstance(base, ArModel):
            raise TypeError("base must be an ArModel")

        self._nc = base.size()
        for name, values in (("a", a), ("b", b)):
            coefficients = np.asarray(values, dtype=np.float64)
            if coefficients.ndim != 1 or coefficients.size != self._nc:
                raise ValueError(
                    f"{name} must contain one coefficient per base component"
                )
            if not np.all(np.isfinite(coefficients)):
                raise ValueError(f"{name} must contain finite coefficients")
            coefficients = coefficients.copy()
            coefficients.flags.writeable = False
            setattr(self, name, coefficients)

        # Snapshot the base representation as well as the native model.
        self._base_declaration = base._model_params_declaration_as_str()
        self._base_setup = base._model_params_as_str()
        self._base_name = "base_model"
        while re.search(
            rf"\b{self._base_name}\b", self._base_declaration
        ) or re.search(rf"\b{self._base_name}\b", self._base_setup):
            self._base_name += "_base"
        self.id = yaeos_c.linear_volume_translation(base.id, self.a, self.b)

    def size(self) -> int:
        """Return the number of components."""
        return self._nc

    def _model_params_declaration_as_str(self) -> str:
        """Return Fortran declarations for both models."""
        declaration = re.sub(
            r"\bar_model\b", self._base_name, self._base_declaration
        )
        return declaration + "\ntype(LinearVolumeTranslation) :: ar_model\n"

    def _model_params_as_str(self) -> str:
        """Return Fortran setup code for both models."""
        setup = re.sub(r"\bar_model\b", self._base_name, self._base_setup)
        a = ", ".join(f"{value}_pr" for value in self.a)
        b = ", ".join(f"{value}_pr" for value in self.b)
        return (
            f"{setup}\n"
            f"ar_model = LinearVolumeTranslation({self._base_name}, "
            f"[{a}], [{b}])\n"
        )

    def __del__(self):
        """Release the registry slot if construction succeeded."""
        if hasattr(self, "id"):
            yaeos_c.make_available_ar_models_list(self.id)


class JiLempeVolumeTranslation(ArModel):
    r"""Apply Ji–Lempe temperature-dependent shifts to a cubic EOS.

    The molar shifts are

    .. math::

       c_i(T) = c_{c,i}
       \frac{0.35}
       {0.35 + \eta_i|\alpha_i(T/T_{c,i})-T/T_{c,i}|^{\gamma_i}}.

    Each :math:`c_{c,i}` is the base cubic's pure-component volume at
    its stored critical pressure and temperature minus the supplied critical
    molar volume. The base EOS and its configured alpha are copied.

    The original correlation was fitted to SRK. Temperature derivatives
    may be singular where the absolute-value argument vanishes, including
    at a critical temperature; temperature-dependent translations can also
    cause isotherm crossings.

    Parameters
    ----------
    base : CubicEoS
        Initialized cubic model to copy and translate.
    vc : array_like
        Critical molar volumes in component order [L/mol].
    eta : array_like
        Nonnegative dimensionless parameters in component order.
    gamma : array_like
        Positive dimensionless exponents in component order.

    Examples
    --------
    >>> from yaeos import JiLempeVolumeTranslation, SoaveRedlichKwong
    >>> base = SoaveRedlichKwong([190.564], [45.99], [0.0115])
    >>> model = JiLempeVolumeTranslation(base, [0.099], [5.5], [1.95])
    >>> volume = model.volume([1.0], 1.0, 300.0, root="vapor")
    """

    def __init__(self, base: CubicEoS, vc, eta, gamma):
        if not isinstance(base, CubicEoS):
            raise TypeError("base must be a CubicEoS")

        self._nc = base.size()
        for name, values in (("vc", vc), ("eta", eta), ("gamma", gamma)):
            coefficients = np.asarray(values, dtype=np.float64)
            if coefficients.ndim != 1 or coefficients.size != self._nc:
                raise ValueError(
                    f"{name} must contain one value per component"
                )
            if not np.all(np.isfinite(coefficients)):
                raise ValueError(f"{name} must contain finite values")
            if name in ("vc", "gamma") and np.any(coefficients <= 0):
                raise ValueError(f"{name} must contain positive values")
            if name == "eta" and np.any(coefficients < 0):
                raise ValueError("eta must contain nonnegative values")
            coefficients = coefficients.copy()
            coefficients.flags.writeable = False
            setattr(self, name, coefficients)

        self._base_declaration = base._model_params_declaration_as_str()
        self._base_setup = base._model_params_as_str()
        if hasattr(base, "alpha"):
            self._base_declaration += (
                base.alpha._model_params_declaration_as_str()
            )
            self._base_setup += base.alpha._model_params_as_str()
            if base.alpha.name in ("AlphaSoave", "AlphaRKPR"):
                self._base_setup += "\nalpha_function%k = k\n"
            elif base.alpha.name == "AlphaMathiasCopeman":
                for coefficient in ("c1", "c2", "c3"):
                    self._base_setup += (
                        f"\nalpha_function%{coefficient} = {coefficient}\n"
                    )
            self._base_setup += "\ncall ar_model%set_alpha(alpha_function)\n"
        self._base_name = "base_model"
        while re.search(
            rf"\b{self._base_name}\b", self._base_declaration
        ) or re.search(rf"\b{self._base_name}\b", self._base_setup):
            self._base_name += "_base"

        model_id = yaeos_c.ji_lempe_volume_translation(
            base.id, self.vc, self.eta, self.gamma
        )
        if model_id == 0:
            raise TypeError("registered base model must be a cubic EOS")
        self.id = model_id

    def size(self) -> int:
        """Return the number of components."""
        return self._nc

    def _model_params_declaration_as_str(self) -> str:
        """Return Fortran declarations for both models."""
        declaration = re.sub(
            r"\bar_model\b", self._base_name, self._base_declaration
        )
        return declaration + "\ntype(JiLempeVolumeTranslation) :: ar_model\n"

    def _model_params_as_str(self) -> str:
        """Return Fortran setup code for both models."""
        setup = re.sub(r"\bar_model\b", self._base_name, self._base_setup)
        arrays = [
            "[" + ", ".join(f"{value}_pr" for value in values) + "]"
            for values in (self.vc, self.eta, self.gamma)
        ]
        return (
            f"{setup}\n"
            f"ar_model = JiLempeVolumeTranslation({self._base_name}, "
            f"{', '.join(arrays)})\n"
        )

    def __del__(self):
        """Release the registry slot if construction succeeded."""
        if hasattr(self, "id"):
            yaeos_c.make_available_ar_models_list(self.id)

    @classmethod
    def srk_correlation(
        cls, critical_temperatures, critical_pressures, critical_volumes
    ) -> tuple:
        r"""Estimate Ji–Lempe parameters for an SRK base EOS.

        Ji and Lempe (1997), Fluid Phase Equilibria 130, 49–63,
        equations 15–16, use the experimental critical compressibility
        :math:`Z_c=P_c v_c/(RT_c)`:

        .. math::

           \eta &= 23.01 e^{-38.267(1/3-Z_c)} + 0.95,\\
           \gamma &= 15.458 e^{-57.684(1/3-Z_c)} + 0.635.

        This method returns parameters only; it does not construct a model
        or calculate the critical molar shift.

        Parameters
        ----------
        critical_temperatures : array_like
            Pure-component critical temperatures [K].
        critical_pressures : array_like
            Pure-component critical pressures [bar].
        critical_volumes : array_like
            Experimental critical molar volumes [L/mol].

        Returns
        -------
        tuple of numpy.ndarray
            ``(eta, gamma)``: two dimensionless arrays in input order.

        Raises
        ------
        ValueError
            If the critical-property arrays are empty, not one-dimensional,
            differently sized, or contain nonpositive or nonfinite values.

        Examples
        --------
        >>> from yaeos import JiLempeVolumeTranslation, SoaveRedlichKwong
        >>> tc, pc, vc = [190.564], [45.99], [0.099]
        >>> eta, gamma = JiLempeVolumeTranslation.srk_correlation(tc, pc, vc)
        >>> base = SoaveRedlichKwong(tc, pc, [0.0115])
        >>> model = JiLempeVolumeTranslation(base, vc, eta, gamma)
        """
        tc, pc, vc = _critical_properties(
            critical_temperatures, critical_pressures, critical_volumes
        )
        zc = pc * vc / (R * tc)

        etas = 23.01 * np.exp(-38.267 * (1.0 / 3.0 - zc)) + 0.95
        gammas = 15.458 * np.exp(-57.684 * (1.0 / 3.0 - zc)) + 0.635

        return etas, gammas

    @classmethod
    def vtpr_correlation(
        cls, critical_temperatures, critical_pressures, critical_volumes
    ) -> tuple:
        r"""Estimate Ji–Lempe parameters for a PR76 base EOS.

        Ahlers and Gmehling (2001), Fluid Phase Equilibria 191, 177–188.
        This parameter correlation uses the experimental critical
        compressibility :math:`Z_c=P_c v_c/(RT_c)`:

        .. math::

           \eta &= -74.458Z_c + 26.966,\\
           \gamma &= 246.78Z_c^2 - 107.21Z_c + 12.67.

        It returns parameters only; it does not calculate a constant VTPR
        shift or construct a VTPR model. The calculated values should be
        checked before use: this method does not enforce nonnegative
        :math:`\eta` or positive :math:`\gamma`.

        Parameters
        ----------
        critical_temperatures : array_like
            Pure-component critical temperatures [K].
        critical_pressures : array_like
            Pure-component critical pressures [bar].
        critical_volumes : array_like
            Experimental critical molar volumes [L/mol].

        Returns
        -------
        tuple of numpy.ndarray
            ``(eta, gamma)``: two dimensionless arrays in input order.

        Raises
        ------
        ValueError
            If the critical-property arrays are empty, not one-dimensional,
            differently sized, or contain nonpositive or nonfinite values.

        Examples
        --------
        >>> from yaeos import JiLempeVolumeTranslation, PengRobinson76
        >>> tc, pc, vc = [190.564], [45.99], [0.099]
        >>> eta, gamma = JiLempeVolumeTranslation.vtpr_correlation(tc, pc, vc)
        >>> base = PengRobinson76(tc, pc, [0.0115])
        >>> model = JiLempeVolumeTranslation(base, vc, eta, gamma)
        """
        tc, pc, vc = _critical_properties(
            critical_temperatures, critical_pressures, critical_volumes
        )
        zc = pc * vc / (R * tc)

        etas = -74.458 * zc + 26.966
        gammas = 246.78 * zc**2 - 107.21 * zc + 12.67

        return etas, gammas
