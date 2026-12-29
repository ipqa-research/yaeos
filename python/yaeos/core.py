"""yaeos Python API core module.

Residual Helmholtz models (ArModel) and Gibbs excess models (GeModel) abstract
classes definition. Also, the implementation of the models' thermoprops
methods.

Here you will find all the methods that are available for the models in yaeos.
"""

from abc import ABC, abstractmethod
from typing import Union
from warnings import warn

from intersect import intersection

import numpy as np

from yaeos.constants import root_kinds
from yaeos.envelopes import (
    EnvelopeStatus,
    PTEnvelope,
    PXEnvelope,
    TXEnvelope,
)
from yaeos.flash_status import FlashStatus, warn_flash_failure
from yaeos.lib import yaeos_c

MAX_POINTS_ENVELOPES = 1000
LL_SEED_TEMPERATURE_STEP = 2.0
"""Temperature step [K] used to track the unstable trial phase upwards
to the liquid-liquid cloud point when seeding a PT liquid-liquid line."""


def adjust_root_kind(number_of_phases: int, kinds_x=None, kind_w=None):
    """Convert the kinds of each phase to the corresponding value.

    The C interface of `yaeos` expects the kinds of each phase to be defined
    as integer values, so this function converts the kinds of each phase
    to the corresponding integer value. If the kind is not specified, it
    defaults to "stable" for all phases.

    Parameters
    ----------
    number_of_phases : int
        Number of phases in the system, besides the reference phase
    kinds_x : list, optional
        Kinds of the phases in the system, by default None
    kind_w : str, optional
        Kind of the test phase, by default None
    Returns
    -------
    tuple
        kinds_x_out : list
            List of kinds for each phase in the system
        kind_w_out : str
            Kind of the test phase
    """
    if kinds_x is None:
        kinds_x_out = [root_kinds["stable"] for _ in range(number_of_phases)]
    else:
        kinds_x_out = [root_kinds[kind] for kind in kinds_x]

    if kind_w is None:
        kind_w_out = root_kinds["stable"]
    else:
        kind_w_out = root_kinds[kind_w]

    return kinds_x_out, kind_w_out


def _phases_at_crossing(env, temperature, pressure):
    """Main-phase compositions of an envelope at a point of its trace.

    Linear interpolation on the segment of `env` closest to the point, in
    the scaled coordinates ``T/temperature`` and ``P/pressure``.

    Parameters
    ----------
    env : PTEnvelope
        Envelope that passes through (or near) the point.
    temperature : float
        Temperature of the point [K].
    pressure : float
        Pressure of the point [bar].

    Returns
    -------
    ndarray, shape (n_main_phases, nc)
        Interpolated main-phase mole fractions.
    """
    t = np.asarray(env["T"]) / temperature
    p = np.asarray(env["P"]) / pressure
    x = env.main_phases_compositions
    if len(t) < 2:
        return x[0]
    dt, dp = np.diff(t), np.diff(p)
    length2 = dt**2 + dp**2
    with np.errstate(invalid="ignore", divide="ignore"):
        u = ((1 - t[:-1]) * dt + (1 - p[:-1]) * dp) / length2
    u = np.clip(np.nan_to_num(u), 0, 1)
    dist2 = (t[:-1] + u * dt - 1) ** 2 + (p[:-1] + u * dp - 1) ** 2
    i = int(np.argmin(dist2))
    return (1 - u[i]) * x[i] + u[i] * x[i + 1]


def _main_phase_mismatch(x1, x2):
    """Largest difference between two sets of main phases.

    Each phase of `x1` is matched with the closest phase of `x2` (in the
    largest mole-fraction difference).

    Parameters
    ----------
    x1, x2 : ndarray, shape (n_main_phases, nc)
        Main-phase mole fractions.

    Returns
    -------
    float
        Largest mole-fraction difference of a matched pair; ``inf`` if the
        numbers of main phases differ.
    """
    if x1.shape != x2.shape:
        return np.inf
    return max(
        min(np.max(np.abs(xa - xb)) for xb in x2) for xa in x1
    )


class GeModel(ABC):
    """Excess Gibbs (Ge) model abstract class."""

    @abstractmethod
    def size(self) -> int:
        """Get number of components in the model.

        Raises
        ------
        NotImplementedError
            Abstract error, this method must be implemented in the subclass
        """
        raise NotImplementedError

    @abstractmethod
    def _model_params_as_str(self) -> str:
        """Return the model parameters as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters. This string should be valid
        Fortran code that assigns the model variables.
        """
        pass

    @abstractmethod
    def _model_params_declaration_as_str(self) -> str:
        """Return the model parameters declaration as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters declaration. This string should
        be valid Fortran code that declares the model variables.
        """
        pass

    def ln_gamma(
        self, moles, temperature: float, dt: bool = False, dn: bool = False
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        r"""Calculate natural logarithm of activity coefficients.

        Calculate :math:`\ln \gamma_i(n,T)` vector.

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[np.ndarray, tuple[np.ndarray, dict]]
            :math:`\ln \gamma_i(n,T)` vector, or a tuple with that vector
            and a derivatives dictionary (keys ``"dt"`` with shape ``(nc,)``
            and ``"dn"`` with shape ``(nc, nc)``; ``None`` if not asked) if
            any derivative is asked

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import NRTL


            a = np.array([[0, 0.3], [0.3, 0]])
            b = np.array([[0, 0.4], [0.4, 0]])
            c = np.array([[0, 0.5], [0.5, 0]])

            nrtl = NRTL(a, b, c)

            # Evaluating ln_gamma only
            print(nrtl.ln_gamma([5.0, 5.6], 300.0))

            # Asking for derivatives

            print(nrtl.ln_gamma([5.0, 5.6], 300.0, dt=True, dn=True))
        """
        nc = len(moles)

        dt = np.empty(nc, order="F") if dt else None
        dn = np.empty((nc, nc), order="F") if dn else None

        res = yaeos_c.ln_gamma_ge(
            self.id,
            moles,
            temperature,
            dlngamma_dt=dt,
            dlngamma_dn=dn,
        )

        if dt is None and dn is None:
            ...
        else:
            res = (res, {"dt": dt, "dn": dn})
        return res

    def excess_gibbs(
        self,
        moles,
        temperature: float,
        dt: bool = False,
        dt2: bool = False,
        dn: bool = False,
        dtn: bool = False,
        dn2: bool = False,
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        """Calculate excess Gibbs energy [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dt2 : bool, optional
            Calculate temperature second derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False
        dtn : bool, optional
            Calculate cross temperature and moles derivative, by default False
        dn2 : bool, optional
            Calculate moles second derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess Gibbs energy or tuple with excess Gibbs energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            from yaeos import UNIFACVLE

            # Ethanol - water system
            groups = [{1: 2, 2: 1, 14: 1}, {16: 1}]

            model = UNIFACVLE(groups)

            # Evaluating excess Gibbs energy only
            print(model.excess_gibbs([0.5, 0.5], 303.15))

            # Asking for derivatives
            print(
                model.excess_gibbs(
                    [0.5,0.5],
                    303.15,
                    dt=True,
                    dt2=True,
                    dn=True,
                    dtn=True,
                    dn2=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dt2 = np.array(0, dtype=np.float64) if dt2 else None
        dn = np.empty(nc, order="F") if dn else None
        dtn = np.empty(nc, order="F") if dtn else None
        dn2 = np.empty((nc, nc), order="F") if dn2 else None

        possible_derivatives = [dt, dt2, dn, dtn, dn2]
        all_none = all([d is None for d in possible_derivatives])

        res = yaeos_c.excess_gibbs_ge(
            self.id,
            moles,
            temperature,
            get=dt,
            get2=dt2,
            gen=dn,
            getn=dtn,
            gen2=dn2,
        )

        if all_none:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dt2": dt2 if dt2 is None else float(dt2),
                    "dn": dn,
                    "dtn": dtn,
                    "dn2": dn2,
                },
            )

        return res

    def excess_enthalpy(
        self, moles, temperature: float, dt: bool = False, dn: bool = False
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        """Calculate excess enthalpy [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess enthalpy or tuple with excess enthalpy and derivatives
            dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            from yaeos import UNIFACVLE

            # Ethanol - water system
            groups = [{1: 2, 2: 1, 14: 1}, {16: 1}]

            model = UNIFACVLE(groups)

            # Evaluating excess enthalpy only
            print(model.excess_enthalpy([0.5, 0.5], 303.15))

            # Asking for derivatives
            print(model.excess_enthalpy([0.5, 0.5], 303.15, dt=True, dn=True))
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.excess_enthalpy_ge(
            self.id,
            moles,
            temperature,
            het=dt,
            hen=dn,
        )

        if dt is None and dn is None:
            ...
        else:
            res = (res, {"dt": dt if dt is None else float(dt), "dn": dn})

        return res

    def excess_entropy(
        self, moles, temperature: float, dt: bool = False, dn: bool = False
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        """Calculate excess entropy [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess entropy or tuple with excess entropy and derivatives
            dictionary if any derivative is asked [bar L / K]

        Example
        -------
        .. code-block:: python

            from yaeos import UNIFACVLE

            # Ethanol - water system
            groups = [{1: 2, 2: 1, 14: 1}, {16: 1}]

            model = UNIFACVLE(groups)

            # Evaluating excess entropy only
            print(model.excess_entropy([0.5, 0.5], 303.15))

            # Asking for derivatives
            print(model.excess_entropy([0.5, 0.5], 303.15, dt=True, dn=True))
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.excess_entropy_ge(
            self.id,
            moles,
            temperature,
            set=dt,
            sen=dn,
        )

        if dt is None and dn is None:
            ...
        else:
            res = (res, {"dt": dt if dt is None else float(dt), "dn": dn})

        return res

    def excess_cp(self, moles, temperature: float) -> float:
        """Calculate excess heat capacity [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        temperature : float
            Temperature [K]

        Returns
        -------
        float
            Excess heat capacity [bar L / K]

        Example
        -------
        .. code-block:: python

            from yaeos import UNIFACVLE

            # Ethanol - water system
            groups = [{1: 2, 2: 1, 14: 1}, {16: 1}]

            model = UNIFACVLE(groups)

            # Evaluating excess heat capacity
            print(model.excess_cp([0.5, 0.5], 303.15))
        """
        res = yaeos_c.excess_cp_ge(self.id, moles, temperature)

        return res

    def stability_analysis(self, z, temperature: float) -> tuple[dict, dict]:
        """Perform stability analysis.

        Find all the possible minima values that the :math:`tm` function,
        defined by Michelsen and Mollerup.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        temperature : float
            Temperature [K]

        Returns
        -------
        tuple[dict, dict]
            dict
                Stability analysis result dictionary with keys: `w:` value of
                the test phase that minimizes the :math:`tm` function `tm:`
                minimum value of the :math:`tm` function. If this value is
                negative, the system is unstable.
            dict
                All found minimum values of the :math:`tm` function and the
                corresponding test phase mole fractions. `w:` all values of
                :math:`w` that minimize the :math:`tm` function `tm:` all
                values found minima of the :math:`tm` function
        """
        w_min, tm_min, all_mins = yaeos_c.stability_zt_ge(
            id=self.id, z=z, t=temperature
        )

        all_mins_w = all_mins[:, : len(z)]
        all_mins = all_mins[:, -1]

        return {"w": w_min, "tm": tm_min}, {"tm": all_mins, "w": all_mins_w}

    def flash_t(self, z, temperature: float, k0=None) -> dict:
        """Two-phase split with specification of temperature.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        temperature : float
            Temperature [K]
        k0 : array_like, optional
            Initial guess for the split, by default None (will use stability
            analysis)

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x: "phase 1" mole fractions
                - y: "phase 2" mole fractions
                - T: temperature [K]
                - beta: "phase 2" fraction. If beta is -1 flash was not
                        successful.
                - status: how the flash ended, a
                        :class:`~yaeos.flash_status.FlashStatus`
        """
        if k0 is None:
            k0 = np.zeros(len(z))

        x, y, pressure, temperature, volume_x, volume_y, beta, status = (
            yaeos_c.flash_ge(self.id, z, t=temperature, k0=k0)
        )
        warn_flash_failure(
            "flash_t", status, f"T = {temperature} K"
        )

        flash_result = {
            "x": x,
            "y": y,
            "T": temperature,
            "beta": beta,
            "status": FlashStatus(status),
        }

        return flash_result

    def flash_t_second_order(
        self, z, temperature: float, k0=None, max_iter=200, tol=1e-8
    ) -> dict:
        """Second order two-phase split with specification at T.

        Implementation of the Michelsen's second order two-phase flash
        calculation.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        temperature : float
            Temperature [K]
        k0 : array_like, optional
            Initial guess for the split, by default None (will use stability
            analysis)
        max_iter : int, optional
            Maximum iteration number, by default 200
        tol : float, optional
            Calculation tolerance, Michelsen's recommendation is to leave it at
            1e-8, by default 1e-8

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x: "phase 1" mole fractions
                - y: "phase 2" mole fractions
                - T: temperature [K]
                - beta: "phase 2" fraction. If beta is -1 flash was not
                        successful.
                - status: how the flash ended, a
                        :class:`~yaeos.flash_status.FlashStatus`
        """
        if k0 is None:
            k0 = [0 for i in range(len(z))]

        x, y, pressure, temperature, volume_x, volume_y, beta, status = (
            yaeos_c.flash_second_order_ge(
                self.id, z, t=temperature, k0=k0, miters=max_iter, tol=tol
            )
        )
        warn_flash_failure(
            "flash_t_second_order", status, f"T = {temperature} K"
        )

        flash_result = {
            "x": x,
            "y": y,
            "T": temperature,
            "beta": beta,
            "status": FlashStatus(status),
        }

        return flash_result

    def __del__(self) -> None:
        """Delete the model from the available models list (Fortran side)."""
        yaeos_c.make_available_ge_models_list(self.id)


class ArModel(ABC):
    """Residual Helmholtz (Ar) model abstract class."""

    def helmholtz_residual_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dv: bool = False,
        dn: bool = False,
        dtv: bool = False,
        dv2: bool = False,
        dt2: bool = False,
        dvn: bool = False,
        dtn: bool = False,
        dn2: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual Helmholtz given volume and temperature [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dv : bool, optional
            Calculate volume derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False
        dtv : bool, optional
            Calculate cross temperature and volume derivative, by default False
        dv2 : bool, optional
            Calculate volume second derivative, by default False
        dt2 : bool, optional
            Calculate temperature second derivative, by default False
        dvn : bool, optional
            Calculate cross volume and moles derivative, by default False
        dtn : bool, optional
            Calculate cross temperature and moles derivative, by default False
        dn2 : bool, optional
            Calculate moles second derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual Helmholtz free energy or tuple with Residual Helmholtz free
            energy and derivatives dictionary if any derivative is asked [bar
            L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.helmholtz_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0)
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dv = np.array(0, dtype=np.float64) if dv else None
        dn = np.empty(nc, order="F") if dn else None
        dtv = np.array(0, dtype=np.float64) if dtv else None
        dv2 = np.array(0, dtype=np.float64) if dv2 else None
        dt2 = np.array(0, dtype=np.float64) if dt2 else None
        dvn = np.empty(nc, order="F") if dvn else None
        dtn = np.empty(nc, order="F") if dtn else None
        dn2 = np.empty((nc, nc), order="F") if dn2 else None

        res = yaeos_c.helmholtz_residual_vt(
            self.id,
            moles,
            volume,
            temperature,
            art=dt,
            arv=dv,
            arn=dn,
            artv=dtv,
            arv2=dv2,
            art2=dt2,
            arvn=dvn,
            artn=dtn,
            arn2=dn2,
        )

        all_d_none = all(
            d is None for d in [dt, dv, dn, dtv, dv2, dt2, dvn, dtn, dn2]
        )

        if all_d_none:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dv": dv if dv is None else float(dv),
                    "dn": dn,
                    "dtv": dtv if dtv is None else float(dtv),
                    "dv2": dv2 if dv2 is None else float(dv2),
                    "dt2": dt2 if dt2 is None else float(dt2),
                    "dvn": dvn,
                    "dtn": dtn,
                    "dn2": dn2,
                },
            )
        return res

    @abstractmethod
    def size(self) -> int:
        """Get number of components in the model.

        Raises
        ------
        NotImplementedError
            Abstract error, this method must be implemented in the subclass
        """
        raise NotImplementedError

    @abstractmethod
    def _model_params_as_str(self) -> str:
        """Return the model parameters as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters. This string should be valid
        Fortran code that assigns the model variables.
        """
        pass

    @abstractmethod
    def _model_params_declaration_as_str(self) -> str:
        """Return the model parameters declaration as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters declaration. This string should
        be valid Fortran code that declares the model variables.
        """
        pass

    # =========================================================================
    # Thermoprops: Residual properties at VT
    # -------------------------------------------------------------------------
    def lnphi_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        r"""Calculate fugacity coefficient given volume and temperature.

        Calculate :math:`ln \phi_i(n,V,T)` and its derivatives with respect to
        temperature, pressure and moles number.

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[np.ndarray, tuple[np.ndarray, dict]]
            :math:`ln \phi_i(n,V,T)` vector or tuple with
            :math:`ln \phi_i(n,V,T)` vector and derivatives dictionary if any
            derivative is asked

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating ln_phi only
            # will print: [-1.45216274 -2.01044828]

            print(model.lnphi_vt([5.0, 5.6], 1.0, 300.0))

            # Asking for derivatives
            # will print:
            # (
            # array([-1.45216274, -2.01044828]),
            # {'dt': array([0.01400063, 0.01923493]), 'dp': None, 'dn': None}
            # )

            print(model.lnphi_vt([5.0, 5.6], 1.0, 300.0, dt=True))
        """
        if not (dt or dp or dn):
            return yaeos_c.lnphi_vt_only(
                self.id, moles, volume, temperature
            )

        nc = len(moles)

        dt = np.empty(nc, order="F") if dt else None
        dp = np.empty(nc, order="F") if dp else None
        dn = np.empty((nc, nc), order="F") if dn else None

        res = yaeos_c.lnphi_vt(
            self.id,
            moles,
            volume,
            temperature,
            dlnphidt=dt,
            dlnphidp=dp,
            dlnphidn=dn,
        )

        return (
            res,
            {
                "dt": dt,
                "dp": dp,
                "dn": dn,
            },
        )

    def pressure(
        self,
        moles,
        volume: float,
        temperature: float,
        dv: bool = False,
        dt: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate pressure given volume and temperature [bar].

        Calculate :math:`P(n,V,T)` and its derivatives with respect to
        volume, temperature and moles number.

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dv : bool, optional
            Calculate volume derivative, by default False
        dt : bool, optional
            Calculate temperature derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Pressure or tuple with pressure and derivatives dictionary if any
            derivative is asked [bar]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating pressure only
            # will print: 16.011985733846956

            print(model.pressure(np.array([5.0, 5.6]), 2.0, 300.0))

            # Asking for derivatives
            # will print:
            # (
            # 16.011985733846956,
            # {'dv': None, 'dt': np.float64(0.7664672352866752), 'dn': None}
            # )

            print(model.pressure(np.array([5.0, 5.6]), 2.0, 300.0, dt=True))
        """
        nc = len(moles)

        dv = np.array(0, dtype=np.float64) if dv else None
        dt = np.array(0, dtype=np.float64) if dt else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.pressure(
            self.id, moles, volume, temperature, dpdv=dv, dpdt=dt, dpdn=dn
        )

        if dt is None and dv is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dv": dv if dv is None else float(dv),
                    "dt": dt if dt is None else float(dt),
                    "dn": dn,
                },
            )
        return res

    def volume(
        self, moles, pressure: float, temperature: float, root: str = "stable"
    ) -> float:
        """Calculate volume given pressure and temperature [L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        float
            Volume [L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating stable root volume
            # will print: 23.373902973572587

            print(model.volume(np.array([5.0, 5.6]), 10.0, 300.0))

            # Liquid root volume (not stable)
            # will print: 0.8156388756398074

            print(model.volume(np.array([5.0, 5.6]), 10.0, 300.0, "liquid"))
        """
        res = yaeos_c.volume(self.id, moles, pressure, temperature, root)
        return res

    def enthalpy_residual_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dv: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual enthalpy given volume and temperature [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dv : bool, optional
            Calculate volume derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual enthalpy or tuple with Residual enthalpy and derivatives
            dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual enthalpy only
            # will print: -182.50424367123696

            print(
                model.enthalpy_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0)
            )

            # Asking for derivatives
            # will print:
            # (
            # -182.50424367123696,
            # {'dt': 0.21542452742588686, 'dv': None, 'dn': None}
            # )

            print(
                model.enthalpy_residual_vt(
                    np.array([5.0, 5.6]),
                    10.0,
                    300.0,
                    dt=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dv = np.array(0, dtype=np.float64) if dv else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.enthalpy_residual_vt(
            self.id,
            moles,
            volume,
            temperature,
            hrt=dt,
            hrv=dv,
            hrn=dn,
        )

        if dt is None and dv is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dv": dv if dv is None else float(dv),
                    "dn": dn,
                },
            )
        return res

    def internal_energy_residual_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dv: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual internal energy at V and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dv : bool, optional
            Calculate volume derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual internal energy or tuple with Residual internal energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual internal energy only

            print(
                model.internal_energy_residual_vt(
                    np.array([5.0, 5.6]), 10.0, 300.0
                )
            )

            # Asking for derivatives

            print(
                model.internal_energy_residual_vt(
                    np.array([5.0, 5.6]), 10.0, 300.0, dt=True
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dv = np.array(0, dtype=np.float64) if dv else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.internal_energy_residual_vt(
            self.id,
            moles,
            volume,
            temperature,
            urt=dt,
            urv=dv,
            urn=dn,
        )

        if dt is None and dv is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dv": dv if dv is None else float(dv),
                    "dn": dn,
                },
            )
        return res

    def gibbs_residual_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dv: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual Gibbs energy at volume and temperature [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dv : bool, optional
            Calculate volume derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual Gibbs energy or tuple with Residual Gibbs energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual gibbs energy only
            # will print: -138.60374582274

            print(model.gibbs_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0))

            # Asking for derivatives
            # will print:
            # (
            # -138.60374582274,
            # {'dt': 0.289312908265414, 'dv': None, 'dn': None}
            # )

            print(
                model.gibbs_residual_vt(
                    np.array([5.0, 5.6]),
                    10.0,
                    300.0,
                    dt=True
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dv = np.array(0, dtype=np.float64) if dv else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.gibbs_residual_vt(
            self.id,
            moles,
            volume,
            temperature,
            grt=dt,
            grv=dv,
            grn=dn,
        )

        if dt is None and dv is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dv": dv if dv is None else float(dv),
                    "dn": dn,
                },
            )
        return res

    def entropy_residual_vt(
        self,
        moles,
        volume: float,
        temperature: float,
        dt: bool = False,
        dv: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual entropy given volume and temperature [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]
        dt : bool, optional
            Calculate temperature derivative, by default False
        dv : bool, optional
            Calculate volume derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual entropy or tuple with Residual entropy and derivatives
            dictionary if any derivative is asked [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual entropy only
            # will print: -0.1463349928283233

            print(model.entropy_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0))

            # Asking for derivatives
            # will print:
            # (
            # (-0.1463349928283233,
            # {'dt': 0.00024148870662932045, 'dv': None, 'dn': None})
            # )

            print(
                model.entropy_residual_vt(
                    np.array([5.0, 5.6]),
                    10.0,
                    300.0,
                    dt=True
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dv = np.array(0, dtype=np.float64) if dv else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.entropy_residual_vt(
            self.id,
            moles,
            volume,
            temperature,
            srt=dt,
            srv=dv,
            srn=dn,
        )

        if dt is None and dv is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dv": dv if dv is None else float(dv),
                    "dn": dn,
                },
            )
        return res

    def cv_residual_vt(
        self, moles, volume: float, temperature: float
    ) -> float:
        """Residual isochoric heat capacity given V and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]

        Returns
        -------
        float
            Residual isochoric heat capacity [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual isochoric heat capacity only
            # will print: 0.07244661198879614

            print(model.cv_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0))
        """
        return yaeos_c.cv_residual_vt(self.id, moles, volume, temperature)

    def cp_residual_vt(
        self, moles, volume: float, temperature: float
    ) -> float:
        """Calculate residual isobaric heat capacity given V and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        volume : float
            Volume [L]
        temperature : float
            Temperature [K]

        Returns
        -------
        float
            Residual isobaric heat capacity [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating residual isobaric heat capacity only
            # will print: 1.4964025088916886

            print(model.cp_residual_vt(np.array([5.0, 5.6]), 10.0, 300.0))
        """
        return yaeos_c.cp_residual_vt(self.id, moles, volume, temperature)

    # =========================================================================
    # Thermoprops: Residual properties at PT
    # -------------------------------------------------------------------------
    def lnphi_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        r"""Calculate fugacity coefficient given pressure and temperature.

        Calculate :math:`ln \phi_i(n,P,T)` and its derivatives with respect to
        temperature, pressure and moles number.

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[np.ndarray, tuple[np.ndarray, dict]]
            :math:`ln \phi_i(n,P,T)` vector or tuple with
            :math:`ln \phi_i(n,P,T)` vector and derivatives dictionary if any
            derivative is asked

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating ln_phi only
            # will print: [-0.10288733 -0.11909807]

            print(model.lnphi_pt([5.0, 5.6], 10.0, 300.0))

            # Asking for derivatives
            # will print:
            # (
            # array([-0.10288733, -0.11909807]),
            # {'dt': array([0.00094892, 0.00108809]), 'dp': None, 'dn': None}
            # )

            print(model.lnphi_pt([5.0, 5.6], 10.0, 300.0, dt=True))
        """
        if not (dt or dp or dn):
            return yaeos_c.lnphi_pt_only(
                self.id, moles, pressure, temperature, root
            )

        nc = len(moles)

        dt = np.empty(nc, order="F") if dt else None
        dp = np.empty(nc, order="F") if dp else None
        dn = np.empty((nc, nc), order="F") if dn else None

        res = yaeos_c.lnphi_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            dlnphidt=dt,
            dlnphidp=dp,
            dlnphidn=dn,
        )

        return (
            res,
            {
                "dt": dt,
                "dp": dp,
                "dn": dn,
            },
        )

    def helmholtz_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual Helmholtz free energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual Helmholtz free energy or tuple with residual Helmholtz free
            energy and derivatives dictionary if any derivative is asked
            [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.helmholtz_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives
            print(
                model.helmholtz_residual_pt(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.helmholtz_residual_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            art=dt,
            arp=dp,
            arn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def enthalpy_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual enthalpy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual enthalpy or tuple with Residual enthalpy and derivatives
            dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.enthalpy_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives

            print(
                model.enthalpy_residual_pt(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.enthalpy_residual_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            hrt=dt,
            hrp=dp,
            hrn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def gibbs_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual Gibbs energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual Gibbs energy or tuple with Residual Gibbs energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.gibbs_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives
            print(
                model.gibbs_residual_pt(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.gibbs_residual_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            grt=dt,
            grp=dp,
            grn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def entropy_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual entropy given P and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual entropy or tuple with Residual entropy and derivatives
            dictionary if any derivative is asked [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.entropy_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives
            print(
                model.entropy_residual_pt(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.entropy_residual_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            srt=dt,
            srp=dp,
            srn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def internal_energy_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate residual internal energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Residual internal energy or tuple with Residual internal energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.internal_energy_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives
            print(
                model.internal_energy_residual_pt(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.internal_energy_residual_pt(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            urt=dt,
            urp=dp,
            urn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def cv_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> float:
        """Calculate residual isochoric heat capacity at P and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        float
            Residual isochoric heat capacity [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.cv_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        return yaeos_c.cv_residual_pt(
            self.id, moles, pressure, temperature, root
        )

    def cp_residual_pt(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> float:
        """Calculate residual isobaric heat capacity given P and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        float
            Residual isobaric heat capacity [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.cp_residual_pt(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        return yaeos_c.cp_residual_pt(
            self.id, moles, pressure, temperature, root
        )

    # =========================================================================
    # Thermoprops: Excess properties
    # -------------------------------------------------------------------------
    def ln_gamma(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[np.ndarray, tuple[np.ndarray, dict]]:
        r"""Calculate activity coefficients given temperature and pressure.

        Calculate :math:`\ln \gamma_i(n,P,T)` and its derivatives.

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[np.ndarray, tuple[np.ndarray, dict]]
            :math:`\ln \gamma_i(n,P,T)` vector or tuple with
            :math:`\ln \gamma_i(n,P,T)` vector and derivatives dictionary if
            any derivative is asked

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Evaluating ln_gamma only
            print(model.ln_gamma([5.0, 5.6], 1.0, 300.0, root="stable"))

            # Asking for derivatives
            print(
                model.ln_gamma(
                    [5.0, 5.6], 1.0, 300.0, root="stable", dt=True, dn=True
                )
            )
        """
        nc = len(moles)

        dp = np.empty(nc, order="F") if dp else None
        dt = np.empty(nc, order="F") if dt else None
        dn = np.empty((nc, nc), order="F") if dn else None

        res = yaeos_c.ln_gamma_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            dlngammadt=dt,
            dlngammadp=dp,
            dlngammadn=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt,
                    "dp": dp,
                    "dn": dn,
                },
            )
        return res

    def gibbs_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
        dt: bool = False,
        dp: bool = False,
        dn: bool = False,
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess Gibbs energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"
        dt : bool, optional
            Calculate temperature derivative, by default False
        dp : bool, optional
            Calculate pressure derivative, by default False
        dn : bool, optional
            Calculate moles derivative, by default False

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess Gibbs energy or tuple with Excess Gibbs energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.gibbs_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )

            # Asking for derivatives
            print(
                model.gibbs_excess(
                    np.array([5.0, 5.6]),
                    1.0,
                    300.0,
                    root="stable",
                    dp=True,
                    dt=True,
                    dn=True,
                )
            )
        """
        nc = len(moles)

        dt = np.array(0, dtype=np.float64) if dt else None
        dp = np.array(0, dtype=np.float64) if dp else None
        dn = np.empty(nc, order="F") if dn else None

        res = yaeos_c.gibbs_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
            get=dt,
            gep=dp,
            gen=dn,
        )

        if dt is None and dp is None and dn is None:
            ...
        else:
            res = (
                res,
                {
                    "dt": dt if dt is None else float(dt),
                    "dp": dp if dp is None else float(dp),
                    "dn": dn,
                },
            )
        return res

    def enthalpy_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess enthalpy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess enthalpy or tuple with Excess enthalpy and derivatives
            dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.enthalpy_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        res = yaeos_c.enthalpy_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
        )
        return res

    def entropy_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess entropy given P and T [bar L / K].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess entropy or tuple with Excess entropy and derivatives
            dictionary if any derivative is asked [bar L / K]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.entropy_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        res = yaeos_c.entropy_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
        )
        return res

    def volume_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess volume given P and T [L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess volume or tuple with Excess volume and derivatives
            dictionary if any derivative is asked [L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.volume_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        res = yaeos_c.volume_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
        )
        return res

    def helmoltz_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess Helmholtz free energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess Helmholtz free energy or tuple with Excess Helmholtz free
            energy and derivatives dictionary if any derivative is asked
            [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.helmholtz_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        res = yaeos_c.helmholtz_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
        )
        return res

    def internal_energy_excess(
        self,
        moles,
        pressure: float,
        temperature: float,
        root: str = "stable",
    ) -> Union[float, tuple[float, dict]]:
        """Calculate excess internal energy given P and T [bar L].

        Parameters
        ----------
        moles : array_like
            Moles number vector [mol]
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        root : str, optional
            Volume root, use: "liquid", "vapor" or "stable", by default
            "stable"

        Returns
        -------
        Union[float, tuple[float, dict]]
            Excess internal energy or tuple with Excess internal energy and
            derivatives dictionary if any derivative is asked [bar L]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([320.0, 375.0])   # critical temperatures [K]
            pc = np.array([45.0, 60.0])     # critical pressures [bar]
            w = np.array([0.0123, 0.045])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(
                model.internal_energy_excess(
                    np.array([5.0, 5.6]), 1.0, 300.0, root="stable"
                )
            )
        """
        res = yaeos_c.internal_energy_excess_ar(
            self.id,
            moles,
            pressure,
            temperature,
            root,
        )
        return res

    # =========================================================================
    # Equilibrium calculations
    # -------------------------------------------------------------------------
    def pure_saturation_pressure(self, component, temperature):
        """Saturation pressure of a pure component at a given temperature.

        Parameters
        ----------
        component: int
            Which component index to calculate (starting from 0)
        temperature: float
            Temperature at which calculate [K]

        Returns
        -------
        dict
            Pure component saturation pressure dictionary with the keys:
                - P: Pressure [bar]
                - T: Temperature [K]
                - Vx: Liquid molar volume [L/mol]
                - Vy: Vapor molar volume [L/mol]
        """
        psat, vl, vv = yaeos_c.pure_psat(
            id=self.id, ncomp=component + 1, t=temperature
        )
        return {"T": temperature, "P": psat, "Vx": vl, "Vy": vv}

    def pure_saturation_pressures(
        self, component, stop_pressure=0.01, stop_temperature=100
    ):
        """Calculate pure component saturation pressures [bar].

        Calculation starts from the critical point and goes down to the
        stop pressure or stop temperature.

        Parameters
        ----------
        component : int
            Component index (starting from 1). Note that, unlike
            :meth:`pure_saturation_pressure`, this index is 1-based.
        stop_pressure : float, optional
            Stop pressure [bar], by default 0.01
        stop_temperature : float, optional
            Stop temperature [K], by default 100

        Returns
        -------
        dict
            Pure component saturation points dictionary with keys:
                - T: Temperature [K]
                - P: Pressure [bar]
                - Vx: Liquid Phase Volume [L/mole]
                - Vy: Vapor Phase Volume [L/mole]

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76

            tc = np.array([320.0, 375.0])
            pc = np.array([45.0, 60.0])
            w = np.array([0.0123, 0.045])

            model = PengRobinson76(tc, pc, w)

            # Saturation line of the first component (1-based index)
            sat = model.pure_saturation_pressures(1)

            print(sat["T"], sat["P"])
        """
        p, t, vx, vy = yaeos_c.pure_saturation_line(
            self.id, component, stop_p=stop_pressure, stop_t=stop_temperature
        )

        msk = ~np.isnan(t)

        return {"T": t[msk], "P": p[msk], "Vx": vx[msk], "Vy": vy[msk]}

    def flash_pt(
        self, z, pressure: float, temperature: float, k0=None
    ) -> dict:
        """Two-phase split with specification of temperature and pressure.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        k0 : array_like, optional
            Initial guess for the split, by default None (will use k_wilson)

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar]
                - T: temperature [K]
                - beta: light phase fraction. If beta is -1 flash was not
                        successful, and the volumes are NaN. If the
                        iteration failed numerically, beta, x and y are NaN
                        too.
                - status: how the flash ended, a
                        :class:`~yaeos.flash_status.FlashStatus`

        Warns
        -----
        RuntimeWarning
            If the flash did not converge or gave NaN. There is no warning if
            it converged without finding a split.

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([369.83, 507.6])       # critical temperatures [K]
            pc = np.array([42.48, 30.25])        # critical pressures [bar]
            w = np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Flash calculation
            # will print:
            # {
            #   'x': array([0.3008742, 0.6991258]),
            #   'y': array([0.85437317, 0.14562683]),
            #   'Vx': 0.12742569165483714,
            #   'Vy': 3.218831515959867,
            #   'P': 8.0,
            #   'T': 350.0,
            #   'beta': 0.35975821044266726,
            #   'status': <FlashStatus.SPLIT: 1>
            # }

            print(model.flash_pt([0.5, 0.5], 8.0, 350.0))
        """
        if k0 is None:
            k0 = [0 for i in range(len(z))]

        conditions = f"P = {pressure} bar, T = {temperature} K"
        x, y, pressure, temperature, volume_x, volume_y, beta, status = (
            yaeos_c.flash(self.id, z, p=pressure, t=temperature, k0=k0)
        )
        warn_flash_failure("flash_pt", status, conditions)

        flash_result = {
            "x": x,
            "y": y,
            "Vx": volume_x,
            "Vy": volume_y,
            "P": pressure,
            "T": temperature,
            "beta": beta,
            "status": FlashStatus(status),
        }

        return flash_result

    def flash_pt_second_order(
        self,
        z,
        pressure: float,
        temperature: float,
        k0=None,
        light_root="stable",
        max_iters=200,
        tol=1e-8,
    ) -> dict:
        """Two-phase split with specification of temperature and pressure.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        k0 : array_like, optional
            Initial guess for the split, by default None (will use k_wilson)
        light_root : str, optional
            Volume root nature of the light phase (liquid or stable), by
            default stable
        max_iters : int, optional
            Maximum iteration number, by default 200
        tol : float, optional
            Calculation tolerance, Michelsen's recommendation is to leave it at
            1e-8, by default 1e-8

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar]
                - T: temperature [K]
                - beta: light phase fraction. If beta is -1 flash was not
                        successful, and the volumes are NaN.
                - status: how the flash ended, a
                        :class:`~yaeos.flash_status.FlashStatus`

        Warns
        -----
        RuntimeWarning
            If the flash did not converge or gave NaN. There is no warning if
            it converged without finding a split.

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([369.83, 507.6])        # critical temperatures [K]
            pc = np.array([42.48, 30.25])         # critical pressures [bar]
            w =  np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            print(model.flash_pt_second_order([0.5, 0.5], 8.0, 350.0))
        """
        if k0 is None:
            k0 = [0 for i in range(len(z))]

        conditions = f"P = {pressure} bar, T = {temperature} K"
        x, y, pressure, temperature, volume_x, volume_y, beta, status = (
            yaeos_c.flash_second_order(
                self.id,
                z,
                p=pressure,
                t=temperature,
                k0=k0,
                light_root=light_root,
                miters=max_iters,
                tol=tol,
            )
        )
        warn_flash_failure("flash_pt_second_order", status, conditions)

        flash_result = {
            "x": x,
            "y": y,
            "Vx": volume_x,
            "Vy": volume_y,
            "P": pressure,
            "T": temperature,
            "beta": beta,
            "status": FlashStatus(status),
        }

        return flash_result

    def flash_pt_mp(
        self,
        z,
        pressure,
        temperature,
        x_l0,
        w0,
        betas0,
        kinds_x=None,
        kind_w=None,
        max_iters=100,
    ):
        """Multiphase flash with specification of temperature and pressure.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]
        x_l0 : matrix_like
            Initial guess for the main phases mole fractions.
        w0 : array_like
            Initial guess for the reference phase mole fractions.
        betas0 : array_like
            Initial guess for each mole phase fraction. Including the reference
            phase.
        kinds_x : list, optional
            Kinds of the main phases, by default None (will use `stable`).
            Can be "liquid", "vapor" or "stable".
        kind_w : str, optional
            Kind of the reference phase, by default None (will use `stable`).
            Can be "liquid", "vapor" or "stable".
        max_iters : int, optional
            Maximum number of iterations, by default 100

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x_l: main phases mole fractions.
                - w: reference phase mole fractions.
                - betas: mole phase fractions.
                - iters: number of iterations.
                - F: vector of evaluated function values at the last
                  iteration.
        """
        x_l0 = np.asarray(x_l0, order="F")
        kinds_x, kind_w = adjust_root_kind(
            number_of_phases=x_l0.shape[0], kinds_x=kinds_x, kind_w=kind_w
        )

        x_l, w, betas, iters, foo = yaeos_c.solve_mp_flash(
            id=self.id,
            z=z,
            t=temperature,
            p=pressure,
            kinds_x=kinds_x,
            kind_w=kind_w,
            max_iters=max_iters,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
        )

        return {
            "x_l": x_l,
            "w": w,
            "betas": betas,
            "iters": iters,
            "F": foo,
        }

    def flash_vt(self, z, volume: float, temperature: float, k0=None) -> dict:
        """Two-phase split with specification of temperature and volume.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        volume : float
            Molar volume [L/mol]
        temperature : float
            Temperature [K]
        k0 : array_like, optional
            Initial guess for the split, by default None (will use k_wilson)

        Returns
        -------
        dict
            Flash result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar]
                - T: temperature [K]
                - beta: light phase fraction. If beta is -1 flash was not
                        successful, and the volumes are NaN.
                - status: how the flash ended, a
                        :class:`~yaeos.flash_status.FlashStatus`

        Warns
        -----
        RuntimeWarning
            If the flash did not converge or gave NaN. There is no warning if
            it converged without finding a split.

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([507.6, 658.0])        # critical temperatures [K]
            pc = np.array([30.25, 18.20])        # critical pressures [bar]
            w = np.array([0.301261, 0.576385])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Flash calculation
            # will print:
            # {
            #     'x': array([0.26308567, 0.73691433]),
            #     'y': array([0.95858707, 0.04141293]),
            #     'Vx': 0.2417828483590114,
            #     'Vy': 31.706890870110417,
            #     'P': 1.0001131874567775,
            #     'T': 393.15,
            #     'beta': 0.34063818069513246,
            #     'status': <FlashStatus.SPLIT: 1>
            # }

            print(model.flash_vt([0.5, 0.5], 10.96, 393.15))
        """
        if k0 is None:
            k0 = [0 for i in range(len(z))]

        x, y, pressure, temperature, volume_x, volume_y, beta, status = (
            yaeos_c.flash_vt(self.id, z, v=volume, t=temperature, k0=k0)
        )
        warn_flash_failure(
            "flash_vt", status, f"V = {volume} L/mol, T = {temperature} K"
        )

        flash_result = {
            "x": x,
            "y": y,
            "Vx": volume_x,
            "Vy": volume_y,
            "P": pressure,
            "T": temperature,
            "beta": beta,
            "status": FlashStatus(status),
        }

        return flash_result

    def flash_pt_grid(
        self, z, pressures, temperatures, parallel=False
    ) -> dict:
        """Two-phase split with specification of temperature and pressure grid.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressures : array_like
            Pressures grid [bar]
        temperatures : array_like
            Temperatures grid [K]
        parallel : bool, optional
            Use parallel processing, by default False

        Returns
        -------
        dict
            Flash grid result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar]
                - T: temperature [K]
                - beta: light phase fraction
                - status: how the flash of each point ended, an integer array
                        with the values of
                        :class:`~yaeos.flash_status.FlashStatus`

        Warns
        -----
        RuntimeWarning
            One warning for the whole grid, if there are points that did not
            converge or gave NaN.

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76

            tc = np.array([369.83, 507.6])       # critical temperatures [K]
            pc = np.array([42.48, 30.25])        # critical pressures [bar]
            w = np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            temperatures = [350.0, 360.0, 400.0]
            pressures = [10, 20, 30]

            grid = model.flash_pt_grid([0.5, 0.5], pressures, temperatures)

            print(grid["beta"])
        """
        xs, ys, vxs, vys, betas, statuses = yaeos_c.flash_grid(
            self.id, z, pressures, temperatures, parallel=parallel
        )
        warn_flash_failure("flash_pt_grid", statuses, "the given P and T")

        flash = {
            "x": xs,
            "y": ys,
            "Vx": vxs,
            "Vy": vys,
            "P": pressures,
            "T": temperatures,
            "beta": betas,
            "status": statuses,
        }

        return flash

    def saturation_pressure(
        self,
        z,
        temperature: float,
        kind: str = "bubble",
        p0: float = 0,
        y0=None,
    ) -> dict:
        """Saturation pressure at specified temperature.

        Parameters
        ----------
        z: array_like
            Global molar fractions
        temperature: float
            Temperature [K]
        kind: str, optional
            Kind of saturation point, defaults to "bubble". Options are
            "bubble", "dew" and "liquid-liquid".
        p0: float, optional
            Initial guess for pressure [bar]. The default, 0, lets yaeos
            generate its own initial guess.
        y0: array_like, optional
            Initial guess for the incipient phase, by default None
            (will use k_wilson correlation). It is only used if all its
            elements are non-zero.

        Returns
        -------
        dict
            Saturation pressure calculation result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar] (NaN if the calculation failed)
                - T: temperature [K]
                - beta: light phase fraction

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([369.83, 507.6])       # critical temperatures [K]
            pc = np.array([42.48, 30.25])        # critical pressures [bar]
            w = np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Saturation pressure calculation
            # will print:
            # {
            # 'x': array([0.5, 0.5]),
            # 'y': array([0.9210035 , 0.07899651]),
            # 'Vx': 0.11974125553488875,
            # 'Vy': 1.849650524323853,
            # 'T': 350.0,
            # 'P': 12.990142036059941,
            # 'beta': 0.0
            # }

            print(model.saturation_pressure(np.array([0.5, 0.5]), 350.0))
        """
        if y0 is None:
            y0 = np.zeros_like(z)

        p, x, y, volume_x, volume_y, beta = yaeos_c.saturation_pressure(
            id=self.id, z=z, t=temperature, kind=kind, p0=p0, y0=y0
        )

        return {
            "x": x,
            "y": y,
            "Vx": volume_x,
            "Vy": volume_y,
            "T": temperature,
            "P": p,
            "beta": beta,
        }

    def saturation_temperature(
        self, z, pressure: float, kind: str = "bubble", t0: float = 0, y0=None
    ) -> dict:
        """Saturation temperature at specified pressure.

        Parameters
        ----------
        z: array_like
            Global molar fractions
        pressure: float
            Pressure [bar]
        kind: str, optional
            Kind of saturation point, defaults to "bubble". Options are
            "bubble", "dew" and "liquid-liquid".
        t0: float, optional
            Initial guess for temperature [K]. The default, 0, lets yaeos
            generate its own initial guess.
        y0: array_like, optional
            Initial guess for the incipient phase, by default None
            (will use k_wilson correlation). It is only used if all its
            elements are non-zero.

        Returns
        -------
        dict
            Saturation temperature calculation result dictionary with keys:
                - x: heavy phase mole fractions
                - y: light phase mole fractions
                - Vx: heavy phase molar volume [L/mol]
                - Vy: light phase molar volume [L/mol]
                - P: pressure [bar]
                - T: temperature [K] (NaN if the calculation failed)
                - beta: light phase fraction

        Example
        -------
        .. code-block:: python

            import numpy as np

            from yaeos import PengRobinson76


            tc = np.array([369.83, 507.6])       # critical temperatures [K]
            pc = np.array([42.48, 30.25])        # critical pressures [bar]
            w = np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Saturation temperature calculation
            # will print:
            # {
            # 'x': array([0.5, 0.5]),
            # 'y': array([0.9210035 , 0.07899651]),
            # 'Vx': 0.11974125553488875,
            # 'Vy': 1.849650524323853,
            # 'T': 350.0,
            # 'P': 12.99,
            # 'beta': 0.0
            # }

            print(model.saturation_temperature(np.array([0.5, 0.5]), 12.99))
        """
        if y0 is None:
            y0 = np.zeros_like(z)

        t, x, y, volume_x, volume_y, beta = yaeos_c.saturation_temperature(
            id=self.id, z=z, p=pressure, kind=kind, t0=t0, y0=y0
        )

        return {
            "x": x,
            "y": y,
            "Vx": volume_x,
            "Vy": volume_y,
            "T": t,
            "P": pressure,
            "beta": beta,
        }

    # =========================================================================
    # Phase envelopes
    # -------------------------------------------------------------------------
    def _track_unstable_phase(
        self,
        z,
        pressure: float,
        t0: float,
        w0,
        t_max: float,
        dt: float,
        scan_dt: float = 10.0,
    ):
        """Raise the temperature while a trial phase keeps being unstable.

        Starting from an unstable state ``(t0, w0)``, the temperature is
        increased in steps of ``dt``. At each temperature the candidate trial
        phases are the minimum of the stability analysis and the previous
        trial phase; the one with the lowest :math:`tm` is kept while it is
        negative (unstable). At the first stable temperature the region above
        is scanned up to ``t_max`` in steps of ``scan_dt``: if it is unstable
        again (a second liquid-liquid region, stable in between) the tracking
        restarts there, so the result is the highest-temperature unstable
        region found, within ``dt`` of its upper limit. Stable gaps narrower
        than ``scan_dt`` are not detected.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressure : float
            Pressure [bar]
        t0 : float
            Temperature [K] of the unstable state
        w0 : array_like
            Trial phase mole fractions that is unstable at ``t0``
        t_max : float
            Highest temperature [K] to reach
        dt : float
            Temperature step [K] of the tracking
        scan_dt : float, optional
            Temperature step [K] of the scan for another unstable region
            above the one tracked, by default 10.0

        Returns
        -------
        tuple[float, numpy.ndarray]
            Temperature [K] and trial phase mole fractions
        """

        def most_unstable(t, w_prev):
            """Trial phase with the lowest tm at ``t`` and that tm."""
            w_stab = np.asarray(
                self.stability_analysis(z, pressure, t)[0]["w"], dtype=float
            )
            candidates = [w_stab, w_prev]
            tms = [self.stability_tm(z, c, pressure, t) for c in candidates]
            best = int(np.argmin(tms))
            return candidates[best], tms[best]

        t = t0
        w = np.asarray(w0, dtype=float)
        while True:
            # Track the unstable phase up to its upper temperature limit
            while t + dt <= t_max:
                w_next, tm = most_unstable(t + dt, w)
                if tm >= 0:
                    break
                t += dt
                w = w_next

            # Look for another unstable region at higher temperatures
            t_scan = t + dt + scan_dt
            found = False
            while t_scan <= t_max:
                w_next, tm = most_unstable(t_scan, w)
                if tm < 0:
                    t, w = t_scan, w_next
                    found = True
                    break
                t_scan += scan_dt
            if not found:
                return t, w

    def phase_envelope_pt(
        self,
        z,
        kind: str = "dew",
        max_points: int = MAX_POINTS_ENVELOPES,
        t0: float = 150.0,
        p0: float = 1.0,
        w0=None,
        stop_pressure: float = 2500,
        ds0: float = 0.001,
        liquidliquid_min_temperature: float = 100,
    ) -> PTEnvelope:
        """Two phase envelope calculation (PT).

        Parameters
        ----------
        z : array_like
            Global mole fractions
        kind : str, optional
            Kind of saturation point to start the envelope calculation,
            defaults to "dew". Options are
            - "bubble"
            - "dew"
            - "liquid-liquid"
        max_points : int, optional
            Envelope's maximum points to calculate (T, P)
        t0 : float, optional
            Initial guess for temperature [K] for the saturation point of kind:
            `kind`, by default 150.0
        p0 : float, optional
            Initial guess for pressure [bar] for the saturation point of kind:
            `kind`, by default 1.0
        w0 : array_like, optional
            Initial guess for the incipient phase mole fractions,
            by default None In the case of bubble and dew line calculations, it
            will use the k_wilson correlation. In the case of liquid-liquid
            envelope it will make a search for the first unstable component
            when decreasing temperature at the given pressure, and use the
            minimum of the stability analysis at that temperature. Then the
            unstable trial phase is tracked upwards in temperature to the
            cloud point, where the first point is calculated.
        stop_pressure : float, optional
            Stop on pressures above stop_pressure [bar], by default 2500.0.
            If the initial guess pressure is above this value, the
            calculation will stop immediately.
        ds0: float, optional
            Step for the first specified variable, by default 0.001. The
            specified variable is the temperature for bubble and dew lines, and
            pressure for liquid-liquid lines. For bubble and dew lines, the
            step is positive, while for liquid-liquid lines it is negative.
        liquidliquid_min_temperature: float, optional
            Minimum temperature [K] to look for a liquid-liquid separation,
            by default 100. Applies with and without `w0`: a liquid-liquid
            line whose first point converges below it is discarded (empty
            envelope with ``end_status`` ``NOT_CONVERGED`` and a warning).

        Returns
        -------
        PTEnvelope
            PTEnvelope object with the phase envelope information.

        Example
        -------
        .. code-block:: python

            import numpy as np

            import matplotlib.pyplot as plt

            from yaeos import PengRobinson76


            tc = np.array([369.83, 507.6])       # critical temperatures [K]
            pc = np.array([42.48, 30.25])        # critical pressures [bar]
            w = np.array([0.152291, 0.301261])   # acentric factors

            model = PengRobinson76(tc, pc, w)

            # Two phase envelope calculation and plot
            env = model.phase_envelope_pt(
                np.array([0.5, 0.5]),
                t0=150.0,
                p0=1.0
            )

            env.plot()
        """

        if kind == "bubble":
            sat = self.saturation_pressure(z, t0, kind=kind, p0=p0)
            w0 = sat["y"]
            ns0 = len(z) + 3
            p0 = sat["P"]
            kinds_x = ["liquid"]
            kind_w = "vapor"
        elif kind == "dew":
            sat = self.saturation_temperature(z, p0, kind=kind, t0=t0)
            w0 = sat["x"]
            ns0 = len(z) + 3
            t0 = sat["T"]
            kinds_x = ["vapor"]
            kind_w = "liquid"
        elif kind == "liquid-liquid":
            ns0 = len(z) + 2
            if w0 is None:
                # =============================================================
                # Find an initialization for the liquid-liquid envelope
                # -------------------------------------------------------------
                ts = []
                found_liquid_liquid = False

                for i in range(len(z)):
                    w0 = np.zeros_like(z)
                    w0 += 1e-5
                    w0[i] = 1 - np.sum(w0[1:])
                    t = t0
                    tm = 1
                    while tm > -0.01 and t > liquidliquid_min_temperature:
                        tm = self.stability_tm(z, w0, p0, t)
                        t -= 50

                    ts.append(t)

                    if tm < -0.01:
                        found_liquid_liquid = True

                if not found_liquid_liquid:
                    warn("No liquid-liquid region found.")
                    return None

                i = np.argmax(ts)
                # Seed with the most unstable trial phase at the temperature
                # where the instability was found. A nearly pure trial phase
                # is a poor seed: the first point can then converge to
                # the trivial solution or wander near the spinodal.
                t_max = t0
                t0 = ts[i] + 50
                w0 = self.stability_analysis(z, p0, t0)[0]["w"]

                # The scan above stops at a deep instability that can be
                # far below the cloud point (123 K in a CO2 + bicyclohexyl
                # mixture at 1500 bar), and the first Newton solve only
                # converges close to the cloud point (a few K): it slides to
                # the trivial solution otherwise. Track the unstable trial
                # phase upwards, from the stability analysis and from the
                # previous trial phase (the analysis can miss a shallow
                # minimum near criticality), while some of them is unstable.
                t0, w0 = self._track_unstable_phase(
                    z, p0, t0, w0, t_max, LL_SEED_TEMPERATURE_STEP
                )

            kinds_x = ["liquid"]
            kind_w = "liquid"
            ds0 = -ds0

        envelope = self.phase_envelope_pt_mp(
            z,
            x_l0=[z],
            w0=w0,
            betas0=[1],
            t0=t0,
            p0=p0,
            ns0=ns0,
            ds0=ds0,
            max_points=max_points,
            stop_pressure=stop_pressure,
            kinds_x=kinds_x,
            kind_w=kind_w,
        )

        if (
            kind == "liquid-liquid"
            and len(envelope["T"]) > 0
            and envelope["T"][0] < liquidliquid_min_temperature
        ):
            # The first Newton solve can run far from t0 (e.g. to a
            # spurious solution at very low temperature).
            warn(
                "The first liquid-liquid point converged at "
                f"{envelope['T'][0]:.2f} K, below "
                f"liquidliquid_min_temperature = "
                f"{liquidliquid_min_temperature} K: the line is discarded. "
                "Try another w0 or t0."
            )
            envelope = envelope[:0]
            envelope.end_status = EnvelopeStatus.NOT_CONVERGED

        return envelope

    def phase_envelope_px(
        self,
        z0,
        zi,
        temperature,
        kind="bubble",
        max_points=MAX_POINTS_ENVELOPES,
        p0=None,
        w0=None,
        a0=1e-2,
        ns0=None,
        ds0=1e-5,
        stop_pressure=5000,
    ) -> PXEnvelope:
        """Two phase envelope calculation (PX).

        Calculation of a phase envelope that starts at a given composition and
        is related to another composition with some proportion.

        Parameters
        ----------
        z0 : array_like
            Initial global mole fractions
        zi : array_like
            Final global mole fractions
        temperature : float
            Temperature [K]
        kind : str, optional
            Kind of saturation point to start the envelope calculation,
            defaults to "bubble". Options are
            - "bubble"
            - "dew"
        max_points : int, optional
            Envelope's maximum points to calculate.
        p0 : float, optional
            Initial guess for pressure [bar] for the saturation point of kind:
            `kind`, by default None. The first point is tried in order from:
            the saturation point computed from `p0` (if given); the vapor
            pressure of `z0` with infinite-dilution equilibrium ratios (when
            `z0` is a pure component below its critical temperature); the
            saturation points computed from 10 and 100 bar. A start whose
            first point does not converge, or converges to the trivial
            solution (equal phases), is discarded. If every start fails the
            returned envelope is empty and its `end_status` is
            :attr:`~yaeos.envelopes.EnvelopeStatus.NOT_CONVERGED`.
        w0 : array_like, optional
            Initial guess for the incipient phase, by default None
            (will use k_wilson correlation)
        a0 : float, optional
            Initial molar fraction of composition `zi`, by default 0.01
        ns0 : int, optional
            Initial specified variable number, by default None (which selects
            alpha, ``len(z0) + 3``).
            The first `n=len(z)` values correspond to the K-values,
            `len(z)+1` is the main phase molar fraction (usually one) and
            the last two values are the pressure and alpha.
        ds0 : float, optional
            Step for the first specified variable, by default 1e-5
        stop_pressure : float, optional
            The line ends at pressures above `stop_pressure` [bar], by
            default 5000.

        Returns
        -------
        PXEnvelope
            PX envelope object.
        """
        if ns0 is None:
            ns0 = len(z0) + 3

        zi = np.array(zi)
        z0 = np.array(z0)

        if w0 is None:
            w0 = np.zeros_like(z0)

        z = a0 * zi + (1 - a0) * z0

        if kind == "dew":
            kind_x = ["vapor"]
            kind_w = "liquid"
        else:
            kind_x = ["liquid"]
            kind_w = "vapor"

        def from_saturation(p_start):
            sat = self.saturation_pressure(
                z, temperature=temperature, kind=kind, p0=p_start, y0=w0
            )
            w = sat["x"] if kind == "dew" else sat["y"]
            return sat["P"], w

        def from_pure_component():
            # Pure z0 below its critical temperature: start at its vapor
            # pressure with the infinite-dilution equilibrium ratios.
            pure = np.flatnonzero(z0)
            if len(pure) != 1:
                return None
            psat = self.pure_saturation_pressure(int(pure[0]), temperature)[
                "P"
            ]
            if not (np.isfinite(psat) and psat > 0):
                return None
            lnphi_l = self.lnphi_pt(z0, psat, temperature, root="liquid")
            lnphi_v = self.lnphi_pt(z0, psat, temperature, root="vapor")
            k = np.exp(lnphi_l - lnphi_v)
            w = z / k if kind == "dew" else k * z
            return psat, w / np.sum(w)

        starts = [] if p0 is None else [lambda: from_saturation(p0)]
        starts += [
            from_pure_component,
            lambda: from_saturation(10.0),
            lambda: from_saturation(100.0),
        ]

        envelope = None
        for start in starts:
            seed = start()
            if seed is None:
                continue
            p_seed, w_seed = seed
            if not (np.isfinite(p_seed) and p_seed > 0):
                continue
            if not np.all(np.isfinite(w_seed)):
                continue
            envelope = self.phase_envelope_px_mp(
                z0,
                zi,
                temperature,
                x_l0=[z],
                w0=w_seed,
                betas0=[1],
                p0=p_seed,
                alpha0=a0,
                ns0=ns0,
                ds0=ds0,
                max_points=max_points,
                kinds_x=kind_x,
                kind_w=kind_w,
                stop_pressure=stop_pressure,
            )
            if envelope.end_status != EnvelopeStatus.NOT_CONVERGED:
                break

        if envelope is None:
            # No usable start: the trivial first point gives an empty
            # envelope with the NOT_CONVERGED status.
            envelope = self.phase_envelope_px_mp(
                z0,
                zi,
                temperature,
                x_l0=[z],
                w0=z,
                betas0=[1],
                p0=10.0,
                alpha0=a0,
                ns0=ns0,
                ds0=ds0,
                max_points=max_points,
                kinds_x=kind_x,
                kind_w=kind_w,
                stop_pressure=stop_pressure,
            )

        return envelope

    def phase_envelope_tx(
        self,
        z0,
        zi,
        pressure,
        kind="bubble",
        max_points=MAX_POINTS_ENVELOPES,
        t0=150.0,
        a0=0.001,
        ns0=None,
        ds0=0.1,
        w0=None,
    ) -> TXEnvelope:
        """Two phase envelope calculation (TX).

        Calculation of a phase envelope that starts at a given composition and
        is related to another composition with some proportion.

        Parameters
        ----------
        z0 : array_like
            Initial global mole fractions
        zi : array_like
            Final global mole fractions
        pressure : float
            Pressure [bar]
        kind : str, optional
            Kind of saturation point to start the envelope calculation,
            defaults to "bubble". Options are
            - "bubble"
            - "dew"
        max_points : int, optional
            Envelope's maximum points to calculate (P, X).
        t0 : float, optional
            Initial guess for temperature [K] for the saturation point of kind:
            `kind`, by default 150.0
        a0 : float, optional
            Initial molar fraction of composition `zi`, by default 0.001
        ns0 : int, optional
            Initial specified variable number, by default None (which selects
            alpha, ``len(z0) + 3``).
            The first `n=len(z)` values correspond to the K-values,
            `len(z)+1` is the main phase molar fraction (usually one) and
            the last two values are the temperature and alpha.
        ds0 : float, optional
            Step for the first specified variable, by default 0.1
        w0 : array_like, optional
            Initial guess for the incipient phase, by default None
            (will use k_wilson correlation)

        Returns
        -------
        TXEnvelope
            TX envelope object.
        """
        zi = np.array(zi)
        z0 = np.array(z0)

        if not ns0:
            ns0 = len(z0) + 3

        if w0 is None:
            w0 = np.zeros_like(z0)

        z = a0 * zi + (1 - a0) * z0
        sat = self.saturation_temperature(
            z, pressure=pressure, kind=kind, t0=t0, y0=w0
        )

        if kind == "dew":
            w0 = sat["x"]
            kind_x = ["vapor"]
            kind_w = "liquid"
        else:
            w0 = sat["y"]
            kind_x = ["liquid"]
            kind_w = "vapor"

        envelope = self.phase_envelope_tx_mp(
            z0=z0,
            zi=zi,
            p=pressure,
            x_l0=[z],
            w0=w0,
            betas0=[1],
            t0=t0,
            alpha0=a0,
            ns0=ns0,
            ds0=ds0,
            max_points=max_points,
            kinds_x=kind_x,
            kind_w=kind_w,
        )

        return envelope

    def phase_envelope_pt3(
        self,
        z,
        x0,
        y0,
        w0,
        beta0,
        t0,
        p0,
        specified_variable=None,
        first_step=None,
        kinds_x=None,
        kind_w=None,
        max_points=MAX_POINTS_ENVELOPES,
        stop_pressure=2500,
    ) -> PTEnvelope:
        """
        Three-phase envelope tracing method.

        Calculation of a three-phase envelope that starts with an estimated
        compositions, pressure, temperature and phase fractions.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        x0 : array_like
            Initial phase x mole fractions
        y0 : array_like
            Initial phase y mole fractions
        w0 : array_like
            Initial incipient phase w mole fractions
        beta0 : float
            Initial phase fraction between x and y
        t0 : float
            Initial temperature [K]
        p0 : float
            Initial pressure [bar]
        specified_variable : int, optional
            Initial specified variable number, by default 2*len(z)+2+2
            (temperature).  The first `n=(1,len(z))` values correspond to
            the K-values between phase x and w, the next `n=(len(z)+1,
            2*len(z))` are the K-values between phase y and w. The next two
            values are the beta values of the main phases, then the pressure
            and finally temperature.
        first_step : float, optional
            Step for the specified variable, by default 0.1
        kinds_x : list, optional
            Kinds of the main phases, by default None (will use "stable")
        kind_w : str, optional
            Kind of the reference phase, by default None (will use "stable")
        max_points : int, optional
            Maximum number of points to calculate
        stop_pressure : float, optional
            Stop at pressure above stop_pressure [bar], default 2500

        Returns
        -------
        PTEnvelope
            PT envelope object.
        """
        np = 2
        if specified_variable is None:
            specified_variable = 2 * len(z) + np + 2

        if first_step is None:
            first_step = 0.1

        envelope = self.phase_envelope_pt_mp(
            z=z,
            x_l0=[x0, y0],
            w0=w0,
            betas0=[1 - beta0, beta0],
            t0=t0,
            p0=p0,
            ns0=specified_variable,
            ds0=first_step,
            beta_w=0,
            kinds_x=kinds_x,
            kind_w=kind_w,
            max_points=max_points,
            stop_pressure=stop_pressure,
        )

        return envelope

    def phase_envelope_px3(
        self,
        z0,
        zi,
        T,
        x0,
        y0,
        w0,
        beta0,
        a0,
        p0,
        specified_variable=None,
        first_step=None,
        max_points=MAX_POINTS_ENVELOPES,
        kinds_x=None,
        kind_w=None,
    ) -> PXEnvelope:
        """
        Three-phase envelope tracing method.

        Calculation of a three-phase envelope that starts with an estimated
        compositions, pressure, temperature and phase fractions.

        Parameters
        ----------
        z0 : array_like
            Global mole fractions of the original fluid
        zi : array_like
            Global mole fractions of the other fluid
        T : float
            Temperature [K]
        x0 : array_like
            Initial phase x mole fractions
        y0 : array_like
            Initial phase y mole fractions
        w0 : array_like
            Initial incipient phase w mole fractions
        beta0 : float
            Initial phase fraction between x and y
        a0 : float
            Initial molar fraction of the other fluid
        p0 : float
            Initial pressure [bar]
        specified_variable : int, optional
            Initial specified variable number, by default 2*len(z0)+2
            (the molar fraction of phase y).  The first `n=(1,len(z))` values correspond to
            the K-values between phase x and w, the next `n=(len(z)+1,
            2*len(z))` are the K-values between phase y and w. The next two
            values are the beta values of the main phases, then the pressure
            and finally the molar relation between the two fluids.
        first_step : float, optional
            Step for the specified variable, by default 0.1
        max_points : int, optional
            Maximum number of points to calculate
        kinds_x : list, optional
            Kinds of the main phases, by default None (will use "stable").
            Options are "stable", "liquid" and "vapor".
        kind_w : str, optional
            Kind of the reference phase, by default None (will use "stable").
            Options are "stable", "liquid" and "vapor".

        Returns
        -------
        PXEnvelope
            PX envelope object.
        """
        if specified_variable is None:
            specified_variable = 2 * len(z0) + 2

        if first_step is None:
            first_step = 0.1

        kinds_x, kind_w = adjust_root_kind(
            number_of_phases=2, kinds_x=kinds_x, kind_w=kind_w
        )

        envelope = self.phase_envelope_px_mp(
            z0=z0,
            zi=zi,
            t=T,
            x_l0=[x0, y0],
            w0=w0,
            betas0=[1 - beta0, beta0],
            p0=p0,
            alpha0=a0,
            ns0=specified_variable,
            ds0=first_step,
            max_points=max_points,
            kinds_x=kinds_x,
            kind_w=kind_w,
        )
        return envelope

    def phase_envelope_pt_mp(
        self,
        z,
        x_l0,
        w0,
        betas0,
        p0,
        t0,
        ns0,
        ds0,
        beta_w=0,
        kinds_x=None,
        kind_w=None,
        max_points=MAX_POINTS_ENVELOPES,
        stop_pressure=2500,
        allow_negative_betas=False,
        min_pressure=1e-5,
        min_temperature=200,
    ) -> PTEnvelope:
        """Multi-phase PT envelope.

        Calculate a PT phase envelope with a preselected number of phases.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        x_l0 : array_like, matrix [number of phases, number of components]
            A matrix where each row is the composition of a main phase.
            Guess for first point.
        w0 : array_like
            Composition of the reference (usually incipient) phase. Guess for
            first point.
        betas0 : array_like
            Molar fraction of each main phase. Guess for first point.
        p0 : float
            Pressure guess for first point [bar]
        t0 : float
            Temperature guess for first point [K]
        ns0 : int
            Initial specified variable number (1-based). From 1 to
            `number_of_phases*number_of_components` it corresponds to the
            ln K-values of each main phase with respect to the reference
            phase. The next `number_of_phases` values correspond to the
            molar fraction (beta) of each main phase. The last two values are
            the pressure and the temperature, respectively.
        ds0 : float
            Step for the first specified variable.
        beta_w : float, optional
            Molar fraction of the reference phase, by default 0 (incipient
            phase).
        kinds_x : list of str, optional
            Kinds of the main phases ("stable", "liquid" or "vapor"), by
            default None (will use "stable").
        kind_w : str, optional
            Kind of the reference phase ("stable", "liquid" or "vapor"), by
            default None (will use "stable").
        max_points : int, optional
            Maximum number of points to calculate.
        stop_pressure : float, optional
            Stop at pressures above stop_pressure [bar], by default 2500.
        allow_negative_betas : bool, optional
            Allow negative main-phase molar fractions while tracing the
            envelope, by default False.
        min_pressure : float, optional
            Stop at pressures below min_pressure [bar], by default 1e-5.
        min_temperature : float, optional
            Stop at temperatures below min_temperature [K] (while both
            temperature and pressure decrease), by default 200.

        Returns
        -------
        PTEnvelope
            PT envelope object.
        """
        x_l0 = np.array(x_l0)

        number_of_phases = x_l0.shape[0]

        kinds_x, kind_w = adjust_root_kind(
            number_of_phases=number_of_phases, kinds_x=kinds_x, kind_w=kind_w
        )

        (
            x_ls,
            ws,
            betas,
            ps,
            ts,
            iters,
            ns,
            x_kinds,
            w_kinds,
            pcs,
            tcs,
            status,
        ) = yaeos_c.pt_mp_phase_envelope(
            id=self.id,
            np=number_of_phases,
            z=z,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
            t0=t0,
            p0=p0,
            ns0=ns0,
            ds0=ds0,
            beta_w=beta_w,
            kinds_x=kinds_x,
            kind_w=kind_w,
            max_points=max_points,
            stop_pressure=stop_pressure,
            allow_negative_betas=allow_negative_betas,
            min_pressure=min_pressure,
            min_temperature=min_temperature,
        )

        x_kinds = x_kinds.astype(str)
        w_kinds = w_kinds.astype(str)
        x_kinds = np.char.strip(x_kinds)
        w_kinds = np.char.strip(w_kinds)

        envelope = PTEnvelope(
            global_composition=z,
            main_phases_compositions=x_ls,
            reference_phase_compositions=ws,
            reference_phase_kinds=w_kinds,
            main_phases_kinds=x_kinds,
            main_phases_molar_fractions=betas,
            pressures=ps,
            temperatures=ts,
            iterations=iters,
            specified_variable=ns,
            critical_pressures=pcs,
            critical_temperatures=tcs,
            end_status=status,
        )

        return envelope

    def phase_envelope_px_mp(
        self,
        z0,
        zi,
        t,
        x_l0,
        w0,
        betas0,
        p0,
        ns0,
        ds0,
        alpha0=0,
        beta_w=0,
        max_points=MAX_POINTS_ENVELOPES,
        kinds_x=None,
        kind_w=None,
        stop_pressure=5000,
    ) -> PXEnvelope:
        """Multi-phase PX envelope.

        Calculate a phase envelope with a preselected number of phases.

        Parameters
        ----------
        z0: float, array_like
            Original Fluid.
        zi: float, array_like
            Other fluid.
        t: float
            Temperature [K]
        x_l0: float, matrix [number of phases, number of components]
            A matrix where each row is the composition of a main phase.
            Guess for first point.
        w0: float, array_like
            Composition of the reference (usually incipient) phase.
            Guess for first point
        betas0: float, array_like
            Molar fraction of each main phase. Guess for first point
        p0: float
            Pressure guess for first point [bar]
        ns0: int
            Initial specified variable number (1-based). From 1 to
            `number_of_phases*number_of_components` it corresponds to the
            ln K-values of each main phase with respect to the reference
            phase. The next `number_of_phases` values correspond to the
            molar fraction (beta) of each main phase. The last two values are
            the pressure and the molar relation between the two fluids
            (alpha), respectively.
        ds0: float
            Step for the first specified variable.
        alpha0: float, optional
            Initial molar fraction of fluid `zi`, by default 0.
        beta_w: float, optional
            Molar fraction of the reference phase, by default 0 (incipient
            phase).
        max_points: int, optional
            Maximum number of points to calculate.
        kinds_x: list(str), optional
            List of kinds of main phases, defaults to stable. Options are
            "stable", "liquid" and "vapor".
        kind_w: str, optional
            Kind of reference phase, defaults to stable. Options are
            "stable", "liquid" and "vapor".
        stop_pressure: float, optional
            The line ends at pressures above `stop_pressure` [bar], by
            default 5000.

        Returns
        -------
        PXEnvelope
            PX envelope object.
        """
        x_l0 = np.array(x_l0, order="F")

        number_of_phases = x_l0.shape[0]

        kinds_x, kind_w = adjust_root_kind(
            number_of_phases=number_of_phases, kinds_x=kinds_x, kind_w=kind_w
        )

        (
            x_ls,
            ws,
            betas,
            ps,
            alphas,
            iters,
            ns,
            x_kinds,
            w_kinds,
            pcs,
            acs,
            status,
        ) = yaeos_c.px_mp_phase_envelope(
            id=self.id,
            np=number_of_phases,
            z0=z0,
            zi=zi,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
            t=t,
            beta_w=beta_w,
            kinds_x=kinds_x,
            kind_w=kind_w,
            alpha0=alpha0,
            p0=p0,
            ns0=ns0,
            ds0=ds0,
            max_points=max_points,
            stop_pressure=stop_pressure,
        )

        return PXEnvelope(
            temperature=t,
            global_composition_0=z0,
            global_composition_i=zi,
            main_phases_compositions=x_ls,
            reference_phase_compositions=ws,
            main_phases_molar_fractions=betas,
            pressures=ps,
            alphas=alphas,
            iterations=iters,
            specified_variable=ns,
            critical_pressures=pcs,
            critical_alphas=acs,
            main_phases_kinds=x_kinds,
            reference_phase_kinds=w_kinds,
            end_status=status,
        )

    def phase_envelope_tx_mp(
        self,
        z0,
        zi,
        p,
        x_l0,
        w0,
        betas0,
        t0,
        ns0,
        ds0,
        alpha0=0,
        beta_w=0,
        max_points=MAX_POINTS_ENVELOPES,
        kinds_x=None,
        kind_w=None,
    ) -> TXEnvelope:
        """Multi-phase TX envelope.

        Calculate a TX phase envelope with a preselected number of phases.

        Parameters
        ----------
        z0 : array_like
            Original fluid global mole fractions.
        zi : array_like
            Other fluid global mole fractions.
        p : float
            Pressure [bar]
        x_l0 : array_like, matrix [number of phases, number of components]
            A matrix where each row is the composition of a main phase.
            Guess for first point.
        w0 : array_like
            Composition of the reference (usually incipient) phase. Guess for
            first point.
        betas0 : array_like
            Molar fraction of each main phase. Guess for first point.
        t0 : float
            Temperature guess for first point [K]
        ns0 : int
            Initial specified variable number (1-based). From 1 to
            `number_of_phases*number_of_components` it corresponds to the
            ln K-values of each main phase with respect to the reference
            phase. The next `number_of_phases` values correspond to the
            molar fraction (beta) of each main phase. The last two values are
            the temperature and the molar relation between the two fluids
            (alpha), respectively.
        ds0 : float
            Step for the first specified variable.
        alpha0 : float, optional
            Initial molar fraction of fluid `zi`, by default 0.
        beta_w : float, optional
            Molar fraction of the reference phase, by default 0 (incipient
            phase).
        max_points : int, optional
            Maximum number of points to calculate.
        kinds_x : list of str, optional
            Kinds of the main phases ("stable", "liquid" or "vapor"), by
            default None (will use "stable").
        kind_w : str, optional
            Kind of the reference phase ("stable", "liquid" or "vapor"), by
            default None (will use "stable").

        Returns
        -------
        TXEnvelope
            TX envelope object.
        """
        x_l0 = np.array(x_l0, order="F")

        number_of_phases = x_l0.shape[0]

        kinds_x, kind_w = adjust_root_kind(
            number_of_phases=number_of_phases, kinds_x=kinds_x, kind_w=kind_w
        )

        (
            x_ls,
            ws,
            betas,
            ts,
            alphas,
            iters,
            ns,
            main_kinds,
            ref_kinds,
            tcs,
            acs,
            status,
        ) = yaeos_c.tx_mp_phase_envelope(
            id=self.id,
            np=number_of_phases,
            z0=z0,
            zi=zi,
            p=p,
            beta_w=beta_w,
            kinds_x=kinds_x,
            kind_w=kind_w,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
            alpha0=alpha0,
            t0=t0,
            ns0=ns0,
            ds0=ds0,
            max_points=max_points,
        )

        return TXEnvelope(
            pressure=p,
            global_composition_0=z0,
            global_composition_i=zi,
            main_phases_compositions=x_ls,
            reference_phase_compositions=ws,
            main_phases_molar_fractions=betas,
            temperatures=ts,
            alphas=alphas,
            iterations=iters,
            specified_variable=ns,
            critical_temperatures=tcs,
            critical_alphas=acs,
            end_status=status,
            main_phases_kinds=main_kinds,
            reference_phase_kinds=ref_kinds,
        )

    def phase_envelope_pt_from_dsp(
        self,
        z,
        env1: PTEnvelope,
        env2: PTEnvelope,
        dbeta0=1e-5,
        max_points=MAX_POINTS_ENVELOPES,
        stop_pressure=2500,
        min_pressure=1e-5,
        min_temperature=200,
        main_phase_tol=1e-2,
    ) -> list:
        r"""Calculate PT phase envelopes from a DSP.

        This method calculates the phase envelopes that start at the
        intersection of two PT envelopes, `env1` and `env2`. Both lines must
        share their main phases there (a double saturation point, DSP). A
        crossing where they do not (the lines only cross in the PT plane) is
        skipped with a warning.

        Two lines with one more phase start at each DSP (both with the new
        reference phase incipient, beta = 0):

        - ``dsp_1``: main phases of `env1` plus the incipient phase of
          `env2`; the incipient phase of `env1` stays the reference phase.
        - ``dsp_2``: main phases of `env2` plus the incipient phase of
          `env1`; the incipient phase of `env2` stays the reference phase.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        env1 : PTEnvelope
            First PT envelope object
        env2 : PTEnvelope
            Second PT envelope object
        dbeta0 : float, optional
            Initial step for the beta values, by default 1e-5
        max_points : int, optional
            Maximum number of points to calculate
        stop_pressure : float, optional
            Stop at pressures above stop_pressure [bar], by default 2500
        min_pressure : float, optional
            Stop at pressures below min_pressure [bar], by default 1e-5
        min_temperature : float, optional
            Stop at temperatures below min_temperature [K] (while both
            temperature and pressure decrease), by default 200
        main_phase_tol : float or None, optional
            Largest mole-fraction difference between the main phases of the
            two envelopes at a crossing (interpolated along each line) for
            it to count as a DSP, by default 1e-2. At a DSP of oil B71
            (PR78 + QMR) they differ by ~3e-4; at a crossing of two
            three-phase lines with different main phases, by 0.03-0.05.
            ``None`` disables the check.

        Returns
        -------
        tuple[list, list, list]
            ``(dsps, locs_1, locs_2)``: ``dsps`` is a list of lists of two
            PTEnvelope objects ``[dsp_1, dsp_2]``, one pair for each
            intersection point; ``locs_1`` and ``locs_2`` are the indices of
            the points of `env1` and `env2` closest to each intersection
            (in :math:`|\Delta T| + |\Delta P|`). The closest point can lie
            on either side of the crossing, so ``env[:loc]`` may stop one
            point short of it or include one point past it. The new lines
            are seeded with the phase compositions at those points. If more
            than 5 intersections are found, a warning is issued and three
            empty lists are returned.
        """
        nc = env1.number_of_components
        phases = env1.number_of_phases + 1

        temperatures, pressures, *_ = intersection(
            env1["T"], env1["P"], env2["T"], env2["P"]
        )

        dsps = []
        locs_1 = []
        locs_2 = []

        if len(temperatures) > 5:
            warn("""More than 5 intersection points found.
                Assuming overlaped lines""")
            return dsps, locs_1, locs_2

        for t, p in zip(temperatures, pressures):
            if main_phase_tol is not None:
                mismatch = _main_phase_mismatch(
                    _phases_at_crossing(env1, t, p),
                    _phases_at_crossing(env2, t, p),
                )
                if mismatch > main_phase_tol:
                    warn(
                        f"The envelopes cross at T = {t:.2f} K, "
                        f"P = {p:.2f} bar, but their main phases differ "
                        f"(by {mismatch:.3g} in mole fraction): not a DSP, "
                        "skipped."
                    )
                    continue

            env1_loc = np.argmin(np.abs(env1["T"] - t) + np.abs(env1["P"] - p))
            env2_loc = np.argmin(np.abs(env2["T"] - t) + np.abs(env2["P"] - p))

            betas_1 = env1.main_phases_molar_fractions[env1_loc, :]
            betas_2 = env2.main_phases_molar_fractions[env2_loc, :]

            w0 = env1.reference_phase_compositions[env1_loc]
            y0 = env2.reference_phase_compositions[env2_loc]

            # Add to the compositions of the main phases the composition of
            # the oposite reference phase.
            x_l1 = np.vstack(
                (env1.main_phases_compositions[env1_loc, :, :], y0)
            )
            x_l2 = np.vstack(
                (env2.main_phases_compositions[env2_loc, :, :], w0)
            )

            # Convert the kinds to the correct format. Saving first as *_ to
            # avoid issues.
            kinds_x_1 = env1.main_phases_kinds[env1_loc, :]
            kinds_x_2 = env2.main_phases_kinds[env2_loc, :]
            kind_w_1 = env1.reference_phase_kinds[env1_loc]
            kind_w_2 = env2.reference_phase_kinds[env2_loc]
            dsp_1 = self.phase_envelope_pt_mp(
                z=z,
                x_l0=x_l1,
                w0=w0,
                betas0=[*betas_1, 0],
                p0=p,
                t0=t,
                ns0=phases * nc + phases,
                ds0=dbeta0,
                beta_w=0,
                kinds_x=[*kinds_x_1, kind_w_2],
                kind_w=kind_w_1,
                max_points=max_points,
                stop_pressure=stop_pressure,
                min_pressure=min_pressure,
                min_temperature=min_temperature,
            )

            dsp_2 = self.phase_envelope_pt_mp(
                z=z,
                x_l0=x_l2,
                w0=y0,
                betas0=[*betas_2, 0],
                p0=p,
                t0=t,
                ns0=phases * nc + phases,
                ds0=dbeta0,
                beta_w=0,
                kinds_x=[*kinds_x_2, kind_w_1],
                kind_w=kind_w_2,
                max_points=max_points,
                stop_pressure=stop_pressure,
                min_pressure=min_pressure,
                min_temperature=min_temperature,
            )

            locs_1.append(env1_loc)
            locs_2.append(env2_loc)
            dsps.append([dsp_1, dsp_2])

        return dsps, locs_1, locs_2

    def phase_envelope_pt_from_terminal_dsp(
        self,
        z,
        env: PTEnvelope,
        ds0=1e-3,
        dbeta0=1e-5,
        max_points=MAX_POINTS_ENVELOPES,
        stop_pressure=2500,
        min_pressure=1e-5,
        min_temperature=200,
    ) -> dict:
        r"""Calculate the PT lines that meet where a line ends at a DSP.

        A multiphase line that ends because the fraction of one of its main
        phases reaches zero (``end_status`` is
        ``EnvelopeStatus.PHASE_FRACTION_LIMIT``) ends at a double saturation
        point (DSP): two phases are incipient there, the vanishing main
        phase :math:`x_v` and the reference phase :math:`w`. With :math:`X`
        the other main phases, four lines meet at that point:

        - ``env`` itself: main phases :math:`X, x_v`, incipient :math:`w`;
        - ``swapped``: main phases :math:`X, w`, incipient :math:`x_v`
          (the same number of phases as ``env``, started with zero
          fraction of :math:`w` and traced as it grows);
        - ``without_vanishing``: main phases :math:`X`, incipient :math:`w`
          (one phase less), traced in both directions from the DSP;
        - ``vanishing_incipient``: main phases :math:`X`, incipient
          :math:`x_v` (one phase less), traced in both directions.

        The DSP is located by linear interpolation of the last two points of
        ``env`` to zero fraction of :math:`x_v` (the last point already has
        a slightly negative one). The root kinds of the phases are those of
        ``env``, and the fractions of :math:`X` are normalized to add up to
        one.

        Parameters
        ----------
        z : array_like
            Global mole fractions.
        env : PTEnvelope
            Line with at least two main phases that ended with
            ``EnvelopeStatus.PHASE_FRACTION_LIMIT``.
        ds0 : float, optional
            First step in :math:`\ln P` of the lines with one phase less, by
            default 1e-3. Each is traced with ``ds0`` and ``-ds0``.
        dbeta0 : float, optional
            First step of the fraction of :math:`w` in ``swapped``, by
            default 1e-5.
        max_points : int, optional
            Maximum number of points of each line.
        stop_pressure : float, optional
            Stop at pressures above stop_pressure [bar], by default 2500.
        min_pressure : float, optional
            Stop at pressures below min_pressure [bar], by default 1e-5.
        min_temperature : float, optional
            Stop at temperatures below min_temperature [K] (while both
            temperature and pressure decrease), by default 200.

        Returns
        -------
        dict
            ``"T"`` and ``"P"``: temperature [K] and pressure [bar] of the
            DSP; ``"vanishing_phase"``: index of :math:`x_v` among the main
            phases of ``env``; ``"swapped"``: PTEnvelope;
            ``"without_vanishing"`` and ``"vanishing_incipient"``: lists of
            two PTEnvelope, traced with increasing and decreasing pressure
            at the first step.

        Raises
        ------
        ValueError
            If ``env`` did not end with ``PHASE_FRACTION_LIMIT``, has fewer
            than two main phases or fewer than two points.
        """
        if env.end_status != EnvelopeStatus.PHASE_FRACTION_LIMIT:
            raise ValueError(
                "phase_envelope_pt_from_terminal_dsp needs a line that ended "
                "with EnvelopeStatus.PHASE_FRACTION_LIMIT, got "
                f"{env.end_status}."
            )
        n_main = env.number_of_phases
        if n_main < 2 or len(env["T"]) < 2:
            raise ValueError(
                "phase_envelope_pt_from_terminal_dsp needs a line with at "
                "least two main phases and two points, got "
                f"{n_main} main phases and {len(env['T'])} points."
            )
        nc = env.number_of_components

        betas = env.main_phases_molar_fractions
        vanishing = int(np.argmin(betas[-1]))
        others = [i for i in range(n_main) if i != vanishing]

        # Interpolate to beta_v = 0 between the last two points.
        b_prev, b_last = betas[-2, vanishing], betas[-1, vanishing]
        f = 1.0 if b_prev == b_last else b_prev / (b_prev - b_last)
        f = float(np.clip(f, 0, 1))

        def at_dsp(values):
            return (1 - f) * values[-2] + f * values[-1]

        t0 = at_dsp(env["T"])
        p0 = at_dsp(env["P"])
        x_main = at_dsp(env.main_phases_compositions)
        w = at_dsp(env.reference_phase_compositions)
        betas0 = at_dsp(betas)[others]
        betas0 = betas0 / betas0.sum()

        kinds_main = env.main_phases_kinds[-1]
        kind_w = env.reference_phase_kinds[-1]
        kinds_others = [kinds_main[i] for i in others]
        kind_v = kinds_main[vanishing]
        x_others = x_main[others]
        x_v = x_main[vanishing]

        limits = {
            "max_points": max_points,
            "stop_pressure": stop_pressure,
            "min_pressure": min_pressure,
            "min_temperature": min_temperature,
        }

        def one_phase_less(incipient, kind_incipient):
            # Specify ln P: the first point is the DSP itself.
            ns_p = (n_main - 1) * nc + (n_main - 1) + 1
            return [
                self.phase_envelope_pt_mp(
                    z=z,
                    x_l0=x_others,
                    w0=incipient,
                    betas0=betas0,
                    p0=p0,
                    t0=t0,
                    ns0=ns_p,
                    ds0=step,
                    beta_w=0,
                    kinds_x=kinds_others,
                    kind_w=kind_incipient,
                    **limits,
                )
                for step in (ds0, -ds0)
            ]

        # Same phases as env with w as a main phase in place of x_v, its
        # fraction (zero at the DSP) specified.
        x_swapped = x_main.copy()
        x_swapped[vanishing] = w
        betas_swapped = np.zeros(n_main)
        betas_swapped[others] = betas0
        kinds_swapped = list(kinds_main)
        kinds_swapped[vanishing] = kind_w
        swapped = self.phase_envelope_pt_mp(
            z=z,
            x_l0=x_swapped,
            w0=x_v,
            betas0=betas_swapped,
            p0=p0,
            t0=t0,
            ns0=n_main * nc + vanishing + 1,
            ds0=dbeta0,
            beta_w=0,
            kinds_x=kinds_swapped,
            kind_w=kind_v,
            **limits,
        )

        return {
            "T": t0,
            "P": p0,
            "vanishing_phase": vanishing,
            "swapped": swapped,
            "without_vanishing": one_phase_less(w, kind_w),
            "vanishing_incipient": one_phase_less(x_v, kind_v),
        }

    def phase_envelope_px_from_dsp(
        self, z0, zi, env1: PXEnvelope, env2: PXEnvelope, dbeta0=1e-5
    ) -> list:
        """Calculate PX phase envelopes from a DSP.

        This method calculates the phase envelope at the intersection of two
        PX envelopes, `env1` and `env2`.

        Parameters
        ----------
        z0 : array_like
            Global mole fractions of the original fluid
        zi : array_like
            Global mole fractions of the other fluid
        env1 : PXEnvelope
            First PX envelope object
        env2 : PXEnvelope
            Second PX envelope object
        dbeta0 : float, optional
            Initial step for the beta values, by default 1e-5

        Returns
        -------
        list
            List of lists of two PXEnvelope objects, one for each intersection
            point.
        """
        temperature = env1.temperature
        t2 = env2.temperature
        if temperature != t2:
            raise ValueError(
                "The temperatures of the envelopes must be the same"
            )

        nc = env1.number_of_components
        phases = env1.number_of_phases + 1
        alphas, pressures, *_ = intersection(
            env1["a"], env1["P"], env2["a"], env2["P"]
        )
        dsps = []

        for a, p in zip(alphas, pressures):
            env1_loc = np.argmin(abs(env1["a"] - a) + abs(env1["P"] - p))
            env2_loc = np.argmin(abs(env2["a"] - a) + abs(env2["P"] - p))

            betas_1 = env1.main_phases_molar_fractions[env1_loc, :]
            betas_2 = env2.main_phases_molar_fractions[env2_loc, :]

            w0 = env1.reference_phase_compositions[env1_loc]
            y0 = env2.reference_phase_compositions[env2_loc]

            x_l1 = np.vstack(
                (env1.main_phases_compositions[env1_loc, :, :], y0)
            )
            x_l2 = np.vstack(
                (env1.main_phases_compositions[env1_loc, :, :], w0)
            )

            dsp_1 = self.phase_envelope_px_mp(
                z0=z0,
                zi=zi,
                t=temperature,
                x_l0=x_l1,
                w0=w0,
                betas0=[*betas_1, 0],
                p0=p,
                alpha0=a,
                ns0=phases * nc + phases,
                ds0=dbeta0,
                beta_w=0,
                max_points=MAX_POINTS_ENVELOPES,
            )

            dsp_2 = self.phase_envelope_px_mp(
                z0=z0,
                zi=zi,
                t=temperature,
                x_l0=x_l2,
                w0=y0,
                betas0=[*betas_2, 0],
                p0=p,
                alpha0=a,
                ns0=phases * nc + phases,
                ds0=dbeta0,
                beta_w=0,
                max_points=MAX_POINTS_ENVELOPES,
            )

            dsps.append([dsp_1, dsp_2])

        return dsps

    def generalized_isopleth(
        self,
        z,
        kinds_x,
        kind_w,
        x_l0,
        spec_variable,
        spec_variable_value,
        w0,
        betas0,
        p0,
        t0,
        ns0,
        s0,
        ds0,
        ws_stability,
        max_points=100,
    ):
        r"""Calculate a generalized multiphase isoplethic line.

        Calculates a line for a constant composition specification.
        A multiphase line is defined as a line of `np+1` phases, where the
        first `np` phases are what are considered _main_ phases and the `np+1`
        phase is what is considered a _reference_ phase. When the _reference_
        phase :math:`\beta` value is equal to zero, this phase will be an
        incipient phase.
        It is needed to specify a variable that will remain constant. This
        variable is specified with the `spec_variable` argument. It corresponds
        to the index of the variable that should be specified. The first
        `np*nc` variables are the :math:`\ln K_i^l` variables, the next `np+1`
        variables are :math:`\ln\beta^l`. The last two indexes correspond to
        :math:`\ln P` and :math:`\ln T` respectively.
        Another variable must be specified, which will be used as another
        specification to calculate the first point, and will have a step
        defined by `ds0` which will define how the next points will be
        calculated. This variable is specified with the `s0` argument.  The
        `ns0` argument specifies the index of the variable that will be used.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        kinds_x : list(str)
            Kinds of the main phases, options can be - "stable", "liquid",
            "vapor"
        kind_w : str
            Kind of the reference phase, options can be - "stable", "liquid",
            "vapor"
        x_l0 : array_like
            Initial guess for the main phases compositions.
            A matrix where each row is the composition of a main phase.
        spec_variable : int
            Index of the specified variable. From 1 to `np*nc` corresponds to
            each :math:`\ln K_i^l`, from `np*nc+1` to `np*nc+np+1` corresponds
            to each :math:`\ln\beta^l` (the last one being the reference
            phase), and the last two correspond to
            :math:`\ln P` and :math:`\ln T`.
        spec_variable_value : float
            Value of the specified variable.
        w0 : array_like
            Initial guess for the reference phase composition.
        betas0 : array_like
            Initial guess for the main phases molar fractions.
        p0 : float
            Initial guess for pressure [bar]
        t0 : float
            Initial guess for temperature [K]
        ns0 : int
            Initial specified variable number.
        s0 : float
            Initial specified value that will be used.
        ds0 : float
            Step for the specified variable.
        ws_stability : array_like
            List of compositions that will be used to check stability of the
            reference phase.
        max_points : int, optional
            Maximum number of points to calculate, by default 100

        Returns
        -------
        dict
            Dictionary with the following keys:

            - x: main phases compositions
            - w: reference phase compositions
            - betas: main phases molar fractions
            - T: temperatures [K]
            - P: pressures [bar]
            - w_more_stable: composition of the new phase at the first
              unstable state: the minimum of the tangent-plane distance
              :math:`tm` of the reference phase reached from the most
              unstable row of `ws_stability` (not the row itself).
            - found_unstability: boolean indicating if an unstable point was
              found, that is a minimized :math:`tm` below -1e-3.
            - vanished_phase: column of `betas` (0-based; the last column is
              the reference phase) of the phase whose fraction went to zero
              and ended the line, or None if no phase vanished.
            - kinds_x: kinds of the main phases (as given)
            - kind_w: kind of the reference phase (as given)

        Notes
        -----
        The line ends when a new phase appears (`found_unstability`), when a
        phase fraction becomes negative, or when a point does not converge
        even with a negligible step. In the first two cases the last step is
        bisected first, so the last point lies within 1e-6 in
        :math:`\ln T` and :math:`\ln P` of that event. A point that fails
        to converge in the middle of the line is retried with half the step.
        """
        x_l0 = np.asarray(x_l0, order="F")
        ws_stability = np.asarray(ws_stability, order="F")

        kinds_x_as_number, kind_w_as_number = adjust_root_kind(
            number_of_phases=x_l0.shape[0], kinds_x=kinds_x, kind_w=kind_w
        )

        (
            x_ls,
            ws,
            betas,
            ts,
            ps,
            w_more_stable,
            found_unstability,
            vanished_phase,
        ) = yaeos_c.generalized_isopleth(
            id=self.id,
            kinds_x=kinds_x_as_number,
            kind_w=kind_w_as_number,
            z=z,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
            p0=p0,
            t0=t0,
            spec_variable=spec_variable,
            spec_variable_value=spec_variable_value,
            ns0=ns0,
            s0=s0,
            ds0=ds0,
            ws_stab=ws_stability,
            max_points=max_points,
        )

        msk = ~np.isnan(ts)
        return {
            "x": x_ls[msk],
            "w": ws[msk],
            "betas": betas[msk],
            "T": ts[msk],
            "P": ps[msk],
            "w_more_stable": w_more_stable,
            "found_unstability": found_unstability,
            "vanished_phase": (
                int(vanished_phase) - 1 if vanished_phase > 0 else None
            ),
            "kinds_x": kinds_x,
            "kind_w": kind_w,
        }

    def precipitation_line_from_env(
        self,
        env: PTEnvelope,
        spec_value,
        spec="P",
        ds0=1e-5,
        ws_stability=None,
        max_points=100,
        beta0=1e-15,
        pstep="down",
        tstep="down",
    ) -> dict:
        """Calculate precipitation line from a PTEnvelope.

        Starting from a point of `env` at the specified pressure or
        temperature, a new phase is added with a molar fraction `beta0` and a
        line at constant `spec` is traced with
        :meth:`generalized_isopleth`.

        Parameters
        ----------
        env : PTEnvelope
            Envelope from which the precipitation line starts.
        spec_value : float
            Value of the specified variable: pressure [bar] if `spec` is
            "P", temperature [K] if `spec` is "T".
        spec : str, optional
            Specified variable, either "P" or "T", by default "P".
        ds0 : float, optional
            Initial step of the new phase molar fraction, by default 1e-5.
        ws_stability : array_like, optional
            List of compositions that will be used to check stability of the
            reference phase, by default None.
        max_points : int, optional
            Maximum number of points to calculate, by default 100.
        beta0 : float, optional
            Initial molar fraction of the new phase, by default 1e-15.
        pstep : str, optional
            When `spec` is "T", select the intersection with `env` at the
            lowest ("down", default) or highest pressure.
        tstep : str, optional
            When `spec` is "P", select the intersection with `env` at the
            highest ("down", default) or lowest temperature.

        Returns
        -------
        dict
            Result of :meth:`generalized_isopleth`.
        """
        phases = env.number_of_phases
        z = env.global_composition

        if spec == "P":
            spec_variable = phases * len(z) + phases + 1 + 1
            p0 = spec_value
            spec_variable_value = np.log(p0)
            # There can be two (and in more rare cases even more)
            # points at the fixed P value. So we select one based on the value
            # of pstep. Related to the desired step on P
            y = [p0, p0]
            x = [0, 1e10]
            ts, ps, *_ = intersection(x, y, env["T"], env["P"])

            # Add just a little noise in case we are on the last point of
            # the envelope. Using the originally specified value later
            # ensures that there are no errors
            if len(ts) == 0:
                ts, ps, *_ = intersection(x, y, env["T"], env["P"] + 1)
                if len(ts) == 0:
                    ts, ps, *_ = intersection(x, y, env["T"], env["P"] - 1)

            if tstep == "down":
                t0 = max(ts)
            else:
                t0 = min(ts)

            loc = np.argmin((env["T"] - t0) ** 2 + (env["P"] - p0) ** 2)
            loc = np.argmin(np.abs(env["P"] - p0))
            t0 = env["T"][loc]
        elif spec == "T":
            spec_variable = phases * len(z) + phases + 1 + 2
            t0 = spec_value
            spec_variable_value = np.log(t0)

            # There can be two (and in more rare cases even more)
            # points at the fixed T value. So we select one based on the value
            # of pstep. Related to the desired step on P
            x = [t0, t0]
            y = [0, 1e10]

            ts, ps, *_ = intersection(x, y, env["T"], env["P"])
            if pstep == "down":
                p0 = min(ps)
            else:
                p0 = max(ps)
            loc = np.argmin((env["T"] - t0) ** 2 + (env["P"] - p0) ** 2)
        else:
            raise ValueError(
                "spec must be either 'P' or 'T', got: {}".format(spec)
            )
        x_l0 = env["x"][loc]
        w0 = env["w"][loc]
        betas0 = [*env.main_phases_molar_fractions[loc], beta0]

        ns0 = phases * len(z) + phases + 1
        s0 = betas0[-1]
        kinds_x = env.main_phases_kinds[loc, :]
        kind_w = env.reference_phase_kinds[loc]

        prec = self.generalized_isopleth(
            z,
            kinds_x=kinds_x,
            kind_w=kind_w,
            spec_variable=spec_variable,
            spec_variable_value=spec_variable_value,
            x_l0=x_l0,
            w0=w0,
            betas0=betas0,
            t0=t0,
            p0=p0,
            ns0=ns0,
            s0=s0,
            ds0=ds0,
            max_points=max_points,
            ws_stability=ws_stability,
        )

        return prec

    # =========================================================================
    # Stability analysis
    # -------------------------------------------------------------------------
    def stability_analysis(
        self, z, pressure: float, temperature: float
    ) -> tuple[dict, dict]:
        """Perform stability analysis.

        Find all the possible minima values that the :math:`tm` function,
        defined by Michelsen and Mollerup.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]

        Returns
        -------
        tuple[dict, dict]
            dict
                Stability analysis result dictionary with keys: `w:` value of
                the test phase that minimizes the :math:`tm` function `tm:`
                minimum value of the :math:`tm` function. If this value is
                negative, the system is unstable.
            dict
                All found minimum values of the :math:`tm` function and the
                corresponding test phase mole fractions. `w:` all values of
                :math:`w` that minimize the :math:`tm` function `tm:` all
                values found minima of the :math:`tm` function
        """
        w_min, tm_min, all_mins = yaeos_c.stability_zpt(
            id=self.id, z=z, p=pressure, t=temperature
        )

        all_mins_w = all_mins[:, : len(z)]
        all_mins = all_mins[:, -1]

        return {"w": w_min, "tm": tm_min}, {"tm": all_mins, "w": all_mins_w}

    def stability_tm(self, z, w, pressure, temperature):
        """Calculate the :math:`tm` function.

        Calculate the :math:`tm` function, defined by Michelsen and Mollerup.
        If this value is negative, it means that the feed with composition `z`
        is unstable.

        Parameters
        ----------
        z : array_like
            Global mole fractions
        w : array_like
            Test Phase mole fractions
        pressure : float
            Pressure [bar]
        temperature : float
            Temperature [K]

        Returns
        -------
        float
            Value of the :math:`tm` function. ``inf`` if `w` is not finite
            (e.g. the NaN phase of a failed flash), so that a trial phase
            that does not exist is never selected as the most unstable one.
        """
        if not np.all(np.isfinite(w)):
            return np.inf
        return yaeos_c.tm(id=self.id, z=z, w=w, p=pressure, t=temperature)

    # =========================================================================
    # Critical points and lines
    # -------------------------------------------------------------------------
    def critical_point(self, z0, zi=[0, 0], ns=1, s=0, max_iters=100) -> dict:
        """Critical point calculation.

        Calculate the critical point of a mixture at a given composition.
        The composition is defined as ``z = s*zi + (1-s)*z0`` when the
        specified variable is the molar relation between the two fluids
        (``ns=1``).

        Parameters
        ----------
        z0: array_like
            Mole fractions of original fluid
        zi: array_like, optional
            Mole fractions of other fluid, by default [0, 0]
        ns: int, optional
            Number of specification, by default 1
        s: float, optional
            Specification value, by default 0
        max_iters: int, optional
            Maximum number of iterations, by default 100

        Returns
        -------
        dict
            Critical point calculation result dictionary with keys:
                - x: list containing the critical composition array
                - Tc: critical temperature [K]
                - Pc: critical pressure [bar]
                - Vc: critical volume [L/mol]
        """
        *x, t, p, v = yaeos_c.critical_point(
            self.id, z0=z0, zi=zi, spec=ns, s=s, max_iters=max_iters
        )

        return {"x": x, "Tc": t, "Pc": p, "Vc": v}

    def critical_line(
        self,
        z0,
        zi,
        ns=1,
        s=1e-5,
        ds0=1e-2,
        a0=1e-5,
        v0=0,
        t0=0,
        p0=0,
        stability_analysis=False,
        max_points=MAX_POINTS_ENVELOPES,
        stop_pressure=2500,
    ):
        """Critical Line calculation.

        Calculate the critical line between two compositions

        Parameters
        ----------
        z0: array_like
            Initial global mole fractions
        zi: array_like
            Final global mole fractions
        ns: int, optional
            Specified variable number, by default 1
        s: float, optional
            Specified value, by default 1e-5
        ds0: float, optional
            Step for the specified variable, by default 1e-2
        a0: float, optional
            Initial molar fraction of composition `zi`, by default 1e-5
        v0: float, optional
            Initial guess for volume [L/mol]
        t0: float, optional
            Initial guess for temperature [K]
        p0: float, optional
            Initial guess for pressure [bar]
        stability_analysis: bool, optional
            Perform stability analysis along the line to detect a critical
            end point (CEP), by default False
        max_points: int, optional
            Maximum number of points to calculate
        stop_pressure: float, optional
            Stop when reaching this pressure value [bar], by default 2500

        Returns
        -------
        dict or tuple[dict, dict]
            Critical line dictionary with keys ``a`` (molar fraction of
            `zi`), ``T`` [K], ``P`` [bar] and ``V`` [L/mol]. If
            `stability_analysis` is True, a tuple is returned whose second
            element is the CEP dictionary with keys ``x``, ``y``, ``P``,
            ``Vx``, ``Vy`` and ``T``.
        """
        alphas, vs, ts, ps, *cep = yaeos_c.critical_line(
            self.id,
            ns=ns,
            ds0=ds0,
            a0=a0,
            v0=v0,
            t0=t0,
            p0=p0,
            s=s,
            stability_analysis=stability_analysis,
            z0=z0,
            zi=zi,
            max_points=max_points,
            stop_pressure=stop_pressure,
        )

        msk = ~np.isnan(ts)

        if stability_analysis:
            return {
                "a": alphas[msk],
                "T": ts[msk],
                "P": ps[msk],
                "V": vs[msk],
            }, {
                "x": cep[0],
                "y": cep[1],
                "P": cep[2],
                "Vx": cep[3],
                "Vy": cep[4],
                "T": cep[5],
            }
        else:
            return {
                "a": alphas[msk],
                "T": ts[msk],
                "P": ps[msk],
                "V": vs[msk],
            }

    def critical_line_liquid_liquid(
        self, z0=[0, 1], zi=[1, 0], pressure=2000, t0=500
    ):
        """Find the start of the Liquid-Liquid critical line of a binary.

        Parameters
        ----------
        z0: array_like
            Initial global mole fractions
        zi: array_like
            Final global mole fractions
        pressure: float
            Pressure [bar]
        t0: float
            Initial guess for temperature [K]

        Returns
        -------
        tuple[float, float, float]
            Molar fraction of `zi` (alpha), temperature [K] and volume
            [L/mol] of the point found.
        """
        a, t, v = yaeos_c.find_llcl(
            self.id, z0=z0, zi=zi, p=pressure, tstart=t0
        )

        return a, t, v

    def binary_llv_from_cep(self, cep):
        """Calculate the binary LLV line from a CEP.

        Parameters
        ----------
        cep : dict
            Dictionary with the keys:
                - x: phase x compositions
                - y: phase y compositions
                - Vx: phase x molar volumes
                - Vy: phase y molar volumes
                - T: temperatures [K]
                - P: pressures [bar]

        Returns
        -------
        dict
            Dictionary with the keys:
                - x1: liquid-phase x1 compositions
                - y1: liquid-phase y1 compositions
                - w1: vapor-phase w1 compositions
                - Vxy: liquid-phase x1 and y1 molar volumes
                - Vy: liquid-phase y1 molar volumes
                - Vw: vapor-phase w1 molar volumes
                - T: temperatures [K]
                - P: pressures [bar]
        """
        x1s, y1s, w1s, vxys, vys, vws, ts, ps = yaeos_c.binary_llv_from_cep(
            self.id,
            cep["x"],
            cep["y"],
            cep["Vx"],
            cep["Vy"],
            cep["T"],
            cep["P"],
        )

        msk = ~np.isnan(ts)
        return {
            "x1": x1s[msk],
            "y1": y1s[msk],
            "w1": w1s[msk],
            "Vxy": vxys[msk],
            "Vy": vys[msk],
            "Vw": vws[msk],
            "T": ts[msk],
            "P": ps[msk],
        }

    def __del__(self) -> None:
        """Delete the model from the available models list (Fortran side)."""
        if hasattr(self, "id"):
            yaeos_c.make_available_ar_models_list(self.id)
