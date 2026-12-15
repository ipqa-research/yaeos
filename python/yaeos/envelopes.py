"""Envelopes Module.

This module contains the classes that wrap the data structures used to
represent different kinds of phase envelopes.
"""

from enum import IntEnum
from functools import cached_property

from IPython.display import display

import matplotlib.pyplot as plt

import numpy as np

import pandas as pd


def _envelope_dataframe(
    first_columns: dict,
    main_phases_compositions: np.ndarray,
    reference_phase_compositions: np.ndarray,
    main_phases_molar_fractions: np.ndarray,
) -> pd.DataFrame:
    """Table of an envelope's points, built in one call.

    Parameters
    ----------
    first_columns : dict
        Leading columns, name -> array of shape (n_points,), e.g. T and P.
    main_phases_compositions : np.ndarray
        Shape (n_points, n_phases, n_components).
    reference_phase_compositions : np.ndarray
        Shape (n_points, n_components).
    main_phases_molar_fractions : np.ndarray
        Shape (n_points, n_phases).

    Returns
    -------
    pd.DataFrame
        The leading columns, then for each component i the columns
        'x_i^j' (main phase j) and 'w_i', then 'beta^j'. Inserting the
        columns one at a time cost about 2 ms per envelope.
    """
    columns = dict(first_columns)
    n_phases = main_phases_compositions.shape[1]
    n_components = reference_phase_compositions.shape[1]
    for i in range(n_components):
        for j in range(n_phases):
            columns[f"x_{i + 1}^{j + 1}"] = main_phases_compositions[:, j, i]
        columns[f"w_{i + 1}"] = reference_phase_compositions[:, i]
    for j in range(n_phases):
        columns[f"beta^{j + 1}"] = main_phases_molar_fractions[:, j]
    return pd.DataFrame(columns)


class EnvelopeStatus(IntEnum):
    """Reason why the continuation of a phase envelope ended.

    The values mirror the Fortran ``yaeos__equilibria_boundaries_status``
    enumeration.

    Attributes
    ----------
    RUNNING : int
        The calculation has not finished.
    CRITICAL : int
        The line ended at a critical point (binary Px lines).
    COMPOSITION_LIMIT : int
        The feed reached the boundary of the composition range (a pure
        component in a binary system).
    MAX_PRESSURE : int
        The next point would exceed the maximum pressure.
    MAX_POINTS : int
        The maximum number of points was computed.
    NOT_CONVERGED : int
        The first point did not converge or converged to the trivial
        solution (or, for liquid-liquid PT lines, below the minimum
        temperature); the envelope is empty.
    STEP_REJECTED : int
        No reduced step gave an acceptable point (non-convergence, jump to
        another solution, or the trivial solution).
    STALLED : int
        The continuation step vanished.
    USER_STOP : int
        A user-provided stop condition ended the line.
    MIN_PRESSURE : int
        The pressure fell below the lower limit.
    MIN_TEMPERATURE : int
        The line went to low temperatures with decreasing pressure.
    PHASE_FRACTION_LIMIT : int
        A phase fraction left the [0, 1] range.
    DISCONTINUITY : int
        The residuals are discontinuous just ahead (with "stable" root
        kinds, where the stable root of a phase switches); the line ends at
        the last point before it.
    """

    RUNNING = 0
    CRITICAL = 1
    COMPOSITION_LIMIT = 2
    MAX_PRESSURE = 3
    MAX_POINTS = 4
    NOT_CONVERGED = 5
    STEP_REJECTED = 6
    STALLED = 7
    USER_STOP = 8
    MIN_PRESSURE = 9
    MIN_TEMPERATURE = 10
    PHASE_FRACTION_LIMIT = 11
    DISCONTINUITY = 12


class PTEnvelope:
    """PTEnvelope.

    This class represents a pressure-temperature envelope.

    Attributes
    ----------
    global_composition : np.ndarray
        The global composition of the system. Shape is (n_components,).
    main_phases_compositions : np.ndarray
        The compositions of the main phases along the envelope.
        Shape is (n_points, n_phases, n_components).
    reference_phase_compositions : np.ndarray
        The compositions of the reference phase along the envelope.
        Shape is (n_points, n_components).
    main_phases_molar_fractions : np.ndarray
        The molar fractions of the main phases along the envelope.
        Shape is (n_points, n_phases).
    pressures : np.ndarray
        The pressures along the envelope. [bar]
    temperatures : np.ndarray
        The temperatures along the envelope. [K]
    iterations : np.ndarray
        The number of iterations taken to compute the envelope at each point.
        Shape is (n_points,).
    specified_variable : np.ndarray
        The specified variable used to compute the envelope at each point.
        Shape is (n_points,).
    critical_pressures : np.ndarray
        The critical pressures of the envelope.
    critical_temperatures : np.ndarray
        The critical temperatures of the envelope.
    end_status : EnvelopeStatus or None
        Why the continuation ended, None when it is not known.
    reference_phase_kinds : np.ndarray
        The kinds of the reference phase at each point.
        Shape is (n_points,).
    main_phases_kinds : np.ndarray
        The kinds of the main phases at each point.
        Shape is (n_points, n_phases).
    df : pd.DataFrame
        A DataFrame containing the data of the envelope. The columns are:

        - 'T': Temperatures along the envelope.
        - 'P': Pressures along the envelope.
        - 'x_i^j': Compositions of the main phases, where `i` is the component
          index and `j` is the phase index.
        - 'w_i': Compositions of the reference phase, where `i` is the
          component index.
        - 'beta^j': Molar fractions of the main phases, where `j` is the
          phase index.

    """

    def __init__(
        self,
        global_composition,
        main_phases_compositions,
        reference_phase_compositions,
        reference_phase_kinds,
        main_phases_kinds,
        main_phases_molar_fractions,
        pressures,
        temperatures,
        iterations,
        specified_variable,
        critical_pressures,
        critical_temperatures,
        end_status=None,
    ):

        msk = ~np.isnan(pressures)
        msk_cp = ~np.isnan(critical_pressures)
        self.end_status = (
            None if end_status is None else EnvelopeStatus(int(end_status))
        )
        self.number_of_components = len(global_composition)
        self.number_of_phases = main_phases_compositions.shape[1]
        self.global_composition = global_composition
        self.main_phases_compositions = main_phases_compositions[msk, :, :]
        self.reference_phase_compositions = reference_phase_compositions[
            msk, :
        ]
        self.main_phases_molar_fractions = main_phases_molar_fractions[msk]
        self.pressures = pressures[msk]
        self.temperatures = temperatures[msk]
        self.iterations = iterations[msk]
        self.specified_variable = specified_variable[msk]
        self.reference_phase_kinds = reference_phase_kinds[msk]
        self.main_phases_kinds = main_phases_kinds[msk]
        self.critical_pressures = critical_pressures[msk_cp]
        self.critical_temperatures = critical_temperatures[msk_cp]

    @cached_property
    def df(self) -> pd.DataFrame:
        """Table of the envelope's points, built on first access.

        Columns: 'T', 'P', 'x_i^j' (component i
        of main phase j), 'w_i' (reference phase) and 'beta^j' (main-phase
        molar fractions).
        """
        return _envelope_dataframe(
            {"T": self.temperatures, "P": self.pressures},
            self.main_phases_compositions,
            self.reference_phase_compositions,
            self.main_phases_molar_fractions,
        )

    def plot(self, **plot_kwargs):
        """Plot the envelope.

        Plot the envelope in a matplotlib axis. Using the natural variables of
        the envelope (temperature and pressure). If the `ax` keyword argument
        is provided, it will be used as the axis to plot on. Otherwise, the
        current axis will be used.

        Parameters
        ----------
        plot_kwargs : dict
            Keyword arguments to pass to the `plot` method of the axis.
        """
        if "ax" in plot_kwargs:
            ax = plot_kwargs["ax"]
            del plot_kwargs["ax"]
        else:
            ax = plt.gca()
        ax.plot(self.temperatures, self.pressures, **plot_kwargs)
        ax.set_xlabel("Temperature [K]")
        ax.set_ylabel("Pressure [bar]")
        ax.scatter(
            self.critical_temperatures,
            self.critical_pressures,
            color="black",
            zorder=10,
        )

    def __getitem__(self, key):
        """Get item from the envelope.

        This method allows for indexing into the envelope object to retrieve
        specific data. It supports slices, numpy arrays and lists of point
        indices (or boolean masks), and the string keys 'T', 'P', 'Tc', 'Pc',
        'z', 'x' and 'w'.

        Parameters
        ----------
        key : slice, np.ndarray, list, str
            The key to index into the envelope. Integer keys are not
            supported.

        Returns
        -------
        PTEnvelope or np.ndarray
            A new PTEnvelope object with the selected points when `key` is a
            slice, array or list; the requested array when `key` is a string.
        """
        if "key" in self.__dict__:
            return self.__dict__["key"]
        elif isinstance(key, slice):
            return PTEnvelope(
                global_composition=self.global_composition,
                main_phases_compositions=self.main_phases_compositions[key],
                reference_phase_compositions=self.reference_phase_compositions[
                    key
                ],
                main_phases_molar_fractions=self.main_phases_molar_fractions[
                    key
                ],
                main_phases_kinds=self.main_phases_kinds[key],
                reference_phase_kinds=self.reference_phase_kinds[key],
                pressures=self.pressures[key],
                temperatures=self.temperatures[key],
                iterations=self.iterations[key],
                specified_variable=self.specified_variable[key],
                critical_pressures=self.critical_pressures,
                critical_temperatures=self.critical_temperatures,
                end_status=self.end_status,
            )
        elif isinstance(key, np.ndarray) or isinstance(key, list):
            return PTEnvelope(
                global_composition=self.global_composition,
                main_phases_compositions=self.main_phases_compositions[key],
                reference_phase_compositions=self.reference_phase_compositions[
                    key
                ],
                main_phases_molar_fractions=self.main_phases_molar_fractions[
                    key
                ],
                main_phases_kinds=self.main_phases_kinds[key],
                reference_phase_kinds=self.reference_phase_kinds[key],
                pressures=self.pressures[key],
                temperatures=self.temperatures[key],
                iterations=self.iterations[key],
                specified_variable=self.specified_variable[key],
                critical_pressures=self.critical_pressures,
                critical_temperatures=self.critical_temperatures,
                end_status=self.end_status,
            )
        elif key == "T":
            return self.temperatures
        elif key == "Tc":
            return self.critical_temperatures
        elif key == "Pc":
            return self.critical_pressures
        elif key == "P":
            return self.pressures
        elif key == "z":
            return self.global_composition
        elif key == "x":
            return self.main_phases_compositions
        elif key == "w":
            return self.reference_phase_compositions
        else:
            raise KeyError(
                f"Key {key} not found in PTEnvelope. "
                "Available keys are: 'T', 'Pc', 'P', 'z', 'x', 'w'."
            )

    def __repr__(self):
        """Return a representation of the envelope."""
        display(self.df)
        return ""

    def __len__(self):
        """Return the length of the envelope."""
        return len(self.temperatures)


class PXEnvelope:
    r"""PXEnvelope.

    This class represents a pressure-composition envelope.

    Attributes
    ----------
    temperature : float
        The temperature at which the envelope is defined. [K]
    global_composition_0 : np.ndarray
        The global composition at the point where :math:`\alpha = 0`.
    global_composition_i : np.ndarray
        The global composition at the point where :math:`\alpha = 1`.
    main_phases_compositions : np.ndarray
        The compositions of the main phases along the envelope.
        Shape is (n_points, n_phases, n_components).
    reference_phase_compositions : np.ndarray
        The compositions of the reference phase along the envelope.
        Shape is (n_points, n_components).
    main_phases_molar_fractions : np.ndarray
        The molar fractions of the main phases along the envelope.
        Shape is (n_points, n_phases).
    pressures : np.ndarray
        The pressures along the envelope. [bar]
    alphas : np.ndarray
        The molar fraction of the `global_composition_i`, :math:`\alpha`.
        Shape is (n_points,).
    critical_pressures : np.ndarray
        The critical pressures of the envelope. Shape is (n_critical_points,).
    critical_alphas : np.ndarray
        The molar fractions of the `global_composition_i` at the critical
        points, :math:`\alpha`.  Shape is (n_critical_points,).
    iterations : np.ndarray
        The number of iterations taken to compute the envelope at each point.
        Shape is (n_points,).
    specified_variable : np.ndarray
        The specified variable used to compute the envelope at each point.
        Shape is (n_points,).
    end_status : EnvelopeStatus or None
        Why the continuation ended, None when it is not known.
    df : pd.DataFrame
        A DataFrame containing the data of the envelope. The columns are:

        - 'alpha': Molar fraction of the `global_composition_i`.
        - 'P': Pressures along the envelope.
        - 'x_i^j': Compositions of the main phases, where `i`
          is the component index and `j` is the phase index.
        - 'w_i': Compositions of the reference phase, where `i` is the
          component index.
        - 'beta^j': Molar fractions of the main phases, where `j`
          is the phase index.

    """

    def __init__(
        self,
        temperature,
        global_composition_0,
        global_composition_i,
        main_phases_compositions,
        reference_phase_compositions,
        main_phases_molar_fractions,
        pressures,
        alphas,
        iterations,
        specified_variable,
        critical_pressures,
        critical_alphas,
        main_phases_kinds,
        reference_phase_kinds,
        end_status=None,
    ):

        msk = ~np.isnan(pressures)
        msk_cp = ~np.isnan(critical_pressures)

        self.end_status = (
            None if end_status is None else EnvelopeStatus(int(end_status))
        )
        self.temperature = temperature
        self.number_of_components = len(global_composition_0)
        self.number_of_phases = main_phases_compositions.shape[1]
        self.global_composition_0 = global_composition_0
        self.global_composition_i = global_composition_i
        self.main_phases_compositions = main_phases_compositions[msk, :, :]
        self.reference_phase_compositions = reference_phase_compositions[
            msk, :
        ]
        self.main_phases_molar_fractions = main_phases_molar_fractions[msk]
        self.pressures = pressures[msk]
        self.alphas = alphas[msk]
        self.iterations = iterations[msk]
        self.specified_variable = specified_variable[msk]
        self.main_phases_kinds = main_phases_kinds[msk]
        self.reference_phase_kinds = reference_phase_kinds[msk]
        self.critical_pressures = critical_pressures[msk_cp]
        self.critical_alphas = critical_alphas[msk_cp]

    @cached_property
    def df(self) -> pd.DataFrame:
        """Table of the envelope's points, built on first access.

        Columns: 'alpha', 'P', 'x_i^j' (component i
        of main phase j), 'w_i' (reference phase) and 'beta^j' (main-phase
        molar fractions).
        """
        return _envelope_dataframe(
            {"alpha": self.alphas, "P": self.pressures},
            self.main_phases_compositions,
            self.reference_phase_compositions,
            self.main_phases_molar_fractions,
        )

    def plot(self, **plot_kwargs):
        """Plot the envelope.

        Plot the envelope in a matplotlib axis. Using the natural variables of
        the envelope (:math:`alpha` and pressure)  If the `ax` keyword argument
        is provided, it will be used as the axis to plot on. Otherwise, the
        current axis will be used.

        Parameters
        ----------
        plot_kwargs : dict
            Keyword arguments to pass to the `plot` method of the axis.
            This can include line style, color, etc.
        """
        if "ax" in plot_kwargs:
            ax = plot_kwargs["ax"]
            del plot_kwargs["ax"]
        else:
            ax = plt.gca()
        ax.plot(self.alphas, self.pressures, **plot_kwargs)
        ax.set_xlabel(r"$\alpha$")
        ax.set_ylabel("Pressure [bar]")
        ax.scatter(
            self.critical_alphas,
            self.critical_pressures,
            color="black",
            zorder=10,
        )

    def __getitem__(self, key):
        """Get item from the envelope.

        This method allows for indexing into the envelope object to retrieve
        specific data. It supports slices, numpy arrays and lists of point
        indices (or boolean masks), and the string keys 'alpha' (or 'a'),
        'P', 'x' and 'w'.

        Parameters
        ----------
        key : slice, np.ndarray, list, str
            The key to index into the envelope. Integer keys are not
            supported.

        Returns
        -------
        PXEnvelope or np.ndarray
            A new PXEnvelope object with the selected points when `key` is a
            slice, array or list; the requested array when `key` is a string.
        """
        if "key" in self.__dict__:
            return self.__dict__["key"]
        elif isinstance(key, slice):
            return PXEnvelope(
                global_composition_0=self.global_composition_0,
                global_composition_i=self.global_composition_i,
                temperature=self.temperature,
                main_phases_compositions=self.main_phases_compositions[key],
                reference_phase_compositions=self.reference_phase_compositions[
                    key
                ],
                main_phases_molar_fractions=self.main_phases_molar_fractions[
                    key
                ],
                pressures=self.pressures[key],
                alphas=self.alphas[key],
                iterations=self.iterations[key],
                specified_variable=self.specified_variable[key],
                main_phases_kinds=self.main_phases_kinds[key],
                reference_phase_kinds=self.reference_phase_kinds[key],
                critical_pressures=self.critical_pressures,
                critical_alphas=self.critical_alphas,
                end_status=self.end_status,
            )
        elif isinstance(key, np.ndarray) or isinstance(key, list):
            return PXEnvelope(
                global_composition_0=self.global_composition_0,
                global_composition_i=self.global_composition_i,
                temperature=self.temperature,
                main_phases_compositions=self.main_phases_compositions[key],
                reference_phase_compositions=self.reference_phase_compositions[
                    key
                ],
                main_phases_molar_fractions=self.main_phases_molar_fractions[
                    key
                ],
                pressures=self.pressures[key],
                alphas=self.alphas[key],
                iterations=self.iterations[key],
                specified_variable=self.specified_variable[key],
                main_phases_kinds=self.main_phases_kinds[key],
                reference_phase_kinds=self.reference_phase_kinds[key],
                critical_pressures=self.critical_pressures,
                critical_alphas=self.critical_alphas,
                end_status=self.end_status,
            )
        elif key == "alpha" or key == "a":
            return self.alphas
        elif key == "P":
            return self.pressures
        elif key == "z":
            return self.global_composition
        elif key == "x":
            return self.main_phases_compositions
        elif key == "w":
            return self.reference_phase_compositions

    def __repr__(self):
        """Return a representation of the envelope."""
        display(self.df)
        return ""

    def __len__(self):
        """Return the length of the envelope."""
        return len(self.alphas)


class TXEnvelope:
    r"""TXEnvelope.

    This class represents a temperature-composition envelope.

    Attributes
    ----------
    pressure : float
        The pressure at which the envelope is defined. [bar]
    global_composition_0 : np.ndarray
        The global composition at the point where :math:`\alpha = 0`.
    global_composition_i : np.ndarray
        The global composition at the point where :math:`\alpha = 1`.
    main_phases_compositions : np.ndarray
        The compositions of the main phases along the envelope. Shape is
        (n_points, n_phases, n_components).
    reference_phase_compositions : np.ndarray
        The compositions of the reference phase along the envelope. Shape is
        (n_points, n_components).
    main_phases_molar_fractions : np.ndarray
        The molar fractions of the main phases along the envelope. Shape is
        (n_points, n_phases).
    temperatures : np.ndarray
        The temperatures along the envelope. [K]
    alphas : np.ndarray
        The molar fraction of the `global_composition_i`, :math:`\alpha`. Shape
        is (n_points,).
    iterations : np.ndarray
        The number of iterations taken to compute the envelope at each point.
        Shape is (n_points,).
    specified_variable : np.ndarray
        The specified variable used to compute the envelope at each point.
        Shape is (n_points,).
    temperature : float
        The temperatures along envelope. [K]
    critical_temperatures : np.ndarray
        The critical temperatures of the envelope.
        Its shape is (n_critical_points,).
    critical_alphas : np.ndarray
        The molar fractions of the `global_composition_i` at the critical
        points, :math:`\alpha`.  Shape is (n_critical_points,).
    end_status : EnvelopeStatus or None
        Why the continuation ended, None when it is not known.
    df : pd.DataFrame
        A DataFrame containing the data of the envelope. The columns are:

        - 'alpha': Molar fraction of the `global_composition_i`.
        - 'T': Temperatures along the envelope.
        - 'x_i^j': Compositions of the main phases, where `i` is the
          component index and `j` is the phase index.
        - 'w_i': Compositions of the reference phase, where `i` is the
          component index.
        - 'beta^j': Molar fractions of the main phases, where `j` is the
          phase index.
    """

    def __init__(
        self,
        pressure,
        global_composition_0,
        global_composition_i,
        main_phases_compositions,
        reference_phase_compositions,
        main_phases_molar_fractions,
        temperatures,
        alphas,
        iterations,
        specified_variable,
        critical_temperatures,
        critical_alphas,
        main_phases_kinds,
        reference_phase_kinds,
        end_status=None,
    ):

        msk = ~np.isnan(temperatures)
        self.end_status = (
            None if end_status is None else EnvelopeStatus(int(end_status))
        )
        msk_cp = ~np.isnan(critical_temperatures)

        self.pressure = pressure
        self.temperature = pressure  # kept for compatibility
        self.number_of_components = len(global_composition_0)
        self.number_of_phases = main_phases_compositions.shape[1]
        self.global_composition_0 = global_composition_0
        self.global_composition_i = global_composition_i
        self.main_phases_compositions = main_phases_compositions[msk, :, :]
        self.reference_phase_compositions = reference_phase_compositions[
            msk, :
        ]
        self.main_phases_molar_fractions = main_phases_molar_fractions[msk]
        self.temperatures = temperatures[msk]
        self.alphas = alphas[msk]
        self.iterations = iterations[msk]
        self.specified_variable = specified_variable[msk]
        self.critical_temperatures = critical_temperatures[msk_cp]
        self.critical_alphas = critical_alphas[msk_cp]
        self.main_phases_kinds = main_phases_kinds[msk]
        self.reference_phase_kinds = reference_phase_kinds[msk]

    @cached_property
    def df(self) -> pd.DataFrame:
        """Table of the envelope's points, built on first access.

        Columns: 'alpha', 'T', 'x_i^j' (component i
        of main phase j), 'w_i' (reference phase) and 'beta^j' (main-phase
        molar fractions).
        """
        return _envelope_dataframe(
            {"alpha": self.alphas, "T": self.temperatures},
            self.main_phases_compositions,
            self.reference_phase_compositions,
            self.main_phases_molar_fractions,
        )

    def plot(self, **plot_kwargs):
        """Plot the envelope.

        Plot the envelope in a matplotlib axis. Using the natural variables of
        the envelope (:math:`alpha` and temperature)  If the `ax` keyword
        argument is provided, it will be used as the axis to plot on.
        Otherwise, the current axis will be used.

        Parameters
        ----------
        plot_kwargs : dict
            Keyword arguments to pass to the `plot` method of the axis.
            This can include line style, color, etc.
        """
        if "ax" in plot_kwargs:
            ax = plot_kwargs["ax"]
            del plot_kwargs["ax"]
        else:
            ax = plt.gca()
        ax.plot(self.alphas, self.temperatures, **plot_kwargs)
        ax.set_xlabel(r"$\alpha$")
        ax.set_ylabel("Temperature [K]")
        ax.scatter(
            self.critical_alphas,
            self.critical_pressures,
            color="black",
            zorder=10,
        )

    def __getitem__(self, key):
        """Get item from the envelope.

        This method allows for indexing into the envelope object to retrieve
        specific data. It supports numpy arrays and lists of point indices
        (or boolean masks), and the string keys 'alpha' (or 'a'), 'T', 'x'
        and 'w'.

        Parameters
        ----------
        key : np.ndarray, list, str
            The key to index into the envelope. Integer and slice keys are
            not supported.

        Returns
        -------
        TXEnvelope or np.ndarray
            A new TXEnvelope object with the selected points when `key` is an
            array or list; the requested array when `key` is a string.
        """
        if "key" in self.__dict__:
            return self.__dict__["key"]
        elif isinstance(key, np.ndarray) or isinstance(key, list):
            return TXEnvelope(
                global_composition_0=self.global_composition_0,
                global_composition_i=self.global_composition_i,
                pressure=self.pressure,
                main_phases_compositions=self.main_phases_compositions[key],
                reference_phase_compositions=self.reference_phase_compositions[
                    key
                ],
                main_phases_molar_fractions=self.main_phases_molar_fractions[
                    key
                ],
                temperatures=self.temperatures[key],
                alphas=self.alphas[key],
                iterations=self.iterations[key],
                specified_variable=self.specified_variable[key],
                critical_temperatures=self.critical_temperatures,
                critical_alphas=self.critical_alphas,
                main_phases_kinds=self.main_phases_kinds[key],
                reference_phase_kinds=self.reference_phase_kinds[key],
                end_status=self.end_status,
            )
        elif key == "alpha" or key == "a":
            return self.alphas
        elif key == "T":
            return self.temperatures
        elif key == "z":
            return self.global_composition
        elif key == "x":
            return self.main_phases_compositions
        elif key == "w":
            return self.reference_phase_compositions

    def __repr__(self):
        """Return a representation of the envelope."""
        display(self.df)
        return ""

    def __len__(self):
        """Return the length of the envelope."""
        return len(self.alphas)
