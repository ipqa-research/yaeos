"""Termination status of the two-phase flashes."""

from enum import IntEnum
from warnings import warn

import numpy as np


class FlashStatus(IntEnum):
    """How a two-phase flash ended.

    The values mirror the Fortran ``yaeos__equilibria_flash_status``
    enumeration.

    ``TRIVIAL`` and ``NO_SPLIT`` are the usual results for a feed with a
    single phase, but they do not prove that the feed is stable: another
    initialization can find a split. Only a stability analysis
    (``model.stability_analysis``) tests it.

    Attributes
    ----------
    NOT_SET : int
        No flash was calculated.
    SPLIT : int
        Two phases that fulfill the isofugacity criterion, with
        0 < beta < 1.
    TRIVIAL : int
        The iteration converged to two equal phases (K = 1).
    NO_SPLIT : int
        The iteration converged, but its K-factors have no solution with
        0 < beta < 1. In the second-order flash: the amount of one phase went
        to zero.
    NOT_CONVERGED : int
        The iterations ran out, there was no acceptable step, or the pressure
        of a flash at specified volume was not found.
    NUMERICAL_ERROR : int
        The calculation produced NaN.
    """

    NOT_SET = 0
    SPLIT = 1
    TRIVIAL = 2
    NO_SPLIT = 3
    NOT_CONVERGED = 4
    NUMERICAL_ERROR = 5


def warn_flash_failure(method: str, status, conditions: str = "") -> None:
    """Warn if flashes did not converge or produced NaN.

    The other results without a split are expected for a feed with a single
    phase, so they do not warn. Calls with many points give one warning.

    Parameters
    ----------
    method : str
        Name of the method that the user called.
    status : int or array_like
        Status of the flash, or two-dimensional array with the ones of a grid.
    conditions : str, optional
        Conditions of a single flash, for the message.
    """
    status = np.atleast_1d(status)
    not_converged = np.count_nonzero(status == FlashStatus.NOT_CONVERGED)
    nans = np.count_nonzero(status == FlashStatus.NUMERICAL_ERROR)

    if not_converged + nans == 0:
        return

    if status.ndim > 1:
        message = (
            f"{method}: {not_converged} points did not converge and {nans} "
            f"gave NaN, of {status.size}; see the status of each point."
        )
    else:
        reason = "NaN result" if nans else "not converged"
        message = (
            f"{method} failed at {conditions} ({reason}); try another k0."
        )

    warn(message, RuntimeWarning, stacklevel=3)
