"""PC-SAFT Equation of State."""

from operator import index

import numpy as np

from yaeos.core import ArModel
from yaeos.lib import yaeos_c


class PCSAFT(ArModel):
    """PC-SAFT Equation of State.

    This class implements the residual contribution of the PC-SAFT equation of
    state for multi-component systems. If no association arguments are
    provided, the calculations of the association contribution terms are
    avoided.

    Parameters
    ----------
    m: list, float
        Segment number for each component.
    sigma: list, float
        Segment diameter for each component (in Angstroms).
    epsilon_k: list, float
        Segment energy parameter for each component (in Kelvin).
    kij: list, list, float, optional
        Binary interaction parameter matrix. Default is None, which sets all
        interaction parameters to zero.
    sites_a : array_like of int, optional
        Number of type A sites per molecule of each component.
    sites_b : array_like of int, optional
        Number of type B sites per molecule of each component.
    epsilon_assoc : array_like of float, optional
        Association energy divided by Boltzmann's constant [K] for each
        component.
    kappa_assoc : array_like of float, optional
        Dimensionless association volume for each component.
    fixed_point_iterations : int, optional
        Maximum fixed-point iterations in the association solver. Default 50.
    newton_iterations : int, optional
        Maximum Newton iterations after the fixed-point stage. Default 50.

    Notes
    -----
    To enable association, supply `sites_a`, `sites_b`, `epsilon_assoc` and
    `kappa_assoc` together, with one entry per component in the same order as
    `m`.

    Example
    -------
    .. code-block:: python

        from yaeos import PCSAFT

        m = [1.0582, 3.3004] sigma = [3.6316, 3.8639] epsilon_k = [145.5257,
        224.0780]

        model = PCSAFT(m, sigma, epsilon_k)

        # Or use kij matrix for binary interaction parameters kij = [[0.0,
        0.03],
               [0.03, 0.0]]

        model = PCSAFT(m, sigma, epsilon_k, kij=kij)
    """

    def __init__(
        self,
        m: np.ndarray,
        sigma: np.ndarray,
        epsilon_k: np.ndarray,
        kij=None,
        sites_a=None,
        sites_b=None,
        epsilon_assoc=None,
        kappa_assoc=None,
        fixed_point_iterations: int = 50,
        newton_iterations: int = 50,
    ):
        """Initialize PC-SAFT model."""
        if kij is None:
            kij = [[0.0 for _ in m] for _ in m]

        self.m = m
        self.sigma = sigma
        self.epsilon_k = epsilon_k
        self.kij = kij

        self.sites_a = sites_a
        self.sites_b = sites_b
        self.epsilon_assoc = epsilon_assoc
        self.kappa_assoc = kappa_assoc
        self.fixed_point_iterations = index(fixed_point_iterations)
        self.newton_iterations = index(newton_iterations)
        
        if min(self.fixed_point_iterations, self.newton_iterations) < 0:
            raise ValueError(
                "Association iteration limits must be nonnegative"
            )

        association = (sites_a, sites_b, epsilon_assoc, kappa_assoc)
        
        if all(param is None for param in association):
            self.id = yaeos_c.pcsaft(m, sigma, epsilon_k, kij)
        elif any(param is None for param in association):
            raise ValueError(
                "Supply sites_a, sites_b, epsilon_assoc "
                "and kappa_assoc together"
            )
        else:
            self.id = yaeos_c.pcsaft_associating(
                m,
                sigma,
                epsilon_k,
                kij,
                *association,
                self.fixed_point_iterations,
                self.newton_iterations,
            )

    def set_kij(self, i, j, kij):
        """Set the kij value between component i and j.

        Parameters
        ----------
        i: int
            Component i. Counting from 0 (negative indices count from the
            end)
        j: int
            Component j. Counting from 0 (negative indices count from the
            end)
        kij: float
            kij value
        """

        nc = self.size()
        if i < 0:
            i = nc + i
        if j < 0:
            j = nc + j

        yaeos_c.pcsaft_set_kij(self.id, i + 1, j + 1, kij)

    def size(self) -> int:
        """Return the number of components in the model."""
        return len(self.m)

    def _model_params_as_str(self) -> str:
        """Return the model parameters as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters. This string should be valid
        Fortran code that assigns the model variables.
        """
        fcode = ""

        # Pure component parameters
        fcode += (
            f"m = [{', '.join(str(m) + '_pr' for m in self.m)}]\n"
            f"sigma = [{', '.join(str(s) + '_pr' for s in self.sigma)}]\n"
            "epsilon_k = "
            f"[{', '.join(str(ek) + '_pr' for ek in self.epsilon_k)}]\n\n"
        )

        # Binary interaction parameters
        kij_c = ""

        for i in range(len(self.kij)):
            kij_c += f"kij({i + 1}, :) = ["

            for j in range(len(self.kij)):
                if j < len(self.kij) - 1:
                    kij_c += f"{self.kij[i][j]}_pr, "
                else:
                    kij_c += f"{self.kij[i][j]}_pr]\n"

        fcode += kij_c + "\n"

        # Setup PCSAFT
        if self.sites_a is None:
            fcode += "ar_model = init_pcsaft(m, sigma, epsilon_k, kij)\n"
        else:
            fcode += "ar_model = init_pcsaft(m, sigma, epsilon_k, kij, &\n"
            for name in ("sites_a", "sites_b", "epsilon_assoc", "kappa_assoc"):
                array = getattr(self, name)
                if name.startswith("sites"):
                    values = ", ".join(str(index(v)) for v in array)
                else:
                    values = ", ".join(f"{float(v)}_pr" for v in array)
                fcode += f"   {name}=[{values}], &\n"
            fcode += (
                f"   fixed_point_iterations={self.fixed_point_iterations}, &\n"
                f"   newton_iterations={self.newton_iterations})\n"
            )

        return fcode

    def _model_params_declaration_as_str(self) -> str:
        """Return the model parameters declaration as a string.

        This method should be implemented by subclasses to return a string
        representation of the model parameters declaration. This string should
        be valid Fortran code that declares the model variables.
        """
        fcode = (
            f"integer, parameter :: nc={self.size()}\n"
            "\n"
            "type(PcSaft) :: ar_model\n"
            "\n"
            "real(pr) :: m(nc), sigma(nc), epsilon_k(nc), kij(nc,nc)\n"
            "\n"
        )

        return fcode
