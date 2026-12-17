# -*- coding: utf-8 -*-
"""Drux Korsmeyer-Peppas-2 model implementation."""

from .base_model import DrugReleaseModel
from ..errors import DruxValidationError
from ..messages import (
    ERROR_KORSMEYER_PEPPAS_2_DIFFUSIVITY,
    ERROR_KORSMEYER_PEPPAS_2_LENGTH,
    ERROR_KORSMEYER_PEPPAS_2_RELEASE_EXPONENT,
    ERROR_KORSMEYER_PEPPAS_2_GEOMETRY,
)
from dataclasses import dataclass
from math import pi


@dataclass
class KorsmeyerPeppas2Parameters:
    """
    Parameters for the Korsmeyer-Peppas-2 model.

    Attributes:
        M0 (float): initial amount of drug in the solution (most times, M0 = 0) (mg)
        M (float): entire releasable amount of drug (normally M > 0) (mg)
        D (float): drug diffusivity in the polymer carrier (cm^2/s)
        L (float): half-thickness of a slab, or radius of a cylinder or a sphere (cm)
        n (float): release exponent
        geometry (int): geometry of the device (1=slab, 2=cylinder, 3=sphere)
    """

    M0: float
    M: float
    D: float
    L: float
    n: float
    geometry: int


class KorsmeyerPeppas2Model(DrugReleaseModel):
    """Simulator for the Korsmeyer-Peppas-2 drug release model."""

    def __init__(self, M: float, D: float, L: float, n: float, geometry: int, M0: float = 0) -> None:
        """
        Initialize the Korsmeyer-Peppas-2 model with the given parameters.

        :param M: entire releasable amount of drug (normally M > 0) (mg)
        :param D: drug diffusivity in the polymer carrier (cm^2/s)
        :param L: half-thickness of a slab, or radius of a cylinder or a sphere (cm)
        :param n: release exponent
        :param geometry: geometry of the device (1=slab, 2=cylinder, 3=sphere)
        :param M0: initial amount of drug in the solution (mg), default is 0
        """
        super().__init__()
        self._parameters = KorsmeyerPeppas2Parameters(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
        self._plot_parameters["label"] = "Korsmeyer-Peppas-2 Model"

    def __repr__(self):
        """Return a string representation of the Korsmeyer-Peppas-2 model."""
        return (
            f"drux.KorsmeyerPeppas2Model(M={self._parameters.M}, D={self._parameters.D}, "
            f"L={self._parameters.L}, n={self._parameters.n}, geometry={self._parameters.geometry}, "
            f"M0={self._parameters.M0})"
        )

    @staticmethod
    def model_function(t: float, M0: float, M: float, D: float, L: float, n: float, geometry: int) -> float:
        """
        Calculate the drug release at time t using the Korsmeyer-Peppas-2 model.

        Formula:
        - Slab: M(t) = M0 + M * 4 * (D * t / (pi * (2 * L)^2))^n
        - Cylinder: M(t) = M0 + M * 4 * (D * t / (pi * L^2))^n
        - Sphere: M(t) = M0 + M * 6 * (D * t / (pi * L^2))^n
        :param t: time (s)
        :param M0: initial amount of drug in the solution (mg)
        :param M: entire releasable amount of drug (mg)
        :param D: drug diffusivity in the polymer carrier (cm^2/s)
        :param L: half-thickness of a slab, or radius of a cylinder or a sphere (cm)
        :param n: release exponent
        :param geometry: geometry of the device (1=slab, 2=cylinder, 3=sphere)
        """
        coefficient = 6 if geometry == 3 else 4
        length = 2 * L if geometry == 1 else L
        Mt = M0 + M * coefficient * (D * t / (pi * length**2))**n

        return Mt

    def _validate_parameters(self) -> None:
        """Validate the parameters of the Korsmeyer-Peppas-2 model."""
        if self._parameters.D < 0:  # a negative base gives a complex power
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_2_DIFFUSIVITY)
        if self._parameters.L == 0:  # division by zero
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_2_LENGTH)
        if self._parameters.n < 0:  # division by zero at t = 0
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_2_RELEASE_EXPONENT)
        if self._parameters.geometry not in (1, 2, 3):  # the geometry selects the formula
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_2_GEOMETRY)
