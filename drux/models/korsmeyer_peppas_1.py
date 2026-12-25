# -*- coding: utf-8 -*-
"""Drux Korsmeyer-Peppas-1 model implementation."""

from .base_model import DrugReleaseModel
from ..errors import DruxValidationError
from ..messages import (
    ERROR_KORSMEYER_PEPPAS_1_INITIAL_AMOUNT,
    ERROR_KORSMEYER_PEPPAS_1_RELEASE_RATE,
    ERROR_KORSMEYER_PEPPAS_1_RELEASE_EXPONENT,
)
from dataclasses import dataclass


@dataclass
class KorsmeyerPeppas1Parameters:
    """
    Parameters for the Korsmeyer-Peppas-1 model.

    Attributes:
        M0 (float): initial amount of drug in the solution (most times, M0 = 0) (mg)
        k (float): release rate constant (mg/s^n)
        n (float): release exponent
    """

    M0: float
    k: float
    n: float


class KorsmeyerPeppas1Model(DrugReleaseModel):
    """Simulator for the Korsmeyer-Peppas-1 drug release model."""

    def __init__(self, k: float, n: float, M0: float = 0) -> None:
        """
        Initialize the Korsmeyer-Peppas-1 model with the given parameters.

        :param k: release rate constant (mg/s^n)
        :param n: release exponent
        :param M0: initial amount of drug in the solution (mg), default is 0
        """
        super().__init__()
        self._parameters = KorsmeyerPeppas1Parameters(M0=M0, k=k, n=n)
        self._plot_parameters["label"] = "Korsmeyer-Peppas-1 Model"

    def __repr__(self):
        """Return a string representation of the Korsmeyer-Peppas-1 model."""
        return (
            f"drux.KorsmeyerPeppas1Model(k={self._parameters.k}, n={self._parameters.n}, "
            f"M0={self._parameters.M0})"
        )

    @staticmethod
    def model_function(t: float, M0: float, k: float, n: float) -> float:
        """
        Calculate the drug release at time t using the Korsmeyer-Peppas-1 model.

        Formula:
        - M(t) = M0 + k * t^n
        :param t: time (s)
        :param M0: initial amount of drug in the solution (mg)
        :param k: release rate constant (mg/s^n)
        :param n: release exponent
        """
        Mt = M0 + k * t**n

        return Mt

    def _validate_parameters(self) -> None:
        """Validate the parameters of the Korsmeyer-Peppas-1 model."""
        if self._parameters.M0 < 0:
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_1_INITIAL_AMOUNT)
        if self._parameters.k < 0:
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_1_RELEASE_RATE)
        if self._parameters.n <= 0:
            raise DruxValidationError(ERROR_KORSMEYER_PEPPAS_1_RELEASE_EXPONENT)
