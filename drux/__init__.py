# -*- coding: utf-8 -*-
"""Drux modules."""

from .params import DRUX_VERSION
from .errors import DruxError, DruxValidationError
from .models import HiguchiModel, HiguchiParameters
from .models import ZeroOrderModel, ZeroOrderParameters
from .models import FirstOrderModel, FirstOrderParameters
from .models import WeibullModel, WeibullParameters
from .models import HopfenbergModel, HopfenbergParameters
from .models import QuadraticModel, QuadraticParameters
from .models import CubicModel, CubicParameters
from .models import KorsmeyerPeppas1Model, KorsmeyerPeppas1Parameters
from .models import KorsmeyerPeppas2Model, KorsmeyerPeppas2Parameters
from .curve_fit import CurveFit, FitResult

__version__ = DRUX_VERSION
