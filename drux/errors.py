# -*- coding: utf-8 -*-
"""Drux custom exceptions."""


class DruxError(Exception):
    """Base exception for all Drux errors."""


class DruxValidationError(DruxError, ValueError):
    """Exception raised when input values or model parameters are invalid."""
