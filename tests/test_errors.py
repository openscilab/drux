"""Tests for Drux custom exceptions."""

from pytest import raises
from drux import DruxError, DruxValidationError


def test_drux_error():
    error = DruxError("Test error")
    assert str(error) == "Test error"
    assert isinstance(error, Exception)


def test_drux_validation_error():
    error = DruxValidationError("Invalid parameter")
    assert str(error) == "Invalid parameter"
    assert isinstance(error, DruxError)
    assert isinstance(error, ValueError)


def test_drux_error_catching():
    with raises(DruxError):
        raise DruxValidationError("Invalid parameter")


def test_drux_validation_error_catching():
    with raises(DruxValidationError):
        raise DruxValidationError("Invalid parameter")


def test_value_error_compatibility():
    with raises(ValueError):
        raise DruxValidationError("Invalid parameter")
