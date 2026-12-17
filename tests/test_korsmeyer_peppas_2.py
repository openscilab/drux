"""Tests for the Korsmeyer-Peppas-2 model implementation in drux package."""

from pytest import raises
from numpy import isclose
from math import pi
from re import escape
from drux import KorsmeyerPeppas2Model, DruxValidationError

TEST_CASE_NAME = "Korsmeyer-Peppas-2 model tests"
M0, M, D, L, n, geometry = 0.01, 1, 2e-5, 0.5, 0.45, 1
SIM_DURATION, SIM_TIME_STEP = 7200, 60
RELATIVE_TOLERANCE = 1e-2


def test_korsmeyer_peppas_2_parameters():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    assert model._parameters.M0 == M0
    assert model._parameters.M == M
    assert model._parameters.D == D
    assert model._parameters.L == L
    assert model._parameters.n == n
    assert model._parameters.geometry == geometry


def test_korsmeyer_peppas_2_default_initial_amount():
    model = KorsmeyerPeppas2Model(M=M, D=D, L=L, n=n, geometry=geometry)
    assert model._parameters.M0 == 0


def test_invalid_parameters():
    with raises(DruxValidationError, match=escape("Diffusivity (D) must be non-negative.")):
        KorsmeyerPeppas2Model(M0=M0, M=M, D=-D, L=L, n=n, geometry=geometry).simulate(
            duration=SIM_DURATION, time_step=SIM_TIME_STEP)

    with raises(DruxValidationError, match=escape("Half-thickness or radius (L) must not be zero.")):
        KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=0, n=n, geometry=geometry).simulate(
            duration=SIM_DURATION, time_step=SIM_TIME_STEP)

    with raises(DruxValidationError, match=escape("Release exponent (n) must be non-negative.")):
        KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=-n, geometry=geometry).simulate(
            duration=SIM_DURATION, time_step=SIM_TIME_STEP)

    with raises(DruxValidationError, match=escape("Geometry (geometry) must be 1 (slab), 2 (cylinder), or 3 (sphere).")):
        KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=4).simulate(
            duration=SIM_DURATION, time_step=SIM_TIME_STEP)


def test_korsmeyer_peppas_2_calculable_parameters():  # values that the formula can calculate are not rejected
    times = range(0, SIM_DURATION + SIM_TIME_STEP, SIM_TIME_STEP)
    for M0_, M_, D_, L_, n_ in [(-M0, M, D, L, n), (M0, -M, D, L, n), (M0, M, 0, L, n), (M0, M, D, -L, n),
                                (M0, M, D, L, 0)]:
        model = KorsmeyerPeppas2Model(M0=M0_, M=M_, D=D_, L=L_, n=n_, geometry=geometry)
        profile = model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
        actual_release = [M0_ + M_ * 4 * (D_ * t / (pi * (2 * L_)**2))**n_ for t in times]
        assert all(isclose(p, a, rtol=RELATIVE_TOLERANCE) for p, a in zip(profile, actual_release))


def test_repr():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    repr_str = repr(model)
    assert repr_str == f"drux.KorsmeyerPeppas2Model(M={M}, D={D}, L={L}, n={n}, geometry={geometry}, M0={M0})"


def test_korsmeyer_peppas_2_simulation():  # Reference: http://dx.doi.org/10.17515/resm2020.178na0122
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    profile = model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    actual_release = [M0 + M * 4 * (D * t / (pi * (2 * L)**2))**n
                      for t in range(0, SIM_DURATION + SIM_TIME_STEP, SIM_TIME_STEP)]
    assert all(isclose(p, a, rtol=RELATIVE_TOLERANCE) for p, a in zip(profile, actual_release))


def test_korsmeyer_peppas_2_geometries():  # the cylinder and the sphere use the radius, not the double of it
    cylinder = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=2)
    profile = cylinder.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    actual_release = [M0 + M * 4 * (D * t / (pi * L**2))**n
                      for t in range(0, SIM_DURATION + SIM_TIME_STEP, SIM_TIME_STEP)]
    assert all(isclose(p, a, rtol=RELATIVE_TOLERANCE) for p, a in zip(profile, actual_release))

    sphere = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=3)
    profile = sphere.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    actual_release = [M0 + M * 6 * (D * t / (pi * L**2))**n
                      for t in range(0, SIM_DURATION + SIM_TIME_STEP, SIM_TIME_STEP)]
    assert all(isclose(p, a, rtol=RELATIVE_TOLERANCE) for p, a in zip(profile, actual_release))


def test_korsmeyer_peppas_2_full_release():  # D = 2e-5 cm^2/s, L = 0.5 cm and n = 0.45 release all drug at 7200 s
    model = KorsmeyerPeppas2Model(M=M, D=D, L=L, n=n, geometry=geometry)
    profile = model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    assert isclose(profile[-1], M, rtol=RELATIVE_TOLERANCE)


def test_korsmeyer_peppas_2_simulation_errors():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)

    with raises(DruxValidationError, match="Duration and time step must be positive values"):
        model.simulate(duration=-100, time_step=10)

    with raises(DruxValidationError, match="Duration and time step must be positive values"):
        model.simulate(duration=100, time_step=-10)

    with raises(DruxValidationError, match="Time step cannot be greater than duration"):
        model.simulate(duration=10, time_step=20)


def test_korsmeyer_peppas_2_plot1():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    fig, ax = model.plot()
    assert fig is not None
    assert ax is not None
    assert ax.get_title() == model._plot_parameters["title"]
    assert ax.get_xlabel() == model._plot_parameters["xlabel"]
    assert ax.get_ylabel() == model._plot_parameters["ylabel"]
    assert [text.get_text() for text in ax.get_legend().get_texts()] == [model._plot_parameters["label"]]


def test_korsmeyer_peppas_2_plot2():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    fig, ax = model.plot(title="test-title", xlabel="test-xlabel", ylabel="test-ylabel", label="test-label")
    assert fig is not None
    assert ax is not None
    assert ax.get_title() == "test-title"
    assert ax.get_xlabel() == "test-xlabel"
    assert ax.get_ylabel() == "test-ylabel"
    assert [text.get_text() for text in ax.get_legend().get_texts()] == ["test-label"]


def test_korsmeyer_peppas_2_plot_error():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)

    with raises(DruxValidationError, match=escape("No simulation data available. Run simulate() first.")):
        model.plot()

    model._time_points = [0]  # manually set time points to simulate error (TODO: it will be caught with prior errors)
    # manually set a too short profile to simulate error (TODO: it will be caught with prior errors)
    model._release_profile = [0.0]
    with raises(DruxValidationError, match="Release profile is too short to calculate release rate."):
        model.plot()


def test_korsmeyer_peppas_2_release_rate():  # Reference: https://www.wolframalpha.com/input?i=get+the+derivative+of+M0+%2B+M+*+4+*+%28D+*+t+%2F+%28pi+*+%282+*+L%29%5E2%29%29%5En+with+respect+to+t
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)
    rate = model.get_release_rate()
    actual_rate = [M * 4 * n * (D / (pi * (2 * L)**2))**n * t**(n - 1)
                   for t in range(SIM_TIME_STEP, SIM_DURATION + SIM_TIME_STEP, SIM_TIME_STEP)]  # not defined at t=0
    # skip the first points to avoid the numerical derivative inaccuracies near t=0
    assert all(isclose(r, a, rtol=RELATIVE_TOLERANCE) for r, a in zip(rate[10:], actual_rate[9:]))


def test_korsmeyer_peppas_2_release_rate_error():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)

    with raises(DruxValidationError, match=escape("No simulation data available. Run simulate() first.")):
        model.get_release_rate()

    model._time_points = [0]  # manually set time points to simulate error (TODO: it will be caught with prior errors)
    # manually set a too short profile to simulate error (TODO: it will be caught with prior errors)
    model._release_profile = [0.0]
    with raises(DruxValidationError, match="Release profile is too short to calculate release rate."):
        model.get_release_rate()


def test_korsmeyer_peppas_2_time_for_release():  # Reference: https://www.wolframalpha.com/input?i=solve+for+t+in+0.01+%2B+4*%282e-5*t%2Fpi%29%5E0.45+%3D+0.5*%280.01+%2B+4*%282e-5*7200%2Fpi%29%5E0.45%29
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)
    model.simulate(duration=SIM_DURATION, time_step=1)
    tx = model.time_for_release(0.5 * model._release_profile[-1])
    assert isclose(tx, 1508.9, rtol=1e-2)


def test_korsmeyer_peppas_2_time_for_release_error():
    model = KorsmeyerPeppas2Model(M0=M0, M=M, D=D, L=L, n=n, geometry=geometry)

    with raises(DruxValidationError, match=escape("No simulation data available. Run simulate() first.")):
        model.time_for_release(0.5)
    model.simulate(duration=SIM_DURATION, time_step=SIM_TIME_STEP)

    with raises(DruxValidationError, match="Target release must be non-negative."):
        model.time_for_release(-0.1)

    with raises(DruxValidationError, match="Target release exceeds maximum release of the simulated duration."):
        model.time_for_release(model._release_profile[-1] + 0.1)
