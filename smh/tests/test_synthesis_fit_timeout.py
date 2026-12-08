import subprocess

import numpy as np
import pytest

from smh.radiative_transfer.moog import utils
from smh.spectral_models import SpectralSynthesisModel
import smh.spectral_models.synthesis as synthesis


def test_synthesis_curve_fit_uses_declared_parameter_bounds():
    lower, upper = synthesis._curve_fit_bounds(
        ["log_eps(Fe)", "vrad", "sigma_smooth"],
        {"vrad": (-5, 5), "sigma_smooth": (-5, 5)}
    )

    np.testing.assert_array_equal(lower, [-np.inf, -5, -5])
    np.testing.assert_array_equal(upper, [np.inf, 5, 5])


def test_synthesis_fit_checks_deadline_before_work(monkeypatch):
    model = object.__new__(SpectralSynthesisModel)
    previous_result = object()
    model.metadata = {"fitted_result": previous_result}
    monkeypatch.setattr(synthesis, "monotonic", iter((0.0, 1.1)).__next__)

    with pytest.raises(TimeoutError):
        model.fit(max_fit_time=1)

    assert model.metadata["fitted_result"] is previous_result


def test_synthesis_uncertainty_timeout_returns_unavailable_model_error():
    def objective_function(*args):
        raise TimeoutError("fit deadline exceeded")

    model_yerr, timed_out = synthesis._estimate_synthesis_model_yerr(
        objective_function,
        np.array([1.0, 2.0]),
        np.array([0.0]),
        np.array([[1.0]]),
        np.array([0.9, 0.8]),
        draws=1,
        percentiles=(16, 84),
        remaining_time=lambda: None,
        progress_callback=None,
        wavelength=5000.0
    )

    assert timed_out
    assert np.isnan(model_yerr).all()


def test_moogsilent_kills_child_on_timeout(monkeypatch, tmp_path):
    class Process:
        returncode = -9

        def __init__(self):
            self.killed = False
            self.calls = 0

        def communicate(self, input=None, timeout=None):
            self.calls += 1
            if input is not None:
                raise subprocess.TimeoutExpired("moogsilent", timeout)
            return b"", b""

        def kill(self):
            self.killed = True

    process = Process()
    monkeypatch.setattr(utils.subprocess, "Popen", lambda *args, **kwargs: process)
    monkeypatch.setattr(utils, "moogsilent_path", b"/mock/moogsilent")
    monkeypatch.setattr(utils, "acceptable_moog_return_codes", (0,))

    with pytest.raises(TimeoutError, match="MOOG process exceeded"):
        utils.moogsilent(
            str(tmp_path / "batch.par"), cwd=str(tmp_path), env={}, timeout=0.1
        )

    assert process.killed
    assert process.calls == 2
