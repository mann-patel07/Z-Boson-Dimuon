"""Tests for the Breit-Wigner x Crystal Ball line shape (added after the first version)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import config
import dimuon

A, B = config.Z_RANGE
HALF_WIDTH = 0.5 * config.PDG_GAMMA_Z


def test_bw_cb_density_integrates_to_one():
    grid = np.linspace(A, B, 4001)
    dens = dimuon.bw_cb_pdf(grid, 91.0, 1.3, 1.5, 3.0, HALF_WIDTH, A, B)
    assert abs(np.trapezoid(dens, grid) - 1.0) < 1e-6


def test_a_negligible_tail_gives_the_voigt_density():
    x = np.linspace(A, B, 401)
    cb = dimuon.bw_cb_pdf(x, 91.0, 1.3, 8.0, 3.0, HALF_WIDTH, A, B)
    vo = dimuon.voigt_pdf(x, 91.0, 1.3, HALF_WIDTH, A, B)
    assert np.max(np.abs(cb / vo - 1.0)) < 1e-4


def test_the_tail_is_on_the_low_side():
    x = np.array([91.0 - 6.0, 91.0 + 6.0])
    short = dimuon.bw_cb_pdf(x, 91.0, 1.3, 1.0, 3.0, HALF_WIDTH, A, B)
    none = dimuon.bw_cb_pdf(x, 91.0, 1.3, 8.0, 3.0, HALF_WIDTH, A, B)
    assert short[0] > none[0]
    assert short[1] < none[1] * 1.05 or short[1] < short[0]


def test_a_fit_recovers_the_mass_of_events_drawn_from_the_signal_shape():
    grid = np.linspace(A, B, 40001)
    dens = dimuon.bw_cb_pdf(grid, 91.0, 1.2, 1.3, 3.0, HALF_WIDTH, A, B)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(grid))])
    cdf /= cdf[-1]
    rng = np.random.default_rng(123)
    data = np.interp(rng.random(20000), cdf, grid)
    model = dimuon.build_model("z_bw_cb", A, B, len(data), cb_n=3.0)
    res = dimuon.fit_unbinned(data, model, do_minos=False)
    assert abs(res["mass"] - 91.0) < 3 * res["mass_err"]


def test_the_model_has_the_expected_parameter_names():
    model = dimuon.build_model("z_bw_cb", A, B, 1000)
    assert model["names"] == ["mass", "sigma", "beta", "lam", "Ns", "Nb"]
