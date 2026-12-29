# SPDX-License-Identifier: MIT
"""The correction matrix from dye solutions must undo a chosen crosstalk."""
import numpy as np
import pytest

import tttrlib

ABSORBANCE_A, ABSORBANCE_D = 0.31, 0.12


def _recover(matrix, rates, truth):
    got = matrix @ rates
    np.testing.assert_allclose(got / got.sum(), truth / truth.sum(), rtol=1e-12)


@pytest.mark.parametrize("order", ["AD", "DA"])
def test_two_channels(order):
    a, d = order.index("A"), order.index("D")
    detect = np.zeros((2, 2))                # [channel, dye], dye 0 is the acceptor
    detect[a] = 0.8, 0.09
    detect[d] = 0.02, 0.5
    matrix = tttrlib.rcm_from_dye_solutions(
        700 * ABSORBANCE_D * detect[:, 1], 700 * ABSORBANCE_A * detect[:, 0],
        ABSORBANCE_A / ABSORBANCE_D, [(s, "P") for s in order], anisotropy=(0.2, 0.3))
    assert matrix[a, a] == pytest.approx(1.0)
    for efficiency in (0.0, 0.35, 0.9):
        photons = np.array([efficiency, 1 - efficiency])
        got = matrix @ (detect @ photons)
        assert got[a] / got.sum() == pytest.approx(efficiency, abs=1e-12)


@pytest.mark.parametrize("anisotropy", [(0.0, 0.0), (0.25, 0.1)])
def test_four_channels_with_polarisation(anisotropy):
    channels = [("D", "S"), ("A", "P"), ("D", "P"), ("", ""), ("A", "S")]
    where = {name: i for i, name in enumerate(channels)}
    detect = {"P": np.array([[0.8, 0.09], [0.02, 0.5]]),     # [A or D channel, A or D dye]
              "S": np.array([[0.6, 0.05], [0.03, 0.7]])}
    # a dye in solution gives I_P : I_S = (1 + 2 r) : (1 - r)
    r_d, r_a = anisotropy
    solution = {"P": np.array([1 + 2 * r_a, 1 + 2 * r_d]) / (2 + np.array([r_a, r_d])),
                "S": np.array([1 - r_a, 1 - r_d]) / (2 + np.array([r_a, r_d]))}
    donor, acceptor = np.zeros(5), np.zeros(5)
    for side in "PS":
        for row, species in enumerate("AD"):
            i = where[(species, side)]
            acceptor[i] = ABSORBANCE_A * detect[side][row, 0] * solution[side][0]
            donor[i] = ABSORBANCE_D * detect[side][row, 1] * solution[side][1]
    matrix = tttrlib.rcm_from_dye_solutions(donor, acceptor, ABSORBANCE_A / ABSORBANCE_D,
                                            channels, anisotropy=anisotropy)
    assert matrix[1, 1] == pytest.approx(1.0)
    np.testing.assert_array_equal(matrix[3], np.eye(5)[3])
    np.testing.assert_array_equal(matrix[:, 3], np.eye(5)[3])

    photons, rates = np.zeros(5), np.zeros(5)
    for side, sent in (("P", (3.0, 5.0)), ("S", (2.0, 4.0))):
        seen = detect[side] @ np.array(sent)
        for row, species in enumerate("AD"):
            photons[where[(species, side)]] = sent[row]
            rates[where[(species, side)]] = seen[row]
    _recover(matrix, rates, photons)


def test_four_channels_with_a_plain_splitter():
    detect = np.array([[0.8, 0.09], [0.02, 0.5]]), np.array([[0.6, 0.05], [0.03, 0.7]])
    channels = [("A", ""), ("A", ""), ("D", ""), ("D", "")]
    acceptor = ABSORBANCE_A * np.array([d[row, 0] for row in (0, 1) for d in detect])
    donor = ABSORBANCE_D * np.array([d[row, 1] for row in (0, 1) for d in detect])
    matrix = tttrlib.rcm_from_dye_solutions(donor, acceptor, ABSORBANCE_A / ABSORBANCE_D,
                                            channels, anisotropy=(0.3, 0.3))
    photons = np.array([3.0, 2.0, 5.0, 4.0])
    first, second = detect[0] @ photons[[0, 2]], detect[1] @ photons[[1, 3]]
    _recover(matrix, np.array([first[0], second[0], first[1], second[1]]), photons)


def test_bad_input():
    pair = [("A", ""), ("D", "")]
    call = tttrlib.rcm_from_dye_solutions
    for args in [([1.0], [1.0, 2.0], 1.0, pair),                   # lengths
                 ([0.0, 1.0], [1.0, 0.0], 1.0, [("A", ""), ("A", "")]),
                 ([1.0, 2.0], [2.0, 4.0], 1.0, pair),              # the same dye twice
                 ([0.0] * 6, [0.0] * 6, 1.0, pair * 3)]:
        with pytest.raises(ValueError):
            call(*args)
