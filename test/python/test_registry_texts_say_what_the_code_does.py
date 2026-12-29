# SPDX-License-Identifier: BSD-3-Clause
"""Registry texts that a program shows to its user: units, parameters and results as the code has them."""
import json

import tttrlib


def entries(operation_type=None, name=None):
    """All registry entries with this operation type or name, wherever they are listed."""
    found = []

    def walk(node):
        if isinstance(node, dict):
            if (operation_type and node.get("operation_type") == operation_type) or \
                    (name and node.get("name") == name):
                found.append(node)
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(json.loads(tttrlib.registry_json()))
    assert found, "no registry entry for %s" % (operation_type or name)
    return found


def properties(entry):
    schema = entry.get("settings_schema") or entry.get("params_schema")
    if isinstance(schema, str):
        schema = json.loads(schema)
    return schema["properties"]


class TestPda:
    """The background of PDA is a mean number of photons in a time window, not a count rate."""

    def test_the_background_of_the_histogram(self):
        for entry in entries(operation_type="pda_histogram_computation"):
            for key in ("background_ch1", "background_ch2"):
                assert properties(entry)[key]["unit"] == "photons"
                assert "time window" in properties(entry)[key]["description"]

    def test_the_background_of_the_burst_likelihood(self):
        for entry in entries(operation_type="pda_burst_likelihood"):
            text = properties(entry)["background"]["description"]
            assert "kHz" not in text and "number of background photons" in text


class TestDecayFits:
    """What `fit23` and `fit24` do with their parameters."""

    @staticmethod
    def fit(name):
        return json.loads(tttrlib.registry_json())["fit"][name]

    def test_r0_and_rho_of_fit23(self):
        parameters = self.fit("fit23")["params_schema"]["properties"]
        assert "do not search" in parameters["r0"]["description"]
        assert "Perrin" in parameters["rho"]["description"] and "do not search" in parameters["rho"]["description"]

    def test_gamma_and_offset_of_fit24(self):
        parameters = self.fit("fit24")["params_schema"]["properties"]
        assert "0 to 0.999" in parameters["gamma"]["description"]
        assert "share" in parameters["offset"]["description"]
        assert "added to every channel (uncorrelated dark counts)" not in parameters["offset"]["description"]

    def test_the_g_factor_is_vv_by_vh(self):
        setup = json.loads(tttrlib.registry_json())["fit_setup"]["mle"]
        text = properties(setup)["g_factor"]["description"]
        assert "VV divided by VH" in text and "only for the anisotropy" not in text
