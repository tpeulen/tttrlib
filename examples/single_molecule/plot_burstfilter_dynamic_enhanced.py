"""
Changing burst filters
======================

Burst filters usually need some trying. This example finds the bursts of a measurement once and then
applies different filters to them.

Each filter works on the bursts that are left. A looser filter therefore does not bring removed bursts
back. Call ``clear_filters`` first, which restores all bursts that were found.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt

import tttrlib

# Make the `examples` package importable when this script is run directly,
# from any working directory.
sys.path[:0] = [str(_p) for _p in Path(__file__).resolve().parents
                if (_p / "examples" / "_example_data.py").is_file()][:1]

from examples._example_data import get_data_path

data = tttrlib.TTTR(str(get_data_path("bh/bh_spc132.spc")), "SPC-130")

# %%
# Find the bursts
# ---------------
burst_filter = tttrlib.BurstFilter(data)
burst_filter.set_burst_parameters(min_photons=30, window_photons=10, window_time_max=1e-3)
burst_filter.find_bursts()
all_bursts = burst_filter.burst_properties
print(f"bursts found: {len(all_bursts)}")

# %%
# Apply filters
# -------------
# Sizes are numbers of photons, durations are in seconds.
burst_filter.filter_by_size(100, 1000)
print(f"at least 100 photons: {len(burst_filter.get_bursts())}")

burst_filter.filter_by_duration(2e-3, 10e-3)
strict = burst_filter.burst_properties
print(f"and 2 to 10 ms long: {len(strict)}")

# %%
# A looser filter changes nothing, because the smaller bursts are already removed.
burst_filter.filter_by_size(40, 1000)
print(f"looser size filter on top: {len(burst_filter.get_bursts())}")

# %%
# Start again with other filters
# ------------------------------
# The burst search does not have to be repeated.
burst_filter.clear_filters()
print(f"after clear_filters: {len(burst_filter.get_bursts())}")

burst_filter.filter_by_size(40, 1000)
burst_filter.filter_by_duration(2e-3, 10e-3)
loose = burst_filter.burst_properties
print(f"at least 40 photons and 2 to 10 ms long: {len(loose)}")

# %%
# Compare the selections
# ----------------------
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for bursts, color, size, label in (
        (all_bursts, "0.75", 14, "all bursts"),
        (loose, "tab:orange", 22, "at least 40 photons, 2 to 10 ms"),
        (strict, "tab:blue", 22, "at least 100 photons, 2 to 10 ms")):
    ax.scatter(bursts["duration"] * 1e3, bursts["size"], s=size, color=color,
               label=f"{label} ({len(bursts)})")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("duration (ms)")
ax.set_ylabel("photons per burst")
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
