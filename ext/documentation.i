// SPDX-License-Identifier: BSD-3-Clause
// Made by tools/update_docstrings.py from the comments of the C++ headers. Do not edit:
// change the comment in the header and run the script again.

%feature("docstring") tttrlib::AccurateFretResult "
Per-burst accurate E/S, their errors, distances and population summaries.

`deviation` (E minus the static line at the burst's lifetime) is filled only
when lifetimes and a line are given (`has_deviation`).
";

%feature("docstring") tttrlib::AdamState "
The moments and the step count Adam carries between steps.
";

%feature("docstring") tttrlib::AdamState::reset "
Zero state for `n` parameters.
";

%feature("docstring") pto::Address "
A container file and the member path inside it, split out of an address.

Data inside a container is addressed as a path, `<path>[/<member>...]`:
`run.pto/m001.ptu`, `m000.pto/burstwise/bursts`, `proj.cs.pto/decay_green`.

par: The rule
    The container is the **shortest leading prefix of the address that is an
    existing regular file**; everything after it is the member path, `\"\"` for
    the whole container. A directory is never a container, whatever it is
    called, so `fake.pto/real.pto/run1` finds `real.pto` inside the directory
    `fake.pto`. The separator is `/` (on Windows `\\` also separates, in the
    filesystem part); the member path always comes back with `/`. Nothing else
    separates: `|`, which earlier versions used as a selector, is an ordinary
    character of a file name, so `run.pto|m001.ptu` names no container.

Resolution touches the filesystem, so an address is only an address of something
that exists: `new/out.pto` with nothing on disk is not found, and a writer
creating a container uses the plain path. The table every implementation runs is
`tests/data/address_cases.json`.
";

%feature("docstring") pto::AddressTarget "
What a member path names inside an open container.

`uid` is the object; `rest` is what is left of the member path below it. Usually
`rest` is empty. It is not when the object is itself a container stored as a
member (`proj.cs.pto/m000.pto/burstwise/bursts` gives the object `m000.pto` and
`rest` = `burstwise/bursts`): a File opens files, not payload regions, so
opening the inner container and resolving `rest` there is the caller's next
step. `uid` 0 with an empty `rest` is the whole container.
";

%feature("docstring") tttrlib::AlgorithmDescriptor "
What an algorithm declares about itself.

Every field except `impl` is data the registry serves to consumers: a UI renders
`display_name`, `summary`, `description` and `references_json`; a form builder
renders `settings_schema`; the provenance system reads `operation_type`,
`row_grain`, `inputs_json`, `outputs_json` and `can_replay`.

`impl` is opaque to the host. A capability registrar knows how to turn it into
the C++ object or call for its capability — which is the seam that lets a C ABI
plugin table and a C++ built-in factory travel one registration path.
";

%feature("docstring") tttrlib::AlgorithmTable "
The table registrations go into, and the JSON it serves.

templateparam
-------------
* `Json` :
    an nlohmann-compatible JSON type; `nlohmann::ordered_json` keeps key order.

Thread-safe. A registration is never replaced or removed, so a descriptor found
once stays where it was.
";

%feature("docstring") tttrlib::AlgorithmTable::add "
Register one algorithm.

Returns
-------
false if the descriptor is incomplete (no operation_type or no capability) or if
its key (`name`, else `operation_type`) is already registered. A duplicate is
rejected rather than overwritten: two algorithms answering to one name is not a
preference the registry can resolve, and silently keeping the last one
registered makes the result depend on load order.
";

%feature("docstring") tttrlib::AlgorithmTable::add_json "
Register one algorithm from a complete JSON entry.

The entry is what the registry will show under `capability` / `key:` the generic
descriptor fields are read from it (`label`, `summary`, `description`,
`operation_type` (defaults to `key`), `params_schema` / `settings_schema`,
`inputs`, `outputs`, `row_grain`, `can_replay`, `method`, `provider`) and the
whole object is carried as `extra_json`, so every key the entry had is emitted
back exactly.

Returns
-------
as add(); also false if `entry_json` is not a JSON object.
";

%feature("docstring") tttrlib::AlgorithmTable::entries "
Every registration of one capability, `{key: entry}`, in registration order.
";

%feature("docstring") tttrlib::AlgorithmTable::capabilities "
The capabilities that have at least one registration, in registration order.
";

%feature("docstring") tttrlib::AlgorithmTable::find "
The descriptor registered under `key`, or nullptr. The pointer stays valid.
";

%feature("docstring") tttrlib::AlgorithmTable::keys "
Every key registered under `capability`, in registration order.
";

%feature("docstring") tttrlib::AlgorithmTable::replayable "
The `can_replay` registrations, each with `kind` (defaulting to its capability).
";

%feature("docstring") tttrlib::AlgorithmTable::categories "
Every capability as `{capability: {key: entry}}`.

The capabilities named in `leading` come first, in that order; every other one
follows alphabetically -- not in registration order, which is link order and
differs between bindings. A capability without registrations is left out.
";

%feature("docstring") tttrlib::AlgorithmTable::parse_or "
Parse a JSON field, or fall back. A descriptor written by hand -- or by a plugin
author who is not obliged to be careful -- can carry a malformed schema; that
must degrade to an empty object in the registry rather than throw out of the
registry and take the whole library's introspection with it.
";

%feature("docstring") tttrlib::AlgorithmTable::entry_of "
The entry a registration emits.
";

%feature("docstring") AlternationFold "
Folds the laser alternation of µs-ALEX data out of the macro-time clock.

Under µs-ALEX the lasers alternate with a period P that is long compared to the
photon arrival times many analyses resolve: in each period the donor-excitation
photons arrive in one time slot and the acceptor-excitation photons in another.
Anything that models or correlates photon arrival times on the raw macro-time
clock sees that alternation as a property of the molecule. A hidden Markov model
of a burst finds states that cycle between donor- and acceptor-excitation
photons at the alternation rate, a correlation curve oscillates with period P,
and a short time window sees only one laser.

Folding maps every alternation period onto the length of one excitation slot and
overlays the slots, as if both lasers were on at the same time (the photons then
look like PIE data). With the period divided into slots that start at phases s_0
< s_1 < ... (circularly, relative to s_0) and the longest slot length L, a
photon at macro time t with alternation phase phi is mapped to

    psi = (phi - s_0) mod P        phase relative to the first slot
    k   = the slot containing psi
    c   = t - psi                  macro time at which its period started
    t'  = floor(c * L / P) + (psi - (s_k - s_0)) + L
 so consecutive periods are L folded ticks apart and the position of a photon
inside its slot is kept. For two equal slots at phase 0 this is t' = floor(t /
P) * P/2 + (t mod P) mod P/2 + P/2. The constant L at the end keeps the folded
time of a photon in the first, partial period of a file non-negative; it shifts
every folded time equally and does not change any interval.

One folded tick corresponds on average to P / L macro-time ticks of real time
(get_tick_scale): 2 for a 50/50 duty cycle, P / L_max in general. Rates and
correlation lags computed on the folded clock are converted to real time with
that factor.

The phase comes from one of two places. After TTTR::alex_to_microtime the micro
time *is* the alternation phase, and the per-photon cycle start c = t - psi is
exact even when a container concatenates files whose clocks start at different
phases. For a stream that was not converted the phase is (t - period_shift) mod
P.

The slot layout has to match the excitation windows: every window must lie
inside one slot without crossing a slot boundary, or part of it lands at the
other end of the folded period. from_windows places the slots for a set of
windows and also aligns them: the detection windows of the lasers rarely have
the same length or the same position in their slot (2026-11 BmrA data: 578-3782
and 4278-7762 of 8000, i.e. offsets 578 and 278 in their half periods), so a
plain overlay leaves a few µs of every folded period in which only one
excitation is gated. A photon-by-photon HMM models that as a state visited once
per period (seen on simulated static molecules: an S = 0 state at ~3e5/s). With
aligned windows the common window of length l = min(window lengths) is cut from
the centre of every window and placed at the centre of the folded period,

    x  = psi - lo_k,  lo_k = start of window k + (length_k - l) / 2
    t' = floor(c * L / P) + (L - l) / 2 + x + L      for 0 <= x < l,
 so that at every folded time inside it all excitations are gated.
in_common_window tells the photons inside; analyses that compare the excitations
photon by photon (H2MM) use only those, analyses of one excitation's photons
(BVA, PDA) or of whole periods (SVA) use all. Photons outside keep the plain
slot position. The folded clock is not monotonic within a period (a late donor-
excitation photon folds after an early acceptor-excitation photon); consumers
that need sorted times sort the folded times of a burst (stably) and permute the
photon attributes with them.

What is folded and what is not: quantities that model the arrival process at
time scales of the alternation period or below use the folded clock (photon-by-
photon HMMs, BVA/SVA windows, burst-wise PDA time windows, correlation at lags
below P). Burst search, burst durations and count rates keep the real clock:
they describe how long a molecule spent in the focus and how many photons per
real second it gave, and a folded duration would be shorter by P / L without
meaning anything else.
";

%feature("docstring") AlternationFold::AlternationFold "
A fold with explicit slot starts.

Parameters
----------
* `period` :
    Alternation period in macro-time ticks (> 0).
* `slot_starts` :
    Phases in [0, period) at which the slots start. Their order around the
    circle is taken from their values; at least one.

Exceptions
----------
* `std::invalid_argument` :
    for a non-positive period, no slot, a start outside [0, period) or two equal
    starts.
";

%feature("docstring") AlternationFold::get_common_window_length "
Length of the common (aligned) window in macro ticks; 0 when the windows are not
aligned.
";

%feature("docstring") AlternationFold::in_common_window "
Whether a photon of this phase lies in the common window of the aligned
excitations.

Parameters
----------
* `phase` :
    Alternation phase in [0, period).

Returns
-------
true for every phase when the fold has no aligned windows.
";

%feature("docstring") AlternationFold::get_period "
Alternation period in macro-time ticks (0 for a default-constructed fold).
";

%feature("docstring") AlternationFold::get_slot_starts "
Slot start phases, ascending.
";

%feature("docstring") AlternationFold::get_slot_length "
Length of the longest slot, in macro-time ticks: the folded period.
";

%feature("docstring") AlternationFold::get_tick_scale "
Real macro-time ticks per folded tick, P / L (2 for two equal slots).
";

%feature("docstring") AlternationFold::is_valid "
True when the fold is usable (a period and at least one slot).
";

%feature("docstring") AlternationFold::fold "
Folded time of one photon.

Parameters
----------
* `macro_time` :
    Macro time in ticks.
* `phase` :
    Alternation phase in [0, period): the micro time after
    TTTR::alex_to_microtime, or (macro_time - shift) mod period.

Returns
-------
Folded macro time in folded ticks (see the class description).

Exceptions
----------
* `std::invalid_argument` :
    for an invalid fold or a phase outside [0, period).
";

%feature("docstring") AlternationFold::fold_with_phases "
Folds macro times whose alternation phase is stored as the micro time.

The layout after TTTR::alex_to_microtime. Output is malloc'ed (numpy takes
ownership in the Python binding).

Parameters
----------
* `output` :
    Folded macro times, one per photon, in input order.
* `n_output` :
    Number of photons.
* `macro_times` :
    Macro times in ticks.
* `n_macrotimes` :
    Number of macro times.
* `micro_times` :
    Alternation phases in [0, period).
* `n_microtimes` :
    Number of phases; must equal n_macrotimes.

Exceptions
----------
* `std::invalid_argument` :
    for unequal lengths, an invalid fold or a phase outside [0, period) (the
    micro times are not alternation phases).
";

%feature("docstring") AlternationFold::fold_macro_times "
Folds raw macro times; the phase is (t - period_shift) mod period.

Parameters
----------
* `output` :
    Folded macro times, one per photon, in input order.
* `n_output` :
    Number of photons.
* `macro_times` :
    Macro times in ticks.
* `n_macrotimes` :
    Number of macro times.
* `period_shift` :
    Shift of the alternation phase (as in TTTR::alex_to_microtime); any integer.
";

%feature("docstring") AlternationFold::fold_unchecked "
Internal: fold without range checks (phase already in [0, period)).
";

%feature("docstring") AlternationFold::equal_slots "
n equal slots, the first starting at phase `offset`.

Parameters
----------
* `period` :
    Alternation period in macro-time ticks; must be a multiple of `n_slots` so
    that every slot has the same length.
* `n_slots` :
    Number of excitation slots (lasers) per period.
* `offset` :
    Phase of the first slot start; any integer, taken modulo the period.

Exceptions
----------
* `std::invalid_argument` :
    if the period is not a multiple of n_slots.
";

%feature("docstring") AlternationFold::from_windows "
Places the slots so that every excitation window lies inside one.

Overlapping windows are merged (the detector windows of one laser are usually
listed once per detector). If the period divides into as many equal slots as
there are merged windows with each window inside its own slot, those are used,
with the slot boundaries centred in the gaps the windows leave (the fold is then
exactly the duty-cycle-independent P / n_windows). Otherwise each slot boundary
is put in the middle of the gap between two windows and the slots differ in
length; the folded tick is then P / L_max.

Parameters
----------
* `period` :
    Alternation period in macro-time ticks.
* `windows` :
    Flat list [start_0, stop_0, start_1, stop_1, ...] of inclusive phase windows
    in [0, period). A window with start > stop wraps through phase 0.

Exceptions
----------
* `std::invalid_argument` :
    for an odd-length list, no window, a bound outside [0, period), or windows
    that together cover the whole period (no gap to put a slot boundary in)
    while there are more than one.
";

%feature("docstring") tttrlib::AutoCalibrateOptions "
Options of `auto_calibrate`. A prior with a negative or NaN sigma is absent.

`gamma_source` is \"auto\" (E-S fit, lifetime as fallback), \"es\", \"lifetime\"
or \"combined\" (mean of the two). Factors are clamped to the `*_lo`/`*_hi`
bounds whenever they are written, as the parameter group of the original
implementation did. The static FRET line enables the lifetime route when per-
burst lifetimes are given; without one, the no-linker line E = 1 - tau/tau_D(0)
is used, with tau_D(0) = `donor_lifetime` when positive, else the mean lifetime
of the donor-only class, else the longest observed lifetime.

`dimensions` switches the gating to the multidimensional mixture
(`classify_populations_nd`) over the named columns: \"S\" and \"E\" are the
corrected values of the current pass, every other name a column set with
`auto_calibrate_set_dimensions`. Empty keeps the stoichiometry gating. Without
`remove_outliers`, corrected S or E outside [-0.5, 1.5] (a ratio of nearly empty
channels) counts as missing for the gating instead.

`population_method` picks the finder of the multidimensional gating: \"hdbscan\"
(`classify_populations_hdbscan`, with the `hdbscan_*` options) or \"gmm\"
(`classify_populations_nd`). Without `dimensions` the stoichiometry gating runs
whatever the method. Before either finder, with `remove_outliers`, the declared
columns are pre-cleaned by `flag_dimension_outliers` (`outlier_*` limits;
`outlier_fence` and `outlier_quantile` are its fence_k and quantile): flagged
bursts are in no class and are reported in the split. E counts as missing, not
as an outlier, when the donor-excitation signal gamma F_dd + F_da is not above
`e_min_significance` times its Poisson error (acceptor-only bursts: E is noise
over noise); 0 disables that.

`species_factors` runs `species_factors` on the final FRET populations (with an
acceptor-excitation channel), `sigma_model` being its model floor.
";

%feature("docstring") tttrlib::AutoCalibration "
State and result of the automatic calibration.

`factors` are the current (after `finish`: final) factors. `sigma_*` are
standard uncertainties (NaN when not determined; never a guess). `gamma_*` are
the gamma estimates of the last pass: E-S fit, lifetime line (and its spread),
data value adopted, light-path prior mean and posterior. `estimated_*` say
whether the data identified that factor. `split` is the last population
assignment. The `data_*` vectors hold the input bursts, `boot_*` the bootstrap
samples of each factor, and `populations` the summary of each FRET sub-
population after `finish`.
";

%feature("docstring") tttrlib::hist::Axis "
One axis of a histogram.

Value semantics on purpose: an axis is a description, small enough to copy, and
making it a class hierarchy would put a virtual call in the inner loop of every
fill for the sake of a polymorphism nobody asked for.
";

%feature("docstring") tttrlib::hist::Axis::regular "
Makes an axis with bins of equal width.

Bin i holds the values from lo + i * width up to, but not including, lo + (i +
1) * width, with width = (hi - lo) / n_bins. The value hi itself is above the
axis unless `opt.closed_upper` is set.

Parameters
----------
* `n_bins` :
    number of bins; less than 1 raises a ValueError
* `lo` :
    lower end of the axis (in the unit of the values)
* `hi` :
    upper end of the axis (in the unit of the values)
* `opt` :
    options of the axis; the default has an underflow and an overflow bin
* `label` :
    text that names the axis (default empty)

Returns
-------
the axis
";

%feature("docstring") tttrlib::hist::Axis::log "
Makes an axis with bins of equal width in log(x).

Every bin spans the same factor (hi / lo) to the power 1 / n_bins: from 1 to
1000 with 3 bins the edges are 1, 10, 100, 1000.

Parameters
----------
* `n_bins` :
    number of bins; less than 1 raises a ValueError
* `lo` :
    lower end of the axis (in the unit of the values); must be above 0, else a
    ValueError is raised
* `hi` :
    upper end of the axis (in the unit of the values); must be above 0, else a
    ValueError is raised
* `opt` :
    options of the axis; the default has an underflow and an overflow bin
* `label` :
    text that names the axis (default empty)

Returns
-------
the axis
";

%feature("docstring") tttrlib::hist::Axis::sqrt_axis "
Makes an axis with bins of equal width in the square root of x.

The bins get wider towards hi. A negative value is below the axis.

Parameters
----------
* `n_bins` :
    number of bins; less than 1 raises a ValueError
* `lo` :
    lower end of the axis (in the unit of the values); a negative lo raises a
    ValueError
* `hi` :
    upper end of the axis (in the unit of the values)
* `opt` :
    options of the axis; the default has an underflow and an overflow bin
* `label` :
    text that names the axis (default empty)

Returns
-------
the axis
";

%feature("docstring") tttrlib::hist::Axis::pow_axis "
Makes an axis with bins of equal width in x to the power `power`.

The edges are evenly spaced between lo^power and hi^power. lo, hi and power are
not checked: they must give finite numbers for lo^power and hi^power.

Parameters
----------
* `n_bins` :
    number of bins; less than 1 raises a ValueError
* `lo` :
    lower end of the axis (in the unit of the values)
* `hi` :
    upper end of the axis (in the unit of the values)
* `power` :
    the exponent; 0.5 gives the bins of `sqrt_axis`, 1 those of `regular`
* `opt` :
    options of the axis; the default has an underflow and an overflow bin
* `label` :
    text that names the axis (default empty)

Returns
-------
the axis
";

%feature("docstring") tttrlib::hist::Axis::variable "
Parameters
----------
* `edges` :
    n_edges values in ascending order; the axis has n_edges-1 bins.
";

%feature("docstring") tttrlib::hist::Axis::integer "
One bin per integer in [lo, hi).
";

%feature("docstring") tttrlib::hist::Axis::category "
One bin per listed value, in the order given.

The overflow bin means \"not one of these\" rather than \"above the last
one\" -- categories are not ordered, so there is no above.
";

%feature("docstring") tttrlib::hist::Axis::boolean "
Makes an axis with two bins: bin 0 for False and bin 1 for True.

The value 0 goes to bin 0, every other value to bin 1. The axis has no underflow
and no overflow bin.

Parameters
----------
* `label` :
    text that names the axis (default empty)

Returns
-------
the axis
";

%feature("docstring") tttrlib::hist::Axis::kind "
Tells how the axis places its bins.

Returns
-------
the AxisKind; in Python a number: 0 Regular, 1 Log, 2 Sqrt, 3 Pow, 4 Variable, 5
Integer, 6 Category, 7 Boolean (`tttrlib.AxisKind_Regular` ...)
";

%feature("docstring") tttrlib::hist::Axis::size "
Number of value bins, not counting flow.
";

%feature("docstring") tttrlib::hist::Axis::extent "
Number of stored bins, including flow.
";

%feature("docstring") tttrlib::hist::Axis::options "
Gives the options the axis works with.

They can differ from the options given when the axis was made: a circular axis
has no underflow and no overflow bin, a category axis no underflow bin and a
boolean axis neither.

Returns
-------
AxisOptions with underflow, overflow, circular, growth and closed_upper
";

%feature("docstring") tttrlib::hist::Axis::label "
Gives the text that names the axis.

Returns
-------
the label (default: empty text)
";

%feature("docstring") tttrlib::hist::Axis::set_label "
Sets the text that names the axis; bins and counts do not change.

Parameters
----------
* `s` :
    the label (default of an axis: empty text)
";

%feature("docstring") tttrlib::hist::Axis::lo "
Gives the lower end of the axis.

Returns
-------
lower edge of the first bin (in the unit of the values); 0 for a category axis
and a boolean axis
";

%feature("docstring") tttrlib::hist::Axis::hi "
Gives the upper end of the axis.

Returns
-------
upper edge of the last bin (in the unit of the values); 0 for a category axis
and a boolean axis
";

%feature("docstring") tttrlib::hist::Axis::bin_lower "
Lower edge of bin i. For Category and Boolean this is the bin number.
";

%feature("docstring") tttrlib::hist::Axis::bin_upper "
Gives the upper edge of bin i; the edge itself belongs to the next bin.

Only the last bin holds its upper edge, and only with the option `closed_upper`.
For a category axis this is the value of the category and for a boolean axis the
bin number, the same as `bin_lower`. i is not checked against the number of
bins.

Parameters
----------
* `i` :
    number of the bin, 0 to size() - 1 (flow bins are not counted)

Returns
-------
upper edge of the bin (in the unit of the values)
";

%feature("docstring") tttrlib::hist::Axis::bin_center "
Gives the middle of bin i: half the sum of its lower and its upper edge.

This holds for every kind of axis with a width, also for a log axis. For a
category axis it is the value of the category and for a boolean axis the bin
number. i is not checked against the number of bins.

Parameters
----------
* `i` :
    number of the bin, 0 to size() - 1 (flow bins are not counted)

Returns
-------
middle of the bin (in the unit of the values)
";

%feature("docstring") tttrlib::hist::Axis::index "
The bin for `x`.

Returns
-------
`0 .. size()-1` for a value on the axis, AXIS_UNDERFLOW for one below it, and
`size()` for one above. The caller decides what to do with the two flow answers;
the axis does not silently discard them.
";

%feature("docstring") tttrlib::hist::Axis::slot "
Storage slot for the result of index(), or -1 when there is no bin for it.
";

%feature("docstring") tttrlib::hist::Axis::get_edges "
The n+1 edges of the axis, into a caller-owned array.

A front end that asked for \"64 bins from 0 to 100\" still has to label the axis
it got, and reconstructing the edges by hand is where a half-bin shift gets in.
For Category and Boolean the \"edges\" are the bin numbers, because those axes
have no width.
";

%feature("docstring") tttrlib::hist::Axis::get_centers "
Gives the middle of every bin (in Python also `axis.centers`).

Python gets the two output arguments as the returned numpy array.

Parameters
----------
* `out` :
    in Python not given: the returned array
* `n` :
    in Python not given: the length of the returned array

Returns
-------
in Python a numpy array with size() entries, `bin_center(i)` for every bin (in
the unit of the values); flow bins are not in it
";

%feature("docstring") tttrlib::hist::Axis::get_widths "
Gives the width of every bin (in Python also `axis.widths`).

Python gets the two output arguments as the returned numpy array. Divide counts
by these widths to get a density on an axis with bins of unequal width.

Parameters
----------
* `out` :
    in Python not given: the returned array
* `n` :
    in Python not given: the length of the returned array

Returns
-------
in Python a numpy array with size() entries, upper edge minus lower edge of
every bin (in the unit of the values); 0 for the bins of a category axis and a
boolean axis
";

%feature("docstring") tttrlib::hist::Axis::needs_growth "
Can this axis grow to include `x`? See AxisOptions::growth.
";

%feature("docstring") tttrlib::resize_image::AxisMap "
Per-axis area-resize map: for each output index, the clamped source span and the
overlap weights of each span pixel, normalised so the axis sums to 1. Built once
per call -- recomputing the fractional overlap per output pixel was ~16x a
hardcoded 2x2 loop on the bench; the tables are the whole difference (Simd's
resizers do the same, `EstimateIndexAlpha`).
";

%feature("docstring") tttrlib::hist::AxisOptions "
Per-axis options.

`underflow`/`overflow` add the bins that catch what falls off each end.
`circular` wraps instead, which is what an angle or a phase wants -- and is why
it is mutually exclusive with flow bins: nothing can fall off a circle. `growth`
extends the axis to fit whatever arrives.
";

%feature("docstring") tttrlib::hist::AxisOptions::none "
Gives options without underflow and overflow bin.

A histogram does not count a value that is below or above such an axis.

Returns
-------
AxisOptions with underflow, overflow, circular, growth and closed_upper all
False
";

%feature("docstring") tttrlib::hist::AxisOptions::flow "
Gives the default options: an underflow and an overflow bin.

Values below the axis are counted in the underflow bin, values above it in the
overflow bin. The same as `AxisOptions()`.

Returns
-------
AxisOptions with underflow and overflow True, the rest False
";

%feature("docstring") tttrlib::hist::AxisOptions::circular_ "
Gives the options of a circular axis, as for an angle or a phase.

On a regular, log, sqrt or pow axis a value outside the axis is wrapped around
onto it: one bin above the last bin is the first bin. On an integer or a
variable axis every value outside goes to the first bin. There is no underflow
and no overflow bin.

Returns
-------
AxisOptions with circular True, the rest False
";

%feature("docstring") tttrlib::hist::AxisOptions::growing "
Gives the options of an axis that grows with the data.

When a fill brings finite values outside the axis, the histogram replaces the
axis by a longer one with the same bin width (hi - lo) / n_bins and keeps the
counts. The longer axis is always a regular axis. There is no underflow and no
overflow bin.

Returns
-------
AxisOptions with growth True, the rest False
";

%feature("docstring") tttrlib::BayesianBlocksBurstSettings "
Parameters of the Bayesian Blocks burst search.

The defaults target a dilute confocal single-molecule measurement with
millisecond transits. Note what is *not* here: no rate threshold and no window
duration. `m` survives only as the trigger's window and has no influence on
where burst edges are finally placed.
";

%feature("docstring") BetaPrior "
Beta on the open unit interval — for fractions and mixing ratios.
";

%feature("docstring") BetaPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") BetaPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") BetaPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") BetaPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") BetaPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") bfgs::set_bounds "
Soft box constraint on parameter `i:` keep it within [`lo`, `hi`].

Implemented as a smooth exterior penalty added to the objective rather than a
hard projection/clamp. A hard clamp (e.g. the caller sanitising a parameter to a
maximum before evaluating) makes the objective *flat* beyond the bound: the
numerical gradient there is zero, the line search sees no reason to come back,
and the optimiser stalls pinned at the bound even when a better interior point
exists. A soft bound instead adds $k\\,(x-hi)^2$ once $x>hi$ (and symmetrically
below `lo`), which is zero and gradient-free inside the box — so the true
objective is untouched where it matters — but rises with a real gradient
outside, pushing the iterate back in. `stiffness` scales the penalty; the
default suits an O(1) objective. Call with no bound (the default $\\pm\\infty$)
to leave a parameter unconstrained.
";

%feature("docstring") bfgs::seteps "
Set every epsilon-derived default at once.

`eps` (`EpsF`, function-value convergence) is the only quantity the caller
states; everything else used to be *one* derived value, `sqrt_eps`, standing in
for three unrelated things: the gradient-norm convergence test (`EpsG`), the
step-size convergence test (`EpsX`), and the central-difference step. That the
first two happened to want the same formula is not a reason to share a variable
-- it is exactly the kind of accidental coupling that let the third one (the FD
step) go unnoticed as wrong for years (PRD-010, \"Correction 3\": a central
difference wants `eps^(1/3)`, not `sqrt(eps)`, the *forward*-difference
optimum). `EpsG` and `EpsX` get their own members now too, so a future change to
one cannot silently move the other two by construction rather than by
discipline. `set_epsg`/`set_epsx` override the default computed here; this
function does not touch either once a caller has called them.
";

%feature("docstring") bfgs::set_epsg "
Override the gradient-norm convergence threshold (`EpsG`) explicitly. Once
called, `set_gradient` no longer auto-tightens it (see below).
";

%feature("docstring") bfgs::set_epsx "
Override the step-size convergence threshold (`EpsX`) explicitly.
";

%feature("docstring") bfgs::set_gradient "
Register an analytic gradient, replacing central differences.

The callback receives the full-length parameter vector and fills the full-length
gradient, returning $f(x)$. Passing `nullptr` restores the finite-difference
default.

Exact gradients cost one pass instead of $2N$ objective evaluations and remove
the step-size compromise, which also makes the `EpsG` termination test
trustworthy at tight tolerances -- and now actually acts on that: unless a
caller has called `set_epsg` explicitly, registering a gradient tightens `EpsG`
to `eps` (a central difference's own noise floor is `~sqrt(eps)`, which is why
`EpsG` lived there; an exact gradient's floor is accumulated rounding in the
objective itself, which is `eps`-scale, not `sqrt(eps)`-scale). Passing
`nullptr` restores the `sqrt(eps)` default along with the finite-difference
fallback, for the same reason. Both directions leave an explicit `set_epsg`
alone.
";

%feature("docstring") bfgs::has_gradient "
Whether an analytic gradient is in use.
";

%feature("docstring") bfgs::minimize "
Minimize f(x, p) over the non-fixed entries of x (in place).

Returns
-------
-1 wrong parameters, 0 aborted (non-finite target at the start), 1 |dF| below
EpsF, 2 step below EpsX, 4 |grad| below EpsG, 5 iteration limit reached.
";

%feature("docstring") tttrlib::io::BhSetParameter "
One parameter of a \".set\" sidecar, as the file spells it.
";

%feature("docstring") tttrlib::bimap "
Bidirectional map container.

Provides a lightweight bidirectional mapping between two types. Supports insert
and lookup in both directions. Compatible with boost::bimap interface (.left,
.right accessors).

templateparam
-------------
* `Left` :
    Type for left-side keys
* `Right` :
    Type for right-side keys
";

%feature("docstring") tttrlib::bimap::insert "
Insert a pair into the bimap.

Parameters
----------
* `p` :
    Pair of (left, right) values
";

%feature("docstring") tttrlib::bimap::insert "
Insert a pair into the bimap (convenience overload)
";

%feature("docstring") tttrlib::bimap::at_left "
Get right value from left key.
";

%feature("docstring") tttrlib::bimap::at_right "
Get left value from right key.
";

%feature("docstring") tttrlib::bimap::count_left "
Check if left key exists.
";

%feature("docstring") tttrlib::bimap::count_right "
Check if right key exists.
";

%feature("docstring") tttrlib::bimap::size "
Get size.
";

%feature("docstring") tttrlib::bimap::clear "
Clear the bimap.
";

%feature("docstring") pto::BitMask::count "
Number of set bits.
";

%feature("docstring") pto::BitMask::words "
Raw words, for building a mask 64 rows at a time rather than bit by bit.
";

%feature("docstring") pto::BitMask::assign_words "
The inverse of words -- take a mask back from packed words, for a loader that
read them out of a file rather than computing them. Keeps the packing an
implementation detail on both sides.
";

%feature("docstring") pto::BitMask::andnot_with "
Clear every bit that is set in `o`.
";

%feature("docstring") pto::BitMask::from_bytes "
Set from a byte-per-row array, which is what numpy hands over.

A word at a time. Setting one bit at a time is a read-modify-write of a whole
word per row, and this is on the interactive path -- every redraw hands over a
fresh mask of every row in the table.
";

%feature("docstring") pto::BitMask::to_bytes "
Expand into a caller-provided byte-per-row array. Takes a length because a
language binding cannot pass a bare pointer safely.
";

%feature("docstring") tttrlib::BocpdBurstSettings "
Parameters of the BOCPD burst search.
";

%feature("docstring") tttrlib::BurstFeature "
Base class for per-burst *features*.

A burst feature reduces every burst of a burst list to one (or a few) scalar
quantities — e.g. burst variance (tttrlib::BurstVariance) or the 2CDE dynamics
filters (tttrlib::TwoCDE). This differs from tttrlib::BurstFilter, which
*detects and selects* bursts; a feature takes an existing burst list (optionally
from a BurstFilter) and computes a per-burst quantity, and from
tttrlib::BurstFeatureExtractor, which aggregates the standard size/rate/E
properties in one pass.

The base provides the machinery shared by this family:

*   **named photon streams** defined by routing channels, (inclusive) micro-time
    windows and macro-time phase windows (so polarisation-/ spectrally-split
    detectors, PIE time gating and µs-ALEX alternation gating are supported),
    via set_stream and set_alternation;
*   per-photon **stream membership** masks and the per-stream **timestamp
    subsets** (build_streams);
*   an optional **kernel-density estimate** (KDE) of each stream evaluated at
    every photon, Laplace or Gaussian, computed with the bit-exact FRETBursts
    two-pointer sliding window (build_kde) — only features that need it call it;
*   a parallel for_each_burst dispatcher that calls a subclass reducer and
    stores its primary result in get_result (subclasses may write further per-
    burst outputs of their own, keyed by the burst index passed in).

Concrete features subclass this, declare the streams they need, call
build_streams (and build_kde if required), and implement their per-burst
reduction.
";

%feature("docstring") tttrlib::BurstFeature::get_tttr "
TTTR photon stream the burst indices refer to.
";

%feature("docstring") tttrlib::BurstFeature::set_stream "
Define (or redefine) a named photon stream.

Parameters
----------
* `name` :
    Stream key referenced by subclasses.
* `channels` :
    Routing channels belonging to the stream.
* `micro_time_ranges` :
    Inclusive (start, stop) micro-time windows (PIE); an empty list accepts
    every micro time.
* `macro_phase_ranges` :
    Half-open [start, stop) windows of the macro-time phase within the
    alternation period (µs-ALEX), in macro-time ticks; `start > stop` wraps
    around the end of the period. An empty list accepts every phase. Needs
    set_alternation.
";

%feature("docstring") tttrlib::BurstFeature::set_stream_channel_ranges "
Apply detector-specific inclusive micro-time gates to a stream. The gates
intersect the stream's excitation windows. A channel without gates (or given an
empty list) accepts all micro times. Redefining the stream clears its detector
gates; define the stream before setting them.

Exceptions
----------
* `std::invalid_argument` :
    if the stream or channel is not defined.
";

%feature("docstring") tttrlib::BurstFeature::set_alternation "
The µs-ALEX alternation the macro-phase windows refer to.

Parameters
----------
* `period_ticks` :
    Alternation period in macro-time ticks (<= 0: none).
* `offset_ticks` :
    Shift added before folding: the phase of a photon is `(macro_time + offset)
    mod period`.
";

%feature("docstring") tttrlib::BurstFeature::get_alternation_period "
Alternation period in macro-time ticks (0 when none is set).
";

%feature("docstring") tttrlib::BurstFeature::get_alternation_offset "
Alternation offset in macro-time ticks.
";

%feature("docstring") tttrlib::BurstFeature::get_result "
Primary per-burst feature result (one value per burst; NaN where undefined).
";

%feature("docstring") tttrlib::BurstFeatureExtractor "
Makes the table of the bursts of a BurstFilter: one row per burst with its
photons, duration, count rate, counts per channel and FRET efficiency.

`features = tttrlib.BurstFeatureExtractor(burst_filter)` computes the table at
once from the bursts and the named channels of the filter; bursts or channels
that change later are not followed, make a new object then. The FRET efficiency
needs channels with the names \"donor\" and \"acceptor\".

First calls in Python: `features.burst_properties` (numpy array with the fields
start, stop, size, duration, count_rate), `features.fret_efficiencies`,
`features.channel_photons()` and `features.to_dict()`.
";

%feature("docstring") tttrlib::BurstFeatureExtractor::get_burst_properties "
Gives five numbers for every burst (in Python `burst_properties` gives them as a
numpy array with named fields).

Returns
-------
one row per burst: index of the first photon, index of the last photon (it
belongs to the burst), number of events from the first to the last (photons),
time from the first to the last photon (seconds), number of events divided by
that time (photons per second; 0 for a burst of zero duration)
";

%feature("docstring") tttrlib::BurstFeatureExtractor::get_burst_channel_photons "
Gives the number of photons of every burst in every named channel of the
BurstFilter.

A photon counts for a channel when its routing channel and its micro time fit
one part of the channel; both ends of the micro time range of a part belong to
it.

Returns
-------
for every channel name one count per burst (photons); empty when the filter has
no channels. In Python `channel_photons()` gives the same as a dict of numpy
arrays
";

%feature("docstring") tttrlib::BurstFeatureExtractor::get_burst_channel_indices "
Gives the indices of the photons of every burst in every named channel of the
BurstFilter.

The indices are found anew at every call, with the bursts as they were when this
object was made and the channels of the filter as they are at the call.

Returns
-------
for every channel name one list per burst with the photon indices in the TTTR
data. In Python `channel_indices()` gives the same as a dict of lists
";

%feature("docstring") tttrlib::BurstFeatureExtractor::get_fret_efficiencies "
Gives the uncorrected FRET efficiency of every burst (in Python also
`fret_efficiencies`, a numpy array).

E = A / (D + A), with D and A the photons of the burst in the channels named
\"donor\" and \"acceptor\". No background, crosstalk or gamma correction is
applied.

Returns
-------
one value per burst, from 0 to 1; 0 for a burst without photons in the two
channels and when the filter has no such channels
";

%feature("docstring") tttrlib::BurstFilter "
Burst analysis and filtering class for TTTR data.

Provides a cleaner interface for burst analysis similar to FRETBursts, with
methods for background estimation, burst detection, and burst filtering.
";

%feature("docstring") tttrlib::BurstFilter::BurstFilter "
Constructor.

Parameters
----------
* `data` :
    TTTR data to analyze
";

%feature("docstring") tttrlib::BurstFilter::BurstFilter "
Constructor with photon mask.

Parameters
----------
* `data` :
    TTTR data to analyze
* `mask` :
    TTTRMask for pre-filtering photons
";

%feature("docstring") tttrlib::BurstFilter::set_burst_parameters "
Set burst search parameters.

Parameters
----------
* `min_photons` :
    Minimum number of photons per burst (L)
* `window_photons` :
    Number of consecutive photons for rate calculation (m)
* `window_time_max` :
    Maximum time window for rate calculation (T in seconds)
";

%feature("docstring") tttrlib::BurstFilter::set_background_parameters "
Set background estimation parameters.

Parameters
----------
* `time_window` :
    Time window for background estimation (seconds)
* `threshold` :
    Minimum threshold for background photons
";

%feature("docstring") tttrlib::BurstFilter::estimate_background "
Estimate background rates.

Returns
-------
Vector of background rates (photons per second)
";

%feature("docstring") tttrlib::BurstFilter::get_burst_properties "
Get burst properties (size, duration, count rate, etc.)

Parameters
----------
* `burst_index` :
    Index of the burst

Returns
-------
Vector containing [start_index, stop_index, size, duration_seconds,
count_rate_photons_per_second]
";

%feature("docstring") tttrlib::BurstFilter::get_all_burst_properties "
Get all burst properties as a matrix.

Returns
-------
Matrix where each row contains [start_index, stop_index, size, duration_seconds,
count_rate_photons_per_second]
";

%feature("docstring") tttrlib::BurstFilter::get_burst_photons "
Create TTTR object containing only photons from selected bursts.

Parameters
----------
* `selected_bursts` :
    Interleaved burst indices [s0,e0,s1,e1,...] as a pointer/length pair (long
    long so the SWIG IN_ARRAY1 typemaps apply: NumPy int array from Python,
    numeric vector from R, long[] from Java).
* `n_selected_bursts` :
    Length of the selected_bursts array.

Returns
-------
TTTR object with photons from selected bursts
";

%feature("docstring") tttrlib::BurstFilter::get_burst_count "
Get the number of detected bursts.

Returns
-------
Number of bursts
";

%feature("docstring") tttrlib::BurstFilter::get_burst_indices "
Get the current (filtered) bursts as an interleaved index vector
`[s0,e0,s1,e1,...]` for use by BVA / HMM and other C++ callers.
";

%feature("docstring") tttrlib::BurstFilter::get_tttr "
Get the TTTR data the bursts refer to.
";

%feature("docstring") tttrlib::BurstFilter::reset_to_raw_bursts "
Reset to raw (unfiltered) bursts Restores the original burst state before any
filtering was applied.
";

%feature("docstring") tttrlib::BurstFilter::reapply_filters "
Reapply all filters with current parameters Re-runs the filtering pipeline on
raw bursts with updated parameters.
";

%feature("docstring") tttrlib::BurstFilter::clear_filters "
Clear all applied filters Resets to raw bursts and clears filter history.
";

%feature("docstring") tttrlib::BurstFilter::get_bursts "
Get detected bursts as NumPy-compatible arrays.

Parameters
----------
* `output` :
    First and last photon of every burst, one row per burst
* `dim1` :
    Number of bursts
* `dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::find_bursts "
Find bursts and return as NumPy-compatible arrays.

Parameters
----------
* `find_output` :
    First and last photon of every burst, one row per burst
* `find_dim1` :
    Number of bursts
* `find_dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::filter_by_size "
Filter bursts by size and return as NumPy-compatible arrays.

Parameters
----------
* `min_size` :
    Minimum burst size
* `max_size` :
    Maximum burst size (-1 for unlimited)
* `size_output` :
    First and last photon of every burst, one row per burst
* `size_dim1` :
    Number of bursts
* `size_dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::filter_by_duration "
Filter bursts by duration and return as NumPy-compatible arrays.

Parameters
----------
* `min_duration` :
    Minimum burst duration in seconds
* `max_duration` :
    Maximum burst duration in seconds (-1.0 for unlimited)
* `duration_output` :
    First and last photon of every burst, one row per burst
* `duration_dim1` :
    Number of bursts
* `duration_dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::filter_by_background "
Filter bursts by background ratio and return as NumPy-compatible arrays.

Parameters
----------
* `max_background_ratio` :
    Maximum background ratio
* `background_output` :
    First and last photon of every burst, one row per burst
* `background_dim1` :
    Number of bursts
* `background_dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::merge_bursts "
Merge bursts and return as NumPy-compatible arrays.

Parameters
----------
* `max_gap` :
    Maximum gap between bursts to merge
* `merge_output` :
    First and last photon of every burst, one row per burst
* `merge_dim1` :
    Number of bursts
* `merge_dim2` :
    Two
";

%feature("docstring") tttrlib::BurstFilter::to_json "
Serialize burst parameters to JSON.

Returns
-------
JSON object containing burst parameters
";

%feature("docstring") tttrlib::BurstFilter::from_json "
Load burst parameters from JSON.

Parameters
----------
* `j` :
    JSON object containing burst parameters
";

%feature("docstring") tttrlib::BurstFilter::save_parameters "
Save burst parameters to JSON file.

Parameters
----------
* `filename` :
    Path to JSON file
";

%feature("docstring") tttrlib::BurstFilter::load_parameters "
Load burst parameters from JSON file.

Parameters
----------
* `filename` :
    Path to JSON file
";

%feature("docstring") tttrlib::BurstFilter::create_burst_mask "
Create a burst mask from detected bursts.

Returns
-------
TTTRMask with burst regions marked as true
";

%feature("docstring") tttrlib::BurstFilter::apply_mask "
Apply a TTTRMask to filter bursts.

Parameters
----------
* `mask` :
    TTTRMask to apply

Returns
-------
Interleaved vector of filtered burst indices that overlap with mask
[s0,e0,s1,e1,...]
";

%feature("docstring") tttrlib::BurstFilter::get_burst_mask "
Get the current burst mask.

Returns
-------
Shared pointer to the burst mask (may be nullptr if not set)
";

%feature("docstring") tttrlib::BurstFilter::set_burst_mask "
Set a burst mask.

Parameters
----------
* `mask` :
    TTTRMask to set
";

%feature("docstring") tttrlib::BurstFilter::set_photon_mask "
Set photon mask for pre-filtering (channel, microtime, etc)

Parameters
----------
* `mask` :
    TTTRMask for photon pre-filtering
";

%feature("docstring") tttrlib::BurstFilter::get_photon_mask "
Get the current photon mask.

Returns
-------
Shared pointer to the photon mask (may be nullptr if not set)
";

%feature("docstring") tttrlib::BurstFilter::clear_photon_mask "
Clear the photon mask.
";

%feature("docstring") tttrlib::BurstFilter::has_photon_mask "
Check if photon mask is set.

Returns
-------
True if photon mask is active
";

%feature("docstring") tttrlib::BurstFilter::add_channel "
Add a channel definition.

Parameters
----------
* `channel` :
    Shared pointer to Channel object
";

%feature("docstring") tttrlib::BurstFilter::get_channel "
Get a channel by name.

Parameters
----------
* `name` :
    Channel name

Returns
-------
Shared pointer to Channel (nullptr if not found)
";

%feature("docstring") tttrlib::BurstFilter::get_channel_names "
Get all channel names.

Returns
-------
Vector of channel names
";

%feature("docstring") tttrlib::BurstFilter::get_channel_count "
Get number of defined channels.
";

%feature("docstring") tttrlib::BurstFilter::remove_channel "
Remove a channel by name.
";

%feature("docstring") tttrlib::BurstFilter::clear_channels "
Clear all channels.
";

%feature("docstring") tttrlib::BurstFilter::load_channels_from_json "
Load channels from JSON string.

Parameters
----------
* `json_str` :
    JSON string containing channel definitions
";

%feature("docstring") tttrlib::BurstFilter::get_channels_as_json "
Get channels as JSON string.

Returns
-------
JSON string containing all channel definitions
";

%feature("docstring") tttrlib::BurstFilter::get_burst_channel_photons "
Get photon counts for each channel in a burst.

Parameters
----------
* `burst_start` :
    Start index of burst
* `burst_stop` :
    Stop index of burst

Returns
-------
Map of channel name to photon count
";

%feature("docstring") tttrlib::BurstFilter::get_burst_channel_indices "
Get photon indices for each channel in a burst.

Parameters
----------
* `burst_start` :
    Start index of burst
* `burst_stop` :
    Stop index of burst

Returns
-------
Map of channel name to vector of photon indices
";

%feature("docstring") tttrlib::BurstFilter::bursts_from_mask "
Intervals of consecutive selected photons in a boolean mask.

The mask-level twin of the search methods: a photon *filter* (count rate, CUSUM,
species gate ...) produces a per-photon selection mask, and this converts it to
inclusive `[start, stop]` index pairs. Static, because it needs no TTTR -- the
mask already encodes the selection.

Gap rule, ported bit-faithfully from the NumPy reference it replaces (chisurf
`find_bursts`): with `max_gap > 0`, two runs are merged when `next_start -
prev_stop_exclusive - 1 <= max_gap` -- which bridges unselected stretches of up
to `max_gap + 1` photons. That off-by-one is the reference's documented
behaviour (its own doctest merges a 2-gap at `max_gap=1`), so it is kept, not
corrected: every existing burst table was built with it.

Parameters
----------
* `in_mask` :
    selection mask, one entry per photon (0 = unselected)
* `n_mask` :
    its length
* `max_gap` :
    merge threshold as defined above; 0 = no merging
* `mask_output` :
    (k, 2) inclusive [start, stop] pairs
";

%feature("docstring") tttrlib::BurstML "
Maximum-likelihood analysis of single-molecule FRET bursts from freely diffusing
molecules (FRET_burstML, Gopich, Kim & Chung 2023).

The likelihood of every burst's photon sequence is evaluated under a joint model
of (i) diffusion through the 3D-Gaussian focus on a discretised radial
coordinate q (jmax bins up to qmax, detection profile exp(-2 q^2)), (ii) first-
order conformational kinetics between n_states FRET states, and (iii) Poisson
photon counting in n_colours detection channels with per-colour background. The
combined operator L = D + K - N is eigendecomposed once per parameter set
(Francis QR, QREigen.h), so a photon's propagation is a diagonal scaling in the
eigenbasis; the burst likelihood is the product over photons. No binning of the
bursts, no fixed transit time.

Usage: `set_burst_data(times_ms, colours, offsets)` (times in **ms**, colours 0
= acceptor, 1 = donor [, 2 = third colour], `offsets` the burst boundaries),
then either `fit(init, lb, ub, n_states, ...)` (Nelder-Mead on the negative log-
likelihood, returns fitted parameters, Hessian errors, BIC) or
`neg_log_likelihood(params)` after `set_n_states/set_n_colours/set_jmax/
set_qmax/set_t_th/set_n_th` for a manual optimiser or a profile. Parameter
layout: see the file header. `t_th` (ms) is the inter-photon time that ends a
burst and `n_th` the minimum photon count, both part of the likelihood.

Bit-identical (1e-12) to the original GSL-based MEX `mlhDiffNTRbkg_MT.cpp`, 8x
faster on the benchmark set (PERF.md). Example:
`examples/single_molecule/plot_burstml_two_state.py`.
";

%feature("docstring") tttrlib::BurstML::set_burst_data "
Photon data for a set of bursts. All bursts concatenated.

Parameters
----------
* `times` :
    Photon arrival times in ms (all bursts concatenated)
* `colours` :
    Photon colour/channel indices: 0=acceptor, 1=donor
* `offsets` :
    Burst boundaries; burst b spans [offsets[b], offsets[b+1])
";

%feature("docstring") tttrlib::BurstML::set_microtime_emissions "
Attach micro-time emission probabilities to the loaded photons.

`signal` is photon-major, with one value per conformational state for each
photon; `background` has one value per photon. Each value is a probability mass
(or density in consistent units) conditional on the photon's detection colour.
The caller must normalize each underlying micro-time distribution over its
observation domain. Signal and background must be supplied separately: BurstML
mixes them using its fitted brightness, spatial profile and background rates. Do
not include those rates or a background fraction in these arrays.

The marks change photon observations only, leaving evolution and burst selection
normalization unchanged. Set the state count and burst data first. Replacing
burst data clears the emissions; a different state count requires replacing or
clearing them. Throws std::invalid_argument for inconsistent lengths or
nonfinite/negative values.
";

%feature("docstring") tttrlib::BurstML::clear_microtime_emissions "
Restore the original colour-only photon observations.
";

%feature("docstring") tttrlib::BurstML::fit "
Fit burst data to recover parameters.

Uses Nelder-Mead simplex on the negative log-likelihood. The parameter vector
layout depends on n_states and n_colours (see file header).

Parameters
----------
* `init_params` :
    Initial parameter guess (unbounded physical values)
* `lower_bounds` :
    Lower bounds for each parameter
* `upper_bounds` :
    Upper bounds for each parameter
* `n_states` :
    Number of conformational states
* `n_colours` :
    Number of detection colours (2 or 3)
* `jmax` :
    Number of radial spatial bins (default 50)
* `qmax` :
    Max normalised radial coordinate (default 4)
* `t_th` :
    Burst inter-photon time threshold in ms
* `n_th` :
    Minimum photons per burst

Returns
-------
Fit result
";

%feature("docstring") tttrlib::BurstML::neg_log_likelihood "
Evaluate negative log-likelihood for a given parameter set. Exposed for testing
and manual optimisation.
";

%feature("docstring") tttrlib::BurstML::n_bursts "
Number of bursts currently loaded.
";

%feature("docstring") tttrlib::BurstML::n_photons "
Total photon count across all bursts.
";

%feature("docstring") tttrlib::BurstML::set_n_states "
Sets the number of conformational states of the model for `neg_log_likelihood`.

`fit` takes the number as an argument and overwrites this setting.

Parameters
----------
* `n` :
    number of states (default 2); the parameter vector has 5 n entries for two
    colours
";

%feature("docstring") tttrlib::BurstML::set_n_colours "
Sets the number of detection colours of the model for `neg_log_likelihood`.

`fit` takes the number as an argument and overwrites this setting.

Parameters
----------
* `n` :
    number of colours, 2 or 3 (default 2)
";

%feature("docstring") tttrlib::BurstML::set_jmax "
Sets the number of bins of the radial coordinate q for `neg_log_likelihood`.

More bins follow the focus more finely and cost more time. `fit` takes the
number as an argument and overwrites this setting.

Parameters
----------
* `j` :
    number of bins of q between 0 and qmax (default 50)
";

%feature("docstring") tttrlib::BurstML::set_qmax "
Sets the largest radial coordinate q of the model for `neg_log_likelihood`.

q is the distance from the optical axis divided by the beam waist. `fit` takes
the value as an argument and overwrites this setting.

Parameters
----------
* `q` :
    upper end of the q axis (beam waists, default 4.0)
";

%feature("docstring") tttrlib::BurstML::set_t_th "
Sets the time between two photons that ends a burst, for `neg_log_likelihood`.

It must be the threshold the bursts were cut with: it is part of the likelihood.
`fit` takes the value as an argument and overwrites this setting.

Parameters
----------
* `t` :
    threshold of the time between photons (milliseconds, default 0.3)
";

%feature("docstring") tttrlib::BurstML::set_n_th "
Sets the smallest number of photons of a burst, for `neg_log_likelihood`.

It must be the threshold the bursts were selected with: it is part of the
likelihood. `fit` takes the value as an argument and overwrites this setting.

Parameters
----------
* `n` :
    smallest photon count of a burst (photons, default 30)
";

%feature("docstring") tttrlib::BurstML::get_n_states "
Gives the number of conformational states of the model.

Returns
-------
number of states (default 2); after `fit` the number given to it
";

%feature("docstring") tttrlib::BurstML::get_n_colours "
Gives the number of detection colours of the model.

Returns
-------
number of colours (default 2); after `fit` the number given to it
";

%feature("docstring") tttrlib::BurstML::get_jmax "
Gives the number of bins of the radial coordinate q.

Returns
-------
number of bins (default 50); after `fit` the number given to it
";

%feature("docstring") tttrlib::BurstML::get_qmax "
Gives the largest radial coordinate q of the model.

Returns
-------
upper end of the q axis (beam waists, default 4.0); after `fit` the value given
to it
";

%feature("docstring") tttrlib::BurstML::get_t_th "
Gives the time between two photons that ends a burst.

Returns
-------
threshold (milliseconds, default 0.3); after `fit` the value given to it
";

%feature("docstring") tttrlib::BurstML::get_n_th "
Gives the smallest number of photons of a burst.

Returns
-------
photon count (photons, default 30); after `fit` the value given to it
";

%feature("docstring") tttrlib::BurstMLFitResult "
Fit result returned by BurstML::fit().
";

%feature("docstring") tttrlib::BurstPipeline "
The fused burst pipeline; see the file header.
";

%feature("docstring") tttrlib::BurstPipeline::BurstPipeline "
Parameters
----------
* `config` :
    JSON with `detectors`, `windows`, `search`, `selection`, `decays` and
    optional `fits`, `chunk_size`, `n_threads`, `micro_time_resolution_ns`,
    `macro_time_resolution`. See the README.
";

%feature("docstring") tttrlib::BurstPipeline::run "
Search, select, summarise and histogram `tttr`; fits too when `fits` is set.
";

%feature("docstring") tttrlib::BurstPipeline::decays "
The decays of given bursts, without a search.

For a caller that already has the bursts (a burst table read back): the same
classification and CSR decays as `run`, plus the static and detector features.
`binning` and `n_bins` replace the configured decay binning when positive.
";

%feature("docstring") tttrlib::BurstPipeline::fit "
Fit the CSR decays of `result` in place and add the fit columns to it.

Parameters
----------
* `config` :
    JSON `{\"fits\": [...], \"n_threads\": k}`, one entry per fitted detector
    (see the README). Columns written: `fit|<det>|ng_p`, `fit|<det>|ng_s`,
    `fit|<det>|reason` (int64), `fit|<det>|objective`, `fit|<det>|x|<i>`,
    `fit|<det>|r|<j>` (float64).
";

%feature("docstring") tttrlib::BurstPipeline::photon_mle "
Photon-by-photon micro-time ML fits (`PhotonMLE`) of the bursts of `result`.

Parameters
----------
* `tttr` :
    the measurement the result was made from: the photons of burst `b` are read
    in place from its micro-time and routing-channel columns, over the result's
    `first_photon`..`last_photon`, at the TAC's own resolution. Null: the CSR
    decay rows of each detector's decay group are scored instead (one interval
    per histogram bin, the count as its weight).
* `config` :
    JSON `{\"fits\": [...], \"n_threads\": k}`, one `PhotonMLE` configuration
    per detector, keyed by `detector` (a fused fit entry is accepted as it is;
    `channels`, `mirror` and `n` default to the decay group's).

Columns written: `pmle|<det>|<name>` for every column of `PhotonMLEResult`
(float64: tau, rho, gamma, r0, sigma, r, r_scatter, r_experimental,
log_likelihood, log_likelihood_table, log_likelihood_joint, duration_nll,
two_istar, tau_start; int64: n_vv, n_vh, n_photons, iterations, converged,
reason). With `fit23_compatible: true` (the default when any entry names model
`fit23`), all entries must use fit23, which performs the fit using the CSR rows,
preserving its objectives and corrections; this is a compatibility fallback, not
the photon-by-photon optimization. The TTTR argument is not used in this mode.
`sigma`, `tau_start` and the two likelihood columns are NaN because fit23 does
not return those quantities. Explicitly set `fit23_compatible: false` to use the
experimental photon likelihood.
";

%feature("docstring") tttrlib::BurstPipeline::photon_mle_fit23_compatible "
Whether `photon_mle` supports the exact fit23 compatibility fallback.
";

%feature("docstring") tttrlib::BurstPipeline::set_burst_backgrounds "
One background pattern per burst for fit entry `fit_index`.

Rows are bursts, columns are the fitted background (`2 * fitted bins`), already
normalised the way the model expects. Replaces the shared background of that
entry in the next `fit`.
";

%feature("docstring") tttrlib::BurstPipeline::cancel "
Ask a running call to stop at the next chunk.

The call returns the bursts of the photons read so far, with `cancelled()` true.
The last burst of a cancelled `run` may be cut short; `decays` leaves out the
bursts it has not read to the end.
";

%feature("docstring") tttrlib::BurstPipeline::progress_photons "
Photons the current or last call has read.
";

%feature("docstring") tttrlib::BurstPipeline::progress_total "
Photons of the measurement the current or last call reads.
";

%feature("docstring") tttrlib::BurstPipeline::progress_bursts "
Bursts finished so far.
";

%feature("docstring") tttrlib::BurstPipeline::progress_fits "
Bursts fitted so far (all fitted detectors of a burst count as one).
";

%feature("docstring") tttrlib::BurstPipeline::config "
The configuration, as given.
";

%feature("docstring") tttrlib::BurstPipeline::calls "
Number of calls into this object (`run`, `decays`, `fit`, ...), for crossing
counts.
";

%feature("docstring") tttrlib::BurstPipelineResult "
Columns produced by a `BurstPipeline` run, owned here.

Scalar columns are addressed by name (`column_names()`), stored as `float64` or
`int64`. The decays are one CSR matrix per decay group: row `b` is burst `b`,
the column index is `role * n_bins + bin` (role 0 parallel, 1 perpendicular),
and the value is the photon count. `decay_sum(g)` is every burst's decay added,
`2 * n_bins` long. The buffers do not move after the call that filled them
returns, so a view stays valid for the lifetime of this object.
";

%feature("docstring") tttrlib::BurstPipelineResult::n_bursts "
Number of bursts (rows of every burst column).
";

%feature("docstring") tttrlib::BurstPipelineResult::column_names "
Names of every scalar column, float64 ones first.
";

%feature("docstring") tttrlib::BurstPipelineResult::has_column "
Whether a float64 column of that name exists.
";

%feature("docstring") tttrlib::BurstPipelineResult::has_index_column "
Whether an int64 column of that name exists.
";

%feature("docstring") tttrlib::BurstPipelineResult::column "
View of a float64 column.

Exceptions
----------
* `std::out_of_range` :
    when no float64 column has that name.
";

%feature("docstring") tttrlib::BurstPipelineResult::index_column "
View of an int64 column.

Exceptions
----------
* `std::out_of_range` :
    when no int64 column has that name.
";

%feature("docstring") tttrlib::BurstPipelineResult::n_decay_groups "
Number of decay groups (one per distinct detector channel list).
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_group_name "
Name of decay group `g:` the first detector that uses its channel list.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_group_channels "
Channels of decay group `g`, in the detector's order (P at even, S at odd
positions).
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_group_of "
Index of the decay group of detector `name`, or -1.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_n_bins "
Bins per polarisation of decay group `g`.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_indptr "
CSR row pointer of decay group `g`, `n_bursts + 1` long.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_bins "
CSR column index of decay group `g:` `role * n_bins + bin`.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_counts "
CSR values (photon counts) of decay group `g`.
";

%feature("docstring") tttrlib::BurstPipelineResult::decay_sum "
Summed decay of decay group `g` over every burst, `2 * n_bins` long.
";

%feature("docstring") tttrlib::BurstPipelineResult::outside_histogram "
Raw micro-time histogram of the photons outside every burst, per channel.

One row per entry of `histogram_channels()`, `histogram_length()` bins of one
raw micro-time channel each, row-major.
";

%feature("docstring") tttrlib::BurstPipelineResult::histogram_channels "
Routing channels of the rows of `outside_histogram`.
";

%feature("docstring") tttrlib::BurstPipelineResult::histogram_length "
Bins per row of `outside_histogram`.
";

%feature("docstring") tttrlib::BurstPipelineResult::stats_json "
Timing, sizes and counters of the run, as JSON.

Keys: `photons`, `subset_photons`, `bursts`, `search_bursts`, `cancelled`,
`seconds` (per stage), `peak_buffered_photons` (the largest number of photon
codes held at once), `peak_buffered_subset`, `bytes_out` (bytes of every buffer
this result owns).
";

%feature("docstring") tttrlib::BurstPipelineResult::cancelled "
True when the run was stopped by `BurstPipeline::cancel()`.
";

%feature("docstring") tttrlib::BurstPipelineResult::nbytes "
Bytes of every buffer this result holds.
";

%feature("docstring") tttrlib::BurstVariance "
Sub-burst variance of a two-stream photon ratio — the engine behind BVA and SVA.

Burst variance analyses share one computation (BVA, SVA, and anisotropy variance
with set_statistic). Each burst is cut into slices, and for every slice the
ratio $ r = n_A / (n_A + n_B) $ of two photon streams is computed. The burst's
scatter of $ r $ over its slices is compared with the scatter a static molecule
produces from shot noise alone. A burst whose scatter is larger changed its
ratio within the burst.

*   **BVA** (Torella et al., Biophys. J. 2011): A = acceptor and B = donor
    photons under donor excitation. $ r $ is the proximity ratio, and excess
    scatter is FRET dynamics.
*   **SVA**: A = donor-excitation photons (both detectors) and B = acceptor-
    excitation photons. $ r $ is the stoichiometry, and excess scatter is
    bleaching, blinking or two molecules in the focus.

Slicing works on the photons of A ∪ B inside the burst. Photons in neither
stream are not counted.

*   PHOTONS: consecutive chunks of `photons_per_slice` photons. The trailing
    partial chunk is dropped, so every slice has the same photon number.
*   TIME: abutting windows of `window_ticks` on the time axis (macro time, or
    the axis given to set_time_axis, e.g. folded µs-ALEX time or alternation-
    period indices). The windows are aligned to the burst's earliest photon, and
    the trailing partial window is dropped. With `align_ticks > 0` the first
    window starts at the first whole multiple of `align_ticks` after the
    earliest photon, and windows end at the last whole multiple before the
    latest photon. Under µs-ALEX (align = alternation period) every window then
    covers whole periods and samples both lasers equally.

A slice counts when it holds at least `min_photons` photons. A burst is *tested*
when it has at least `min_slices` counted slices.

Per tested burst: mean and SD (`ddof`) of the slice ratios, the pooled ratio $ p
= \\sum n_A / \\sum N $, the binomial $ \\chi^2 = \\sum (n_{A,i} - N_i p)^2 /
(N_i p (1-p)) $ (`k - 1` degrees of freedom), the slice count and the mean slice
photon number. The photon number of every counted slice is kept
(get_slice_photons / get_slice_owner) for the static bound.

static_bound simulates each tested burst as a static molecule: binomial slices
with the burst's own photon numbers and pooled ratio, drawn from the counter-
based tttrlib RNG, so the result is the same for any thread count. The bound is
the quantile of the simulated slice SD times $ \\sqrt{\\phi} $, where $ \\phi $
is the dispersion every molecule of a population shares. classify turns observed
SD and bound into 1 (static), 0 (dynamic) or -1 (untested).
";

%feature("docstring") tttrlib::BurstVariance::set_stream_a "
The numerator stream A of the ratio n_A / (n_A + n_B).
";

%feature("docstring") tttrlib::BurstVariance::set_stream_b "
The complement stream B of the ratio n_A / (n_A + n_B).
";

%feature("docstring") tttrlib::BurstVariance::set_masks "
Per-photon stream membership instead of channel/micro-time streams.

One 0/1 entry per photon of the TTTR stream for A and for B. This takes any
gating the caller computes (per-detector PIE gates, µs-ALEX excitation phase, a
folded clock) and overrides set_stream_a / set_stream_b. Empty masks restore the
streams.
";

%feature("docstring") tttrlib::BurstVariance::set_time_axis "
Slice on this per-photon time axis instead of the macro times.

One value per photon of the TTTR stream, for example folded µs-ALEX times or
alternation-period indices. The values need not be monotonic within a burst. An
empty axis restores the macro times.
";

%feature("docstring") tttrlib::BurstVariance::set_statistic "
The slice statistic: RATIO (default) or ANISOTROPY of the photons of the VV
detector (A) and of the VH detector (B) with the G factor and the l1, l2
polarisation mixing.

Every statistic is a function of the slice fraction n_A / N, so static_bound
simulates the same binomial slices and transforms them. get_ratio stays the
pooled fraction.
";

%feature("docstring") tttrlib::BurstVariance::transform "
The statistic of n_A out of n photons (the configured transform).
";

%feature("docstring") tttrlib::BurstVariance::compute "
Slice every burst and reduce its slices.

Parameters
----------
* `bursts` :
    Inclusive photon index ranges as an (n_bursts, 2) array.
* `slice_mode` :
    PHOTONS or TIME.
* `photons_per_slice` :
    Photons per slice (PHOTONS).
* `window_ticks` :
    Window length in time-axis units (TIME).
* `align_ticks` :
    Window grid alignment in time-axis units (TIME, 0: none).
* `align_offset` :
    Added to the time axis before aligning (alternation offset).
* `min_photons` :
    Fewest photons a slice needs to count.
* `min_slices` :
    Fewest counted slices a burst needs to be tested.
* `ddof` :
    Delta degrees of freedom of the slice SD (1: sample SD, 0: population SD).
";

%feature("docstring") tttrlib::BurstVariance::get_mean "
Mean of the slice statistic per burst (NaN: untested); alias of get_result.
";

%feature("docstring") tttrlib::BurstVariance::get_sd "
SD of the slice statistic per burst (NaN: untested).
";

%feature("docstring") tttrlib::BurstVariance::get_ratio "
Pooled ratio sum n_A / sum N per burst (NaN: untested).
";

%feature("docstring") tttrlib::BurstVariance::get_chi2 "
Binomial chi-square per burst (NaN: untested, or pooled ratio 0 or 1).
";

%feature("docstring") tttrlib::BurstVariance::get_n_slices "
Counted slices per burst.
";

%feature("docstring") tttrlib::BurstVariance::get_mean_slice_photons "
Mean photon number of the counted slices per burst (NaN: untested).
";

%feature("docstring") tttrlib::BurstVariance::get_slice_photons "
Photon number of every counted slice of every tested burst, in burst order.
";

%feature("docstring") tttrlib::BurstVariance::get_slice_a "
Stream-A photon number of every counted slice (aligned with get_slice_photons).
";

%feature("docstring") tttrlib::BurstVariance::get_pooled_statistic "
The statistic of the pooled counts per burst (the ratio itself for RATIO; NaN:
untested).
";

%feature("docstring") tttrlib::BurstVariance::get_slice_duration "
Duration of every counted slice in time-axis units: last minus first photon of a
photon slice, the window length of a time window (aligned with
get_slice_photons).
";

%feature("docstring") tttrlib::BurstVariance::get_slice_owner "
Burst index of every counted slice (aligned with get_slice_photons).
";

%feature("docstring") tttrlib::BurstVariance::get_tested "
1 where a burst is tested (`min_slices` counted slices), else 0.
";

%feature("docstring") tttrlib::BurstVariance::static_bound "
Per-burst static bound: quantile of the slice SD of a simulated static molecule.

Parameters
----------
* `quantile` :
    Quantile of the simulated SDs (linear interpolation, as numpy).
* `n_mc` :
    Simulations per burst.
* `seed` :
    Seed of the counter-based RNG.
* `dispersion` :
    Shared dispersion phi; the bound is scaled by sqrt(phi).
* `ddof` :
    Delta degrees of freedom of the simulated SD (use the one of compute).
* `background_a`, `background_b` :
    Background rates of A and B in photons per time-axis unit. Each slice is
    then a mixture: a fraction f = (b_A + b_B) d / N of its photons is
    background (A with probability b_A / (b_A + b_B)), the rest signal at the
    ratio that keeps the burst's pooled ratio. A photon slice spans N - 1
    intervals, so its duration d is scaled by N / (N - 1). 0, 0: the plain
    binomial.

Returns
-------
One bound per burst (NaN where untested). Requires compute.
";

%feature("docstring") tttrlib::BurstVariance::shot_noise_sd "
Shot-noise SD of a static ratio: sqrt(phi * p (1 - p) / n), elementwise.
";

%feature("docstring") tttrlib::BurstVariance::classify "
1 where sd <= bound, 0 where sd > bound, -1 where either is not finite.
";

%feature("docstring") tttrlib::Channel "
Represents a detection channel with routing channels and microtime ranges.

A channel consists of one or more routing channel/microtime range pairs.
Example: redParallel = {rout=1, microtime=0-2048}, {rout=9, microtime=0-2048}
";

%feature("docstring") tttrlib::Channel::Channel "
Constructor.

Parameters
----------
* `name` :
    Channel name
";

%feature("docstring") tttrlib::Channel::get_name "
Get channel name.
";

%feature("docstring") tttrlib::Channel::set_name "
Set channel name.
";

%feature("docstring") tttrlib::Channel::add_component "
Add a routing channel with microtime range.

Parameters
----------
* `routing_channel` :
    Routing channel number
* `microtime_start` :
    Start of microtime range (inclusive)
* `microtime_stop` :
    End of microtime range (inclusive)
";

%feature("docstring") tttrlib::Channel::get_components "
Get all components.

Returns
-------
Vector of (routing_channel, microtime_start, microtime_stop) tuples
";

%feature("docstring") tttrlib::Channel::get_component_count "
Get number of components.
";

%feature("docstring") tttrlib::Channel::clear_components "
Clear all components.
";

%feature("docstring") tttrlib::Channel::to_json "
Serialize channel to JSON.
";

%feature("docstring") tttrlib::Channel::from_json "
Deserialize channel from JSON.
";

%feature("docstring") tttrlib::CholeskyFactor "
In-place Cholesky solve of `A x = b`, `A` symmetric, row-major.

Returns false if `A` is not positive definite, which is information rather than
an error: a Newton or scoring matrix that fails here is telling the caller the
quadratic model is not a bowl at this point, and the damping loop below responds
by adding to the diagonal until it is.

A Cholesky factor kept, so `n` right-hand sides cost one factorisation.

`cholesky_solve` factorises on every call, which is right for a stepper that
changes its matrix every time and wrong for anything that solves repeatedly
against the same curvature -- inverting an `n x n` information matrix column by
column, for instance, where it turns `O(n^3)` into `O(n^4)`.
";

%feature("docstring") tttrlib::CholeskyFactor::factor "
Factor `A` (`n x n`, row-major, symmetric). False if it is not positive
definite.
";

%feature("docstring") tttrlib::CholeskyFactor::solve "
Solve `A x = b` with the kept factor.
";

%feature("docstring") tttrlib::CholeskyFactor::log_det_half "
`sum log L_ii`, so `log det A = 2 *` this.
";

%feature("docstring") CLSMFrame "
One frame of a CLSMImage: a list of scanned lines, and the range of events of
the frame in the TTTR data.

A frame comes from an image: `frame = image[i]`. `frame[j]` is a CLSMLine,
`len(frame)` the number of lines, `frame.intensity` the counts per pixel (numpy
array lines x pixels) and `frame.shape` the pair (lines, pixels). A frame is a
TTTRSelection: `frame.start` and `frame.stop` are its first and its last event.
`frame.copy()` gives a frame that does not belong to the image.
";

%feature("docstring") CLSMFrame::get_lines "
Get a vector containing pointers to the CLSMLines in the CLSMFrame.

This function returns a vector containing pointers to the CLSMLines stored in
the CLSMFrame.

Returns
-------
A vector of CLSMLine pointers.
";

%feature("docstring") CLSMFrame::get_tttr "
Gives the TTTR object of the frame.

The image sets it when it builds the frame.

Returns
-------
the TTTR object; None if the frame has none
";

%feature("docstring") CLSMFrame::set_tttr "
Sets the TTTR object of the frame and of all its lines.

Lines, pixels and the range of events of the frame stay as they are.

Parameters
----------
* `tttr` :
    TTTR object that the frame and its lines use from this call on
";

%feature("docstring") CLSMFrame::size "
Get the number of lines in the CLSMFrame.

Returns
-------
The number of lines in the CLSMFrame.
";

%feature("docstring") CLSMFrame::CLSMFrame "
Default constructor for CLSMFrame.

This constructor creates an empty CLSMFrame object.
";

%feature("docstring") CLSMFrame::CLSMFrame "
Copy constructor for CLSMFrame.

Parameters
----------
* `old_frame` :
    Reference to the existing CLSMFrame object to be copied.
* `fill` :
    If set to false, the content of the pixels is not copied.
";

%feature("docstring") CLSMFrame::CLSMFrame "
Constructor for CLSMFrame with specified frame indices and a TTTR object.

This constructor initializes a CLSMFrame object with the specified frame indices
(frame_start to frame_stop) using a TTTR (Time-Tagged Time-Resolved) data
object.

Parameters
----------
* `frame_start` :
    The starting frame index for the CLSMFrame.
* `frame_stop` :
    The stopping frame index for the CLSMFrame.
* `tttr` :
    Pointer to a TTTR object containing time-resolved data.
";

%feature("docstring") CLSMFrame::~CLSMFrame "
Destructor for CLSMFrame.

Deletes dynamically allocated CLSMLine objects in the lines vector.
";

%feature("docstring") CLSMFrame::append "
Append a CLSMLine to the current CLSMFrame.

Parameters
----------
* `line` :
    Pointer to the CLSMLine to be appended.
";

%feature("docstring") CLSMFrame::crop "
Crop the CLSMFrame by selecting a region of lines and pixels.

This function crops the CLSMFrame by selecting a specific range of lines (from
line_start to line_stop) and pixels (from pixel_start to pixel_stop).

Parameters
----------
* `line_start` :
    The starting line index for cropping.
* `line_stop` :
    The stopping line index for cropping.
* `pixel_start` :
    The starting pixel index for cropping.
* `pixel_stop` :
    The stopping pixel index for cropping.
";

%feature("docstring") CLSMFrame::get_intensity "
Get the intensity array for this frame.

This function computes the intensity (photon count) for each pixel in the frame
and returns it as a 2D array (lines × pixels).

Parameters
----------
* `output` :
    Pointer to the output array (will be allocated).
* `dim1` :
    Number of lines.
* `dim2` :
    Number of pixels per line.
";

%feature("docstring") CLSMFrame::get_intensity_u32 "
Get the intensity array for this frame with 32-bit counters.

Identical to get_intensity(), but the per-pixel photon counts are not truncated
to 16 bits. Use this when a pixel may exceed 65535 photons.

Parameters
----------
* `output` :
    Pointer to the output array (will be allocated).
* `dim1` :
    Number of lines.
* `dim2` :
    Number of pixels per line.
";

%feature("docstring") CLSMFrame::get_intensity_t "
Counter-width-generic implementation behind get_intensity/get_intensity_u32.
Instantiated for unsigned short and unsigned int in CLSMFrame.cpp.
";

%feature("docstring") CLSMFrame::get_memory_usage_bytes "
Get the memory usage of this frame in bytes.

Returns
-------
Total memory usage in bytes.
";

%feature("docstring") CLSMImage "
An image of a laser scanning microscope made from TTTR data: frames of lines of
pixels, every pixel with the indices of its photons.

`image = tttrlib.CLSMImage(tttr, channels=[0, 1])` takes the scan settings
(markers, pixels per line) from the header of the file, builds frames and lines
from the markers and puts the photons of the routing channels into the pixels;
without `channels` all used channels are taken. `micro_time_ranges=[(start,
stop)]` keeps the photons with start <= micro time <= stop (micro time channels;
both ends belong to the range). `split_by_channel=True` makes one block of
frames per channel.

First calls: `image.intensity` (counts; frames x lines x pixels), `image.shape`,
`image.get_mean_lifetime(tttr)`, `image.get_phasor(tttr)`,
`image.get_fluorescence_decay(tttr)`. `image[i]` is a CLSMFrame.
";

%feature("docstring") CLSMImage::set_pixel_duration_matrix "
Set per-pixel dwell times used by fill() to assign photons to pixels.

The matrix is indexed as durations[line][pixel], is given in macro time units,
and applies to every frame. The values are copied; cumulative sums are
precomputed once so filling stays fast. Pass an empty vector to return to
uniform pixel durations.
";

%feature("docstring") CLSMImage::set_pixel_duration_matrix "
Set per-pixel dwell times from a flat row-major 2D array.

Parameters
----------
* `data` :
    Row-major matrix of dwell times (macro time units), copied.
* `nx` :
    Number of lines.
* `ny` :
    Number of pixels per line.
";

%feature("docstring") CLSMImage::get_pixel_duration_matrix "
Get the per-pixel dwell times as a newly allocated flat row-major 2D array (nx
lines, ny pixels per line). Outputs nullptr / 0 when no matrix is set. The
caller owns the array.
";

%feature("docstring") CLSMImage::get_pixel_duration_matrix "
Per-pixel dwell time matrix (lines x pixels); empty when uniform.
";

%feature("docstring") CLSMImage::has_non_uniform_durations "
True when a per-pixel dwell time matrix is set.
";

%feature("docstring") CLSMImage::get_cumulative_durations "
Cumulative dwell times of one line (empty when out of range or unset). The
durations apply to all frames; frame_idx only needs to be >= 0.
";

%feature("docstring") CLSMImage::get_intensity_masked "
Compute an intensity image directly from a per-event acceptance bitmask on the
TTTR stream, without filling pixels (\"virtual fill\").

Instead of storing photon indices in every pixel (fill + get_intensity), a
packed acceptance bitmask (one bit per TTTR event; photon type, channel and
micro time acceptance) is built in a single pass and the photons are scatter-
added into the intensity image on the fly. The pixels of the image are not
modified. Uses the line event ranges of the existing image structure; pixel-
marker binning (use_pixel_markers) is not supported here.

Parameters
----------
* `output` :
    Intensity image (frames x lines x pixel), allocated by the function.
* `dim1` :
    Number of frames.
* `dim2` :
    Number of lines.
* `dim3` :
    Number of pixels per line.
* `tttr_data` :
    TTTR stream (uses the stored tttr when nullptr).
* `channels` :
    Routing channels (all used channels when empty).
* `micro_time_ranges` :
    Optional inclusive micro time ranges.
";

%feature("docstring") CLSMImage::get_tttr_indices "
Get the sorted TTTR indices of all photons contained in the image.

Union over all pixels (all channel blocks in split mode). Derived from the
stream acceptance bitmask when the image has not been materialized, otherwise
aggregated from the pixels. The output array is allocated by the function.
";

%feature("docstring") CLSMImage::get_photon_positions "
Get per-photon positions with exact fractional x coordinates.

This method extracts frame, line, exact fractional x, line index, and TTTR event
indices for all photons. The x coordinate is computed exactly from macro times
within each line, giving sub-pixel resolution along the fast scan axis.

Parameters
----------
* `tttr` :
    TTTR object for macro time access
* `out_frame` :
    Output frame indices (n_photons), caller must free
* `out_line` :
    Output line indices (n_photons), caller must free
* `out_x_exact` :
    Output exact fractional x coordinates (n_photons), caller must free
* `out_y_line` :
    Output y line coordinates (n_photons), caller must free
* `out_event_idx` :
    Output TTTR event indices (n_photons), caller must free
* `n_photons` :
    Output number of photons
";

%feature("docstring") CLSMImage::get_tttr "
Gives the TTTR object that the image keeps.

It is the object the image was made from, or the one given to `set_tttr`. `fill`
and `get_intensity_masked` use it when they get no TTTR object.

Returns
-------
the TTTR object; None if the image has none
";

%feature("docstring") CLSMImage::set_tttr "
Sets the TTTR object that the image keeps.

Frames, lines and the photons in the pixels stay as they are; call `fill` to put
the photons of the given object into the pixels. The photon indices of the image
are only right for data with the same events in the same order.

Parameters
----------
* `v` :
    TTTR object that the image uses from this call on
";

%feature("docstring") CLSMImage::get_settings "
Gives the scan settings the image was made with.

They hold the reading routine, the marker numbers of frame start, line start and
line stop, the number of pixels per line and the switches given to the
constructor, as the image resolved them from the header and the arguments.

Returns
-------
the CLSMSettings of the image (read only; it belongs to the image)
";

%feature("docstring") CLSMImage::get_image_info "
Imaging metadata parsed from the TTTR header (geometry, markers, pixel/line
timing, physical calibration). Container-agnostic.
";

%feature("docstring") CLSMImage::get_record_kinds "
The kind of every record of this image's TTTR data (CLSMRecordKind).

Uses the marker settings this image resolved from the file header and its
reading routine, so a record is called a line marker exactly when the image
reconstruction treats it as one.

Parameters
----------
* `output` :
    Per-record kinds (CLSMRecordKind), one per TTTR record.
* `n_output` :
    Number of records.
";

%feature("docstring") CLSMImage::size "
Get the number of frames in the CLSMImage.
";

%feature("docstring") CLSMImage::split_frames_by_channel "
Split frames by routing channel.

Duplicates each original frame for every routing channel, creating separate
frame copies that can be filled independently per channel. This is useful for
multi-channel CLSM data where you want to separate photons by routing channel.

After calling this method:

*   settings.split_by_channel is set to true
*   n_frames is multiplied by the number of channels
*   Each channel block is marked with channel flip flags
*   Original frames are replaced with empty copies (structure preserved)

Parameters
----------
* `channels` :
    List of routing channels to split by.
* `tttr_data` :
    TTTR data pointer (uses stored tttr if nullptr).

Returns
-------
The channel block size (original number of frames).
";

%feature("docstring") CLSMImage::fill "
Fills the time-tagged time-resolved (TTTR) indices of the pixels with the
indices of the photons that fall within each pixel.

This function processes the TTTR data to associate routing channels with pixels
based on specified criteria. The TTTR indices of the channels within each pixel
are stored.

Parameters
----------
* `tttr_data` :
    Pointer to the TTTR object containing the data to be processed (default is
    nullptr).
* `channels` :
    List of routing channels. Events that have routing channels in this vector
    are added to pixels of corresponding time.
* `clear` :
    If set to true (default), the pixels are cleared before being filled. If set
    to false, new TTTR indices are added to the pixels.
* `micro_time_ranges` :
    List of pairs representing micro-time ranges. If provided, only events
    within these ranges are considered. Can be a single range list (applied to
    all channels) or a vector of range lists (one per channel).
* `micro_time_bitmap` :
    Pre-computed bitmap for micro-time filtering (65536 elements). If provided
    (not nullptr), this is used instead of micro_time_ranges.

    *   If n_micro_time_bitmap == 65536: single bitmap for all channels
    *   If n_micro_time_bitmap == 65536 * n_channels: per-channel bitmaps
* `n_micro_time_bitmap` :
    Size of the bitmap array (65536 for single, 65536*n_channels for per-
    channel).
";

%feature("docstring") CLSMImage::fill_pixels "
Fills the time-tagged time-resolved (TTTR) indices of the pixels with the
indices of the channels that fall within each pixel.

Deprecated
Use the 'fill' function instead.

This function is deprecated in favor of 'fill'. It processes the TTTR data to
associate routing channels with pixels based on specified criteria. The TTTR
indices of the channels within each pixel are stored.

Parameters
----------
* `tttr_data` :
    Pointer to the TTTR object containing the data to be processed.
* `channels` :
    List of routing channels. Events that have routing channels in this vector
    are added to pixels of corresponding time.
* `clear_pixel` :
    If set to true (default), the pixels are cleared before being filled. If set
    to false, new TTTR indices are added to the pixels.
* `micro_time_ranges` :
    List of pairs representing micro-time ranges. If provided, only events
    within these ranges are considered.
";

%feature("docstring") CLSMImage::clear "
Clears the time-tagged time-resolved (TTTR) indices stored in the pixels.
";

%feature("docstring") CLSMImage::clear_pixels "
Clears the time-tagged time-resolved (TTTR) indices stored in the pixels.

Deprecated
Use the 'clear' function instead.

This function is deprecated in favor of 'clear'. It removes the stored TTTR
indices from the pixels.
";

%feature("docstring") CLSMImage::strip "
Strips time-tagged time-resolved (TTTR) indices from all pixels in the image.

This function removes specified TTTR indices from all pixels in the image. It
assumes that each TTTR index is present only once in the image.

Parameters
----------
* `tttr_indices` :
    List of TTTR indices to be removed from the pixels.
* `offset` :
    Offset value added to the TTTR indices before removal (default is 0).
";

%feature("docstring") CLSMImage::get_fcs_image "
Computes an image where pixels represent correlation curves.

This function calculates a correlation image where each pixel corresponds to a
correlation curve. The resulting image is determined by the specified parameters
and is stored in the provided output array.

Parameters
----------
* `output` :
    Pointer to the array that will contain the correlation image. The array is
    allocated by the function.
* `dim1` :
    Number of correlation curves in the image (frames or time bins).
* `dim2` :
    Number of lines per frame in the correlation image.
* `dim3` :
    Number of pixels per line in the correlation image.
* `dim4` :
    Number of cascades in the correlation image.
* `tttr` :
    Shared pointer to the TTTR object containing the data.
* `clsm_other` :
    Pointer to another CLSMImage object (default is nullptr).
* `correlation_method` :
    Method used for correlation computation (default is \"default\").
* `n_bins` :
    Number of bins used for correlation computation (default is 50).
* `n_casc` :
    Number of cascades in the correlation image (default is 1).
* `stack_frames` :
    If true, correlation curves are stacked into a single image (default is
    false).
* `normalized_correlation` :
    If true, correlation curves are normalized (default is false).
* `min_photons` :
    Minimum number of photons required for correlation computation (default is
    2).
";

%feature("docstring") CLSMImage::get_frames "
Retrieves the frames stored in the CLSMImage.

Returns
-------
Vector of CLSMFrame pointers representing the frames in the CLSMImage.
";

%feature("docstring") CLSMImage::get_intensity "
Computes an intensity image.

This function calculates an intensity image and stores it in the provided output
array. The dimensions of the intensity image are returned in the output
parameters.

Parameters
----------
* `output` :
    Pointer to the array that will contain the intensity image. The array is
    allocated by the function.
* `dim1` :
    Number of frames in the intensity image.
* `dim2` :
    Number of lines per frame in the intensity image.
* `dim3` :
    Number of pixels per line in the intensity image.
";

%feature("docstring") CLSMImage::get_intensity_u32 "
Computes an intensity image with 32-bit photon counters.

Identical to get_intensity(), but per-pixel counts are neither truncated nor
wrapped at 65536. Prefer this for long acquisitions; get_intensity() is retained
unchanged for backward compatibility.

Parameters
----------
* `output` :
    Pointer to the array that will contain the intensity image. The array is
    allocated by the function.
* `dim1` :
    Number of frames in the intensity image.
* `dim2` :
    Number of lines per frame in the intensity image.
* `dim3` :
    Number of pixels per line in the intensity image.
";

%feature("docstring") CLSMImage::get_intensity_t "
Counter-width-generic implementation behind get_intensity/get_intensity_u32.
Instantiated for unsigned short and unsigned int in CLSMImage.cpp.
";

%feature("docstring") CLSMImage::get_fluorescence_decay "
Computes an image stack where the value of each pixel corresponds to a histogram
of micro times in each pixel. The micro times can be coarsened by integer
numbers.

This function calculates an image stack where each pixel represents a histogram
of micro times. The resulting image stack is stored in the provided output
array, and the dimensions of the image stack are returned in the output
parameters.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `output` :
    Pointer to the output array of unsigned chars that will contain the image
    stack. The array is allocated by the function.
* `dim1` :
    Number of frames in the image stack.
* `dim2` :
    Number of lines per frame in the image stack.
* `dim3` :
    Number of pixels per line in the image stack.
* `dim4` :
    Number of micro time channels in the histogram.
* `micro_time_coarsening` :
    Constant used to coarsen the micro times. The default value is 1, and the
    micro times are binned without coarsening.
* `stack_frames` :
    If true, the frames are stacked.
* `max_micro_time_channels` :
    If positive, cap the returned micro-time axis at this many channels. This
    avoids allocating unused bins beyond one excitation period while the default
    (-1) preserves the full hardware TAC axis.
";

%feature("docstring") CLSMImage::get_decay_of_pixels "
Computes micro time histograms for the stacks of images and a selection of
pixels. Photons in pixels that are selected by the selection array contribute to
the returned array of micro time histograms.

This function calculates micro time histograms for selected pixels in the image
stack, based on a provided mask. The resulting micro time histograms are stored
in the provided output array, and the dimensions of the output array are
returned in the output parameters.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `mask` :
    A stack of images used as a mask to select pixels.
* `dmask1` :
    Number of frames in the mask.
* `dmask2` :
    Number of lines in the mask.
* `dmask3` :
    Number of pixels per line in the mask.
* `output` :
    Pointer to the output array of unsigned int that contains the micro time
    histograms. The array is allocated by the function.
* `dim1` :
    Dimension of the output array, i.e., the number of stacks.
* `dim2` :
    Dimension of the output array, i.e., the number of micro time channels.
* `tac_coarsening` :
    Constant used to coarsen the micro times.
* `stack_frames` :
    If true, the frames are stacked.
* `channels` :
    Optional routing channels. If non-empty, the output holds one decay per
    channel (frames stacked), vstacked as [n_channels][n_tac] with dim1 =
    n_channels; photons on channels not listed are ignored. Empty (default)
    keeps the per-frame behaviour above.
";

%feature("docstring") CLSMImage::get_mean_micro_time "
Calculates an image stack where the value of each pixel corresponds to the mean
micro time (in units of the micro channel resolution).

Pixels with fewer than `minimum_number_of_photons` photons are discriminated and
written as -1 (a pixel with exactly the minimum is kept); a mean micro time is
never negative, so -1 is an unambiguous \"no estimate\" a caller can mask on.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `output` :
    Pointer to the output array that will contain the image stack. The array is
    allocated by the function.
* `dim1` :
    Returns the number of frames.
* `dim2` :
    Returns the number of lines.
* `dim3` :
    Returns the number of pixels per line.
* `microtime_resolution` :
    Micro channel resolution (default is -1.0, which means it will be obtained
    from the TTTR object).
* `minimum_number_of_photons` :
    The minimum number of photons in a micro time (default is 2).
* `stack_frames` :
    If true, the frames are stacked (default is false). If stack frames is set
    to true, the mean arrival time is computed using the TTTR indices of all
    pixels (corresponding to the photon-weighted mean arrival time).
";

%feature("docstring") CLSMImage::get_decay_irf_offset "
Estimate the instrument-response (IRF) offset from the decay rise.

Returns the position of the maximum (the rise) of the aggregate micro-time decay
histogram, converted to a time via microtime_resolution. Subtracting this offset
from a mean-arrival-time image yields an IRF-referenced FastLifetime image.

Parameters
----------
* `tttr_data` :
    TTTR stream (uses the stored one when nullptr).
* `microtime_resolution` :
    Micro-time resolution; if < 0 the header value is used. The returned offset
    is in the same unit as get_mean_micro_time (channel * resolution).
";

%feature("docstring") CLSMImage::get_phasor "
Computes the phasor values for every pixel.

Pixels with at most `minimum_number_of_photons` photons are discriminated and
written as (g, s) = (-1, -1) -- outside the universal semicircle, so a caller
can mask on it.

Parameters
----------
* `output` :
    Pointer to the output array that will contain the image stack. The array is
    allocated by the function.
* `dim1` :
    Returns the number of frames.
* `dim2` :
    Returns the number of lines.
* `dim3` :
    Returns the number of pixels per line.
* `dim4` :
    Returns 2 (first is the g phasor value (cos), second the s phasor (sin)).
* `tttr_data` :
    Pointer to a TTTR object.
* `tttr_irf` :
    Pointer to a TTTR object representing the Instrument Response Function (IRF)
    (default is nullptr).
* `frequency` :
    Modulation frequency for phasor computation (default is -1, which means it
    will be obtained from the TTTR object).
* `minimum_number_of_photons` :
    The minimum number of photons in a micro time (only used if frames are not
    stacked, default is 2).
* `stack_frames` :
    If true, the frames are stacked (default is false). If stack frames is set
    to true, the mean arrival time is computed using the TTTR indices of all
    pixels (corresponding to the photon-weighted mean arrival time).
";

%feature("docstring") CLSMImage::get_mean_lifetime "
Computes an image of average lifetimes.

The average lifetimes are computed (not fitted) by the methods of moments (Irvin
Isenberg, 1973, Biophysical journal).

Pixels with at most `minimum_number_of_photons` photons are discriminated and
written as 0.

By default, the fluorescence lifetimes of the pixels are computed in units of
nanoseconds.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `output` :
    Pointer to the output array that will contain the image stack. The array is
    allocated by the function.
* `dim1` :
    Returns the number of frames.
* `dim2` :
    Returns the number of lines.
* `dim3` :
    Returns the number of pixels per line.
* `minimum_number_of_photons` :
    The minimum number of photons in a micro time (default is 3).
* `tttr_irf` :
    Pointer to a TTTR object of the Instrument Response Function (IRF) (default
    is nullptr).
* `m0_irf` :
    The zero moment of the IRF (optional, default is 1.0).
* `m1_irf` :
    The first moment of the IRF (optional, default is 1.0).
* `stack_frames` :
    If true, the frames are stacked (default is false).
* `background` :
    Vector of background values (optional, default is an empty vector).
* `m0_bg` :
    The zero moment of the background (optional, default is 0.0).
* `m1_bg` :
    The first moment of the background (optional, default is 0.0).
* `background_fraction` :
    Background fraction used for discrimination (default is -1.0, which disables
    discrimination).
";

%feature("docstring") CLSMImage::to1D "
Convert three-dimensional coordinates (frame, line, pixel) to a one-dimensional
index.

This inline function calculates a unique one-dimensional index for a given set
of three-dimensional coordinates representing a position in an array.

Parameters
----------
* `frame` :
    Index of the frame.
* `line` :
    Index of the line within the frame.
* `pixel` :
    Index of the pixel within the line.

Returns
-------
One-dimensional index corresponding to the input coordinates.
";

%feature("docstring") CLSMImage::to3D "
Convert a one-dimensional index to three-dimensional coordinates (frame, line,
pixel).

This inline function calculates the three-dimensional coordinates (frame, line,
pixel) corresponding to a given one-dimensional index in an array.

Parameters
----------
* `idx` :
    One-dimensional index to be converted.

Returns
-------
Vector containing frame, line, and pixel indices in that order.
";

%feature("docstring") CLSMImage::getPixel "
Get a pointer to a CLSMPixel object based on a one-dimensional index.

This member function calculates the three-dimensional coordinates (frame, line,
pixel) corresponding to a given one-dimensional index and returns a pointer to
the corresponding CLSMPixel object.

Parameters
----------
* `idx` :
    One-dimensional index to determine the CLSMPixel.

Returns
-------
Pointer to the CLSMPixel object.
";

%feature("docstring") CLSMImage::get_n_frames "
Get the number of frames in the CLSM image.

This member function returns the number of frames in the CLSM image.

Returns
-------
The number of frames in the CLSM image.
";

%feature("docstring") CLSMImage::get_n_lines "
Get the number of lines per frame in the CLSMImage.

This member function returns the number of lines per frame in the CLSMImage.

Returns
-------
The number of lines per frame in the CLSMImage.
";

%feature("docstring") CLSMImage::get_n_pixel "
Get the number of pixels per line in a frame of the CLSMImage.

This member function returns the number of pixels per line in a frame of the
CLSMImage.

Returns
-------
The number of pixels per line in a frame of the CLSMImage.
";

%feature("docstring") CLSMImage::get_channel_frame_count "
Gives the number of frames of one channel block.

An image that is split by channel holds one block of frames per channel, in the
order of the channels given to the constructor.

Parameters
----------
* `ch` :
    number of the block, counted from 0 (not the routing channel number)

Returns
-------
number of frames of the block; 0 if there is no such block. For an image that is
not split: the number of all frames, for every ch
";

%feature("docstring") CLSMImage::get_channel_of_frame "
Channel a flat frame index belongs to. Frames of one channel are stored as a
contiguous block, so this is the inverse of get_frame_for_channel. Returns 0 for
an unsplit image and -1 for an out-of-range index.
";

%feature("docstring") CLSMImage::get_channel_frame_offset "
First flat frame index of a channel (see get_channel_of_frame).
";

%feature("docstring") CLSMImage::frame_at "
The frame at a flat index over all channels; negative counts from the end.
Throws std::out_of_range beyond the frames.
";

%feature("docstring") CLSMImage::get_frame_for_channel "
Gives one frame of one channel block.

For an image that is not split by channel, ch is not used and frame counts over
all frames. The frame belongs to the image.

Parameters
----------
* `ch` :
    number of the channel block, counted from 0 (not the routing channel number)
* `frame` :
    number of the frame in the block, counted from 0; negative numbers do not
    count from the end

Returns
-------
the CLSMFrame; None if ch or frame is out of range
";

%feature("docstring") CLSMImage::copy "
Copy information from another CLSMImage object.

Copies the information from another CLSMImage object, including pixel indices,
if the `fill` parameter is set to true (default is false).

Parameters
----------
* `p2` :
    The CLSMImage object from which information is copied.
* `fill` :
    If set to true (default is false), the time-tagged time-resolved indices of
    the pixels are copied.
";

%feature("docstring") CLSMImage::append "
Append a CLSMFrame to the CLSM image.

Appends a CLSMFrame to the CLSM image.

Parameters
----------
* `frame` :
    The CLSMFrame to be appended.
";

%feature("docstring") CLSMImage::transform "
Move the content of the Pixels based on source and target pixel indices.

The input is an interleaved array of source and target pixel indices. A pixel
index is a mapping from frames, lines, and pixel combination to an index.

Parameters
----------
* `input` :
    Pointer to an interleaved array containing source and target pixel indices.
* `n_input` :
    Number of elements in the input array.
";

%feature("docstring") CLSMImage::rebin "
Rebin a CLSMImage.

Rebinning redistributes photons and macro times in pixels.

Note: Rebinning may alter the distribution of photons and macro times in the
image.

Parameters
----------
* `bin_line` :
    Binning factor for lines.
* `bin_pixel` :
    Binning factor for pixels within lines.
";

%feature("docstring") CLSMImage::crop "
Crop the CLSMImage.

Crop the image by specifying the range of frames, lines, and pixels to keep.

Parameters
----------
* `frame_start` :
    Starting frame index for cropping.
* `frame_stop` :
    Stopping frame index for cropping.
* `line_start` :
    Starting line index for cropping.
* `line_stop` :
    Stopping line index for cropping.
* `pixel_start` :
    Starting pixel index for cropping.
* `pixel_stop` :
    Stopping pixel index for cropping.
";

%feature("docstring") CLSMImage::reshape "
Reshape the image from (n_frames × n_lines × n_pixel) into (new_n_frames ×
new_n_lines × new_n_pixel). The total number of pixels must remain constant.
After calling reshape, pixel (f, l, p) in the old layout moves to the new
position in row‐major order.
";

%feature("docstring") CLSMImage::stack_frames "
Stack frames in the CLSMImage.

This function stacks the frames in the CLSMImage by summing the pixel values of
each corresponding pixel in all frames.
";

%feature("docstring") CLSMImage::CLSMImage "
Copy constructor for CLSMImage.

Constructs a new CLSMImage by copying the content of another CLSMImage.

Parameters
----------
* `p2` :
    The CLSMImage object from which the content is copied.
* `fill` :
    If set to true (default is false), the time-tagged time-resolved indices of
    the pixels are copied.
";

%feature("docstring") CLSMImage::CLSMImage "
Constructs a CLSMImage object from TTTR data.

Constructs a CLSMImage object from Time-Tagged Time-Resolved (TTTR) data, using
specified markers, settings, and optional source CLSMImage.

Parameters
----------
* `tttr_data` :
    Pointer to TTTR object containing the raw data.
* `settings` :
    CLSMSettings object specifying parameters for image construction.
* `source` :
    A CLSMImage object used as a template. All frames and lines are copied, and
    empty pixels are created. If fill is set to true (default), the content of
    the pixels is copied.
* `fill` :
    If set to true (default), the lines are filled with pixels containing either
    the photons of the specified channels or the photons from the source
    CLSMImage instance.
* `channels` :
    The channel number of the events used to fill the pixels.
* `micro_time_ranges` :
    Vector of pairs specifying the micro time ranges.

See also: CLSMSettings for more details on available settings.
";

%feature("docstring") CLSMImage::get_line_duration "
Obtains the duration of a line (in milliseconds) for a specified frame and line.

This function calculates the duration of a line in milliseconds for a given
frame and line based on the time-tagged time-resolved (TTTR) data and header
information.

Parameters
----------
* `frame` :
    Number of the frame in the image (default is 0).
* `line` :
    Number of the line in the image (default is 0).

Returns
-------
Duration of the line in the selected frame in milliseconds. Returns -1.0 if the
TTTR object is not initialized or if frame and line indices are out of bounds.
";

%feature("docstring") CLSMImage::get_pixel_duration "
Obtains the duration of a pixel (in milliseconds) for a specified frame and
line.

This function calculates the duration of a pixel in milliseconds for a given
frame and line, based on the time-tagged time-resolved (TTTR) data, header
information, and the number of pixels per line.

Parameters
----------
* `frame` :
    Selected frame number (default is 0).
* `line` :
    Selected line number (default is 0).

Returns
-------
Duration of the pixel in the selected frame in milliseconds. Returns -1.0 if the
TTTR object is not initialized, or if frame and line indices are out of bounds.
";

%feature("docstring") CLSMImage::get_memory_usage_bytes "
Get the total memory usage of the CLSMImage in bytes.

This function calculates the total memory used by the CLSMImage, including:

*   Frame, line, and pixel container overhead
*   TTTR indices stored in pixels
*   Range markers (start/stop) for frames, lines, and pixels

Returns
-------
Total memory usage in bytes.
";

%feature("docstring") CLSMImage::get_memory_usage_detailed "
Get detailed memory usage statistics for the CLSMImage.

This function provides a breakdown of memory usage by component:

*   overhead: Container and object overhead
*   indices: TTTR photon indices storage
*   ranges: Start/stop range markers

Parameters
----------
* `overhead` :
    Memory used by container overhead (bytes)
* `indices` :
    Memory used by TTTR indices (bytes)
* `ranges` :
    Memory used by range markers (bytes)
";

%feature("docstring") CLSMImage::classify_records "
Classify every record of a TTTR object as photon or marker kind.

A record whose event type is RECORD_PHOTON is a photon. A marker is a frame,
line-start, line-stop or pixel marker when it matches the corresponding setting
the way the frame/line/pixel edge search matches it (routing channel; micro-time
bits on channel marker_event_type for CLSM_SP8), and an \"other\" marker
otherwise. Pass the settings of a CLSMImage built on the same data
(CLSMImage::get_settings) to classify by the conventions the file header
implies.

Parameters
----------
* `output` :
    Per-record kinds (CLSMRecordKind).
* `n_output` :
    Number of records.
* `tttr` :
    The TTTR data.
* `settings` :
    The marker settings (reading routine, marker channels).
";

%feature("docstring") CLSMImage::classify_records_events "
classify_records on raw record arrays (the `*_events` form).

The three arrays are the per-record event types, routing channels and micro
times (TTTR::get_event_type, get_routing_channel, get_micro_times) and must have
the same length; the shortest length is used otherwise.
";

%feature("docstring") CLSMImage::compute_ics "
Performs an image correlation spectroscopy analysis via FFTs for a set of
frames.

This function computes the image correlation for a set of frames, either
specified by an array or a CLSMImage object. It can compute image cross-
correlation and image auto-correlations based on the type of correlation
specified by a vector of pairs.

Parameters
----------
* `output` :
    Array that will contain the Image Correlation Spectrscopy analysis (ICS).
* `dim1` :
    Number of frames in the ICS.
* `dim2` :
    Number of lines (line shifts) in the ICS.
* `dim3` :
    Number of pixels (pixel shifts) in the ICS.
* `tttr_data` :
    Pointer to TTTR object containing the raw data (optional).
* `clsm` :
    Optional pointer to a CLSMImage object.
* `images` :
    Optional pointer to an image array.
* `input_frames` :
    Number of frames in the image array.
* `input_lines` :
    Number of lines in the image array.
* `input_pixel` :
    Number of pixels per line in the image array.
* `x_range` :
    Defines the region of interest (ROI) in the image (pixel).
* `y_range` :
    Defines the ROI in y-direction (lines).
* `frames_index_pairs` :
    Vector of integer pairs corresponding to frame numbers used for cross-
    correlation (default computes auto-correlation).
* `subtract_average` :
    Specifies background correction: \"stack\" subtracts the average over all
    frames, \"frame\" subtracts the average of each frame. Default is no
    correction.
* `mask` :
    Stack of images used as a mask to select pixels (optional).
* `dmask1` :
    Number of frames; if smaller than ROI, the first mask frame is applied to
    all ROI frames greater than dmask1.
* `dmask2` :
    Number of lines; if smaller than ROI, the outside region is selected, and
    the mask is applied to all lines smaller than dmask2.
* `dmask3` :
    Number of pixels per line in the mask.
";

%feature("docstring") CLSMImage::get_roi "
Copies a region of interest (ROI) from the input images, performs background
correction, and stores the result in a new array.

The ROI is defined by specifying ranges for pixels and lines. The function
supports various correction options, such as subtracting a constant background
value, clipping output values, and correcting by the mean intensity of frames.

Parameters
----------
* `output` :
    Pointer to the array that will contain the ROI. The array is allocated by
    the function.
* `dim1` :
    Number of frames in the output ROI.
* `dim2` :
    Number of lines per frame in the output ROI.
* `dim3` :
    Number of pixels per line in the output ROI.
* `clsm` :
    Pointer to a CLSMImage object (default is nullptr).
* `x_range` :
    Range (selection) of pixels for the ROI.
* `y_range` :
    Range (selection) of lines for the ROI.
* `subtract_average` :
    If set to \"stack,\" the mean image of the ROIs computed by averaging over
    all frames is subtracted from each frame, and the mean intensity of all
    frames and pixels is added to the pixels. If set to \"frame,\" the average
    of each frame is subtracted from that frame. Default is no correction.
* `background` :
    Constant number subtracted from each pixel.
* `clip` :
    If true, values in the ROI are clipped to the range [clip_min, clip_max]
    (default is false).
* `clip_max` :
    Maximum value when output ROIs are clipped.
* `clip_min` :
    Minimum value when output ROIs are clipped.
* `images` :
    Input array of images used to define ROIs (default is nullptr).
* `n_frames` :
    Number of frames in the input array images.
* `n_lines` :
    Number of lines in the input array images.
* `n_pixels` :
    Number of pixels per line in the input array images.
* `mask` :
    Stack of images used to select pixels (default is nullptr).
* `dmask1` :
    Number of frames; if smaller than ROI, the first mask frame is applied to
    all ROI frames greater than dmask1.
* `dmask2` :
    Number of lines; if smaller than ROI, the outside region is selected, and
    the mask is applied to all lines smaller than dmask2.
* `dmask3` :
    Number of pixels per line in the mask.
* `selected_frames` :
    List of frames used to define the ROIs. If empty, all frames in the input
    are used.
";

%feature("docstring") CLSMImage::get_frame_edges "
Retrieves the time-tagged time-resolved (TTTR) indices of frame markers for a
Leica SP8 microscope.

This function analyzes a TTTR object to extract frame marker information. The
frame markers are identified by specified parameters, and the corresponding TTTR
indices are returned as a vector.

Parameters
----------
* `tttr` :
    Pointer to the TTTR object that is inspected (default is nullptr).
* `start_event` :
    Starting event index for analysis (default is 0).
* `stop_event` :
    Stopping event index for analysis (default is -1, indicating the end of the
    TTTR data).
* `marker_frame_start` :
    Vector specifying the frame markers to consider (default is {4, 6}).
* `marker_event_type` :
    Event type associated with frame markers (default is 15).
* `reading_routine` :
    Type of reading routine, e.g., CLSM_SP8 (default is CLSM_SP8).
* `skip_before_first_frame_marker` :
    If true, skip events before the first frame marker (default is false).
* `skip_after_last_frame_marker` :
    If true, skip events after the last frame marker (default is false).

Returns
-------
Vector of TTTR indices corresponding to frame markers.
";

%feature("docstring") CLSMImage::get_frame_edges "
Retrieves frame boundaries with an explicit closing line marker.

Opening line or pixel markers at the frame marker's macro time belong to that
frame regardless of their event ordering. A distinct line-stop marker at the
same time closes the preceding frame and must remain there. Otherwise its stop
is paired with the next line's start, giving zero-duration lines and silently
discarding their photons.

The original overload and its binary symbol are retained for callers without a
closing-marker configuration. CLSM reconstruction supplies its configured stop
marker through this overload. Other arguments keep the semantics documented for
the original overload.

This overload is C++-only; Python reconstruction passes its settings internally
while its original keyword-callable helper stays unchanged.

Parameters
----------
* `marker_line_stop` :
    Closing marker routing channel. A negative value, CLSM_MARKER_NO_STOP, or
    marker_line_start has no distinct stop barrier (a single-channel line
    clock).
";

%feature("docstring") CLSMImage::get_line_edges "
Identifies line edges by reading start and stop markers in a time-tagged time-
resolved (TTTR) dataset.

This function analyzes a TTTR object to extract line edges based on specified
start and stop markers. The corresponding TTTR indices are returned as a vector.

Parameters
----------
* `tttr` :
    Pointer to the TTTR object that is inspected.
* `start_event` :
    Starting event index for analysis.
* `stop_event` :
    Stopping event index for analysis.
* `marker_line_start` :
    Marker value indicating the start of a line (default is 1).
* `marker_line_stop` :
    Marker value indicating the stop of a line (default is 2).
* `marker_event_type` :
    Event type associated with line markers (default is 15).
* `reading_routine` :
    Type of reading routine, e.g., CLSM_SP8 (default is CLSM_SP8).
* `marker_pixel` :
    Routing channel of the pixel clock, or -1 for none (default). Only consulted
    when the hardware emits line starts without stops: the pixel clock is then
    what closes the final line, which start-to-start pairing alone has to
    discard.

Returns
-------
Vector of TTTR indices corresponding to line edges.
";

%feature("docstring") CLSMImage::get_line_edges_by_duration "
Identifies line edges by reading a start marker and using line duration as the
stop criterion in a time-tagged time-resolved (TTTR) dataset.

This function analyzes a TTTR object to extract line edges based on a specified
start marker and line duration. The corresponding TTTR indices are returned as a
vector.

Parameters
----------
* `tttr` :
    Pointer to the TTTR object that is inspected.
* `start_event` :
    Starting event index for analysis.
* `stop_event` :
    Stopping event index for analysis.
* `marker_line_start` :
    Marker value indicating the start of a line (default is 1).
* `line_duration` :
    Duration of a line, used as the stop criterion (default is 2).
* `marker_event_type` :
    Event type associated with line markers (default is 15).
* `reading_routine` :
    Type of reading routine, e.g., CLSM_SP8 (default is CLSM_SP8).

Returns
-------
Vector of TTTR indices corresponding to line edges.
";

%feature("docstring") CLSMImage::detect_bh_frame1_extra_line "
Detect if BH SPC-130 Frame 1 has an extra initialization line.

For BH SPC data, Frame 1 often has an extra partial line at the start that
should be skipped. This compares line marker counts between Frame 1 and Frame 2.

Parameters
----------
* `tttr` :
    Pointer to TTTR data
* `frame_marker` :
    Frame marker routing channel (default 4)
* `line_marker` :
    Line marker routing channel (default 2)
* `marker_event_type` :
    Marker event type (default 1)

Returns
-------
true if Frame 1 has one extra line marker compared to Frame 2
";

%feature("docstring") CLSMImageInfo "
Container-agnostic CLSM imaging metadata parsed from a TTTR header.

All fields are decoded from the header tags of whichever container the data
lives in (PicoQuant PTU/HT3, Becker & Hickl SPC-130 sidecar, ...) into one
uniform representation. The marker channels are normalized: whatever the source
container stores (PTU stores an index and needs 2^(idx-1), HT3 stores the
routing channel directly), the fields here always hold the actual routing-
channel values that the record stream uses.
";

%feature("docstring") CLSMImageInfo::is_valid "
True when geometry could be read from the header.
";

%feature("docstring") CLSMImageInfo::pixel_duration_macro "
Dwell time per magnified pixel in macro-time units (rounds time_per_pixel_s /
macro_time_resolution_s).
";

%feature("docstring") CLSMImageInfo::line_duration_macro "
Line duration in macro-time units (pixel_duration * n_pixel).
";

%feature("docstring") CLSMImageInfo::from_header "
Parse CLSM imaging metadata from a TTTR header. Handles the marker encoding
differences between containers (PTU 2^idx vs HT3 raw) and the
geometry/calibration tags common to imaging acquisitions.
";

%feature("docstring") CLSMLine "
One scanned line of a CLSMFrame: its pixels, and the range of events of the line
in the TTTR data.

A line comes from an image: `line = image[frame_number][line_number]`. `line[i]`
is a CLSMPixel and `len(line)` the number of pixels. A line is a TTTRSelection:
`line.start` and `line.stop` are the first and the last event of the line, and
`line.tttr_indices` gives all events between them, not only the photons that are
in the pixels. `line.pixel_duration` is the duration of one pixel (macro time
clock ticks).
";

%feature("docstring") CLSMLine::size "
Get the number of pixels per line a frame of the CLSMImage.
";

%feature("docstring") CLSMLine::get_pixels "
Gives the pixels of the line, in the order of the scan.

Returns
-------
the list of CLSMPixel of the line. In Python it is a plain handle without list
functions: use `line[i]` and `len(line)` for the pixels
";

%feature("docstring") CLSMLine::get_tttr "
Gives the TTTR object of the line.

The image sets it when it builds the line. The line reads the macro times of its
first and last event from it for the duration of a pixel.

Returns
-------
the TTTR object; None if the line has none
";

%feature("docstring") CLSMLine::set_tttr "
Sets the TTTR object of the line.

The pixels and the range of events of the line stay as they are.

Parameters
----------
* `tttr` :
    TTTR object whose macro times give the duration of the line
";

%feature("docstring") CLSMLine::set_pixel_duration "
Sets one duration for all pixels of the line.

`CLSMImage.fill` uses this duration to put the photons of the line into its
pixels.

Parameters
----------
* `v` :
    duration of one pixel (macro time clock ticks). A negative value (the
    default is -1) means: the time from the first to the last event of the line,
    divided by the number of pixels
";

%feature("docstring") CLSMLine::set_pixel_durations "
Stores a list of pixel durations in the line.

With a list that is not empty, `pixel_duration` gives its first entry and
`has_non_uniform_durations` is True. `CLSMImage.fill` does not read this list:
to fill an image with pixels of unequal duration, give the durations to
`CLSMImage.set_pixel_duration_matrix`.

Parameters
----------
* `durations` :
    one duration per pixel (macro time clock ticks); an empty list removes the
    list
";

%feature("docstring") CLSMLine::get_pixel_durations "
Gives the list of pixel durations stored with `set_pixel_durations`.

Returns
-------
one duration per pixel (macro time clock ticks), in Python a tuple; empty if no
list was set
";

%feature("docstring") CLSMLine::has_non_uniform_durations "
Tells whether the line has a list of pixel durations.

Returns
-------
True if `set_pixel_durations` stored a list that is not empty (default False)
";

%feature("docstring") CLSMLine::get_cumulative_durations "
Gives the running sum of the list of pixel durations.

Entry i is the time from the start of the line to the end of pixel i.

Returns
-------
one sum per pixel (macro time clock ticks), in Python a tuple; empty if no list
was set with `set_pixel_durations`
";

%feature("docstring") CLSMLine::get_pixel_duration_for "
Like get_pixel_duration() but derives the per-pixel dwell time from an
externally supplied pixel count (the image's n_pixel) instead of this line's
materialized pixel vector size(). Identical to get_pixel_duration() once pixels
are built (then size() == n_pixel), but also correct when the pixels were never
allocated (the \"virtual fill\" intensity path).
";

%feature("docstring") CLSMLine::crop "
Cuts the line down to a range of its pixels.

The pixels pixel_start to pixel_stop - 1 stay; the others are removed with their
photons. The range of events of the line does not change. pixel_start must not
be above pixel_stop and pixel_stop must not be negative; the line does not check
this.

Parameters
----------
* `pixel_start` :
    number of the first pixel that stays, counted from 0; a negative number is
    taken as 0
* `pixel_stop` :
    number of the first pixel that is removed again; a number above the number
    of pixels is taken as the number of pixels
";

%feature("docstring") CLSMLine::get_memory_usage_bytes "
Get the memory usage of this line in bytes.

Returns
-------
Total memory usage in bytes.
";

%feature("docstring") CLSMPixel "
One pixel of a CLSMLine: the sorted list of the indices of its photons in the
TTTR data.

A pixel comes from an image: `pixel =
image[frame_number][line_number][pixel_number]`. `pixel.tttr_indices` (also
`get_tttr_indices()`) gives the photon indices as a numpy array and
`pixel.size()` the number of photons. `get_mean_microtime(tttr)`,
`get_microtime_histogram(tttr, ...)` and `get_mean_lifetime(tttr)` work on these
photons. The list is empty before the image is filled.
";

%feature("docstring") CLSMPixel::is_dense "
Tells that a pixel stores a list of photon indices and not a range.

Returns
-------
always True
";

%feature("docstring") CLSMPixel::is_inverted "
Tells that the list of a pixel is the photons of the pixel and not their
complement.

Returns
-------
always False
";

%feature("docstring") CLSMPixel::get_memory_usage_bytes "
Get the memory usage of this pixel in bytes.

Returns
-------
Total memory usage in bytes.
";

%feature("docstring") CLSMSettings "
The settings that tell a CLSMImage where frames, lines and pixels are in the
records of a TTTR object.

A scanning microscope writes marker records at the start of a frame and at the
start and the stop of a line. The settings name these markers, the size of the
image and the reading routine of the microscope. Make one with
CLSMSettings(marker_frame_start=[4], marker_line_start=1, marker_line_stop=2,
...); every field can be read and set afterwards. In Python, CLSMImage(tttr,
marker_frame_start=..., ...) takes the same names as keyword arguments and makes
the settings itself. CLSMImage.get_settings() gives the settings an image works
with: what was left open is filled in from the file header, and a reading
routine other than CLSM_DEFAULT sets its own markers.
CLSMImage.classify_records(tttr, settings) uses the settings to tell photons
from markers.
";

%feature("docstring") CLSMSettings::CLSMSettings "
CLSMSettings Constructor.

Constructs a CLSMSettings object with the specified parameters.

Parameters
----------
* `skip_before_first_frame_marker` :
    If true, skip TTTR events before the first frame marker (default: false).
* `skip_after_last_frame_marker` :
    If true, skip TTTR events after the last frame marker (default: false).
* `reading_routine` :
    Integer specifying the reading routine used to decode a CLSM image out of
    TTTR data. By default, CLSM_DEFAULT.
* `marker_line_start` :
    Routing‐channel or micro‐time index serving as a marker for the start of a
    new line (default: 3).
* `marker_line_stop` :
    Routing‐channel or micro‐time index serving as a marker for the end of a
    line (default: 2).
* `marker_frame_start` :
    Vector of routing‐channel (or micro‐time) indices serving as frame‐start
    markers (default: {1}).
* `marker_event_type` :
    Event type to treat as a “marker” (default: 1).
* `n_pixel_per_line` :
    Number of pixels per line (default: 1). If set to zero, the code will
    auto‐determine based on the first frame.
* `n_lines` :
    Number of lines per frame. If -1, auto‐detect from the first frame (default:
    -1).
* `bidirectional_scan` :
    If true, every odd line was scanned in reverse direction (default: false).
* `split_by_channel` :
    If true, split frames into multiple channels using channel-flip markers
    (default: false).
* `use_pixel_markers` :
    If true, use markers to determine pixel edges (default: false).
* `marker_pixel` :
    Routing channel of pixel markers (default: 1).
";

%feature("docstring") CLSMSuperRes "
Super-resolution reconstructions for CLSM data.

Photon-level eSRRF:

*   rgc_map: the Radial Gradient Convergence field on a magnified grid
*   reassign_photons: redistribute photons onto a finer raster
*   temporal_combine: AVG/VAR/TAC2 over a stack of per-frame fields
*   get_photon_positions: the exact fractional photon positions both build on
*   write: the reassigned stream as a magnified-raster TTTR file

Array-detector (ISM) reconstructions:

*   shift_vectors: per-element registration shifts
*   apr_reconstruction: adaptive pixel reassignment
*   focus_reconstruction: in-focus / out-of-focus separation

All methods are static and work on plain C arrays for SWIG compatibility. Output
arrays are malloc()ed and ownership is transferred to the caller (numpy will
free() them via ARGOUTVIEWM typemaps).
";

%feature("docstring") CLSMSuperRes::rgc_map "
Compute Radial Gradient Convergence (RGC) map on magnified grid.

Parameters
----------
* `img` :
    Input intensity image (ny, nx) in row-major order
* `nx` :
    Native image width (pixels)
* `ny` :
    Native image height (pixels)
* `magnification` :
    Magnification factor M (output is M*ny by M*nx)
* `fwhm` :
    PSF FWHM in native pixels (NanoJ calls this \"Radius\")
* `sensitivity` :
    Exponent applied to normalized RGC (higher = sharper)
* `intensity_weighting` :
    If true, multiply RGC by interpolated intensity
* `output` :
    Output RGC array (M*ny * M*nx), caller must free()
* `n_output1` :
    Output height (= M*ny)
* `n_output2` :
    Output width (= M*nx)
";

%feature("docstring") CLSMSuperRes::reassign_photons "
Reassign photons to new positions using RGC as spatial prior.

For each photon, sample a new (x, y) position from the RGC-weighted distribution
within the search radius. Micro times and routing channels are preserved
unchanged.

Parameters
----------
* `clsm` :
    CLSMImage containing the photons (must be filled)
* `tttr` :
    TTTR object for macro time access
* `magnification` :
    Magnification factor M
* `fwhm` :
    PSF FWHM in native pixels
* `sensitivity` :
    RGC sensitivity exponent
* `search_radius` :
    Search radius in native pixels (default: fwhm/2)
* `channel_mode` :
    \"merged\" or \"split\" (see below)
* `method` :
    Super-resolution method (default \"esrrf\"); see SuperResMethod
* `seed` :
    RNG seed for reproducibility (controlled by TTTR_RNG_SEED if 0)

channel_mode:

*   \"merged\": one RGC field from sum over all channels, all photons sample
    from it
*   \"split\": one RGC field per channel, photons use only their own channel's
    field

Returns: New TTTR object with reassigned photons (caller owns the memory)
";

%feature("docstring") CLSMSuperRes::temporal_combine "
Combine RGC-weighted frames with SOFI-like temporal statistics.

Parameters
----------
* `stack` :
    Stack of per-frame RGC (or intensity-weighted RGC) images (n_frames, ny, nx)
    in row-major order
* `n_frames` :
    Number of frames
* `ny` :
    Frame height
* `nx` :
    Frame width
* `mode` :
    Combination mode: \"AVG\", \"VAR\", \"TAC2\", or \"INT\"
* `output` :
    Output combined image (ny, nx), caller must free()
* `n_output1` :
    Output height (= ny)
* `n_output2` :
    Output width (= nx)
";

%feature("docstring") CLSMSuperRes::get_photon_positions "
Get per-photon positions from a CLSMImage (exact fractional x)

This exposes the photon position stream that for_each_mask_photon uses
internally, making exact-x photon positions available for reassignment.

Parameters
----------
* `clsm` :
    CLSMImage containing the photons (must be filled)
* `tttr` :
    TTTR object for macro time access
* `out_frame` :
    Output frame indices (n_photons), caller must free()
* `out_line` :
    Output line indices (n_photons), caller must free()
* `out_x_exact` :
    Output exact fractional x coordinates (n_photons), caller must free()
* `out_y_line` :
    Output y line coordinates (n_photons), caller must free()
* `out_event_idx` :
    Output TTTR event indices (n_photons), caller must free()
* `n_photons` :
    Output number of photons
";

%feature("docstring") CLSMSuperRes::write "
Write reassigned photons to a TTTR file with magnified raster.

Decodes each photon's magnified flat position from the reassigned TTTR macro
times, synthesizes frame/line markers for the (M*nx) x (M*ny) raster, and writes
the stream to disk. The container type is inferred from the output filename
extension (PTU, HT3, ...); ImgHdr geometry tags are emitted so the file reads
back as a CLSMImage.

Timing model:

*   frame f starts at frame_base = f * (my*line_duration + frame_marker_delay)
*   line l starts at line_base = frame_base + l * line_duration
*   a photon at subpixel x sits at line_base + x * pixel_duration

Macro time is synthetic: position is faithfully preserved, but correlation/FCS
on the raster timescale is not meaningful on the output.

Parameters
----------
* `tttr_reassigned` :
    Reassigned TTTR object (macro times encode the magnified flat position
    frame*my*mx + y*mx + x)
* `nx` :
    Native width (pixels)
* `ny` :
    Native height (pixels)
* `magnification` :
    Magnification factor M
* `output_filename` :
    Path for the output file; the container type is inferred from its extension
* `pixel_duration` :
    Dwell time per magnified pixel (macro time units); if <= 0, defaults to 1
* `line_duration` :
    Total time per magnified line; if <= 0, defaults to M*nx * pixel_duration
* `frame_marker_delay` :
    Extra macro-time gap inserted between frames

Returns
-------
true on success, false if the container type is unsupported
";

%feature("docstring") CLSMSuperRes::shift_vectors "
Shift vectors of an array-detector cube (BrightEyes-ISM ShiftVectors)

Phase cross-correlates every detector element against a reference element and
returns the shift that registers it onto that reference. The images are Hann-
apodized and optionally denoised first, and the correlation peak is refined to
1/usf of a pixel.

Parameters
----------
* `data` :
    Detector cube, (n_det, ny, nx) or (ny, nx, n_det)
* `channels_last` :
    True when the detector axis is last
* `usf` :
    Upsampling factor of the peak refinement (1 = integer pixels)
* `ref_idx` :
    Reference detector element; < 0 selects the centre
* `filter_sigma` :
    Gaussian denoising before the correlation, in pixels
* `n_det` :
    Use only the first n_det channels; < 0 uses all
* `output` :
    (n_det, 2) shifts as (dy, dx) in pixels, row axis first, matching
    skimage/scipy. Caller owns the memory (std::free).
";

%feature("docstring") CLSMSuperRes::apr_reconstruction "
Adaptive Pixel Reassignment (APR-ISM) reconstruction.

Estimates a shift vector per detector element (see shift_vectors), registers
every channel image with its vector and sums them. Mirrors BrightEyes-ISM
APR_lib.APR.

Parameters
----------
* `output` :
    (1, ny, nx) reassigned sum; caller owns the memory.
";

%feature("docstring") CLSMSuperRes::s2ism_reconstruction "
s2ISM: joint super-resolution and optical sectioning

Adaptive maximum-likelihood deconvolution of an array-detector dataset over a
stack of axial planes (Zunino et al., Nat. Photonics 2025). The detector array
is treated as Nch images of one object seen through Nch different PSFs, and a
multi-image Richardson-Lucy iteration inverts them jointly:

est_ch = sum_z obj_z (*) psf_z,ch ; frac_ch = data_ch / est_ch ; obj_z <- obj_z
* sum_ch frac_ch (corr) psf_z,ch

Giving the object several axial planes with their own PSFs is what buys the
sectioning: out-of-focus signal is explained by the out-of-focus planes instead
of being smeared into the focal one. Unlike APR, this needs a PSF model -- it
does not derive one from the data.

Parameters
----------
* `data` :
    Detector cube, (n_ch, ny, nx)
* `psf` :
    Per-plane, per-element PSF, (nz, n_ch, ny, nx), same ny/nx as the data and
    centred in the frame. Normalized internally.
* `max_iter` :
    Maximum Richardson-Lucy iterations
* `threshold` :
    Halt when the focal-plane photon count changes by less than this fraction of
    the total, twice in a row
* `auto_stop` :
    Use that adaptive rule; otherwise run max_iter
* `init_from_sum` :
    Start from the channel sum shared over the planes rather than a flat object
* `output` :
    (nz, ny, nx) object estimate; the focal plane is nz/2. Caller owns the
    memory (std::free).
";

%feature("docstring") CLSMSuperRes::sofism_reconstruction "
SOFISM: super-resolution optical fluctuation image scanning microscopy.

Combines the two independent resolution mechanisms of ISM and SOFI. At every
scan position the array detector records a short time series; for each pair of
detector elements the temporal cross-correlation of the fluctuations is formed,

C_ij(r, tau) = 1/(N_t - tau) * sum_t dI_i(r,t) dI_j(r,t+tau),

whose effective PSF is the product of the two elements' PSFs (narrower by
sqrt(2) for Gaussians). The pair acts as one virtual detector midway between the
two elements, so it is reassigned by the mean of their ISM shifts, v_ij = (v_i +
v_j)/2, and the shifted correlation images are summed. Sroda et al., Optica 7,
1308 (2020).

The contrast comes from emitters blinking *independently*: cross-terms between
different emitters average away, which is what leaves a per-emitter, PSF-squared
response. Data without genuine fluctuations (a static sample, or shot noise
alone) carries no SOFI signal.

Parameters
----------
* `data` :
    Photon counts, (n_time, n_det, ny, nx): the time series recorded at each
    scan position, one plane per detector element
* `lag` :
    Correlation delay tau, in time bins. 0 is the variance-like zero-lag
    cumulant; a small non-zero lag suppresses the uncorrelated shot-noise spike
    at tau = 0.
* `usf` :
    Upsampling factor of the shift estimate (see shift_vectors)
* `ref_idx` :
    Reference detector element; < 0 selects the centre
* `filter_sigma` :
    Gaussian denoising before the shift correlation only
* `include_auto` :
    Include the i == j autocorrelation terms. Off by default: their shot noise
    does not cancel and enters the result as a bias.
* `output` :
    (ny, nx) SOFISM image; caller owns the memory (std::free)
";

%feature("docstring") CLSMSuperRes::focus_reconstruction "
Focus-ISM: separate in-focus signal from out-of-focus background.

After an APR pass, every pixel's micro-image (its distribution over the detector
array) is fitted with two Gaussians sharing the array centre -- a narrow in-
focus one whose width is calibrated from the fingerprint of a central patch, and
a wider free one for the background. Mirrors BrightEyes-ISM
FocusISM_lib.focusISM / pixel_fit_2.

Parameters
----------
* `sigma_bound` :
    Lower bound of the background width, in units of the in-focus width
* `threshold` :
    Pixels whose total photon count does not exceed this are assigned wholly to
    the background
* `calibration_size` :
    Side of the central patch the in-focus fingerprint is calibrated on, in
    pixels
* `parallelize` :
    Fit pixel rows in parallel
* `detector_coords` :
    Optional (n_det, 2) element coordinates. Without them a square lattice is
    assumed, and a non-square channel count is an error.
* `output` :
    (3, ny, nx): in-focus signal, background, APR sum
";

%feature("docstring") pto::Codec "
A compression codec, by name.

The standard codec names are `zstd`, `brotli`, `lz4` and `deflate`. CMake
selects each provider with PTOLIB_<NAME>_PROVIDER: bundled, system, or disabled.
Bundled sources are compiled separately and require no installed codec
libraries. PTOLIB_DECODE_ONLY and PTOLIB_DECODE_ONLY_CODECS omit encoding
callbacks globally or by name.

A codec may provide encoding, decoding, or both. Use can_compress() and
can_decompress() to query supported operations; has_codec() reports whether the
name is registered. register_codec() replaces a codec of the same name. A
missing callback denotes an unsupported operation. Brotli's encoder dictionary
remains private to its separately compiled encoder.

`compress` writes the whole of `in` as one stream into `out`, at `level` (`-1`
for the codec's default: zstd 3, brotli 5, lz4 0 which is its fast coder; lz4 3
and above is its HC coder; deflate 6, zlib's default). Brotli writes with the
largest standard window (lgwin 24) at every quality, so a stream written at
quality 11 is byte-identical to the reference `brotli -q 11 -w 24` tool.
`decompress` writes exactly `raw_size` bytes into `out`, or, when `raw_size` is
0 because the writer did not record it, as many as the stream holds. Both return
false on failure and must never throw.
";

%feature("docstring") pto::Column "
One column.

Exactly one of the typed vectors is populated, chosen by type. Nothing is
promoted on the way in: a float32 column stays float32, because half the memory
is the point and the histogram fill is templated on the type anyway.
Strings are stored, not binned
A text column is dictionary-encoded: the distinct values once, plus an int32
code per row. That is the compression, and it is also what makes such a column
usable -- the codes ARE a category axis, so \"how many rows per label\" needs no
separate pass. The strings themselves never reach a histogram.
";

%feature("docstring") pto::Column::name "
The column's name, and the key it is looked up by.

An attribute of metadata rather than a field beside it, cached here because
lookup is the hot path and parsing JSON per lookup would not be. Returned by
reference: no allocation, no parse.
";

%feature("docstring") pto::Column::set_name "
Set the name, and the `name` attribute of metadata with it.
";

%feature("docstring") pto::Column::metadata "
Everything known about the column, as a JSON object.

A column carries one extensible description instead of a growing list of
members: units, the dictionary item it corresponds to, a longer label. Adding
one is another key rather than a change to this class, to the `.dstore`
directory record, to four bindings and to the format version.

The store neither validates nor interprets what is in here. `units` is
conventional and is what this exists for -- a burst duration in milliseconds and
a lifetime in nanoseconds otherwise say so only in their column names, when
whoever wrote them remembered.

Empty when the column has none; nothing fabricates an object.
";

%feature("docstring") pto::Column::set_metadata "
Replace the description.

Parameters
----------
* `json` :
    a JSON **object**, or the empty string for none.

Exceptions
----------
* `std::invalid_argument` :
    if it does not parse, or is not an object. Rejecting here rather than
    storing it means the failure is at the call that got it wrong, not at some
    later read.
";

%feature("docstring") pto::Column::attribute "
One attribute, or `\"\"` when absent, so a caller never has to parse.
";

%feature("docstring") pto::Column::attribute_json "
One attribute as JSON **text**, or `\"\"` when absent.

The difference from attribute is quoting, and it is what makes the round trip
exact: a stored string comes back as `\"ns\"` with its quotes, a stored array as
`[[2,4]]`. attribute unquotes a string so a caller reading `units` need not
parse, which leaves it unable to say whether `[[2,4]]` was an array or a string
that looked like one.
";

%feature("docstring") pto::Column::set_attribute "
Set one attribute to a string value, creating the description if there was none.

The value is stored as a JSON **string**, whatever it looks like:
`set_attribute(\"na\", \"[[2,4]]\")` stores the seven characters, not an array
of ranges. Use set_attribute_json for anything structured.
";

%feature("docstring") pto::Column::set_attribute_json "
Set one attribute to a JSON value given as text.

Parameters
----------
* `json_value` :
    a JSON value -- `42`, `[[2,4]]`, `{\"of\":\"run.ptu\"}`, `\"ns\"` **with**
    its quotes for a string. The empty string erases the key, matching
    set_attribute.

Exceptions
----------
* `std::invalid_argument` :
    if it does not parse.

Text rather than a variant because a string crosses four bindings with no
typemap; the type is preserved from here on, and metadata is stored as msgpack,
so an integer written as an integer stays one.
";

%feature("docstring") pto::Column::units "
The `units` attribute -- what this was built for. `\"\"` when unsaid.
";

%feature("docstring") pto::Column::set_units "
Set the `units` attribute.
";

%feature("docstring") pto::Column::shrink_to_fit "
Release any capacity beyond what is stored.

Bulk-loading a column through push_string leaves a vector with up to twice the
capacity it needs, which on a hundred-million-row column is hundreds of
megabytes of nothing. nbytes() reports capacity rather than size precisely so
that this is visible.
";

%feature("docstring") pto::Column::nbytes "
Bytes actually held -- CAPACITY, not size.

The buffers: values, dictionary and mask. NOT the description, which is how a
column that records its gaps as ranges rather than as bits shows that it
allocated no mask -- and which is a description rather than a buffer, so
counting it would make \"a float32 column is half a float64
one\" false for a reason that has nothing to do with dtypes.
";

%feature("docstring") pto::Column::push_string "
Append one string, dictionary-encoded.

Repeated values cost four bytes, not the string. A column of ten million rows
drawn from twenty labels is 40 MB of codes plus a few hundred bytes, rather than
several hundred megabytes of std::string.
";

%feature("docstring") pto::Column::set_dictionary "
Install a dictionary and codes wholesale.

For a bulk loader that already knows the distinct values. push_string does a
hash lookup per row, which is right when values arrive one at a time and
catastrophic when a million of them arrive at once: merging per-block
dictionaries this way turned a million lookups into one per distinct value.
";

%feature("docstring") pto::Column::set_codes "
See also: set_dictionary. Codes must index into it.
";

%feature("docstring") pto::Column::reserve "
Room for `n` elements of the column's own type, for an appending loader.
";

%feature("docstring") pto::Column::resize "
Size the column and hand out its buffer.

For a loader that knows where each of its pieces belongs and wants to write them
straight into place. That is the difference between a parser that produces the
column and one that produces something which is then copied into the column --
at a hundred million rows the copy is the dominant cost and the peak is twice
what it needs to be.

Bool and String have no raw buffer here on purpose: bool is bit-packed, so two
writers can collide inside one word, and a string needs its dictionary. Both
take a staging array and one pass at the end.
";

%feature("docstring") pto::Column::resize_uninitialized "
Size the column WITHOUT initialising it.

For a reader that is about to write every element. resize() zeroes first, which
on a large file is a full extra pass over the memory; this is what the malloc it
replaced did. Anything not written is whatever was in the page, so a caller that
does not fill the column must use resize().
";

%feature("docstring") pto::Column::grow "
Grow to `n`, KEEPING what is already there.

resize() clears, which is what a loader filling a column wants; this is what a
container growing one wants. Two names because getting the wrong one silently
loses data rather than failing.
";

%feature("docstring") pto::Column::truncate "
Keep the first `n` elements and drop the rest, without reallocating.

For a reader that allocated for the record count in the file and then found
fewer valid events -- which is every photon-record reader, because invalid and
overflow records are not events.
";

%feature("docstring") pto::Column::append_f64 "
Append raw values of the column's own type, without an intermediate copy.
";

%feature("docstring") pto::Column::append_from "
Append `src`'s values to this column.

Exceptions
----------
* `std::invalid_argument` :
    if the types differ. Promoting silently -- a float32 column meeting a
    float64 one -- would lose the dtype this whole class exists to keep, and
    quietly.
";

%feature("docstring") pto::Column::append_missing "
Extend by `n` rows that were never measured.

The values are zeroed and the column says so, which is what lets a column absent
from one store keep its dtype through a concat instead of being widened to hold
a NaN.

Recorded as one range, not as `n` zero bits: the rows are contiguous by
construction -- they are one store's whole contribution -- so a bit per row
would be a million copies of one fact.

Parameters
----------
* `why` :
    travels with it, which is the part a bit cannot carry.

See also: add_na_range, which decides between the two representations.
";

%feature("docstring") pto::Column::take_from "
Gather rows `rows[0..n)` of `src` into this column, which is emptied first.
";

%feature("docstring") pto::Column::value_at "
The value of row `i` as a double, whatever the column holds.

For a string column this is the dictionary CODE, not the text -- which is the
only numeric thing a string has, and is what a category axis wants.
";

%feature("docstring") pto::Column::copy_f64 "
Rows `[first, first + n)` widened to double, into `out`.

One switch on the type per call rather than one per row, which is what makes a
two-column scan run at the speed of the memory rather than of the dispatch:
value_at is the right call for one value and the wrong one for a million. For a
String column the dictionary codes; for a Bool column 0 or 1. Rows past the end
are not written; the return value says how many were.
";

%feature("docstring") pto::Column::get_f64_view "
Zero-copy views, valid while the column is alive and unmodified.
";

%feature("docstring") pto::Column::data_ptr "
The buffer itself, untyped.

For a reader or writer that moves a whole column at once and already knows its
type -- an HDF5 dataset, a memory-mapped block. Untyped because the alternative
is a switch that names all eleven typed accessors at every such call site, and
the caller has just read type to decide which one it would name.

Null for a Bool column, whose values are bit-packed and so do not exist as
elements to point at.
";

%feature("docstring") pto::Column::data_ptr "
See also: data_ptr
";

%feature("docstring") pto::Column::has_mask "
Whether a bit mask is allocated.

Storage, not meaning: a column whose missing rows are recorded as ranges answers
`false` here and still has missing rows. Ask has_missing for the question that
is usually meant, and valid for one row.
";

%feature("docstring") pto::Column::has_missing "
Whether any row is not valid, in whichever form this column stores it.
";

%feature("docstring") pto::Column::validity "
Validity as a bit mask, whatever the storage.

Empty when every row is valid, which is the same convention mask uses. Ranges
are expanded here rather than kept expanded, so a column that nobody asks pays
nothing: the whole point of the range form is that a million rows of one fact do
not become a million bits.
";

%feature("docstring") pto::Column::na_ranges "
The runs recorded as not measured, in the order they were recorded.
";

%feature("docstring") pto::Column::add_na_range "
Record `[first, last)` as never measured, with a reason.

Stored in metadata under `na`, so it travels with the column through any format
that carries a description and costs about forty bytes rather than one bit per
row. A column that already carries a bit mask gets bits instead -- mixing the
two representations in one column would make every reader carry both paths for
no gain.
";

%feature("docstring") pto::Column::bits "
The packed bits of a Bool column, for a writer that moves memory rather than
values. Empty for every other type, which have data_ptr.
";

%feature("docstring") pto::Column::set_bits "
See also: bits. The inverse, for a loader reading packed words off disk -- eight
    times less to read than a byte per row, and no expansion pass.
";

%feature("docstring") pto::Column::set_mask_bits "
See also: mask. The inverse, same reason.
";

%feature("docstring") pto::Column::valid "
Whether row `i` holds a measurement.

The interface, whichever way the answer is stored. The range scan is a loop over
as many entries as there were files in the merge, and it is reached only by a
column that has ranges at all -- a column with neither form costs the one branch
it always cost.
";

%feature("docstring") pto::Column::mask_non_finite "
Mark every non-finite value invalid.

A NaN in a measured column means \"not measured\", and the alternative to saying
so is that it silently lands in a flow bin and is counted as data that was
merely off-scale.
";

%feature("docstring") pto::ColumnInfo "
What StoreReader::info reports about one column.
";

%feature("docstring") tttrlib::ContainerRecords "
What a container holds, learned without decoding any of it.

Costs a header read. Everything in it comes from the header plus the file size,
which is why n_records is available on a four-gigabyte file for the price of a
few kilobytes.
";

%feature("docstring") CorrelationCurveSettings "
The lag axis of a correlation curve: how many lag times it has, how they are
spaced and how long one clock tick is.

Every CorrelatorCurve has one as its field `settings`. A Correlator fills it:
the tick duration when it gets TTTR data, the method when a correlation method
is chosen. To change the number of lag times use set_n_bins and set_n_casc of
the curve or of the Correlator (in Python the attributes n_bins and n_casc):
they compute the lag times again. Writing a field here does not.
";

%feature("docstring") CorrelationCurveSettings::get_ncorr "
The number of points in a correlation curve.
";

%feature("docstring") Correlator::CorrelationMethod "
One correlation method: the kernel that fills `curve.correlation` from the two
photon streams, and the normalisation that fills `curve.corr_normalized` from
it.

The three built-ins (wahl, felekyan, laurence) are entries of this table;
`register_correlation_method` adds another under a new name, which
`set_correlation_method` then accepts and `correlation_method_names` lists. The
lag axis is still chosen by name in `CorrelatorCurve::update_axis` (multi-tau
for everything but felekyan).
";

%feature("docstring") Correlator "
Computes the correlation curve of two photon streams (FCS): the auto-correlation
of one stream or the cross-correlation of two.

`correlator = tttrlib.Correlator(tttr=data, channels=([0], [2]))` correlates the
photons of routing channel 0 with those of routing channel 2. `tttr=(tttr_1,
tttr_2)` takes two TTTR objects, and `macro_times=(t1, t2)` with `weights=(w1,
w2)` takes plain arrays. `method` is \"wahl\" (default), \"felekyan\" or
\"laurence\"; `n_bins` (default 17) and `n_casc` (default 25) set the lag times;
`make_fine=True` adds the micro time to the macro time for lag times below one
macro time clock tick.

`correlator.x_axis` gives the lag times (seconds for TTTR data) and
`correlator.correlation` the normalised correlation, both as numpy arrays. The
curve is computed when it is first read, and again after a setting or the data
changed.
";

%feature("docstring") Correlator::dt "
Compute the time difference in macro time units between the first and the last
event.

This function calculates the time difference in macro time units between the
first and the last event in the event stream.

Returns
-------
Time difference in macro time units.
";

%feature("docstring") Correlator::Correlator "
Correlator Constructor.

Constructs a Correlator object with the specified parameters.

Parameters
----------
* `tttr` :
    Optional TTTR object. If provided, the macro and micro time calibration of
    the TTTR object header calibrate the correlator.
* `method` :
    Name of the correlation method used by the correlator.
* `n_bins` :
    Number of equally spaced correlation bins per block (determines correlation
    bins).
* `n_casc` :
    Number of blocks (determines correlation bins).
* `make_fine` :
    If true, macro and micro time are combined.
";

%feature("docstring") Correlator::set_n_casc "
Set the number of cascades (blocks) of the correlation curve.

This function sets the number of cascades (blocks) of the correlation curve and
updates the curve accordingly.

Parameters
----------
* `n_casc` :
    Number of cascades (blocks) of the correlation curve.
";

%feature("docstring") Correlator::get_curve "
Get the correlation curve.

Computes the correlation (if necessary) and returns the correlation curve.

Returns
-------
Correlation curve.
";

%feature("docstring") Correlator::get_n_casc "
Get the number of correlation blocks.

Returns the number of correlation blocks (cascades) in the correlation curve.

Returns
-------
Number of correlation blocks.
";

%feature("docstring") Correlator::set_n_bins "
Set the number of equally spaced correlation channels per block.

This function sets the number of equally spaced correlation channels per block
and updates the correlation curve accordingly.

Parameters
----------
* `v` :
    Number of equally spaced correlation channels per block.
";

%feature("docstring") Correlator::get_n_bins "
Get the number of equally spaced correlation channels per block.

Returns the number of equally spaced correlation channels per block in the
correlation curve.

Returns
-------
Number of equally spaced correlation channels per block.
";

%feature("docstring") Correlator::set_correlation_method "
Set the correlation method.

This function sets the correlation method used by the correlator.

Parameters
----------
* `cm` :
    The name of the method. Options: \"felekyan\", \"wahl\", or \"laurence\".

References:

*   Felekyan, S., et al., 2005. Full correlation from picoseconds to seconds by
    time-resolved and time-correlated single photon detection. Review of
    Scientific Instruments, 76(8), p.083104.
*   Wahl, M., et al., 2003. Fast calculation of fluorescence correlation data
    with asynchronous time-correlated single-photon counting, Opt Express Vol.
    11, No. 26, p. 3583.
*   Laurence, T.A., et al., 2006. Fast, flexible algorithm for calculating
    photon correlations, Opt Lett. 15;31(6):829-31.
";

%feature("docstring") Correlator::get_correlation_method "
Get the name of the used correlation method.

Returns the name of the correlation method currently set in the correlator.

Returns
-------
Name of the used correlation method.
";

%feature("docstring") Correlator::set_microtimes "
Add microtime information to the event stream.

This function adds microtime information to the event stream for correlation
analysis.

Parameters
----------
* `tac_1` :
    The micro times of the first correlation channel.
* `n_tac_1` :
    The number of events in the first correlation channel.
* `tac_2` :
    The micro times of the second correlation channel.
* `n_tac_2` :
    The number of events in the second correlation channel.
* `number_of_microtime_channels` :
    The maximum number of TAC channels of the micro times.
";

%feature("docstring") Correlator::set_macrotimes "
Add macrotimes information to the event stream.

This function adds macrotimes information to the event stream for correlation
analysis.

Parameters
----------
* `t1` :
    Time events in the first correlation channel.
* `n_t1` :
    The number of time events in the first channel.
* `t2` :
    Time events in the second correlation channel.
* `n_t2` :
    The number of time events in the second channel.
";

%feature("docstring") Correlator::get_macrotimes "
Get event times of the first and second correlation channel.

This function returns the event times of the first and second correlation
channel.

Returns
-------
A pair of vectors containing event times of the first and second correlation
channel.
";

%feature("docstring") Correlator::set_events "
Set time events and weights for the first and second correlation channels.

This function sets the time events and weights for the first and second
correlation channels.

Parameters
----------
* `t1` :
    An array containing the time events of the first channel.
* `n_t1` :
    The number of time events in the first channel.
* `weight_ch1` :
    A vector of weights for the time events of the first channel.
* `n_weights_ch1` :
    The number of weights for the first channel.
* `t2` :
    An array containing the time events of the second channel.
* `n_t2` :
    The number of time events in the second channel.
* `weight_ch2` :
    A vector of weights for the time events of the second channel.
* `n_weights_ch2` :
    The number of weights for the second channel.
";

%feature("docstring") Correlator::set_weights "
Set weights used for correlation.

This function sets and updates weights for the events in the first and second
correlation channels.

Parameters
----------
* `weight_ch1` :
    A vector of weights for the time events of the first channel.
* `n_weights_ch1` :
    The number of weights for the first channel.
* `weight_ch2` :
    A vector of weights for the time events of the second channel.
* `n_weights_ch2` :
    The number of weights for the second channel.
";

%feature("docstring") Correlator::get_weights "
Get weights used for correlation.

This function retrieves the weights for the events in the first and second
correlation channels.

Returns
-------
A pair of vectors containing weights for the first and second correlation
channels, respectively.
";

%feature("docstring") Correlator::get_x_axis "
Get correlation bins (axis)

Parameters
----------
* `output` :
    x_axis / time axis of the correlation
* `n_output` :
    number of elements in the axis of the x-axis
";

%feature("docstring") Correlator::set_x_axis "
Use lags of your own.

Value k of the curve counts the photon pairs with a lag of lags[k] ... lags[k+1]
- 1 clock ticks. The last lag only closes the last bin, its own value is 0.
Method \"laurence\" and methods of plugins take any lags; \"wahl\" and
\"felekyan\" have their own axis. set_n_bins, set_n_casc and
set_correlation_method bring back the axis of the method.

Parameters
----------
* `lags` :
    At least two lags in clock ticks, each larger than the one before.

Exceptions
----------
* `std::invalid_argument` :
    if the method has its own axis or the lags do not increase.
";

%feature("docstring") Correlator::get_corr_normalized "
Get the normalized correlation.

Parameters
----------
* `output` :
    an array that containing normalized correlation
* `n_output` :
    the number of elements of output
";

%feature("docstring") Correlator::get_corr "
Get the (unnormalized) correlation.

Parameters
----------
* `output` :
    a pointer to an array that will contain the correlation
* `n_output` :
    a pointer to the an integer that will contain the number of elements of the
    x-axis
";

%feature("docstring") Correlator::run "
compute the correlation

Compute the correlation function. Usually calling this method is not necessary
the the validity of the correlation function is tracked by the attribute
is_valid.
";

%feature("docstring") Correlator::set_tttr "
Sets the time and the weights using TTTR objects.

Set the event times (and weights) using TTTR objects. By default the weights are
all set to one.

The header of the first TTTR object is used for calibration. Both TTTR objects
should have the same calibration (this is not checked).

Parameters
----------
* `tttr_1` :
* `tttr_2` :
* `make_fine` :
    if true a full correlation is computed that uses the micro time in the TTTR
    objects (default is false).
";

%feature("docstring") Correlator::get_tttr "
Gives the two TTTR objects that are correlated (in Python also
`correlator.tttr`).

They are the objects given to `set_tttr` or made by the constructor from `tttr`
and `channels`. For an auto-correlation both are the same object.

Returns
-------
in Python a tuple (TTTR of the first stream, TTTR of the second stream); an
entry is None when the stream never got a TTTR object, as with data from plain
arrays (`set_macrotimes`)
";

%feature("docstring") Correlator::set_filter "
Update weights based on a filter map and event information.

This function updates the weights. Non-zero weights are assigned a filter value
based on a filter map and the micro time of the event.

Parameters
----------
* `filter` :
    A map of filters where the first element in the map is the routing channel
    number, and the second element is a vector that maps a micro time to a
    filter value.
* `micro_times_1` :
    Micro times of events in the first correlation channel.
* `routing_channels_1` :
    Routing channels of events in the first correlation channel.
* `micro_times_2` :
    Micro times of events in the second correlation channel.
* `routing_channels_2` :
    Routing channels of events in the second correlation channel.
";

%feature("docstring") Correlator::correlation_methods "
The registered methods by name (built-ins installed on first use).
";

%feature("docstring") Correlator::register_correlation_method "
Add or replace a method. Not thread-safe against concurrent `run()`.
";

%feature("docstring") Correlator::correlation_method_names "
Registered method names, sorted: the built-in table plus every kernel a drop-in
plugin contributed (`tttrlib_correlation_method_v1`).
";

%feature("docstring") Correlator::has_correlation_method "
Whether `name` is a built-in or plugin method.
";

%feature("docstring") Correlator::joined_correlation_method_names "
Gives the names of all correlation methods as one text.

The names are those of `correlation_method_names`: the methods of the library
and the methods that plugins added, sorted by name.

Returns
-------
the names joined by a comma and a blank, for example \"felekyan, laurence,
wahl\"
";

%feature("docstring") Correlator::species_matrix_correlation "
Correlate a whole species weight matrix in ONE pass over the photon stream (the
batched form of filtered FCS).

Species-filtered FCS (fFCS) applies `n_species` per-photon lifetime-filter
weight streams to the SAME arrival times and needs every auto- (i,i) and cross-
(i,j) correlation among them -- n_species*(n_species+1)/2 curves. Composing that
from one `Correlator` per pair walks the identical stream that many times.

It does not have to. In fFCS every pair shares the arrival times, and both
weight-independent halves of the multi-tau kernel -- the coarsening of the time
axis and the pointer walk that finds each photon's partners -- can therefore be
done once for all pairs. This entry carries the shared time axis with
`n_species` weight rows attached, coarsens them together, and updates the whole
matrix as a rank-1 outer product per photon pair (the accumulator is lag-major,
pair-minor, so one pair's contribution is a contiguous n*n block).

The result is bit-identical to the per-pair composition single-threaded, not
merely close. Coarsening merges photons that land in one coarse bin by time
alone; the only weight-dependent step is dropping an entry whose merged weight
is zero, and here an entry is dropped only when it is zero in *every* row. That
difference cannot change the estimator -- a zero weight contributes zero to
every product, and a dropped or retained zero cannot change which survivors
merge, because they merge on their own times. (With threads on, the two agree to
~1e-12 relative: the reduction order of the partial sums differs, exactly as it
does between two runs of the per-pair path.)

The single-pass kernel is the multi-tau (\"wahl\") one. Any other `method` --
\"felekyan\", \"laurence\", a plugin kernel -- is composed per pair internally
instead, so this entry is always correct and is fast where the shared-axis
argument holds.

Parameters
----------
* `macro_times` :
    Shared macro-time stream (every pair correlates these same arrival times;
    only the per-photon weights differ).
* `n_photons` :
    Number of photons in `macro_times`.
* `weights` :
    Row-major `(n_species, n_photons)` weight matrix -- one per-photon weight
    stream per species (a lifetime filter evaluated at each photon's micro
    time).
* `n_species` :
    Number of species (rows of `weights`).
* `n_weights_per_species` :
    Columns of `weights`; must equal `n_photons`.
* `n_bins` :
    Multi-tau correlation bins per cascade.
* `n_casc` :
    Multi-tau cascades.
* `method` :
    Correlation method name; empty or \"default\" means \"wahl\" (the only
    method with a single-pass kernel, see above).
* `out_x_axis` :
    Lag axis in macro-time-tick units (identical for every pair; multiply by the
    macro-time resolution for seconds). Allocated here with `malloc`, as every
    other `Correlator` getter does; the caller (or the binding's typemap) owns
    and frees it.
* `out_n_lags` :
    Number of lag points (`n_casc * n_bins + 1`).
* `out_matrix` :
    Row-major `(n_pairs, n_lags)` normalized correlation matrix, allocated here
    with `malloc`. Pairs are packed upper-triangular in `(i, j)`, `i <= j`, row-
    major: `pair_index(i, j) = i * n_species - i * (i - 1) / 2 + (j - i)`, i.e.
    `(0,0), (0,1), ..., (0,n-1), (1,1), ..., (n-1,n-1)`. The auto-correlations
    are the pairs with `j == i`.
* `out_n_pairs` :
    Number of pairs (`n_species*(n_species+1)/2`).
* `out_n_matrix_lags` :
    Lag points per row of `out_matrix` (equal to `*out_n_lags`; its own output
    so the matrix shape is self-describing on the binding side).
";

%feature("docstring") CorrelatorCurve "
A correlation curve: the lag times, the correlation as counted and the
normalized correlation.

A Correlator owns its curve and fills it. Get it with Correlator.get_curve(),
which computes the correlation first when that is needed. get_x_axis() gives the
lag times (clock ticks times settings.macro_time_duration; seconds for TTTR
data), get_corr() the correlation before normalization and get_corr_normalized()
the normalized correlation; all three are arrays of size() values. In Python
`curve.x` is get_x_axis() and `curve.y` is get_corr_normalized(). A curve made
by itself, CorrelatorCurve(), has no lag times until set_n_bins or set_n_casc is
called, and its correlation stays zero.
";

%feature("docstring") CorrelatorCurve::size "
Get the size of the correlation curve.

This method returns the size of the correlation curve, which corresponds to the
number of elements in the x-axis and correlation vectors.

Returns
-------
The size of the correlation curve.

Example Usage:
";

%feature("docstring") CorrelatorCurve::get_x_axis "
Get the x-axis of the correlation.

This method retrieves the x-axis (time axis) of the correlation curve.

Parameters
----------
* `output` :
    A pointer to an array that will contain the x-axis.
* `n_output` :
    A pointer to an integer that will contain the number of elements in the
    x-axis.
";

%feature("docstring") CorrelatorCurve::set_n_bins "
Set the number of equally spaced correlation channels per block.

This method updates the number of bins in the correlation curve. The number of
bins is set to the maximum of the specified value and 1. After updating the
settings, the x-axis (correlation bins) is also updated accordingly.

Parameters
----------
* `v` :
    The number of equally spaced correlation channels per block.
";

%feature("docstring") CorrelatorCurve::get_n_bins "
Get the number of equally spaced correlation channels per block.

This method retrieves the number of bins in the correlation curve.

Returns
-------
The number of equally spaced correlation channels per block.
";

%feature("docstring") CorrelatorCurve::set_n_casc "
Set the number of cascades (blocks) in the correlation curve and update the
correlation axis.

This method sets the number of cascades (blocks) in the correlation curve and
ensures it is at least 1. It then updates the correlation axis accordingly.

Parameters
----------
* `v` :
    The desired number of cascades.
";

%feature("docstring") CorrelatorCurve::get_n_casc "
Get the number of cascades (blocks) in the correlation curve.

This method returns the current number of cascades (blocks) in the correlation
curve.

Returns
-------
The number of cascades.
";

%feature("docstring") CorrelatorCurve::get_corr "
Get the non-normalized correlation values.

Parameters
----------
* `output` :
    A pointer to an array that will contain the non-normalized correlation
    values.
* `n_output` :
    A pointer to an integer that will contain the number of elements in the
    correlation array.
";

%feature("docstring") CorrelatorCurve::get_corr_normalized "
Get the normalized correlation values.

Parameters
----------
* `output` :
    A pointer to an array that will contain the normalized correlation values.
* `n_output` :
    A pointer to an integer that will contain the number of elements in the
    normalized correlation array.
";

%feature("docstring") CorrelatorPhotonStream "
CorrelatorPhotonStream class gathers event times and weights.
";

%feature("docstring") CorrelatorPhotonStream::CorrelatorPhotonStream "
Default constructor for CorrelatorPhotonStream.
";

%feature("docstring") CorrelatorPhotonStream::CorrelatorPhotonStream "
Copy constructor for CorrelatorPhotonStream.

Parameters
----------
* `a` :
    Another CorrelatorPhotonStream object to copy.
";

%feature("docstring") CorrelatorPhotonStream::~CorrelatorPhotonStream "
Default destructor for CorrelatorPhotonStream.
";

%feature("docstring") CorrelatorPhotonStream::empty "
Check if the CorrelatorPhotonStream is empty.

Returns
-------
True if both the times and weights arrays are empty, false otherwise.
";

%feature("docstring") CorrelatorPhotonStream::size "
Get the size of the CorrelatorPhotonStream.

Returns
-------
The number of elements in the times array.
";

%feature("docstring") CorrelatorPhotonStream::clear "
Clear the CorrelatorPhotonStream.

Clears the times and weights arrays, making them empty.
";

%feature("docstring") CorrelatorPhotonStream::resize "
Resize the CorrelatorPhotonStream.

Resizes the times and weights arrays to the specified size, setting the initial
value of weights to the provided value.

Parameters
----------
* `n` :
    The new size for the arrays.
* `x` :
    The initial value of the weights (default is 1.0).
";

%feature("docstring") CorrelatorPhotonStream::make_fine "
Make time events fine by adding micro time to macro time.

Changes the time events by adding the micro time to the macro time. The micro
times should match the macro time, i.e., the length of the micro time array
should be at least the same length as the macro time array.

Parameters
----------
* `tac` :
    An array containing the micro times corresponding to macro times.
* `n_tac` :
    The number of micro times.
* `number_of_microtime_channels` :
    The maximum number of TAC channels of the micro times.
";

%feature("docstring") CorrelatorPhotonStream::set_weights "
Set weights using a filter for time events.

The weights are set based on a filter map and optional micro times and routing
channels.

Parameters
----------
* `filter` :
    Map of filters. The first element in the map is the routing channel number,
    and the second element of the map is a vector that maps a micro time to a
    filter value.
* `micro_times` :
    Optional array containing micro times.
* `routing_channels` :
    Optional array containing routing channels.
";

%feature("docstring") CorrelatorPhotonStream::set_events "
Set time events and weights.

Sets the time events and their corresponding weights based on provided arrays.

Parameters
----------
* `t` :
    Array containing time events.
* `n_t` :
    Number of time events.
* `weight` :
    Array containing weights.
* `n_weight` :
    Number of weights.
";

%feature("docstring") CorrelatorPhotonStream::coarsen "
Coarsen the time events.

Coarsens the time events by dividing the times by two. If two consecutive time
events have the same time, the weights of the two events are added to the
following weight element, and the value of the previous weight is set to zero.
";

%feature("docstring") CorrelatorPhotonStream::dt "
Compute the time difference in macro time units between the first and last
event.

Returns
-------
The time difference between the first and last event, 0 without events.
";

%feature("docstring") CorrelatorPhotonStream::sum_of_weights "
Compute the sum of weights in the correlation stream.

Returns
-------
The sum of weights in the correlation stream.
";

%feature("docstring") CorrelatorPhotonStream::mean_count_rate "
Compute the mean count rate in the correlation stream.

Returns
-------
The mean count rate in counts per macro time clock.
";

%feature("docstring") CorrelatorPhotonStream::set_time_axis_calibration "
Set the time axis calibration.

The time axis calibration represents the duration between two sync signals
(macro time clock).

Parameters
----------
* `v` :
    The time axis calibration in seconds.
";

%feature("docstring") CorrelatorPhotonStream::get_time_axis_calibration "
Get the calibration of the time axis.

Returns the calibration of the time axis in seconds, which represents the
duration of a sync signal (macro time clock).

Returns
-------
The calibration of the time axis in seconds.
";

%feature("docstring") CorrelatorPhotonStream::set_tttr "
Set the TTTR object for the CorrelatorPhotonStream.

Sets the TTTR object for the CorrelatorPhotonStream and optionally makes the
time events fine by adding the micro time to the macro time.

Parameters
----------
* `tttr` :
    The TTTR object to set.
* `make_fine` :
    If true, makes the time events fine by adding the micro time to the macro
    time.
";

%feature("docstring") CorrelatorPhotonStream::get_tttr "
Get the TTTR object associated with the CorrelatorPhotonStream.

Returns
-------
The shared pointer to the TTTR object.
";

%feature("docstring") CorrelatorPhotonStream::make_fine_times "
Make time events fine by adding micro time to macro time.

Changes the time events by adding the micro time to the macro time. The micro
times should match the macro time, i.e., the length of the micro time array
should be at least the same length as the macro time array.

Parameters
----------
* `t` :
    An array containing the time events (macro times).
* `n_times` :
    The number of macro times.
* `tac` :
    An array containing the micro times corresponding to macro times.
* `n_tac` :
    The number of micro times.
";

%feature("docstring") tttrlib::io::CsvOptions "
The options of the CSV reader: how a row is split into values, which values
count as missing and how the columns get their types.

Make one with CsvOptions(), set the fields that differ from the defaults and
give it to read_csv_into(store, filename, options), infer_csv_columns(filename,
options) or read_csv_column_names(filename, options). In Python
read_csv(filename, delimiter=\",\", ...) takes the same settings as keyword
arguments, makes the options itself and returns the DataStore.
";

%feature("docstring") tttrlib::io::CsvWriteOptions "
The options of the CSV writer: the delimiter and the quotes, the text for
missing values and for numbers, which rows and columns are written, and the
threads.

Make one with CsvWriteOptions(), set the fields that differ from the defaults
and give it to write_csv(filename, store, options) or write_csv_string(store,
options). In Python write_csv(filename, store, delimiter=\",\", ...) takes the
settings as keyword arguments and makes the options itself; there has_header is
`header`, null_string is `na_rep` and nan_string is `nan_rep`.
";

%feature("docstring") photonscore::D7Dataset "
One entry of the file's table of contents.
";

%feature("docstring") photonscore::D7Header "
Parsed \".photons\" header (table of contents + versions).
";

%feature("docstring") photonscore::D7WriteDataset "
One dataset to write into a \".photons\" file.
";

%feature("docstring") tttrlib::DampedNewton "
A damped Newton (or Fisher scoring) step with a gradient fallback.

**The step.** Solve `(A + mu diag|A|) s = g` and move to `theta + s`, where `A`
is minus the curvature of the objective and `g` its gradient. With `mu = 0` this
is Newton's method; the damping interpolates toward a scaled gradient step,
which is Levenberg-Marquardt's idea and the reason it survives a curvature that
is wrong, indefinite or merely far from the mode.

**The schedule.** Multiply `mu` by `mu_up` whenever the solve fails or the
objective does not decrease; divide by `mu_down` on success, with a floor.
Growing faster than shrinking is deliberate: a rejected step means the quadratic
model is untrustworthy right now and the cost of finding that out again is
another objective evaluation, while a successful step costs nothing to be
slightly over-damped.

**Backtrack along the direction before re-damping it.** When the full step
overshoots, `theta + alpha s` for `alpha < 1` is tried first, accepted on
Armijo's sufficient-decrease condition (Nocedal & Wright, *Numerical
Optimization* 2nd ed., §3.1, Alg. 3.1), and only if the whole ray fails does
`mu` grow. The two shrink the step in different ways and it matters which:
raising `mu` shrinks EVERY direction, including the ones the quadratic model
describes perfectly, while backtracking keeps the Newton direction and moves
less far along it. On a Poisson model whose mean is exponential in some
coordinates and linear in others -- the usual case -- the first behaviour costs
an order of magnitude in iterations. Measured on the s89 posterior (114
coordinates, 1694 dof): the pure damping schedule reached its stopping rule in
50 steps and 122 objective evaluations, this one in 15 and 27.

**The fallback matters more than it looks.** If no damping makes the curvature
direction descend, the code tries a plain backtracking gradient step. If THAT
fails too, the gradient and the objective disagree -- a derivative bug, or an
objective that is not differentiable where it is being evaluated -- and the
caller should report a failure rather than a converged fit. Silently returning
the current point is how a wrong derivative gets reported as an answer.

**The decrement, not the gradient norm, is the convergence measure.** `grad .
step` is the predicted improvement in the objective's own units, so it is
comparable across parameters with wildly different scales, which a gradient norm
is not. It is also what distinguishes a fit that has stalled from one that is
simply approaching slowly.

`Objective` is any callable `double(const double* theta)`. A non-finite value is
treated as a rejection, so a caller may return infinity for a point outside the
model's domain rather than guarding every step.
";

%feature("docstring") tttrlib::DampedNewton::step "
One step. On acceptance `theta` is advanced in place.

Parameters
----------
* `A` :
    minus the curvature, `n x n` row-major and symmetric
* `grad` :
    the gradient of the objective being MAXIMISED
* `f_old` :
    its current value, as a quantity being MINIMISED (`-log p`)
* `theta` :
    the parameters, advanced in place on acceptance

< not accepted: the caller must not call this converged
";

%feature("docstring") pto::DataStore "
A table of columns, all the same length.

Plus a row mask, which is the selection: \"the bursts currently shown\". A fill
honours it and the column's own validity mask together, so neither a deselected
row nor an unmeasured value can reach a histogram.
";

%feature("docstring") pto::DataStore::DataStore "
Registration is per INSTANCE, including copies.

A copy is a second table holding a second lot of memory, and the registry exists
to show exactly that. Move transfers the identity instead, because a moved-from
store holds nothing.
";

%feature("docstring") pto::DataStore::id "
Registry identity. Stable for the life of this instance.
";

%feature("docstring") pto::DataStore::label "
What this store is, for someone reading the registry listing.
";

%feature("docstring") pto::DataStore::release "
Drop every column and free the memory, keeping the object.

For a caller who knows a table is finished with but cannot drop the handle -- a
cache eviction, a plot that has been closed. Views handed out before this DO
keep their own memory alive, because they hold a reference to the column; what
is freed is this store's claim on it.

**Drops the groups too**, so nbytes() really does go to zero. A release that
left most of a tree alive would defeat the one thing it is for. Handles into the
tree die with it, exactly as for clear_groups().
";

%feature("docstring") pto::DataStore::find "
The index of a column of this store, or -1.

Never looks in a group, and must not start. This is the hottest lookup in the
class -- column_by_name goes through it, and so does every
where/region/interval/histogram call from a binding -- and a group is not a
column, so a hit here could not be returned anyway. It is also what keeps
`store[\"meta\"]` unambiguous when there is both a column and a group called
meta: the accessors differ, so nothing has to guess.
";

%feature("docstring") pto::DataStore::column_names "
The columns of this store. A group is not a column and never appears here;

See also: group_names.
";

%feature("docstring") pto::DataStore::add_column "
Add an empty column and return its index.
";

%feature("docstring") pto::DataStore::remove_column "
Drop a column and free it.

Indices of the columns after it shift down by one, which is the price of keeping
them contiguous; a caller holding indices must adjust them.
";

%feature("docstring") pto::DataStore::set_n_rows "
Declare the row count.

Columns are checked against it rather than resized: a column of the wrong length
is a mistake upstream, and silently padding it turns that into a plot nobody can
explain.
";

%feature("docstring") pto::DataStore::inconsistent_columns "
Every column of THIS store that disagrees with n_rows(), by name.

Does not look into the groups, and must not: a group with a different row count
from its parent is the normal shape, not a fault. A results table has one row
per pixel and the meta beside it has one row, and reporting that would make the
arrangement this feature exists for look broken.
";

%feature("docstring") pto::DataStore::append_rows "
Append `other`'s rows to this store.

Columns line up by NAME, not by position: two burst tables written by different
runs need not have listed their columns in the same order. A column whose type
differs between the two throws rather than being promoted -- widening a float32
to meet a float64 loses the dtype the store exists to keep, and does it
silently.

With Join::Outer a column missing from one side keeps its dtype and the rows
that had no value are marked not-measured. That is the advantage over a data
frame here, and it is not a small one: pandas has to widen an int64 column to
float64 to hold a NaN, and the dtype cannot be recovered afterwards.

Exceptions
----------
* `std::invalid_argument` :
    on a type conflict, naming the column.
";

%feature("docstring") pto::DataStore::append_columns "
Put `other`'s columns beside this store's.

For files describing the SAME rows -- several analyses of one burst table. Row
counts must match: a mismatch throws and names both counts rather than skipping
the file, because a merge that quietly drops a measurement is worse than one
that stops.

Exceptions
----------
* `std::invalid_argument` :
    on a row-count mismatch, or on a duplicate column name unless
    OnDuplicate::KeepFirst is asked for.
";

%feature("docstring") pto::DataStore::take_into "
Fill `out` with rows `take_rows[0..n)` of this store.

A copy, not a view: a `Column` owns its buffer and cannot borrow one, and making
it able to is a far larger change than this is worth. Column order, dtypes,
metadata, dictionaries and validity all come across. The row selection does not,
because the result IS the selection.

Groups are not descended into -- their row counts are their own, so one index
list cannot mean anything across them.
";

%feature("docstring") pto::DataStore::compact_into "
See also: take_into, for the rows the selection currently keeps. What every
    `select_*` was missing: 29 ways to express a gate and not one that yielded a
    store you could hand on or write back out.
";

%feature("docstring") pto::DataStore::copy_into "
Fill `out` with an independent copy of this store, tree and all.

Deep: every column owns its own buffer afterwards, so writing through one
store's values does not touch the other's. The group tree, dtypes, dictionaries,
validity, descriptions, labels and the row selection all come across -- unlike
take_into and compact_into, which drop the selection because their result *is*
one.

The copy constructor did this already. It is a named method as well because that
is what a caller looks for, and because a constructor is not how the other three
bindings say it: `take_into` and `compact_into` are reachable from all four and
this has to be too, or \"copy the store before
mutating it\" is a Python-only idea.
";

%feature("docstring") pto::DataStore::set_row_mask_bits "
See also: BitMask::assign_words -- for a loader taking the selection back off
    disk in the form it is held in.
";

%feature("docstring") pto::DataStore::select_range "
Select the rows whose value in column `col` lies in [lo, hi).

Evaluated in C++ over the column's own type -- a float32 column is compared as
float32 -- and written straight into the bit-packed selection. The pattern this
replaces is a bool array per condition, combined with numpy and then turned into
an index array: eight times the memory for the mask, plus a second array of
indices, plus the copy that fancy-indexing makes.

Rows the column marks invalid are never selected: \"not measured\" cannot
satisfy a range.
";

%feature("docstring") pto::DataStore::select_expression "
Select the rows for which a boolean expression is true.

The general form of a gate, where select_range and the geometric selectors are
fixed shapes: `\"(g-b)/(r-b) > 0.3\"` names columns and is compiled once, then
evaluated over the store's own memory.

Columns are referred to by name. Only the columns the expression names are read,
so a gate on two columns of a forty-column store touches two. The expression is
compiled by ExpressionEngine and evaluated a block of rows at a time, straight
into the packed bits of the answer. An expression over float32 columns is
evaluated in single precision -- the data's own -- so it agrees bit for bit with
the same expression in numpy or pandas; anything else is evaluated in double,
with each column converted as its block is read rather than widened into a copy
first.

Rows a referenced column marks invalid are never selected, the same rule
select_range follows: \"not measured\" cannot satisfy a condition. A row past
the end of a referenced column is treated the same way.

Python's `**` may be used for exponentiation, and `&`, `|`, `~` for the
elementwise boolean operators. A result that is not already boolean is true
where it is not zero, as `numpy.ndarray.astype(bool)` is.

There is no second evaluator behind this one: an expression the engine cannot
compile is an error, stated, rather than an answer from a slower path that might
disagree. A Bool or String column reads as 0/1 or as its dictionary code, the
way Column::value_at reports it.

Parameters
----------
* `expr` :
    boolean expression over the column names
* `how` :
    how to combine the result with the current selection

Exceptions
----------
* `std::invalid_argument` :
    if the expression does not compile, names an unknown column, or reads an
    Int64/UInt64 column whose values cannot be represented exactly. Python
    callers see this as a ValueError.
";

%feature("docstring") pto::DataStore::expression_mask "
The rows an expression selects, without touching the selection.

Shared by select_expression and count_expression so the two cannot drift apart.
";

%feature("docstring") pto::DataStore::clear_expression_cache "
Drop compiled expressions; anything that moves a column must call this.
";

%feature("docstring") pto::DataStore::apply_validity "
Clear the bit of every row a referenced column marks as not measured.
";

%feature("docstring") pto::DataStore::count_expression "
How many rows an expression selects, without changing the selection or
materialising a mask.

The cheapest form of the question, for a caller that only wants the count.
";

%feature("docstring") pto::DataStore::select_equal "
Select the rows whose value in `col` equals `value`. For categories and integer
columns, where a range is the wrong question.
";

%feature("docstring") pto::DataStore::select_interval "
Select the rows whose value in `col` lies in an interval whose endpoints may
each be open or closed.

select_range is the library's own rule -- half-open, missing values dropped --
and is unchanged. This is for reproducing a gate defined somewhere else, where
those two decisions were made differently and changing them would change which
points a published figure contains:

*   **Closed endpoints.** Most gates a scientist draws are `lo <= v <= hi`. A
    half-open interval quietly drops the points exactly on the upper edge, which
    for integer-valued or binned columns is not a rounding detail but a visible
    bite out of the population.
*   **`invalid_selected`.** A front end that writes its gate as `(v >= lo) & (v
    <= hi)` in numpy keeps every NaN, because both comparisons are false and the
    point is never excluded by THIS gate -- it is left for a separate \"drop the
    non-finite\" step to decide. Passing true reproduces that; the default
    reproduces the library's rule.

`lo` and `hi` may be infinite, which is how a one-sided gate is written. An
infinite bound is a real comparison, not a missing value: with `hi = +inf` a
stored `+inf` is inside a closed interval and outside an open one, exactly as
the arithmetic says.
";

%feature("docstring") pto::DataStore::select_finite "
Select the rows where every listed column has a finite, valid value.
";

%feature("docstring") pto::DataStore::select_rectangle "
Rows inside the axis-aligned rectangle [x0, x1) x [y0, y1).
";

%feature("docstring") pto::DataStore::select_ellipse "
Rows inside an ellipse centred at (cx, cy) with semi-axes (rx, ry), rotated by
`angle` radians.

The rotation is folded into two constants so the inner test is a pair of
multiply-adds and a comparison -- no trigonometry per point.
";

%feature("docstring") pto::DataStore::select_quadratic "
Rows where a quadratic form about (cx, cy) is at most `threshold`.

`(dx, dy) M (dx, dy)^T <= threshold` with `M = [[a, b], [b, c]]`. With `M` the
inverse of a covariance matrix and `threshold` the square of a number of
standard deviations, this is a Mahalanobis gate -- the ellipse drawn around a
fitted 2-D Gaussian population.

select_ellipse says the same thing in centre-radii-angle form and is what a
drawn shape has. This says it in the form a FIT has, and the difference is not
presentation: converting one to the other means diagonalising `M`, and a
comparison against a boundary computed through two square roots and an
arctangent does not agree bit for bit with one computed from the coefficients
directly. For a gate that decides which points appear in a published population,
reproducing the arithmetic is worth a second entry point. It also stays
meaningful when `M` is not positive definite -- a covariance from a failed fit
-- where the radii form has no answer at all.
";

%feature("docstring") pto::DataStore::select_mask_rows "
Combine a row-per-byte boolean mask into the selection.

The way in for a condition the store has no primitive for. A caller can read the
one or two columns it needs as zero-copy views, decide in whatever language it
is written in, and combine the answer here -- rather than taking the selection
out, combining outside, and putting a whole new one back, which is where a
second representation of the selection starts.
";

%feature("docstring") pto::DataStore::select_polygon "
Rows inside a polygon, by the crossing-number rule.

A lasso has a hundred vertices and the test is O(vertices) per point, so the
bounding box is checked first: a drawn region covers a small part of the plane,
most points fail four comparisons and never touch the edge loop, and that is the
difference between this being usable and not.
";

%feature("docstring") pto::DataStore::select_mask_image "
Rows whose (x, y) falls on a set pixel of a painted mask.

`image` is `ny` rows of `nx` bytes -- row-major, y varying slowest -- covering
[x0, x1) x [y0, y1). The parameter order says so: a 2-D numpy array binds its
first dimension to the first length, and that dimension is the row count. Naming
the row count `nx` and then indexing `iy * nx + ix` transposes every non-square
mask, silently and only for non-square masks, which is exactly the bug this
order exists to prevent.

One multiply-add and a load per point, whatever the shape painted -- which is
why an arbitrary drawing is no more expensive than a rectangle.
";

%feature("docstring") pto::DataStore::select_all "
Everything selected.
";

%feature("docstring") pto::DataStore::select_none "
Nothing selected.
";

%feature("docstring") pto::DataStore::select_all_recursive "
Ungate this store and every group under it.

A selection does NOT propagate down a tree: groups have different row counts, so
a mask over one of them means nothing over another. Clearing every gate at once
is the exception, because it is the one tree-wide operation callers actually
want -- \"show me all of it again\" -- and it is well defined whatever the row
counts are.

This is the one that also frees the masks, select_all() being a clear rather
than a fill.
";

%feature("docstring") pto::DataStore::select_none_recursive "
See also: select_all_recursive. Selects nothing, everywhere; keeps the masks.
";

%feature("docstring") pto::DataStore::invert_selection "
Flip the selection.

Every row flips, including rows whose coordinates a region could not be
evaluated on because a column marks them missing. That is what \"flip\" means
and it is the only thing a mask operation can mean, but it is usually not what a
caller inverting a REGION wants: a point whose position is unknown cannot be
shown to be outside a shape any more than inside it. Express that as
`select_finite({x, y})` followed by the region with Combine::AndNot, which keeps
the missing rows out under both polarities.
";

%feature("docstring") pto::DataStore::n_groups "
Direct children only.
";

%feature("docstring") pto::DataStore::clear_groups "
Drop every group, and everything under them. Invalidates any handle into the
tree; the store's own columns are untouched.
";

%feature("docstring") pto::DataStore::group "
The group at `path`.

A borrowed reference into the tree, owned by the root. It survives any number of
later add_group calls and the removal of unrelated siblings; what invalidates it
is removing it, or an ancestor.

note: A group has no registry identity -- `id()` is 0 and it never appears in
    the live-store listing. The root's entry reports the whole tree.

Exceptions
----------
* `std::invalid_argument` :
    if there is no such group.
";

%feature("docstring") pto::DataStore::add_group "
Add an empty group as a direct child.

Parameters
----------
* `name` :
    a name, not a path -- a separator in it throws, because add_group(\"a/b\")
    reads as \"make b inside a\" and does not.

Exceptions
----------
* `std::invalid_argument` :
    if a group of that name is already there. Replacing one is remove_group then
    add_group, said out loud.
";

%feature("docstring") pto::DataStore::ensure_group "
The group at `path`, creating it and any intermediate it needs. Idempotent:
calling it twice gives the same group, not two.
";

%feature("docstring") pto::DataStore::remove_group "
False when there was no such group. Handles into the removed subtree die with
it; handles to anything else survive.
";

%feature("docstring") pto::DataStore::group_names "
Direct children, in the order they were added. Not alphabetical: insertion order
is what a round trip has to preserve.
";

%feature("docstring") pto::DataStore::group_paths "
Every descendant, depth first and parent before child, so every intermediate
appears before anything under it.
";

%feature("docstring") pto::DataStore::nbytes "
Total bytes held, by this store and every group under it.

Columns and row masks only -- not the group names, not the container -- so the
total stays exactly the sum of the per-column figures that memory_report()
lists. A subtotal that counted anything else would make the two disagree.

**Warning**: Called by DataStoreRegistry::list() and total_bytes() while they
    hold a non-recursive mutex. Nothing this reaches -- including the recursion
    into groups -- may touch the registry, or the first data_store_report()
    deadlocks. Groups are unregistered, which is what makes that safe.
";

%feature("docstring") pto::DataStoreInfo "
What one live store is, for the registry.
";

%feature("docstring") pto::DataStoreRegistry "
Every store currently alive in the process.

A session accumulates these without meaning to: a photon stream is one, the
bursts extracted from it are another, an SMLM localisation table a third, and
each is potentially most of the memory in the process. Without somewhere to
look, \"why is this using 12 GB\" has no answer short of a profiler.

Stores register themselves and deregister on destruction, so the list is always
what is actually there rather than what someone remembered to record. It holds
raw pointers deliberately -- a registry that kept the stores alive would be the
leak it exists to diagnose.
";

%feature("docstring") pto::DataStoreRegistry::instance "
The one registry in the process.

Defined in DataStore.cpp, NOT inline here. A function-local static in an inline
function is merged across translation units only when the symbol is exported,
and the Python extension is built with hidden visibility -- so core and the
extension each got their own registry, and a store created through one was
invisible to a listing taken through the other. It looked exactly like the
registration not happening.
";

%feature("docstring") pto::DataStoreRegistry::list "
Snapshot of what is live. Defined after DataStore, which it inspects.
";

%feature("docstring") pto::DataStoreRegistry::size "
Number of live stores.
";

%feature("docstring") DecayFit2 "
An owning, value-semantic handle on a fit model.

The language bindings' entry point. `make_decay_fit` returns a `shared_ptr<const
DecayFitModel>`, which is the right thing in C++ and an awkward thing to wrap:
SWIG has to be taught the smart pointer, the const qualifier and the abstract
base separately, in four languages. This is a plain class instead — construct it
with a name, call methods on it — so every binding gets the same natural object
with no smart-pointer machinery.

Copying is cheap and shares the underlying model, which is safe because the
model is immutable.
";

%feature("docstring") DecayFit2::DecayFit2 "
Build the fit registered under `name`.

Parameters
----------
* `name` :
    Registry key, e.g. `\"fit23\"`; see `decay_fit_names()`.
* `setup` :
    Flat setup vector, laid out by the model's `fit_setup` entry.
* `irf` :
    Instrument response the model precomputes from.

Exceptions
----------
* `std::invalid_argument` :
    when `name` is not registered.
";

%feature("docstring") DecayFit2::name "
Registry key of the wrapped model.
";

%feature("docstring") DecayFit2::n_parameters "
Gives the length of the parameter vector of the model for a problem.

The length can depend on the problem: on the number of components that its setup
names, or on the number of entries of a batch. The names and the order of the
parameters are in the registry entry of the model.

Parameters
----------
* `problem` :
    the measurement that is fitted

Returns
-------
number of parameters that `fit` and `evaluate` take for this problem
";

%feature("docstring") DecayFit2::n_results "
Gives the length of the result vector of the model for a problem.

The names and the order of the results are in the registry entry of the model.

Parameters
----------
* `problem` :
    the measurement that is fitted

Returns
-------
number of results that a fit of this problem gives
";

%feature("docstring") DecayFit2::supports_lnprob "
Tells whether the model can give the log probability of its parameters.

Returns
-------
True if `lnprob` can be called for this model, else False
";

%feature("docstring") DecayFit2::supports_gradient "
Tells whether the model can give the derivatives of its objective.

Returns
-------
True if the model has a gradient, else False
";

%feature("docstring") DecayFit2::evaluate "
Score `parameters` without optimising.

Returns
-------
the objective; `problem.model` is left evaluated there.
";

%feature("docstring") DecayFit2::model_curve "
The model curve at `parameters`, with no reference to the data.

What simulation and plotting need, and what `evaluate` cannot give for a model
whose amplitude is profiled against the observed counts.

Exceptions
----------
* `std::runtime_error` :
    when this model has no data-free curve.
";

%feature("docstring") DecayFit2::supports_model_curve "
Whether `model_curve` is available for this model.
";

%feature("docstring") DecayFit2::fit "
Optimise from `parameters`.

`problem.model` is left evaluated at the optimum.
";

%feature("docstring") DecayFit2::lnprob "
Log posterior at `parameters:` log likelihood plus log prior.

The log likelihood is that of all counts in the fitted channels, not per
channel; see `DecayFitModel::lnprob`. Minus infinity where the prior or the
model excludes them.
";

%feature("docstring") DecayFit2::fit_linked "
Fit every row **together**, with parameters shared between rows.

See fit_linked. Constraints are defined over the concatenated vector, so a link
group spanning rows ties those rows to one shared value — unlike `fit_many`,
where the rows never meet.
";

%feature("docstring") DecayFit2::fit_many "
Fit every row of `data_matrix`, each independently.
";

%feature("docstring") DecayFit23::modelf "
Build the model decay for `param` into `mfunction`.

Parameters
----------
* `param` :
    `[tau, gamma, r0, rho]`, already through `correct_input`.
* `irf` :
    Instrument response, `2 * Nchannels` (parallel then perpendicular).
* `bg` :
    Background pattern, same layout.
* `Nchannels` :
    Bins **per polarization**.
* `dt` :
    Micro-time bin width.
* `corrections` :
    `[period, g, l1, l2, convolution_stop]`.
* `mfunction` :
    Output, `2 * Nchannels`.
";

%feature("docstring") DecayFit23::targetf "
Objective handed to the optimiser.

Parameters
----------
* `x` :
    Packed parameter vector.
* `pv` :
    A `DecayFitContext*`.
";

%feature("docstring") DecayFit23::evaluate "
Score `x` without optimising.

Runs the same preamble as `fit` — integrated signals, held-parameter state —
which `targetf` needs and does not do itself, so calling `targetf` cold yields
NaN rather than a score.
";

%feature("docstring") DecayFit23::fit "
Optimise `x` in place; returns 2I* at the optimum.

Parameters
----------
* `x` :
    `[tau, gamma, r0, rho, softbifl_flag, p2s_flag, r_scatter, r_experimental]`;
    the last two are outputs, named as the original fit23 named them:
    `r_scatter` is the anisotropy of the scatter- and background-corrected
    fluorescence (`DecayFitIntegrateSignals::r()` from Fp, Fs), `r_experimental`
    the anisotropy of the raw signals (`rs()` from Sp, Ss). Neither is \"the
    anisotropy of the scatter\".
* `fixed` :
    Which of the first four parameters are held.
* `p` :
    Borrowed data context.
";

%feature("docstring") DecayFit23::fit_tau_only_unpolarized_row "
Fast path for the unpolarized, tau-only case.

Used by the model when gamma and r0 are zero, only tau is free, and the two IRF
halves are identical — the shape a batch of bursts normally has. The general
`fit` would give the same answer; this exists because the batched per-fit cost
is a number people rely on.

Returns
-------
false when the preconditions do not hold, so the caller falls back to `fit`.
";

%feature("docstring") DecayFit23::correct_input "
Map the user-facing parameters onto the model's internal ones.

Parameters
----------
* `return_r` :
    when non-zero, also writes the anisotropy outputs into `x`.
";

%feature("docstring") DecayFit24::modelf "
Bi-exponential model function.

Bi-exponential model function with two fluorescence lifetimes tau1, tau2 and
amplitude of the second lifetime A2, fraction scattered light gamma, and a
constant offset. A2 (A1 + A2 = 1)

The model function does not describe anisotropy. The decays passed as a Jordi
format are treated identical in first and the second channel of the stacked
arrays.

mfunction[i] * (1. - gamma) / sum_m + bg[i] * gamma / sum_s + offset

Parameters
----------
* `param` :
    array containing the parameters of the model [0] tau1, [1] gamma, [2] tau2,
    [3] A2, [4] offset
* `irf` :
    instrument response function in Jordi format
* `bg` :
    background pattern in Jordi format
* `Nchannels` :
    number of channels (half the length of the Jordi arrays)
* `dt` :
    time difference between two consecutive counting channels
* `corrections` :
    [0] excitation period, [1] unused, [2] unused, [3] unused, [4] convolution
    stop channel.
* `mfunction` :
    output array of the computed decay in Jordi format. The output array has to
    have twice the number of channels. It needs to be allocated by beforehand.

Returns
-------
";

%feature("docstring") DecayFit24::targetf "
Target function (to minimize) for fit23.

Parameters
----------
* `x` :
    array containing the parameters of the model [0] tau1, [1] gamma, [2] tau2,
    [3] A2, [4] offset
* `pv` :
    a pointer to a DecayFitContext container that contains the data and a set of
    corrections.

Returns
-------
a normalized chi2
";

%feature("docstring") DecayFit24::evaluate "
Score `x` without optimising (runs the preamble `fit` does).

Fit a bi-exponential decay model

This function fits a bi-exponential decay model to two decays that are stacked
using global parameters for the lifetimes and amplitudes.

Bi-exponential model function with two fluorescence lifetimes tau1, tau2 and
amplitude of the second lifetime A2, fraction scattered light gamma, and a
constant offset. A2 (A1 + A2 = 1)

The model function does not describe anisotropy. The decays passed as a Jordi
format are treated identical in first and the second channel of the stacked
arrays.

The anisotropy is computed assuming that the first and the second part of the
Jordi input arrays are for parallel and perpendicular using the correction array
of the attribute p of the type DecayFitContext.

Parameters
----------
* `x` :
    array containing the parameters of the model [0] tau1, [1] gamma, [2] tau2,
    [3] A2, [4] offset, [5] BIFL scatter fit? (flag) - if smaller than 0 uses
    soft bifl scatter fit (seems to be unused) [6] r Scatter (output only), [7]
    r Experimental (output only)
* `fixed` :
    an array at least of length 5 for the parameters [0] tau1, [1] gamma, [2]
    tau2, [3] A2, [4] offset. If a value is not set to fixed the parameter is
    optimized.
* `p` :
    an instance of DecayFitContext that contains relevant information. Here,
    experimental data, the instrument response function, and the background
    decay are used.

Returns
-------
Quality parameter 2I*
";

%feature("docstring") DecayFit24::correct_input "
Correct input parameters and compute anisotropy for fit24.

limits (0.001 < A2 < 0.999), (0.001 < gamma < 0.999), (tau1 > 0), (tau2 > 0),
background > 0 (called offset in other places)

Parameters
----------
* `x` :
    [0] tau1, [1] gamma [2] tau2, [3] A2, [4] background, [5] BIFL scatter fit?
    (flag, not used), [6] anisotropy r (scatter corrected, output), [7]
    anisotropy (no scatter correction, output)
* `xm` :
    array for corrected parameters (amplied range)
* `corrections` :
    [1] g factor, [2] l1, [3] l2
* `return_r` :
    if true computes the anisotropy.
";

%feature("docstring") DecayFit25::correct_input "
adjust parameters for fit25 and compute anisotropy

Makes sure that (0 < gamma < 0.999) and (0<rho).

Parameters
----------
* `x` :
    parameters as given
* `xm` :
    array for the corrected parameters
* `corrections` :
    [1] g factor, [2] l1, [3] l2
* `return_r` :
    if true computes the anisotropy
";

%feature("docstring") DecayFit25::targetf "
Function used to compute the target value in fit 25

This is misleadingly named target25. Fit25 selects out of a set of 4 lifetimes
the lifetime that describes best the data.

Parameters
----------
* `x` :
* `pv` :

Returns
-------
";

%feature("docstring") DecayFit25::evaluate "
Selects the lifetime out of a set of 4 fixed lifetimes that best describes the
data.

This function selects out of a set of 4 lifetimes tau the lifetime that fits
best the data and returns the lifetime through the parameter x[0].

If softBIFL flag is set to (x[6] < 0) and fixed[4] is zero gamma is optimized
for each lifetime tau and the best gamma is returned by x[4]. The gamma is
fitted with fit23.

Parameters
----------
* `x` :
    array containing the parameters [0] tau1 output for best tau (always fixed),
    [1] tau2 (always fixed), [2] tau3 (always fixed), [3] tau4 (always fixed),
    [4] gamma (input, output), [5] fundamental anisotropy r0, [6] BIFL scatter
    fit? (flag), [7] r Scatter (output only), [8] r Experimental (output only)
* `fixed` :
    array that is of least of length 5. Only the element fixed[4] is used. If
    fixed[4] is zero gamma is optimized for each lifetime.
* `p` :
    an instance of DecayFitContext that contains all relevant information, i.e.,
    experimental data, the instrument response function, the needed corrections
    for the anisotropy (g-factor, l1, l2)

Returns
-------

Score `x` without optimising (runs the preamble `fit` does).
";

%feature("docstring") DecayFit26::correct_input "
Correct input for fit 26

Constrains the fraction x1 of the first pattern to (0 < x1 < 1).

Parameters
----------
* `x` :
    x[0] fraction of first pattern
* `xm` :
    xm[0] corrected fraction of first pattern
";

%feature("docstring") DecayFit26::evaluate "
Score `x` without optimising (runs the preamble `fit` does).

Pattern-fit

Fits the fraction of a mixture of two patterns

The two patterns are set by the attributes irf and background of the
DecayFitContext structure.

Parameters
----------
* `x` :
    [0] fraction of pattern 1
* `fixed` :
    not used
* `p` :
    an instance of DecayFitContext that contains the patterns. The fist pattern
    is contained in the instrument response function array, the second in the
    background, array, the experimental data is in the array expdata.

Returns
-------
";

%feature("docstring") DecayFitBatchOutcome "
What a batch of fits produced; all arrays are row-major.
";

%feature("docstring") DecayFitConstraints "
Which parameters are fitted, which are held, and which move together.

One integer per parameter slot expresses all three states that used to need a
boolean mask plus a convention:

*   `link[i] < 0` — **fixed**: held at its supplied value.
*   `link[i] == 0` — **free**: optimised on its own.
*   `link[i] == k` (`k > 0`) — **linked**: every slot carrying group `k` is
    optimised as a single shared value.

Linking is what makes a batch more than parallel independent fits. Fitting many
measurements together is worthwhile precisely because some parameters are
properties of the *instrument* and must be common — a g-factor, a fundamental
anisotropy, a timeshift — while others are properties of each *sample* and must
not be. Without shared parameters a batch buys only threading.

par: Group ids are global slot ids
    A group is defined over the whole concatenated parameter vector, not as a
    `(row, parameter)` pair. That costs nothing today, when a batch holds
    entries of one model, and means a batch of *different* models later needs no
    change here: entries simply carry different lengths and offsets while the
    resolution below is untouched.

Priors are optional and per slot; see DecayFitPrior. Where several linked slots
each carry a prior, the shared value's prior is their product — the beliefs are
about one quantity, so they combine rather than compete.
";

%feature("docstring") DecayFitConstraints::code "
Link code of slot `i`, treating an absent vector as all-free.
";

%feature("docstring") DecayFitConstraints::is_fixed "
Tells whether a parameter is held at its start value in a fit.

Parameters
----------
* `i` :
    number of the parameter in the parameter vector, counted from 0

Returns
-------
True if `link[i]` is negative. False for a free (0) or linked (above 0)
parameter, for an empty `link` and for an i outside `link`
";

%feature("docstring") DecayFitConstraints::prior "
Prior on slot `i`, or null.
";

%feature("docstring") DecayFitConstraints::to_json "
Gives the constraints as a JSON object: the link vector and the priors.

The object has the keys \"link\" (one integer per parameter) and \"priors\" (one
entry per parameter with a prior slot: the state of the prior, or null). In
Python the result is a handle that only `from_json` takes; `get_json()` gives
the same content as text.

Returns
-------
the JSON object
";

%feature("docstring") DecayFitConstraints::all_free "
All parameters free.
";

%feature("docstring") DecayFitConstraints::from_fixed_mask "
Translate a legacy boolean mask (non-zero meaning fixed).
";

%feature("docstring") DecayFitConstraints::from_json "
Makes constraints from a JSON object as `to_json` gives it.

A missing key \"link\" leaves all parameters free, a missing key \"priors\"
leaves them without priors. In Python the argument is the handle that `to_json`
returns; for JSON text use `set_json(text)`.

Parameters
----------
* `j` :
    JSON object with the keys \"link\" and \"priors\"

Returns
-------
the constraints
";

%feature("docstring") DecayFitContext "
Borrowed pointers the MLE decay-model objective needs; owns nothing.
";

%feature("docstring") DecayFitContext::is_usable "
Whether the arrays are sized consistently enough to evaluate.

The objective is reachable directly from the language bindings, so it cannot
assume `fit()` validated first. A short IRF against a longer decay used to read
past the end and crash.
";

%feature("docstring") DecayFitIntegrateSignals::compute_signal_and_background "
Integrate the parallel/perpendicular signal and background.

Takes the arrays rather than a container so it serves every model and does not
tie the shared statistics to one model family's data layout.

Parameters
----------
* `counts` :
    Integer counts, `2 * n_bins`, parallel then perpendicular.
* `bg` :
    Background pattern, same layout.
* `n_bins` :
    Bins per polarization.
";

%feature("docstring") DecayFitLinkedOutcome "
What a *linked* batch produced — one joint fit over many measurements.

Unlike an independent batch this has a single `objective`, because the rows were
fitted together against one shared parameter vector.
";

%feature("docstring") DecayFitLinkMap "
The link vector resolved into optimiser variables.

Built once per fit, before any objective evaluation. It answers the two
questions the optimiser keeps asking — how many variables are there, and where
does variable *v* write in the full parameter vector — without re-scanning the
link codes on every iteration.
";

%feature("docstring") DecayFitLinkMap::DecayFitLinkMap "
Resolve `constraints` over `n_slots` parameters.

Free slots take one variable each; every slot sharing a positive group id takes
one variable between them; fixed slots take none. Group ids need not be
contiguous or ordered — they are labels, not indices — so a caller can assign
them meaningfully without renumbering.
";

%feature("docstring") DecayFitLinkMap::n_variables "
Number of values the optimiser actually searches over.
";

%feature("docstring") DecayFitLinkMap::expand "
Write the variables into the full parameter vector.

Fixed slots are left untouched, so `x` must already hold their values.
";

%feature("docstring") DecayFitLinkMap::contract "
Read starting values for the variables out of a full parameter vector.
";

%feature("docstring") DecayFitLinkMap::bounds "
Hard box bounds per variable, taken from its prior's support.

A variable with no prior is unbounded. This is the only place bounds come from:
there is no separate bounds array, because a bound *is* a uniform prior.
";

%feature("docstring") DecayFitLinkMap::lnprior "
Sum of log prior densities over the variables, at full-vector `x`.
";

%feature("docstring") DecayFitLinkMap::prior_residuals "
Prior residuals of every variable, concatenated.

Appended to the data residuals so a least-squares optimiser minimises the
negative log-posterior rather than $\\chi^2$ alone.
";

%feature("docstring") DecayFitModel "
A fittable decay model.

Every method is `const`: the model holds no mutable state, so a single instance
is safe to share across threads and `fit_batch` copies only the problem.
Anything a model needs to precompute is derived in its constructor from the
setup and IRF it was built with.
";

%feature("docstring") DecayFitModel::name "
Registry key of this model, e.g. `\"fit23\"`.
";

%feature("docstring") DecayFitModel::n_parameters "
Length of the parameter vector for `problem`.

It takes the problem because arity is not always fixed: a multi-exponential
model's length follows the number of components, and a batched model's follows
the number of entries. Both are declared in the registry as arrays whose length
is read from a sibling setup value.
";

%feature("docstring") DecayFitModel::n_results "
Length of the result vector for `problem`, per `results_schema`.
";

%feature("docstring") DecayFitModel::evaluate "
Evaluate the model at `x`, filling `problem.model`.

Returns
-------
the objective (goodness) at `x` — the same quantity `fit` minimises, so a caller
can score parameters without fitting.

note: This scores the model *against the data*, and for models that profile
    their amplitude against the observed counts the returned curve is scaled to
    them — so on empty data it is identically zero. Use `model_curve` to obtain
    the shape itself.
";

%feature("docstring") DecayFitModel::model_curve "
The model curve at `x`, independent of any data.

`evaluate` cannot serve this purpose: several models profile their amplitude
against the observed counts, so evaluating against empty data returns zeros
rather than a shape. Simulating a decay, plotting a model before any measurement
exists, or generating test data all need the curve on its own.

Writes `n_channels * n_bins` values into `curve`. The normalisation is the
model's own — callers that need a particular photon budget should scale the
result themselves.

Returns
-------
false when the model cannot produce a data-free curve, leaving the caller to
fall back on `evaluate`.
";

%feature("docstring") DecayFitModel::fit "
Optimise `x` subject to `constraints`.

Parameters
----------
* `x` :
    In: starting values, full length `n_parameters`. Out: the optimum. Fixed
    slots are returned unchanged.
* `constraints` :
    Which slots are fixed, free or linked, and their priors.
* `problem` :
    The measurement; `problem.model` is left evaluated at the optimum.
* `results` :
    Optional buffer of `n_results` doubles, filled per `results_schema`.

Returns
-------
the objective at the optimum.
";

%feature("docstring") DecayFitModel::supports_lnprob "
Whether `lnprob` is implemented; advertised in the registry.
";

%feature("docstring") DecayFitModel::supports_gradient "
Whether `gradient` is implemented; advertised in the registry.
";

%feature("docstring") DecayFitModel::log_likelihood "
ln of the likelihood that belongs to `score`.

Parameters
----------
* `score` :
    what `evaluate` has just returned for `problem`, whose `model` it filled.

The default is for a model whose objective is $-2\\ln L$ or $\\chi^2$, as the
plugin interface asks for. The built-in models return a score per channel, and
each undoes that here.
";

%feature("docstring") DecayFitModel::lnprob "
Log posterior at `x:` log likelihood plus log prior, for a sampler.

The log likelihood is the natural logarithm of the probability of all counts in
the fitted channels, constants included, and not divided by the number of
channels: $\\sum_i c_i \\ln m_i - m_i - \\ln c_i!$ for the counts $c$ and the
model curve $m$. With the P+2S objective it is the probability of the sums P+2S,
with a least squares objective $-\\chi^2/2$. The soft-BIFL term is part of it if
it is on. The curvature at the maximum gives the errors of the parameters.

Returns
-------
minus infinity where the prior or the model excludes `x`.
";

%feature("docstring") DecayFitModel::gradient "
Gradient of the objective with respect to the free variables.

Returns
-------
false when the model has no analytic gradient, leaving the caller to fall back
on finite differences.
";

%feature("docstring") DecayFitNExp "
General bounded multi-exponential reconvolution by Poisson maximum likelihood.

The IRF and background arguments describe one shared temporal shape. Data may
contain one channel (data.size() == irf.size()) or Jordi VV+VH channels
(data.size() == 2*irf.size()). Jordi channels are pooled while optimizing the
shared lifetime shape. This is exactly equivalent to an independent two-channel
Poisson fit when each detector has its own profiled total count and both
detectors share the same normalized IRF/background shape. The returned Jordi
model retains those two independently profiled totals.

For fixed lifetimes set the corresponding lifetime_fixed entry to a nonzero
value. Free lifetimes are updated by deterministic coordinate-wise Brent
minimization. At every lifetime trial, nonnegative normalized exponential and
background amplitudes are profiled by EM.
";

%feature("docstring") DecayFitNExp::fit "
Fits a sum of exponential decays, convolved with the IRF, to a decay histogram
by Poisson maximum likelihood.

The amplitudes of the exponentials and of the background are fractions that add
up to 1. The lifetimes that are not fixed are searched between `options.tau_min`
and `options.tau_max`. With `options.tail_start` set the fit is a tail fit: the
decays start at that channel and are not convolved with the IRF.

Parameters
----------
* `data` :
    counts per channel: one decay with as many channels as `irf`, or the VV
    decay followed by the VH decay, twice as many (counts)
* `irf` :
    instrument response, one shape for all detectors (counts; any scale). An
    empty IRF raises an error
* `background` :
    shape of the background, as long as `irf`, or empty for none (counts; any
    scale)
* `initial_lifetimes` :
    start values of the lifetimes, at least one (in the unit of `options.dt`)
* `initial_amplitudes` :
    start value of the amplitude of every lifetime; the same length as
    `initial_lifetimes`
* `lifetime_fixed` :
    one entry per lifetime: not 0 holds the lifetime at its start value, which
    must then lie between `options.tau_min` and `options.tau_max`; 0 fits it
* `options` :
    bin width, period, fit range, limits and tolerances of the fit

Returns
-------
DecayFitNExpResult with the lifetimes, the amplitudes, the background amplitude,
the negative log likelihood, the photon count, the model in the layout of `data`
and whether the fit converged
";

%feature("docstring") DecayFitNExp::fit_buffers "
numpy-buffer overload of fit(): the language binding passes array buffers
directly (single copy each), avoiding the per-element Python list <->
std::vector marshalling that dominates a single small fit.

The `b`-prefixed parameter names are load-bearing for SWIG: earlier interface
files apply INPLACE typemaps to patterns like (double* data, int n_data) /
(double* irf, int n_irf), and reusing those names here would leave a stale
argout typemap attached in the R wrapper (referencing locals the IN_ARRAY
typemap does not declare).
";

%feature("docstring") DecayFitNExp::fit_fixed_lifetimes_buffers "
numpy-buffer overload of fit_fixed_lifetimes().
";

%feature("docstring") DecayFitNExp::fit_fixed_lifetimes "
Profile amplitudes by EM with every supplied lifetime held fixed. Fixed
lifetimes must lie within the configured tau bounds; out-of-range values are
rejected rather than silently clamped. This avoids constructing a mask at
language-binding call sites and guarantees that no coordinate-search work is
performed.
";

%feature("docstring") DecayFitNExp::fit_batch_flat "
Fit a row-major matrix without per-row model allocation in the returned value.
n_cols must equal irf.size() or 2*irf.size().

Each output row has width 4 + 2*n_exp and layout: [negative_log_likelihood,
background_amplitude, converged, outer_iterations, lifetime_0..lifetime_n-1,
amplitude_0..amplitude_n-1].

Rows are partitioned across native C++ workers for sufficiently large batches.
TTTRLIB_NUM_THREADS, OMP_NUM_THREADS, and TTTRLIB_USE_OPENMP use the same
meanings as the Fit23 batch surface; small batches stay serial to avoid worker
startup overhead.
";

%feature("docstring") DecayFitNExp::fit_batch_flat_buffers "
numpy-buffer overload: takes raw array pointers so Python can pass NumPy arrays
directly (zero-copy) instead of boxing every element through a std::vector
conversion. Output layout is the same as fit_batch_flat.
";

%feature("docstring") DecayFitNExpOptions "
Controls the bounded multi-exponential Poisson reconvolution fit.

Lifetimes use the same time unit as dt and period. A non-positive period selects
one histogram span (number of bins * dt). A histogram may be longer than the
period: when no photon was counted after the first period, as in files timed
from pulse to pulse, the bins there are left out of the fit and the model is
zero in them. The exponential amplitudes and the optional background amplitude
are constrained to the probability simplex by the EM variable-projection step.
";

%feature("docstring") DecayFitNExpResult "
Result of one profiled multi-exponential Poisson fit.
";

%feature("docstring") DecayFitOutcome "
What one fit produced.

Returned by value rather than written through output parameters: a `double&` or
`vector&` out-argument needs a typemap in every language binding, and gets one
wrong somewhere. A plain struct wraps identically in all of them.
";

%feature("docstring") DecayFitPrior "
Log-density of one scalar parameter, and the bounds it implies.

Subclasses supply `lnpdf`, `kind` and `to_json`; `mode`, `support` and
`residuals` have workable defaults that a distribution overrides when it has a
closed form (a Gaussian's residual is exactly $(x-\\mu)/\\sigma$, so it says so
rather than paying for the generic deviance square root).
";

%feature("docstring") DecayFitPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") DecayFitPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") DecayFitPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") DecayFitPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") DecayFitPrior::residuals "
Residual entries appended to the data residuals for MAP fitting.

The generic form is the signed deviance
$\\mathrm{sign}(x-\\theta^*)\\sqrt{-2[\\ln p(x) - \\ln p(\\theta^*)]}$. Outside
the support it returns one large but *finite* penalty rather than a NaN, so the
optimiser is pushed back toward the feasible region instead of losing its search
direction entirely.
";

%feature("docstring") DecayFitPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") DecayFitPrior::from_json "
Rebuild a prior from a `to_json()` / Python `get_state()` payload.
";

%feature("docstring") DecayFitPrior::kinds_table "
Gives the table that maps the name of a kind of prior to the function that
builds it.

`from_json` looks a prior up here by its key \"kind\". In Python the result is a
handle without functions; use `kinds()` for the names.

Returns
-------
the table of the library: uniform, normal, truncated_normal, half_normal,
lognormal, exponential, gamma, beta, product, callable, and the kinds added with
`register_kind`
";

%feature("docstring") DecayFitPrior::register_kind "
Adds a kind of prior, or replaces one with the same name.

After the call `from_json` builds priors with this \"kind\". The function is
made for C++ code: Python has no object to give as factory.

Parameters
----------
* `kind` :
    name of the kind; an empty name raises an error
* `factory` :
    function that builds the prior from its JSON state; an empty function raises
    an error
";

%feature("docstring") DecayFitPrior::kinds "
Gives the names of all kinds of prior that `from_json` can build.

Returns
-------
sorted names, in Python a tuple of str: the kinds of the library and the kinds
that plugins added. \"callable\" is in the list, but building it raises an
error: it stands for a Python function
";

%feature("docstring") DecayFitProblem "
The measurement a decay model is fitted to.

Layout is channel-major: channel `c`'s bin `i` lives at `c * n_bins + i`, for
`data`, `model` and (when they carry one entry per channel) `irf` and
`background`. A one-channel problem is simply `n_channels == 1`; the historical
two-channel \"Jordi\" arrangement (parallel followed by perpendicular) is
`n_channels == 2` and needs no special case.
";

%feature("docstring") DecayFitProblem::DecayFitProblem "
Build a problem and size `model` to match `data`.

Parameters
----------
* `n_channels` :
    Number of detection channels.
* `n_bins` :
    Number of micro-time bins per channel.
* `dt` :
    Width of one micro-time bin.
";

%feature("docstring") DecayFitProblem::total_size "
Total number of samples, `n_channels * n_bins`.
";

%feature("docstring") DecayFitProblem::irf_is_per_channel "
True when `irf` holds one response per channel rather than one shared.
";

%feature("docstring") DecayFitProblem::irf_of "
Start of channel `c`'s IRF, whether shared or per-channel.

Callers index the IRF through this rather than assuming a layout, so a model
works unchanged with a shared response and with per-detector ones.
";

%feature("docstring") DecayFitProblem::background_of "
Start of channel `c`'s background, whether shared or per-channel.
";

%feature("docstring") DecayFitProblem::start_bin "
First bin included in the objective, clamped into range.
";

%feature("docstring") DecayFitProblem::stop_bin "
One past the last bin included in the objective, clamped into range.
";

%feature("docstring") DecayFitProblem::validation_error "
Reason the problem cannot be fitted, or an empty string.

Checked before any model touches the arrays. The failure this exists to prevent
is real and was hit before: growing `data` to a longer decay while
`irf`/`background` kept their original length made the objective read past the
end of them and crash. Every language binding reaches native code through the
same entry point, so validating once here fails safely everywhere rather than
segfaulting in whichever binding got there first.
";

%feature("docstring") DecayFitProblem::is_valid "
True when the arrays are sized consistently enough to fit.
";

%feature("docstring") DecayFitProblem::require_valid "
Throw `std::invalid_argument` describing the first inconsistency.
";

%feature("docstring") DecayFitProblem::reset_model "
Size `model` to `data` and zero it.
";

%feature("docstring") DecayFitProblem::set_data "
Replace the data with a new decay of the same shape.

Rejects a length change rather than resizing, because a decay of a different
length needs an IRF of that length too — silently accepting one is how the out-
of-bounds read above used to happen.
";

%feature("docstring") DecayFitProblem::to_json "
Describe the problem (not its arrays) as JSON, for provenance records.
";

%feature("docstring") DecayFitProblem::from_json "
Restore the scalar fields written by `to_json`.
";

%feature("docstring") DecayFitProblem::str "
Gives one line of text that describes the problem.

Returns
-------
for example \"DecayFitProblem: 2 x 16 bins, dt = 0.5, fit [0, 16), 0
pattern(s)\": channels x bins, bin width, first bin of the fit range and the bin
after its last one, number of patterns
";

%feature("docstring") DecayPhasor "
Utility class for computing phasor values in decay analysis.

**Error contract.** Two failure modes are deliberately distinguished:

*   *Too few photons* is a property of the data, not a mistake. The
    `compute_phasor*` functions return the sentinel `{-1, -1}`, as they always
    have.
*   *Invalid arguments* are programmer error and throw `std::invalid_argument`
    (surfaced as `ValueError` in Python). Previously several of these returned
    `nan` or read out of bounds instead.

**The IRF phasor must be non-degenerate.** The correction divides by $g_{irf}^2
+ s_{irf}^2$, so `(0, 0)` is not \"no IRF\" — it is a division by zero that used
to yield a silent `nan`. The identity, meaning an ideal delta-function
instrument response, is **`(1, 0)`**, which is the default.
";

%feature("docstring") DecayPhasor::compute_phasor "
Compute the phasor (g, s) for a selection of microtimes.

This function computes the phasor (g, s) for a set of microtimes that are
selected using a second vector of indices. The indices specify which elements of
the microtimes vector are used to compute the phasor.

Parameters
----------
* `microtimes` :
    Vector of microtimes.
* `n_microtimes` :
    Number of elements in the microtimes vector.
* `frequency` :
    The frequency of the phasor.
* `minimum_number_of_photons` :
    Minimum number of photons.
* `g_irf` :
    G-value of instrument response phasor.
* `s_irf` :
    S-value of instrument response phasor.
* `idxs` :
    Vector of selected indices. Every index must be within `[0, n_microtimes)`;
    an out-of-range index throws rather than reading out of bounds.

Returns
-------
Vector of length 2: first element g-value, second element s-value, or `{-1, -1}`
when the selection holds too few photons.

Exceptions
----------
* `std::invalid_argument` :
    on a degenerate or non-finite IRF phasor, a non-finite or non-positive
    frequency, a negative count, a null `microtimes` with `n_microtimes > 0`, or
    an out-of-range index.
";

%feature("docstring") DecayPhasor::compute_phasor_bincounts "
Compute the phasor (g, s) for a histogram/bincounts of microtimes.

This function computes the phasor (g, s) for bincounted microtimes.

Parameters
----------
* `bincounts` :
    Vector of bincounts.
* `frequency` :
    The frequency of the phasor.
* `minimum_number_of_photons` :
    Minimum number of photons.
* `g_irf` :
    G-value of instrument response phasor.
* `s_irf` :
    S-value of instrument response phasor. Together with `g_irf` this must not
    be `(0, 0)`; the identity is `(1, 0)`.

Returns
-------
Vector of length 2: first element g-value, second element s-value, or `{-1, -1}`
when the histogram holds too few photons.

Exceptions
----------
* `std::invalid_argument` :
    on a degenerate or non-finite IRF phasor, or a non-finite or non-positive
    frequency.

note: Negative bin counts are permitted — a background-subtracted decay
    legitimately has them — but the *total* must exceed
    `minimum_number_of_photons` and be positive, or the sentinel is returned.
";

%feature("docstring") DecayPhasor::compute_phasor_bincounts_batch "
The phasor of every row of a (n_decays x n_bins) histogram stack in one call --
`compute_phasor_bincounts` for each row, with the cos/sin table shared and the
rows in parallel.

Same arithmetic as the per-decay method, digit for digit (the table holds the
same `cos(mt * factor)` values that method computes on the fly), so a pixel map
computed here equals the per-pixel loop. One call for a stack is the granularity
rule of `okf/bindings/marshalling-cost.md`; the per-decay method costs more in
the binding than in the arithmetic.

Parameters
----------
* `bincounts2d` :
    row-major (n_decays x n_bins) counts
* `output` :
    allocated (n_decays x 2) array of (g, s), the sentinel `(-1, -1)` for rows
    with too few photons
";

%feature("docstring") DecayPhasor::g "
Calculate g-value for a given set of phasor parameters.

Reference:
https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0194578.s001

Parameters
----------
* `g_irf` :
    G-value of instrument response phasor.
* `s_irf` :
    S-value of instrument response phasor.
* `g_exp` :
    Experimental g-value.
* `s_exp` :
    Experimental s-value.

Returns
-------
Computed g-value.

Exceptions
----------
* `std::invalid_argument` :
    if the IRF phasor is degenerate or non-finite. `(0, 0)` is not \"no IRF\";
    the identity is `(1, 0)`.
";

%feature("docstring") DecayPhasor::s "
Calculate s-value for a given set of phasor parameters.

Reference:
https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0194578.s001

Parameters
----------
* `g_irf` :
    G-value of instrument response phasor.
* `s_irf` :
    S-value of instrument response phasor.
* `g_exp` :
    Experimental g-value.
* `s_exp` :
    Experimental s-value.

Returns
-------
Computed s-value.

Exceptions
----------
* `std::invalid_argument` :
    if the IRF phasor is degenerate or non-finite. `(0, 0)` is not \"no IRF\";
    the identity is `(1, 0)`.
";

%feature("docstring") pto::DefaultInitAllocator "
An allocator whose vectors do not zero what they are about to overwrite.

`std::vector<T>::resize` value-initialises, so growing a buffer for a reader
that is about to write every element writes it twice: once with zeros and once
with the data. On a 28-million-event file that is 458 MB of pointless stores,
and it is exactly what the malloc this replaced did not do.

Only reachable through Column::resize_uninitialized, which says what it does.
Column::resize still zeroes, because a general table should.
";

%feature("docstring") tttrlib::cli::DetectorDef "
One named detector inside a setup.
";

%feature("docstring") tttrlib::cli::DetectorSetup "
One named setup: a set of detectors plus optional PIE windows.
";

%feature("docstring") tttrlib::cli::DetectorSetup::window "
The window of this name, or null.
";

%feature("docstring") tttrlib::cli::DetectorSetup::set_window "
Set the range of a named window, appending it in file order if new.
";

%feature("docstring") tttrlib::cli::DetectorSetup::all_channels "
Union of all configured routing channels, sorted, unique.
";

%feature("docstring") tttrlib::cli::DetectorSetup::parallel_channels "
A detector's parallel channels — `chs[::2]`, chiSurf's interleave.

Getting this backwards inverts every anisotropy computed from the file without
changing a single photon count, so it is written down once here rather than re-
derived at each call site.
";

%feature("docstring") tttrlib::cli::DetectorSetup::perpendicular_channels "
A detector's perpendicular channels — `chs[1::2]`.
";

%feature("docstring") tttrlib::cli::DetectorSetups "
Everything one detector_setups.json holds.
";

%feature("docstring") tttrlib::cli::DetectorSetups::default_setup "
The setup to use when the user gave no --setup-name: last_used, else the first
in the file, else nullptr.
";

%feature("docstring") tttrlib::DimensionOutliers "
Per-dimension outliers, found before any scaling.

Per declared dimension: `n_range` bursts outside the physical range, `n_fence`
further bursts outside the robust fence [lo, hi] (NaN when no fence applies).
`outlier` is 1 for a burst flagged in any dimension.
";

%feature("docstring") tttrlib::DistanceResult "
Distance R = R0 (1/E - 1)^(1/6) and its error.

sigma_R/R = sqrt((sigma_R0/R0)^2 + (sigma_E/(6 E (1-E)))^2). Both are NaN
outside 0 < E < 1. Without `sigma_efficiency` only the R0 term counts.
";

%feature("docstring") tttrlib::Dual::Dual "
Explicit: a constant enters the computation with a zero derivative, and `T(0.5)`
in a templated objective should be visibly a conversion.
";

%feature("docstring") tttrlib::Dual::variable "
Seed for parameter j of a gradient computation.
";

%feature("docstring") tttrlib::DualGradTraits "
How to make a zero derivative for a given carrier.

`GradVec<N>(0.0)` broadcasts, and so does `double(0.0)`, which covers both
carriers the library uses. Carriers that reject a scalar constructor --
`Eigen::Array<double, N, 1>` reads it as a size -- specialize this;
benchmarks/bench_gradvec.cpp does exactly that to keep measuring against Eigen
without the library depending on it.
";

%feature("docstring") tttrlib::EfficiencyUncertainty "
Calibration uncertainty of the efficiency, per element.

With E = F_da/(F_da + gamma F_dd): d_gamma = |E(1-E)/gamma| sigma_gamma, d_alpha
= |(1-E)^2/gamma| sigma_alpha, d_delta = |(1-E)^2 F_aa/(gamma F_dd)| sigma_delta
(0 where F_dd = 0 or without F_aa). `systematic` is their quadrature sum,
`total` adds `statistical` in quadrature.
";

%feature("docstring") pto::Element "
One element of the file as File::elements reports it.
";

%feature("docstring") pto::Encoding "
An object encoding split at its codec suffix.

`\"dstore+zstd\"` is a `.dstore` payload compressed with zstd;
`\"f32.col+brotli\"` a column of float32 under brotli; `\"row16+zstd+delta\"`
rows that were delta-coded by the application and then compressed with zstd. The
part before the first `+` says what the bytes are, the word after it names the
codec, and anything after that is the application's own transform, applied
before the codec and undone by the application after it -- the container knows
the codec and nothing else. An encoding with no `+` has an empty `codec`.
";

%feature("docstring") tttrlib::EsResult "
Per-burst efficiency, stoichiometry and sensitised emission.

`E`, `S` and `fc` have one entry per burst. `S` is empty and `has_s` is false
when no acceptor-excitation channel was given. `fc` is the corrected sensitised
emission F_da (empty for `apparent_es`).
";

%feature("docstring") ExponentialPrior "
Exponential on $x \\ge loc$ — a decaying preference for small values.
";

%feature("docstring") ExponentialPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") ExponentialPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") ExponentialPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") ExponentialPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") ExponentialPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") pto::ExprColumn "
One input column, as a pointer and a type.

The engine reads the caller's memory in place; nothing is copied into it and
nothing is widened ahead of time. A column whose is_vector is false is a single
value at data that broadcasts over every row, which is how a fit parameter
enters an equation without becoming an array.
";

%feature("docstring") pto::ExpressionEngine "
An expression compiled to a block-vectorised program.

Compile once, evaluate many times. The compiled form carries no per-call state,
so the same engine may be evaluated over different row counts and different
buffers without reparsing. Scratch buffers are kept between calls -- allocating
the block stack per call was measured to be most of the cost for the few-
hundred-point curves a fit evaluates -- which makes one engine instance **not**
safe to evaluate from two threads at once.

See also: DataStore::select_expression, which is this engine's first caller.
";

%feature("docstring") pto::ExpressionEngine::compile "
Compile an expression, or report that this evaluator cannot.

Parameters
----------
* `expression` :
    the expression, in the Python spelling a query is written in

Returns
-------
true when a program was produced; false when the expression is malformed, names
a function this evaluator does not implement, or nests deeper than the block
stack allows. Nothing is thrown: a caller that has a fallback wants an answer,
not an exception.

On false the engine is left empty, and ready answers false.
";

%feature("docstring") pto::ExpressionEngine::expression "
The expression as it was handed to compile.
";

%feature("docstring") pto::ExpressionEngine::variables "
The free names of the expression, in first-appearance order.

These are the columns compute_mask and compute_values expect, in the order they
expect them. Names the engine resolves itself -- `pi`, `e`, and every function
it implements -- are not among them.
";

%feature("docstring") pto::ExpressionEngine::ready "
Whether a program is compiled and can be evaluated.
";

%feature("docstring") pto::ExpressionEngine::program_size "
How many instructions the compiled program holds. For tests that pin what the
folder and the subexpression pass actually did.
";

%feature("docstring") pto::ExpressionEngine::cache_slots "
How many block-sized slots the shared-subexpression cache asked for.
";

%feature("docstring") pto::ExpressionEngine::compute_mask "
Evaluate as a gate, writing one bit per row.

Parameters
----------
* `columns` :
    one per name in variables, in that order
* `n_rows` :
    how many rows to evaluate
* `words` :
    destination, `(n_rows + 63) / 64` words, bit *i* of word *i/64* being row
    *i*. Every word written is overwritten whole, and bits past `n_rows` in the
    final word are cleared.

The answer to a gate is a bit, and returning it as an array of doubles costs
eight bytes a row to say one. The block loop already carries its booleans as one
byte per row, so only the block's closing store differs from compute_values: the
bytes are packed into words as the block finishes, and no full-length
intermediate exists at any point.

A result that is not already boolean -- `\"g\"`, or `\"g*2\"` -- is taken as
true where it is not zero, which is numpy's cast to bool.

Exceptions
----------
* `std::domain_error` :
    if no program is compiled, or if `columns` is not one per variable.
";

%feature("docstring") pto::ExpressionEngine::compute_values "
Evaluate as a curve, writing one double per row.

Parameters
----------
* `columns` :
    one per name in variables, in that order
* `n_rows` :
    how many rows to evaluate
* `out` :
    destination, `n_rows` doubles

The arithmetic itself is done in whatever type the columns are -- float32
columns are evaluated in float32 -- and only the result is written as a double.

Exceptions
----------
* `std::domain_error` :
    if no program is compiled, or if `columns` is not one per variable.
";

%feature("docstring") pto::ExpressionEngine::normalise "
Rewrite the Python and pandas spellings into the engine's own.

`**` becomes `^`, and `&`, `|`, `~` become `and`, `or`, `not`. Exposed because a
caller with a second evaluator behind this one has to hand it the same string,
and the two must not drift.

Parameters
----------
* `s` :
    the expression as the user wrote it

Returns
-------
the same expression in the engine's spelling
";

%feature("docstring") pto::ExpressionEngine::free_variables "
The free names of an already-normalised expression.

Parameters
----------
* `s` :
    an expression, after normalise

Returns
-------
the names, deduplicated, in first-appearance order

Exposed for the same reason as normalise: a caller that resolves columns before
compiling needs exactly this list.
";

%feature("docstring") pto::File "
A PTO file, open for reading or for writing.

Everything except payload bytes is held in memory, which is a few kilobytes for
any realistic file, so listing objects and reading tags costs one open. Payloads
are read on demand and are never held.

What the last commit published stays in the file until the next one: closing
without a commit, or dying, leaves that state. The exception is a payload update
replaces in its place. Nothing here waits for the disk, so a loss of power is
not covered.
";

%feature("docstring") pto::File::detail::PtoStoreStream "
pto::File::PtoStoreStream
";

%feature("docstring") pto::File::create "
Create an empty container, replacing anything already at `filename`.

Takes the writer lock (see open) *before* truncating, so being refused cannot
destroy a container someone else is writing.

Parameters
----------
* `banner` :
    text written into the container's banner element, for whoever opens the file
    with no reader at hand. kDefaultBanner says how to decode the framing; an
    application passes its own to add where a reader is found. Empty writes no
    banner.
* `max_objects` :
    how many objects the index must be able to hold. Both indexes are reserved
    at creation and can never grow, so a file that needs more fails to commit
    and has to be compacted. The default reserve (8 KiB) holds a few hundred;
    asking for fewer never shrinks it. compact sizes the copy for twice as many
    objects as the original has.
";

%feature("docstring") pto::File::open "
Open an existing one.

Parameters
----------
* `writable` :
    false opens it read-only.

par: One writer at a time
    A writable open takes an exclusive advisory lock on the file and returns
    false at once -- never blocking -- if another process or another `File`
    already holds it; error then says it is open for writing elsewhere. Two
    writers each carry their own slot table, freelist and generation counter, so
    concurrent writers would corrupt each other's state.

par: Reading while another process writes
    A read-only open takes no lock and returns one committed state: it reads
    again if a commit came in between, and fails after five seconds of commits
    without a pause. Payloads are read later, from the positions of that state,
    whose space a later commit may use again; open again to see the newer one.

The lock lives on the descriptor: close drops it, so does a failed open, and so
does the process ending, however it ends.
";

%feature("docstring") pto::File::open_address "
Open the container an address names and find its member.

`address` is `<path>[/<member>...]` (split_address); the container is opened as
open would, and the member resolved with resolve_member into `target` when one
is given.

Returns
-------
false, with error saying why, when no prefix of the address is an existing file,
the container does not open, or the member names no object in it.
";

%feature("docstring") pto::File::mode "
How this container is currently open.

See also: Mode
";

%feature("docstring") pto::File::error "
Why the last call returned false, or empty.
";

%feature("docstring") pto::File::banner "
The banner text near the head of the file, or \"\" if it has none. compact
carries it over; create takes it as a parameter.
";

%feature("docstring") pto::File::uuid "
16 random bytes, identifying this file across copies and renames.
";

%feature("docstring") pto::File::generation "
Which commit this is. Rises by one each time; 0 for a file never committed.
";

%feature("docstring") pto::File::doctype_version "
The `DocTypeVersion` the EBML header declares. This writer writes 2.
";

%feature("docstring") pto::File::objects "
Every object, **in the order they were written**.

The order is part of the contract, not an accident of the container layout: a
name is a label rather than an identity, so re-running an analysis with a
changed setting writes a second object with the same `(kind, name)` and the
older one deliberately stays reachable. Write order is then the only thing that
says which is which, and every reader needs it to mean the same thing -- see
find and find_all.
";

%feature("docstring") pto::File::object "
Exceptions
----------
* `std::invalid_argument` :
    if there is no such object.
";

%feature("docstring") pto::File::find "
The **most recently written** object with this name, or 0.

Names are labels, not identities: a container may hold several objects with one
name, and this resolves the tie the way a caller asking for \"the\" object
almost always means -- the newest, which is the result of the latest run.

note: This returned the *oldest* match before 2026-08-11, which silently handed
    back the stalest analysis in the container to whoever used the most obvious
    call. Use find_all to see every one, and objects for the full write order.
";

%feature("docstring") pto::File::find_all "
Every object with this name, oldest first, empty if none.

What find hides. A reader that wants to compare runs, or to notice that there is
more than one, asks here rather than re-deriving \"newest wins\" from objects --
which is how two readers come to disagree about which result a container is
showing.
";

%feature("docstring") pto::File::add "
Add an object, and return its UID.

Parameters
----------
* `reserve` :
    bytes to leave after the payload so a later update can grow into it without
    the object moving. Costs nothing but disk.

Returns
-------
0 on failure; see error.
";

%feature("docstring") pto::File::update "
Replace an object's payload, keeping its UID.

Rewrites in place when the new payload fits the room the old one had, which is
the point of the whole format: nothing else in the file moves, whatever else is
in it. When it does not fit, the object is written elsewhere and the old space
becomes free at the next commit -- the UID survives, the offset does not. In
place there is no way back: the old payload is gone at once, and an interrupted
write leaves parts of both. An object whose header crosses a block of 4096
octets is written elsewhere too; only tight files and files of versions up to
0.4.0 have such objects.
";

%feature("docstring") pto::File::remove "
Drop an object. Tags targeting it are left alone, because an application may
want to remember that something was there.
";

%feature("docstring") pto::File::add_file "
Add an object whose payload is a file on disk.

The mirror image of extract, and the way in for something too big to hold: add
takes a pointer and a length, so embedding a four-gigabyte instrument file
through it means having four gigabytes in hand first -- in Python, a `bytes`
object the size of the file.

This is not a second code path. add already writes the header and then streams
the payload after it; this sizes the payload with a stat and replaces that one
write with a block loop. Same header, same slot bookkeeping, same bytes on disk.

Returns
-------
0 if the path is missing or unreadable, or on a write failure; see error.
";

%feature("docstring") pto::File::attach "
Bundle a file on disk, letting the file say what it is.

add_file with pto_classify_path in front of it: the caller hands over a path and
gets an object whose kind, encoding and media type come from the file itself,
named after it. The difference is who decides -- `add_file` is for a caller that
knows what it embedded, this is for one that has a directory of files and wants
them carried.

Every argument after the path overrides what was inferred, so a caller that
knows better about one field does not lose the other two.

Parameters
----------
* `name` :
    what the object is called, and what disassemble writes it back out as.
    Defaults to the filename without its directory.

Returns
-------
0 if the path is missing or unreadable; see error.
";

%feature("docstring") pto::File::add_coded "
Add an object compressed with a registered codec.

The object's encoding becomes `inner_encoding + \"+\" + codec` -- see
split_encoding -- and its decoded size is recorded, so read hands the original
bytes back and a listing can say how big they are.

Parameters
----------
* `level` :
    the codec's level, -1 for its default.

Returns
-------
the uid, or 0 if the codec is not registered or failed; see error.
";

%feature("docstring") pto::File::update_coded "
See also: update, for an object added with add_coded: the new payload is
    compressed with the object's own codec, in place where it fits.
";

%feature("docstring") pto::File::read "
The payload, decoded.

An object whose encoding carries a codec suffix comes back decompressed, as the
bytes it was added with; every other object comes back as stored. read_stored is
the bytes on disk either way.

Exceptions
----------
* `std::runtime_error` :
    if there is no such object, or its codec is not registered -- the message
    names the codec.
";

%feature("docstring") pto::File::read "
`n` bytes of a payload, starting `at` bytes into it.

The binding-facing half of read_at: a caller pages through a payload at whatever
granularity suits, instead of materialising all of it to look at part of it.
Reads short at the end of the payload rather than throwing, like a file read
does. Pages the bytes as stored: a compressed object is paged compressed, since
a window of a compressed stream has no meaning on its own -- read decodes it
whole.

Exceptions
----------
* `std::runtime_error` :
    if there is no such object.
";

%feature("docstring") pto::File::read_stored "
The payload exactly as stored, compressed or not.

Exceptions
----------
* `std::runtime_error` :
    if there is no such object.
";

%feature("docstring") pto::File::read_at "
`n` bytes of a payload into a caller's buffer, no copy in between.

Returns
-------
how many bytes were actually read -- short at the end of the payload, and 0 for
an object that is not there.
";

%feature("docstring") pto::File::stream "
Hand a payload to a sink in blocks, never holding it whole.

The way to stream an object somewhere that is not a file -- a socket, a hash, a
decoder. extract is this with a file-writing sink, which is what it already was
internally.

Parameters
----------
* `sink` :
    called with each block in order; returning false stops the copy and makes
    this return false.
";

%feature("docstring") pto::File::stream_stored "
See also: stream, for the bytes as stored: a coded payload arrives compressed.
";

%feature("docstring") pto::File::extract "
Write an object's payload out as a file of its own.

The way back out of the container: a measurement is saved as one `.pto` holding
the original instrument file and everything computed from it, and this is how
the instrument file becomes a `.ptu` again for something that only reads those.

Copied in blocks, so the payload is never held whole -- extracting an eight-
gigabyte stream costs eight gigabytes of disk and a few kilobytes of memory.

Returns
-------
false if there is no such object, or the file could not be written; see error.
";

%feature("docstring") pto::File::disassemble "
Take the container apart: every object out into a directory.

The way back to separate files. A measurement saved as one `.pto` holding the
instrument file and everything computed from it becomes a `.ptu` and a table
again, for tools that read only those.

Sidecars land beside what they belong to, under their own names, which is what a
Becker & Hickl `.spc` needs: its reader looks for the `.set` next to it on disk,
and would otherwise silently read half a header.

Each object is named by its PtoObject::name, or by its UID when it has none --
and when two share a name, the later ones get the UID as well, because a name is
a label and nothing stops two objects having the same one.

A name is a relative path and is checked against pto_object_names before
**anything** is written: one object that would land outside `directory` fails
the whole call, so a caller who sees the failure does not also have half a
directory. This is the check that stands between a container somebody else wrote
and the filesystem.

Parameters
----------
* `on_written` :
    called with each path as it is written, for a caller that wants to report
    progress. Optional -- and the reason this exists: the CLI used to replicate
    the naming and the loop to get its progress ticks, which is how it came to
    be missing the check above. A second implementation is a second place to
    fix.

Returns
-------
the paths written, in object order. Empty if nothing could be; see error for
why.
";

%feature("docstring") pto::File::tags_for "
Tags whose target is `uid`. Pass 0 for the tags describing the file.
";

%feature("docstring") pto::File::add_tag "
Append a tag. A tag identical in every field to one already present is not
appended again: re-describing an object must not make the container claim the
same fact twice (a parent edge re-written on every re-run once accumulated one
copy per analysis).
";

%feature("docstring") pto::File::set_tag "
State a fact, replacing what was stated before.

Removes every tag with the same `(target, name, index)`, then appends `tag`.
This is \"the row grain IS x\" as against add_tag's \"x is
also true\" — the difference between the two is exactly the difference between a
scalar tag and an edge, and callers re-running an analysis want this one for
everything scalar. Tags describing other objects and other names are untouched.
";

%feature("docstring") pto::File::clear_tags "
Remove every tag with this `target` and `name`, any index.
";

%feature("docstring") pto::File::commit "
Publish the current directory in the alternate generation index.

Writes the index that is not currently live, with a higher generation and a
correct checksum, and then frees what only the one before named. Until that
index is written the file is in the state before. Flushing is not a durability
barrier: a loss of power is not covered.
";

%feature("docstring") pto::File::cues "
The cue table for an object, ascending by event. Empty when it has none.
";

%feature("docstring") pto::File::clear_cues "
Drop an object's cues. They are also dropped when the object is removed or its
payload replaced, because a cue into bytes that changed is worse than no cue at
all.
";

%feature("docstring") pto::File::set_cues "
Replace an object's cue table wholesale.

What a caller that indexed the payload itself hands back -- the container knows
nothing about what an \"event\" is, so building a cue table is the application's
job (a photon library walks its records to do it) and storing one is this.
Written on the next commit.
";

%feature("docstring") pto::File::flush "
Push buffered writes to the operating system, so a second handle on
File::filename sees what this one wrote.
";

%feature("docstring") pto::File::ebml_offset "
Where the EBML header begins: 0 for a plain container, more for an executable
bundle that carries a stub in front of it.
";

%feature("docstring") pto::File::elements "
Every element in the file, in order, with its depth.

The framing only -- no payload is read -- so this is what a `tree` command or an
inspector shows, and what verify walks.
";

%feature("docstring") pto::File::verify "
Check the file against the format, without trusting this reader.

Every element header must decode, no element may reach past its parent, a
master's children must fill it exactly, the Segment must end at the end of the
file, each index's CRC-32 must verify, and payloads should start on an 8-octet
boundary (a warning, or an error when `strict_alignment`). What `pto verify`
prints; empty means clean.
";

%feature("docstring") pto::File::classify "
What a path would become inside this container.

See also: attach

The default is classify_by_extension: a table of names, and `attachment`/`raw`
for anything it does not know. An application that can recognise a file by its
bytes -- a photon library with format sniffers -- overrides this, and attach and
pto_bundle_files then pick its answer up.
";

%feature("docstring") pto::File::external_payload_path "
Where an object of size zero keeps its payload, if anywhere.

A container may carry an object as a *reference* to a file beside it rather than
as bytes inside it; how that reference is recorded is an application's
vocabulary, not the container's. stream and extract ask here when an object has
no bytes of its own. The default knows no such convention and returns the empty
string.
";

%feature("docstring") pto::File::add_link "
Add an object whose payload stays in a file outside the container.

The target's path is recorded relative to the container's directory (absolute
when it is on another volume), with its size, its SHA-256 (read once, in blocks)
and its modification time; see kPtoLinkPath. stream, extract, read and
File::open_address then read the target as if it were inside. Kind, encoding and
media type are inferred like attach when left empty; `name` defaults to the
target's file name.

Returns
-------
the uid, or 0 if the target is missing or unreadable; see error.
";

%feature("docstring") pto::File::add_uri_link "
Add a link whose target is a URI (is_link_uri).

ptolib cannot hash a remote object, so the caller supplies its size and SHA-256
(lowercase hex); reads then go through the scheme's resolver
(register_link_resolver) and are checked against them. `name` defaults to the
last segment of the URI's path; kind and encoding to \"attachment\" and \"raw\"
when left empty.

Returns
-------
the uid, or 0 if `uri` is not a URI or `sha256` is not 64 hex digits.
";

%feature("docstring") pto::File::is_link "
Whether `uid` is a link (kPtoLinkPath).
";

%feature("docstring") pto::File::is_packed "
Whether `uid` is a packed link (pack), whose record unpack restores.
";

%feature("docstring") pto::File::link "
What a link records.

Exceptions
----------
* `std::invalid_argument` :
    if `uid` is not a link.
";

%feature("docstring") pto::File::resolve_link "
The file a link reads, checked by size.

Looks at the recorded path (from the container's directory when it is relative),
then for a file of the same name beside the container. The file found must have
the recorded size -- never a silently different file; the hash is compared only
by verify_links.

Returns
-------
the path, or empty with `why` filled when given.
";

%feature("docstring") pto::File::verify_links "
Check every link: ok, missing, size changed, hash changed.

Parameters
----------
* `hash` :
    false checks presence and size only (no file is read).
";

%feature("docstring") pto::File::relink "
Point a link at a new target -- a moved or renamed original.

The new file must have the recorded size and SHA-256; a mismatch is refused (see
error) unless `force`, which records the new file's size, hash and modification
time instead. `path` may be a URI: it is fetched through its scheme's resolver
and checked the same way, and the link then targets the URI. Switching from a
URI to a file keeps the URI as the link's fallback (`pto.link.uri`).
";

%feature("docstring") pto::File::find_link_candidates "
Files under `root` that may be a link's moved target.

Walks `root` recursively (unreadable folders are skipped) for files whose name
is the target's file name (for a URI target, the last segment of its path),
those with the recorded size first. Nothing is hashed: confirm a candidate with
relink, which checks the hash.
";

%feature("docstring") pto::File::pack "
Replace a link by its target's bytes, streamed into the container.

The target must resolve and match its recorded SHA-256. The uid stays; the link
record moves to `pto.packed.*` so unpack can restore it.
";

%feature("docstring") pto::File::pack_all "
pack every link. False at the first that fails; see error.
";

%feature("docstring") pto::File::unpack "
Write a packed object's bytes back out and make it a link again.

Parameters
----------
* `to` :
    where to write; empty uses the recorded path (relative to the container's
    directory). An existing file there must be the same bytes (size and
    SHA-256), and is then kept rather than rewritten. A link packed from a URI
    target needs an explicit `to`; the URI is kept as the restored link's
    fallback.
";

%feature("docstring") pto::File::free_extents "
The free space in the file. For tests, and for deciding whether a file has
accumulated enough holes to be worth compacting.
";

%feature("docstring") pto::File::compact "
Copy the live objects to a new file, dropping the free space.

The only way space comes back — the same bargain HDF5 makes with `h5repack`.
UIDs are preserved and offsets are not, so nothing but the index may hold an
offset. Tags, annotations and cues come across: a cue addresses a byte offset
*into* a payload, and this moves payloads without changing a byte inside one.

Payloads are streamed, never held, so compacting an eight-gigabyte container
costs a megabyte of memory.

The two knobs are the trade between a small file and a file that stays small.
Neither is right for everyone, which is why neither is the only behaviour:

Parameters
----------
* `tight` :
    drop the padding that puts each payload on an 8-byte boundary as well, so
    the result carries no reclaimable `Void` at all. The file is as small as the
    format allows and its payloads can no longer be mapped and used in place.
    For an archive or a copy that is about to be sent somewhere; alignment is a
    SHOULD, so the result is still conformant.

See also: pto_align.

Parameters
----------
* `reserve` :
    room to leave after every object, as a fraction of its payload — 0.25 gives
    a 4 MiB table a megabyte to grow into. The opposite trade: a bigger file
    that absorbs the next few updates without relocating anything, which is what
    a container being edited wants. Default 0, which is what a container being
    archived wants.

The default is neither: holes gone, payloads aligned, nothing reserved.
";

%feature("docstring") tttrlib::FileFormat "
One file format tttrlib can read and/or write.

`container_type` is the integer that has always identified this format. Built-in
formats own 0-999 permanently: those integers are baked into tests and into user
code that stored them. Anything registered from a plugin is allocated 1000 and
up, in load order, and is therefore session-local -- for a plugin the *name* is
the stable identifier, and `stable` says so.
";

%feature("docstring") tttrlib::FileFormat::accepts_record_type "
True if this format accepts `record_type`.
";

%feature("docstring") tttrlib::FileFormat::has_extension "
True if `extension` (lowercase, no dot) is one of ours.
";

%feature("docstring") tttrlib::FileFormat::write_extension "
The extension to write with; see canonical_extension.
";

%feature("docstring") FitRange "
The channels `first` to `last - 1` of every detection channel.
";

%feature("docstring") FitRange::per_fitted_channel "
What a score per channel of the whole axis is to be multiplied with.
";

%feature("docstring") tttrlib::io::FlimLabsData "
One decoded FLIM LABS time-tagger file.

The four per-event arrays are tttrlib's, so this drops into the same model as
every other container. The fields after them describe what the numbers in those
arrays mean, which for this format is not something a later reader of the file
could work out; see Times are floats, and tttrlib's are not.
";

%feature("docstring") tttrlib::FretFactors "
The correction factors, backgrounds and Förster radius of one two-colour
calibration.

Defaults are the uncorrected calibration: gamma = beta = 1, alpha = delta = 0,
no background, and R0 = 52 Å.
";

%feature("docstring") tttrlib::FretPopulation "
Summary of one population: mean E (nanmean), its standard error (nanstd /
sqrt(n)), the mean per-burst systematic error, their quadrature sum `sigma_E`,
mean S, and the distance of the mean E with its error. With lifetimes: the mean
finite tau_f and, with a line, E_line(tau_f) and deviation = E - E_line.
";

%feature("docstring") GammaPrior "
Gamma with shape `alpha` and **rate** `beta`, shifted by `loc`.
";

%feature("docstring") GammaPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") GammaPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") GammaPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") GammaPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") GammaPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::GopichSzabo "
Gopich-Szabo photon-by-photon likelihood engine.

Precompute the spectral decomposition of the rate matrix once, then score many
bursts cheaply. The per-burst cost is O(n_photons * n_states^2).
";

%feature("docstring") tttrlib::GopichSzabo::set_scheme "
Set the kinetic scheme. rate_matrix is column-major (n*n), emission is row-major
(n_states * n_colors). Returns false if the rate matrix is too degenerate to
diagonalise.
";

%feature("docstring") tttrlib::GopichSzabo::log_likelihood "
Total log-likelihood of all bursts.

Parameters
----------
* `times` :
    flat photon arrival times in seconds (all bursts concatenated)
* `colors` :
    flat photon colour indices in [0, n_colors)
* `offsets` :
    burst boundaries: burst b is [offsets[b], offsets[b+1])

Returns
-------
summed log-likelihood, or -HUGE_VAL if any burst is impossible
";

%feature("docstring") tttrlib::GopichSzabo::viterbi "
Viterbi decoding of a single burst.

Parameters
----------
* `times` :
    photon arrival times for one burst
* `colors` :
    photon colours for one burst

Returns
-------
most likely state per photon
";

%feature("docstring") tttrlib::GopichSzabo::viterbi "
Viterbi decoding of many bursts, each decoded independently.

The overload without `offsets` treats its whole input as one burst, so handing
it concatenated bursts propagates the state across the dark gap between them —
the decoded path at the start of burst *b+1* inherits where burst *b* happened
to end, which is the one thing burst data cannot support. `log_likelihood` has
always taken offsets; this is the same layout.

Each burst restarts from the equilibrium prior, exactly as a separate call
would, so `viterbi(t, c, {0, n})` equals `viterbi(t, c)`.

Parameters
----------
* `offsets` :
    burst boundaries: burst b is [offsets[b], offsets[b+1]), so `offsets.size()`
    is the burst count plus one.

Returns
-------
most likely state per photon, in the input's order
";

%feature("docstring") tttrlib::GopichSzabo::log_likelihood_flat "
`log_likelihood` over borrowed buffers.
";

%feature("docstring") tttrlib::GopichSzabo::viterbi_flat "
`viterbi` over borrowed buffers, allocating the path with malloc.

Parameters
----------
* `out` :
    receives a malloc'd `n_times` array; the binding hands it to the host
    language, which frees it.
";

%feature("docstring") tttrlib::GopichSzabo::n_states "
Gives the number of states of the kinetic scheme.

Returns
-------
the number given to the last `set_scheme`; 0 before the first call
";

%feature("docstring") tttrlib::GopichSzabo::n_colors "
Gives the number of colours (detection channels) of the kinetic scheme.

Returns
-------
the number given to the last `set_scheme`; 0 before the first call
";

%feature("docstring") tttrlib::GopichSzabo::is_valid "
Tells whether the object holds a scheme that can score bursts.

Returns
-------
True after a `set_scheme` that returned True. False before the first call and
after a call that could not diagonalise the rate matrix; `log_likelihood` then
gives minus infinity
";

%feature("docstring") tttrlib::GopichSzabo::relaxation_times "
Relaxation times: -1/Re(lambda) for non-zero eigenvalues.
";

%feature("docstring") tttrlib::GradVec::GradVec "
Broadcast. This is how a zero derivative is made (`DualGradTraits`).
";

%feature("docstring") tttrlib::GradVec::Unit "
The j-th canonical basis vector -- the seed for parameter j.
";

%feature("docstring") HalfNormalPrior "
Half-normal on $x \\ge loc$ — a soft positivity prior.
";

%feature("docstring") HalfNormalPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") HalfNormalPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") HalfNormalPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") HalfNormalPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") HalfNormalPrior::residuals "
Residual entries appended to the data residuals for MAP fitting.

The generic form is the signed deviance
$\\mathrm{sign}(x-\\theta^*)\\sqrt{-2[\\ln p(x) - \\ln p(\\theta^*)]}$. Outside
the support it returns one large but *finite* penalty rather than a NaN, so the
optimiser is pushed back toward the feasible region instead of losing its search
direction entirely.
";

%feature("docstring") HalfNormalPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::io::Hdf5Value "
One value out of a Photon-HDF5 metadata group.

Photon-HDF5 metadata is a tree of small scalar and 1-D datasets whose names and
types are not fixed by the specification, so it is reported rather than mapped:
a caller keeps what it recognises.
";

%feature("docstring") Histogram "
A histogram over one or more axes, counted from a table of values with one row
per point.

In Python the class is doubleHistogram: values and counts are float64. Make one
with doubleHistogram(), give every column of the table an axis with
set_axis(column, name, begin, end, n_bins, \"lin\"), count with update(data),
where data has the shape (points, axes), and read the counts with
get_histogram(). Every update() starts from zero. A point is counted only when
it is inside every axis; a value up to one bin width below the begin of a
\"lin\" axis counts as inside and falls into the first bin.
";

%feature("docstring") Histogram::update "
Count the rows of a table into the histogram, starting from zero.

Each row is one point; the value in a column is binned by the axis set for that
column. The table must have exactly one column per axis, and the axes must be
set for the columns 0, 1, 2, ...: the value of a point is read at row * (number
of axes) + column. The bin edges of all axes are computed again before counting.
In Python the call is update(data) with a float64 array of shape (points, axes).

Parameters
----------
* `data` :
    the table of values, row after row (each column in the unit of its axis)
* `n_rows_data` :
    number of points (rows); in Python taken from the array
* `n_cols_data` :
    number of columns; in Python taken from the array; not used
";

%feature("docstring") Histogram::get_histogram "
The counts of the last update().

In Python the call takes no argument and returns a new float64 array with one
count per bin: (bins of axis 0) * (bins of axis 1) * ... values. The array is
flat and the last axis runs fastest, so reshape(bins of axis 0, bins of axis 1,
...) gives the counts by axis. Before the first update() there are no counts,
and in Python the call raises an error.

Parameters
----------
* `hist` :
    (C++) receives a copy of the counts, made with malloc; the caller frees it.
    Before the first update() it receives a null pointer
* `dim` :
    (C++) receives the number of bins; 0 before the first update()

Returns
-------
in Python: array of counts, one per bin
";

%feature("docstring") Histogram::set_axis "
Set the axis that bins one column of the table, from an axis object.

The axis replaces the one the column had. The counts change with the next
update().

Parameters
----------
* `data_column` :
    index of the column of the table (starts at 0)
* `new_axis` :
    the axis; the histogram keeps a copy
";

%feature("docstring") Histogram::set_axis "
Set the axis that bins one column of the table, from its range and number of
bins.

The axis replaces the one the column had. The counts change with the next
update().

Parameters
----------
* `data_column` :
    index of the column of the table (starts at 0)
* `name` :
    label of the axis
* `begin` :
    lower end of the axis (in the unit of the column); if begin is above end,
    the two are swapped
* `end` :
    upper end of the axis (in the unit of the column)
* `n_bins` :
    number of bins
* `axis_type` :
    \"lin\" for bins of equal width, or \"log10\"; see HistogramAxis for what
    \"log10\" computes
";

%feature("docstring") Histogram::get_axis "
A copy of the axis that bins one column of the table.

Reading an axis does not change the histogram. For a column without an axis the
call returns an axis that is not set up, and adds none. The method is const on
purpose: a lookup with `axes[axis_index]` adds an axis for a column that has
none, and the next update() then counts with one axis more.

Parameters
----------
* `axis_index` :
    index of the column of the table (starts at 0)

Returns
-------
the axis of the column (in Python a doubleAxis); a change of the returned axis
does not reach the histogram, give it back with set_axis
";

%feature("docstring") HistogramAxis "
One axis of a Histogram: a name, a range from begin to end and a number of bins.

In Python the class is doubleAxis (float64 values). Make one with
doubleAxis(name, begin, end, n_bins, \"lin\") and give it to a histogram with
doubleHistogram.set_axis(column, axis). getBinIdx(value) tells the bin of a
value, getBins(array) copies the bin starts. With \"lin\" the bins have the
width (end - begin) / n_bins and bin i starts at begin + i * width. If begin is
above end, the two are swapped. An axis made without arguments, doubleAxis(), is
not set up. With \"log10\" bin i starts at 10 to the power of ln(begin) + i * w
with w = (ln(end) - ln(begin)) / n_bins, and the bin of a value is (log10(value)
- begin) / w, cut to a whole number: these bins do not divide the range from
begin to end.
";

%feature("docstring") HistogramAxis::update "
Recalculates the bin edges of the axis
";

%feature("docstring") HistogramAxis::setAxisType "
Choose how the bins of the axis are spaced.

The bin starts keep their values until update() computes them again;
Histogram::update does that for its axes.

Parameters
----------
* `axis_type` :
    \"lin\" or \"log10\" (see the class description); any other text leaves the
    type as it is
";

%feature("docstring") HistogramAxis::getNumberOfBins "
The number of bins of the axis.

Returns
-------
number of bins, as given when the axis was made
";

%feature("docstring") HistogramAxis::getBinIdx "
The bin that a value falls into.

For a \"lin\" axis the result is (value - begin) / (bin width), cut towards
zero. It is not limited to the bins of the axis: a value at or above end gives
n_bins or more, a value more than one bin width below begin gives a negative
number, and a value up to one bin width below begin gives 0. For a \"log10\"
axis see the class description.

Parameters
----------
* `value` :
    the value (in the unit of the axis)

Returns
-------
index of the bin, counted from 0
";

%feature("docstring") HistogramAxis::getBins "
The bin starts of the axis as a pointer into the axis (C++).

In Python this form, getBins() without an argument, returns a raw pointer that
cannot be read as an array; use getBins(array).

Returns
-------
pointer to getNumberOfBins() bin starts (in the unit of the axis)
";

%feature("docstring") HistogramAxis::getBins "
Copy the bin starts of the axis into an array.

In Python: getBins(array) with a C-contiguous float64 array, which is filled in
place. The length is not checked: the array must not have more entries than the
axis has bins.

Parameters
----------
* `bin_edges` :
    the array that receives the bin starts (in the unit of the axis)
* `n_bins` :
    number of entries to copy, at most getNumberOfBins(); in Python taken from
    the array
";

%feature("docstring") HistogramAxis::getName "
The name of the axis.

Returns
-------
the label given when the axis was made or set with setName
";

%feature("docstring") HistogramAxis::setName "
Set the name of the axis. The name is a label only; it changes no bin.

Parameters
----------
* `name` :
    the new label
";

%feature("docstring") HistogramBinning "
A binning rule reduced to what an inner loop needs.

Every histogram in tttrlib was doing the same three things per value -- decide
linear or logarithmic, work out where the axis starts and how wide a bin is,
then map the value -- and doing them per VALUE rather than per axis. histogram1D
recomputed `log10(bin_edges[0])` and `log10(bin_edges[n-1])` for every photon it
binned. This does that work once, in the constructor, and leaves the loop with a
subtract, a multiply and a floor.

Three conventions have to coexist, because they are all in use:

*   **edges**: bins start at `bin_edges[0]`, and the listed edges are edges.
    What histogram1D and histogram2D use.
*   **centered**: the listed values are bin CENTRES, so the axis actually starts
    half a bin lower. What Pda::get_1dhistogram uses -- its bins are the x
    values it reports back, and shifting them by half a bin would move every
    point in a published PDA plot.
*   **search**: arbitrary, not-necessarily-uniform edges, resolved by binary
    search. No affine map exists, so this one keeps its loop.

Logarithms are natural, not base 10, even for a \"log10\" axis. The bin index is
`(log(v) - log(lo)) / ((log(hi) - log(lo)) / (n - 1))`, and the base cancels out
of that ratio exactly; std::log is the cheaper of the two.
";

%feature("docstring") HistogramBinning::HistogramBinning "
Bins delimited by `bin_edges`. `axis_type` is \"lin\", \"log10\", or anything
else to mean arbitrary edges resolved by search.
";

%feature("docstring") HistogramBinning::bin_of "
The bin for `value`, or -1 if it falls outside the axis.
";

%feature("docstring") HistogramBinning::bin_width "
Width of one bin, in the axis's own (possibly logarithmic) units.
";

%feature("docstring") HistogramBinning::centered "
Bins CENTRED on `n_bins` values spanning `lo` to `hi`.

Parameters
----------
* `lo`, `hi` :
    first and last bin centre
* `n_bins` :
    number of bins
* `log` :
    the centres are geometrically rather than linearly spaced
";

%feature("docstring") tttrlib::hist::HistogramNd "
An N-dimensional histogram over Axis axes.

Storage is row-major with the LAST axis fastest, which is C order and so what
numpy reshapes to without a copy. It includes the flow bins, so the stored shape
is `extent()` per axis rather than `size()`; values_without_flow hands back the
interior when that is what a caller wants to plot.
Variance
A weighted fill accumulates the sum of weights AND the sum of squared weights,
because the first without the second is a number nobody can put an error bar on.
An unweighted fill does not pay for it -- for counts the variance equals the
value, so it is not stored.
";

%feature("docstring") tttrlib::hist::HistogramNd::storage "
Tells what a bin of the histogram adds up.

Returns
-------
the HistStorage; in Python a number: 0 Counts (number of points), 1 Weight (sum
of the weights and of their squares), 2 Mean (mean of a sample), 3 WeightedMean
(weighted mean of a sample) (`tttrlib.HistStorage_Counts` ...)
";

%feature("docstring") tttrlib::hist::HistogramNd::is_profile "
Tells whether a bin holds the mean of a sample and not a count.

A profile is filled with the `fill_..._sample` functions, in Python
`fill_profile`.

Returns
-------
True for the storage Mean or WeightedMean, else False
";

%feature("docstring") tttrlib::hist::HistogramNd::rank "
Gives the number of axes of the histogram (in Python also `ndim`).

Returns
-------
number of axes; 0 only for a histogram made without axes
";

%feature("docstring") tttrlib::hist::HistogramNd::axis "
Gives one axis of the histogram (in Python `axes` gives all of them as a list).

Parameters
----------
* `i` :
    number of the axis, 0 to rank() - 1; another number raises an error

Returns
-------
the Axis; it belongs to the histogram
";

%feature("docstring") tttrlib::hist::HistogramNd::axis "
Gives one axis of the histogram (in Python `axes` gives all of them as a list).

Parameters
----------
* `i` :
    number of the axis, 0 to rank() - 1; another number raises an error

Returns
-------
the Axis; it belongs to the histogram
";

%feature("docstring") tttrlib::hist::HistogramNd::shape "
Stored size of each axis, flow bins included.
";

%feature("docstring") tttrlib::hist::HistogramNd::tracks_variance "
Tells whether the histogram keeps the sum of the squared weights of every bin.

With it a weighted bin has an error: the square root of that sum. A histogram of
plain counts does not keep it; there the variance of a bin is its count.

Returns
-------
False for the storage Counts (the default), True for Weight, Mean and
WeightedMean
";

%feature("docstring") tttrlib::hist::HistogramNd::variances "
Sum of squared weights, empty unless tracking variance.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill "
Add `n_points` points.

Parameters
----------
* `columns` :
    one array per axis, each `n_points` long
* `weights` :
    per-point weights, or nullptr for unit weights
* `n_threads` :
    0 to decide, 1 to force serial, or an explicit count
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_rows "
Fill from one row-major (n_rows, n_cols) array, a point per row.

What a caller coming from numpy has -- `np.column_stack([x, y])` -- and what a
language binding can pass without building an array of pointers. `n_cols` must
equal rank().
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_rows_weighted "
See also: fill_rows
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_1d "
Fill a 1-D histogram from a plain array.

Weighted and unweighted are separate entry points rather than one with a
defaulted weights argument, because a language binding folds a (pointer, length)
pair into a single array parameter and there is no spelling of \"no array\" left
to default to.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_1d_weighted "
See also: fill_1d
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_2d "
Fill a 2-D histogram from two plain arrays.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_2d_weighted "
See also: fill_2d
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_1d_sample "
Add points carrying a SAMPLE, for a profile histogram.

The bin accumulates the mean of `sample` over the points that landed in it,
rather than how many there were. What a caller wants when the question is \"what
is the average lifetime at this position\", where a count answers nothing.

Serial on purpose. Welford's update is a read-modify-write of three numbers per
bin whose result depends on the order they are applied in, so it cannot be split
across private copies and summed the way a count can. Correct beats fast for the
rarer operation.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_1d_sample_weighted "
See also: fill_1d_sample. Separate from the unweighted form for the same reason
    fill_1d is: a binding folds (pointer, length) into one array parameter,
    leaving no spelling of \"no array\" to default to.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_2d_sample "
See also: fill_1d_sample
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_2d_sample_weighted "
See also: fill_1d_sample_weighted
";

%feature("docstring") tttrlib::hist::HistogramNd::get_means "
The per-bin mean of a profile, into a caller-owned array.

For a non-profile histogram this is just the bin value.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_sample_variances "
The SAMPLE variance of the values that landed in each bin.

How spread out the samples were: sum of squared deviations over count-1. A bin
with fewer than two entries has none and reports 0 rather than dividing by zero.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_mean_variances "
The variance OF THE MEAN -- the squared standard error.

The sample variance divided by the count again. This is the one to put an error
bar on a profile point with, and it is what boost-histogram's `variances()`
returns for a Mean or WeightedMean storage; the two differ by a factor of the
count, which is large, so the distinction is worth the two method names.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_counts "
Profiles: the entry count (Mean) or the sum of weights (WeightedMean).
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_with "
Fill from an arbitrary accessor, skipping rows `keep` rejects.

Public and templated so a caller holding columns in their own types -- float32,
int32, dictionary codes -- can fill without converting them to double first.
`get(d, i)` returns the value of axis `d` for row `i`; `keep(i)` returns false
for a row that should not be counted, which is how a selection and a validity
mask are applied without inventing a sentinel value that later gets binned by
accident.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_with "
fill_with, with the weight read through an accessor.

The weights are one per POINT rather than one per axis, so the array form above
meant a caller holding them as a column had to widen the whole column to double
first -- 14 MB per fill on a two-million-row table, three times per redraw, to
read values that are binned and discarded. Reading them the same way the
coordinates are read costs nothing extra.
";

%feature("docstring") tttrlib::hist::HistogramNd::fill_sample_with "
Accumulate a per-point SAMPLE into a Mean or WeightedMean histogram, through the
same accessor form as fill_with.

The parameter-map fill: instead of \"how many points landed in this bin\", each
bin holds the mean of a quantity over the points that landed in it. A lifetime
image is exactly this -- the axes are x and y, the sample is the per-burst
lifetime, and the picture is the mean per pixel.

Public and templated for the same reason fill_with is: a caller holding the
coordinates and the sample as float32 columns should not have to widen three
arrays to double to make a picture out of them. `keep(i)` carries the selection
and the validity of every column involved -- and for this fill that is not
merely an optimisation. Welford's update is recursive, so one NaN sample does
not spoil one entry, it leaves the bin's running mean NaN for every point that
follows. A bin poisoned at row zero is NaN in the finished image.

Serial by construction: the accumulator is a running mean and a running second
moment, and threads would each need their own and a Chan merge to combine them.
That is worth doing when it is measured to matter; it is not worth pretending to
do behind a thread count that is silently ignored.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_values_view "
The value buffer itself, not a copy.

Zero copy: a language binding wraps this pointer, so a 1024x1024 histogram costs
nothing to look at rather than 8 MB. Reshaping to shape and slicing the flow
bins off are both views in numpy, so the whole read path stays copy-free.
What keeps this safe
Two things can invalidate the pointer, and both are handled rather than
documented away:

*   The histogram being destroyed while a view is alive. The Python wrapper
    keeps a reference to the owner ON the array it hands back, so the owner
    cannot be collected first.
*   The buffer being reallocated. Only one operation does that -- a fill on an
    axis declared with growth -- and can_view reports it, so a caller can be
    handed a copy instead. Nothing else resizes: reset, add and scale work in
    place, and slice, rebin and project return new histograms rather than
    modifying this one.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_variances_view "
See also: get_values_view
";

%feature("docstring") tttrlib::hist::HistogramNd::can_view "
Whether a zero-copy view can be handed out safely.

False when any axis can grow, because the next fill may reallocate the buffer
out from under a view that has already been handed out -- and there is no way to
reach back and invalidate a numpy array. A copy is cheap next to a dangling
pointer.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_values "
Values including flow bins, as a fresh malloc'd array the caller owns.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_variances "
Sum of squared weights; empty unless tracking variance.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_values_without_flow "
Values with the flow bins removed.
";

%feature("docstring") tttrlib::hist::HistogramNd::get_shape "
Stored size of each axis, flow included.
";

%feature("docstring") tttrlib::hist::HistogramNd::at "
Value at per-axis bin indices, which may be AXIS_UNDERFLOW or size().
";

%feature("docstring") tttrlib::hist::HistogramNd::set_at "
Writes the value of one bin.

Only the value is written; the sum of squared weights of the bin stays as it is.
A bin that the histogram does not store, as the underflow of an axis without
underflow bin, is not written and gives no error. In Python a list or a numpy
array is not taken for `indices` (TypeError): write into the array of
`view(flow=True)` there, which shares its memory with the histogram unless an
axis grows.

Parameters
----------
* `indices` :
    one bin number per axis, 0 to size() - 1 of that axis; -1 means its
    underflow bin and size() its overflow bin
* `v` :
    the value of the bin
";

%feature("docstring") tttrlib::hist::HistogramNd::sum "
Parameters
----------
* `flow` :
    include the flow bins.
";

%feature("docstring") tttrlib::hist::HistogramNd::values_without_flow "
The interior of the histogram -- flow bins removed -- in C order.
";

%feature("docstring") tttrlib::hist::HistogramNd::project "
Sum over every axis except the listed ones.

The kept axes stay in the order given, so project({1, 0}) transposes as well as
projecting.
";

%feature("docstring") tttrlib::hist::HistogramNd::rebin "
Merge every `group` adjacent bins of axis `dim`.

Flow bins are preserved as flow bins. A trailing partial group is merged into
the overflow bin rather than dropped, so the total is unchanged -- `sum()`
before and after a rebin must agree, or the operation has quietly lost data.
";

%feature("docstring") tttrlib::hist::HistogramNd::slice "
Keep bins [begin, end) of axis `dim`, discarding the rest.

What was cut off is added to the flow bins rather than dropped, so `sum(true)`
is unchanged -- a slice that loses counts is a crop, and boost distinguishes
them for the same reason.

See also: crop
";

%feature("docstring") tttrlib::hist::HistogramNd::crop "
Like slice, but what falls outside is discarded, flow included.
";

%feature("docstring") tttrlib::hist::HistogramNd::shrink "
Restrict axis `dim` to the bins overlapping [lo, hi).

The value form of slice: a caller who knows the range of interest should not
have to convert it to bin indices and get the rounding right.
";

%feature("docstring") tttrlib::hist::HistogramNd::reset "
Zero every bin, keeping the axes.
";

%feature("docstring") tttrlib::hist::HistogramNd::add "
Add another histogram bin by bin.

The axes must match exactly. Adding histograms with different binning is not a
merge, it is a mistake that happens to typecheck.
";

%feature("docstring") tttrlib::hist::HistogramNd::scale "
Multiply every bin by `factor`. Variances scale by the square.
";

%feature("docstring") tttrlib::HMM "
Photon-by-photon Hidden Markov Model engine.

The class is named for the *model*, not for one way of fitting it: `fit` runs
the published **H2MM** maximum-likelihood algorithm, and `optimize` with
restraints runs MAP over the same recursions. Both share one core, which neither
knows nor cares what a symbol means — so further inference paths and richer
alphabets attach here without disturbing either.

A fast C++ port of the ChiSurf numba HMM engine — itself a re-implementation of
Pirchi et al. (J. Phys. Chem. B 2016, 120, 13065) and Harris's `H2MM_C`
reference. It reproduces the two algorithmic wins that make the numba engine
outrun the reference C library:

1.  **Sparse unique- $\\Delta t$ cache.** $ A^{\\Delta t} $ and the expected-
    transition tensor $ \\rho(\\Delta t) $ are built once per *observed* inter-
    photon gap (via the associative pair-power / binary exponentiation
    recursion), not densely for every tick up to the maximum gap.
2.  **Deferred $\\rho$ contraction.** The forward/backward hot loop stays $ O(N
    n^2) $ by accumulating a per-slot transition weight `W`; the $ O(n_{slots}
    n^4) $ contraction $ \\xi = \\sum W \\cdot \\rho $ is done once in the
    serial reduction rather than per photon.

Bursts are processed in parallel with OpenMP; each thread keeps thread-local
Baum-Welch accumulators (no false sharing) that are reduced serially. EM is
accelerated with SQUAREM (Varadhan & Roland 2008, scheme S3), reaching the
identical EM fixed point in far fewer maps.

**Warning**: **One molecule per burst is assumed, and violating it manufactures
    exactly the signal this class exists to detect.**

A burst holding two molecules is a *superposition of two independent chains*,
not one chain, and a single-chain model has only one way to explain interleaved
photons from two sources: rapid switching. Measured on two **static** species (E
= 0.25 and 0.75, so the truth contains no dynamics at all and every reported
transition is an artifact), median over 8 datasets:

coincident bursts

apparent switching / tick

BIC picks 3 states

0 %

none (at the floor)

0 of 8

**5 %**

**7.5e-6**

**8 of 8**

10 %

1.3e-5

8 of 8

25 %

5.4e-5

8 of 8

50 %

7.9e-5

8 of 8

So **5%** coincidence — ordinary at typical burst-analysis concentrations —
already invents kinetics *and* makes the BIC scan report a state that is not
there, in every dataset tried. That is a stronger confound than crosstalk or
background, which bias `E` by 0.03–0.05 but create neither states nor dynamics.

Two failure modes, and the intuitive one is not the dangerous one. With *full*
overlap the two species stop being resolved at all — a superposition at every
timescale has no time structure to separate, so the fit returns something built
from the mixture rather than the species, and the states are destroyed rather
than the kinetics invented. With *partial* overlap, which is what diffusion
actually produces, the burst contains a real change-point that is not a
conformational one, and that is what is read as a transition.

Mitigation is upstream, in burst selection: coincident bursts are both longer
and brighter, so `BurstFilter`'s duration filter and the per-burst count rate it
exposes are the first line, with ALEX stoichiometry the other standard route.
Modelling it instead needs a product state space over the two molecules — see
the notes on the rate-aware likelihood, which needs the same construction and
would additionally make coincidence *detectable*, since two molecules are
roughly twice as bright and this likelihood is blind to rate.
";

%feature("docstring") tttrlib::HMM::set_bursts "
Load per-burst photon streams into the engine's CSR layout.

Parameters
----------
* `times` :
    Per-burst monotonically non-decreasing integer macro-times.
* `streams` :
    Matching per-burst photon stream indices in `[0, n_streams)`.
* `n_streams` :
    Number of photon streams (detector categories).
";

%feature("docstring") tttrlib::HMM::set_bursts_micro "
Load bursts on the **product alphabet**: stream × micro-time bin.

Each photon contributes the symbol `stream * n_micro_bins + bin`, so the
emission table becomes `P(stream|state) * f_state(bin)` and a state is
constrained by *when* its photons arrive as well as by *where*. That is what
separates a dark acceptor from real FRET: both move the intensity ratio, only
one moves the donor lifetime.

Parameters
----------
* `times` :
    Per-burst monotonically non-decreasing macro-times.
* `streams` :
    Per-burst stream indices in `[0, n_streams)`.
* `micro_bins` :
    Per-burst micro-time bin indices in `[0, n_micro_bins)`; out-of-range values
    are clamped, since a photon at the edge of the axis is still a photon and
    dropping it would bias the fit.
* `n_streams` :
    Number of detection streams.
* `n_micro_bins` :
    Micro-time bins per stream (`1` reproduces `set_bursts` exactly).
* `bin_width_ns` :
    Width of one micro-time bin, recorded for callers building an emission table
    on the same axis; 0 when unknown.
";

%feature("docstring") tttrlib::HMM::set_bursts_from_tttr "
Build the engine's photon-stream data directly from a TTTR and a set of bursts,
classifying each photon into a stream.

Each photon in a burst is assigned to the first `stream_channels` entry (a
tttrlib::Channel: routing channel(s) + inclusive micro-time windows) that it
matches; photons matching no stream are dropped. Bursts with fewer than
`min_photons` matched photons are skipped. Macro times are optionally down-
scaled by integer `time_scale` (>=1) to coarsen the clock (fewer unique Δt,
smaller caches). Mirrors the ChiSurf `extract_burst_photons` step so HMM runs
straight off a burst search.

Parameters
----------
* `tttr` :
    Photon stream.
* `bursts` :
    Interleaved **inclusive** index ranges `[s0,e0,...]` (both ends belong to
    the burst, so it spans `e - s + 1` photons) as a pointer/length pair (long
    long so the SWIG IN_ARRAY1 typemaps apply: NumPy int array from Python,
    numeric vector from R, long[] from Java).
* `n_bursts` :
    Length of the bursts array (2x the number of bursts).
* `stream_channels` :
    Stream definitions; the stream index is the entry position (`n_streams =
    stream_channels.size()`).
* `min_photons` :
    Minimum matched photons for a burst to be kept.
* `time_scale` :
    Integer macro-time down-scaling factor (>=1).
* `n_micro_bins` :
    Micro-time bins per stream. `1` (the default) keeps the classic stream-only
    alphabet; anything larger bins each photon's TAC channel over the file's
    full micro-time range and emits the product symbol `stream * n_micro_bins +
    bin`.
";

%feature("docstring") tttrlib::HMM::set_bursts_from_filter "
Convenience: build photon-stream data from a BurstFilter's bursts.
";

%feature("docstring") tttrlib::HMM::get_n_micro_bins "
Micro-time bins per stream; `1` for the stream-only alphabet.
";

%feature("docstring") tttrlib::HMM::get_n_symbols "
Alphabet size the emission table must have: `n_streams * n_micro_bins`.
";

%feature("docstring") tttrlib::HMM::get_micro_time_bin_width_ns "
Width of one micro-time bin in ns, or 0 when it was never supplied.

Only bookkeeping — the engine scores bin *indices* and has no use for a time
unit. It is recorded so the caller building an emission table builds it on the
same axis the data were binned on; a spectrum evaluated on a different grid is
wrong in a way no shape check would catch.
";

%feature("docstring") tttrlib::HMM::get_unique_dt "
Sorted unique inter-photon gaps used to key the caches.
";

%feature("docstring") tttrlib::HMM::get_streams "
Per-photon stream index (CSR values), length `get_n_photons()`.
";

%feature("docstring") tttrlib::HMM::get_gap_slot "
Per-photon slot of $\\Delta t$ to the next photon; `-1` at each burst end.
";

%feature("docstring") tttrlib::HMM::get_offsets "
CSR burst offsets, length `get_n_bursts() + 1`.
";

%feature("docstring") tttrlib::HMM::get_photon_index "
Index in the source TTTR of each photon in the CSR layout.

Length `get_n_photons()`, or empty when the bursts were supplied as plain arrays
through `set_bursts` (there is no source file to point at). Both persistence
paths need it — Path A to rewrite the right records, Path B to place the state
at the right photon.
";

%feature("docstring") tttrlib::HMM::get_n_source_photons "
Number of photons in the source TTTR (0 when set through `set_bursts`).
";

%feature("docstring") tttrlib::HMM::optimize "
Baum-Welch (EM) optimisation of an HMM model.

Parameters
----------
* `init` :
    Initial model (not modified).
* `max_iter` :
    Maximum EM-map evaluations.
* `tol` :
    Convergence threshold on the increment of the objective -- the *penalised*
    one (`loglik + log p`) whenever restraints are supplied, since that is the
    quantity EM is climbing there.
* `min_trans` :
    Floor for off-diagonal transitions (keeps the chain irreducible).
* `accelerate` :
    Use SQUAREM extrapolation (identical fixed point, fewer maps).
* `single_precision` :
    Approximate fast mode: run the A^Δt/ρ caches and the forward-backward hot
    loop in float32 to roughly halve their memory bandwidth (model parameters
    and Baum-Welch reductions stay double). The log-likelihood then carries
    float32 round-off (~1e-2), so the convergence threshold is floored at 1e-3;
    use for exploratory fits on very large datasets, not for final numbers.
* `emission` :
    Optional **parameterised** emission. When supplied, the M-step re-fits the
    spec's decay parameters from the expected counts instead of freeing every
    column of `obs`, and the spec is updated in place so the fitted lifetimes
    can be read back. Required on a product alphabet — see the warning on `fit`.
    Restraints and constraints on `obs` do not apply, because the family is
    itself the constraint; SQUAREM is disabled, because an extrapolated table
    need not be reachable from any parameters.

Returns
-------
The optimised model with loglik / logpost / n_iter / n_phot / converged set.
`logpost == loglik` unless restraints were given.

EM to a fixed point. With `restraints`, MAP instead of MLE.

Both null is plain Baum-Welch — the classic H2MM algorithm, unchanged.

**`restraints` are scored, `constraints` are imposed.** Restraints add Dirichlet
pseudo-counts to the M-step and contribute `log p` to the objective, so the fit
trades them against the likelihood. Constraints pin entries exactly and never
enter the objective at all. Supplying restraints switches **every convergence
test to the penalised objective** `logL + log p`. That last part is not
optional: under a prior the EM fixed point belongs to the penalised map, so
testing the marginal likelihood would stop in the wrong place and would make a
monotonicity check pass while the algorithm climbed a different hill.

The two paths share one loop rather than being duplicated, so \"identical
when unconstrained\" is true by construction instead of by testing.
";

%feature("docstring") tttrlib::HMM::viterbi "
Most-likely hidden-state path per photon (Viterbi) plus ICL.

Parameters
----------
* `model` :
    A (usually optimised) model.
* `output` :
    Per-photon state index, length N (NumPy-owned).
* `n_output` :
    Length of output.
* `icl` :
    Integrated Complete Likelihood $ -2\\log L_{path} + k\\ln N $.
";

%feature("docstring") tttrlib::HMM::posterior "
Per-photon posterior state probabilities $\\gamma$.

$ \\gamma_t(i) = P(s_t = i \\mid \\text{data}, \\lambda) $ from the scaled
forward-backward recursion — the same quantity the reference `H2MM_C` calls
`gamma`, and the one the E-step forms and contracts away. Rows sum to 1.

Unlike `viterbi` this is a *distribution*, not an assignment: it is what to use
when the question is \"how do the photons distribute over states\" rather than
\"what is the single most likely sequence\".

Parameters
----------
* `model` :
    A (usually optimised) model.
* `gamma_out` :
    `(N, n_states)` row-major float32 matrix (NumPy-owned).
* `gamma_rows` :
    N, the photon count.
* `gamma_cols` :
    `n_states`.
* `n_underflow` :
    Photons whose forward scale underflowed to zero; their rows carry no
    information and are returned uniform (`1/n`). Non-zero means the model
    assigns (near-)zero probability to part of the data — treat the decode with
    suspicion.
";

%feature("docstring") tttrlib::HMM::sample_states "
Draw each photon's state independently from its $\\gamma$ row.

The cheap faithful decoder. Viterbi answers \"most likely sequence\" and
therefore reports the photon distribution winner-takes-all: photons at $\\gamma
= (0.7, 0.3)$ all land in state 0 and the 30 % is erased. Drawing from $\\gamma$
reproduces the marginal by construction, so well-separated states stop being
inflated and ambiguous ones stop vanishing.

**Warning**: The draws are **independent per photon**, so the sampled path has
    none of $\\gamma$'s temporal correlation: a solid state at $\\gamma = (0.9,
    0.1)$ fragments into spurious one-photon dwells. Use it for per-photon
    questions (occupancies, per-state decays, per-state spectra); use
    `sample_paths` when dwell times, transition counts or path-level error bars
    matter.

Parameters
----------
* `model` :
    A (usually optimised) model.
* `seed` :
    Seed of the counter-based per-photon RNG. Output is reproducible and
    **independent of the thread count**.
* `output` :
    Per-photon state index, length N (NumPy-owned).
* `n_output` :
    Length of output.
* `n_underflow` :
    Photons whose $\\gamma$ row underflowed (drawn uniformly).
";

%feature("docstring") tttrlib::HMM::sample_paths "
Draw whole state trajectories from $P(\\text{path} \\mid \\text{data})$ (FFBS).

Forward filtering, backward sampling: the shared scaled forward pass, then $ s_N
\\sim \\alpha_N $ and $ s_t \\sim \\alpha_t(i)\\,A^{\\Delta t}[i, s_{t+1}] $
backwards. Each draw is an exact sample from the joint posterior, so it keeps
$\\gamma$'s temporal correlation: the per-photon marginal of many draws
converges to $\\gamma$ *and* the dwell-time statistics are valid, which
independent per-photon draws (`sample_states`) cannot give.

Averaging a quantity over `n_samples` draws is multiple imputation: the spread
across draws is the decoding uncertainty that a single Viterbi path reports as
zero.

Parameters
----------
* `model` :
    A (usually optimised) model.
* `seed` :
    Seed of the counter-based RNG (thread-count independent).
* `n_samples` :
    Number of independent trajectories.
* `paths_out` :
    `(n_samples, N)` row-major int64 matrix (NumPy-owned).
* `path_rows` :
    `n_samples`.
* `path_cols` :
    N, the photon count.
";

%feature("docstring") tttrlib::HMM::photon_states "
Spread a CSR-ordered decode over the full source photon range.

Parameters
----------
* `path` :
    Per-photon state, length `get_n_photons()` (from any decoder).
* `n_path` :
    Length of path.
* `states_out` :
    Per-photon state over `get_n_source_photons()` photons, `HMM_UNASSIGNED`
    where no burst/stream claimed the photon.
* `n_states_out` :
    Length of output.
";

%feature("docstring") tttrlib::HMM::photon_stream_index "
Per-photon stream index over the full source photon range. `HMM_UNASSIGNED`
where no burst/stream claimed the photon.
";

%feature("docstring") tttrlib::HMM::build_channel_map "
Allocate the routing-channel ids a state split will write.

The source file's used ids are compressed to `0..k-1` and the `(stream, state)`
pairs allocated immediately after, densely, stream major / state minor — see
`HmmChannelMap`. The output therefore uses `k + n_streams*n_states` consecutive
ids starting at 0, whatever the source numbering looked like.

Parameters
----------
* `src` :
    Source photon stream (its used channels are compressed).
* `n_states` :
    Number of hidden states.
* `max_channel` :
    Largest id the *target container's record field* can hold. This is the real
    budget, not the in-memory `signed char`: PTU HydraHarp T2/T3 store `unsigned
    channel :6` (0..63), which is why PTU is the assumed target. Narrower
    containers truncate **silently** rather than failing — PicoHarp and SPC-130
    keep 4 bits (an id of 40 reads back as 8), SPC-600/256 keeps 3 — so writing
    a split to one of those quietly merges states into each other.

Exceptions
----------
* `std::runtime_error` :
    naming the numbers when the ids do not fit; the mask path (`state_sidecar`)
    has no budget.
";

%feature("docstring") tttrlib::HMM::split_routing_channels "
Copy `src` with each photon's routing channel replaced by the id `map` allocated
for it.

Every photon stays in the one file. Photons a decoder assigned move to their
`(stream, state)` id; photons it did not — outside every burst, or matching no
stream — move to the **compressed** form of the channel they were already on, so
they stay distinguishable while the file's id space stays dense. Write the
result with `TTTR::write` — per-state decays, FCS and burst analyses are then
ordinary channel selections.

Exceptions
----------
* `std::runtime_error` :
    if a photon sits on a channel `map` does not know, which means the map was
    built from a different file.
";

%feature("docstring") tttrlib::HMM::state_sidecar "
Bundle a decode into the sidecar object (Path B).

Parameters
----------
* `path` :
    Per-photon state from any decoder, length `get_n_photons()`.
* `n_path` :
    Length of path.
* `model` :
    Model the decode ran under.
* `decoder` :
    `\"viterbi\"`, `\"jitter\"` or `\"ffbs\"`.
* `seed` :
    Seed of the draw (0 for Viterbi).
* `map` :
    Optional channel map to record alongside, when Path A also ran.
";

%feature("docstring") tttrlib::HMM::evaluate "
One E-step: log-likelihood, sufficient statistics and score.

The contract for an external consumer. Everything returned is already computed
inside an EM map and then discarded, so this costs exactly one forward-backward
pass and no more.

The point is that the statistics summarise the dataset at the *model's*
dimension rather than the data's, so a host — a joint structural model, say —
can drive its own optimiser or sampler over an HMM submodel without re-touching
photon data. The score comes free from the same pass by Fisher's identity, which
is the difference between gradient-based inference in a host being practical and
being a finite-difference sketch.
";

%feature("docstring") tttrlib::HMM::sample "
Blocked Gibbs: draw from the posterior over $(\\pi, A, B)$.

EM returns one model; this returns a distribution over them, which is what a
credible interval needs and what no amount of post-processing can recover from a
point estimate.

Every step is conjugate, so there is nothing to tune and no accept rate to
watch: sample the photon-level path (FFBS), sample the tick-level bridge through
each gap, count, then draw $\\theta \\sim \\mathrm{Dirichlet}(\\text{counts} +
\\alpha)$.

Parameters
----------
* `n_burnin` :
    Sweeps to discard before keeping any.
* `n_chains` :
    Independent chains; chains after the first start from a draw off the prior,
    because R-hat comparing identical starts measures nothing.
* `restraints` :
    Dirichlet concentrations; flat if null. Used **as-is**, not as `alpha - 1` —
    the MAP M-step wants the mode, a sampler wants the distribution, and
    conflating them is the classic off-by-one that yields a quietly biased
    \"calibrated\" sampler.
* `thin` :
    Keep one draw in `thin`. Set it from a measured ESS rather than by habit:
    autocorrelation depends strongly on how much data each burst carries, and a
    thinning factor carried over from a different dataset is how a posterior
    ends up over-confident.

**Warning**: `sample` is a *sampler*, so its cost is per sweep and a sweep is
    not cheaper than an EM iteration — the bridge costs roughly what skipping
    the rho cache saves. Budget accordingly.

Parameters
----------
* `emission` :
    Optional **parameterised** emission, the sampling counterpart of
    `optimize`'s. Required on a product alphabet: left null, the emission is
    drawn as a free categorical and the sampler explores the degenerate family
    the parameterised M-step exists to avoid — measured on 64 micro-time bins,
    R-hat stalls at 1.04 after 2000 burn-in sweeps, and the failure is in the
    *transitions*, not the emission, because a wandering emission corrupts the
    sampled paths the transition counts come from. Supplied, the stream split
    stays a conjugate Dirichlet draw and each lifetime gets one univariate slice
    update. The spec is updated in place.
";

%feature("docstring") tttrlib::HMM::fit "
Fit an `n_states` model, keeping the best of `n_restarts` runs.

Free categorical emission — every column of `obs` re-estimated from the E-step
counts. That is the classic H2MM fit and it is the right thing on the stream-
only alphabet.

**Warning**: **Not on a product alphabet**, and this applies to `optimize` too —
    anything that re-estimates the emission freely.

The reason is structural, not a matter of resolution. Micro-time bins are not
free parameters: they are one smooth decay, of about two parameters, sampled
onto the TAC grid. Fitting them as independent columns discards that and admits
models no decay can produce — an exact zero in the *interior* of an exponential,
declaring a photon impossible at 3 ns while allowing it at 2 and 4. EM finds
those because they are in the family: a state that calls a symbol impossible
pays nothing for photons it never has to explain, and cannot climb back out.

So this is worse than a search failure. Started at the **exact generating
model**, free EM sometimes walks away from it — three of sixteen runs over four
macro-time seeds and four bin counts fell from ~0.78 per-photon accuracy to
~0.51, and *not* monotonically in bins, which is exactly why no bin count should
be read as the safe one. More bins only widen a family that was already wrong.

**The remedy is `optimize(..., emission)`**, which re-fits the spec's decay
parameters instead of freeing the columns. The degenerate solution is then
unreachable — no lifetime spectrum can put a zero mid-decay — and on the
configuration where free EM falls from 0.775 to 0.509 it reaches 0.776 *starting
from a deliberately wrong seed*. Use `fit` for the stream-only alphabet; use
`optimize` with a spec for a product one.

Note what this is *not*: the per-photon likelihood needs no correction for
counting statistics. No micro-time histogram is ever formed — conditioning on
the photon count, a Poisson likelihood factorises into `Poisson(N)` times
exactly the per-photon categorical this engine scores, so resolution is a
scoring-accuracy knob and free of statistical cost. The sparse histogram appears
only *here*, in estimating one number per bin.

Nor is smoothing the fix. Dirichlet restraints on the emission remove every zero
— the `log(0)` hazard really does go away — and leave accuracy near chance,
because the obstacle is the parameter count, not the sparsity. Build the table
from a `HmmEmissionSpec` instead: a lifetime spectrum is a handful of numbers at
any binning, and its accuracy is flat from 32 to 1024 bins.
";

%feature("docstring") tttrlib::HMM::factory_model "
Build a reasonable initial model for EM (near-identity transitions, spread
emission profiles).

Parameters
----------
* `n_symbols` :
    Alphabet size — the width of `obs`. With a micro-time axis this is
    `n_streams * n_micro_bins`, not the stream count.
* `n_micro_bins` :
    Recorded on the model so it can report its own stream count; it does not
    change the initial numbers.
";

%feature("docstring") tttrlib::HMM::simulate_bursts "
Monte-Carlo sample photon streams from a model along given time axes. The hidden
chain is advanced tick-by-tick with the one-step `trans` matrix (exercises the
exact $ A^{\\Delta t} $ propagation).
";

%feature("docstring") tttrlib::HmmChannelMap "
Routing-channel ids allocated by a state split.

Path A of persisting a decoded state assignment rewrites each photon's routing
channel so the state is visible to every tool that reads the file.

**The whole id space is compacted, not just the new ids.** A source file's
channels are usually sparse — 1, 12 and 30 for three detectors is ordinary — and
those gaps are dead weight in a field only a few bits wide. So the used source
ids are first compressed to `0..k-1` in ascending order, and the `(stream,
state)` pairs are allocated immediately after, **densely, step 1**, stream major
/ state minor:


Every id in the output file is then in `[0, k + n_streams*n_states)` with no
holes, which is what decides whether the result still fits a narrow container:
left uncompressed, the example above would keep a photon on id 30 and need 5
bits to store a file that actually has 7 distinct channels.

Both directions are recorded, so nothing is lost: `used_channels[i]` is the
original id and `compressed_channels[i]` the id it became. The map is a
published lookup table — written into the state sidecar — not something a reader
is expected to derive from arithmetic.
";

%feature("docstring") tttrlib::HmmChannelMap::channel_for "
Allocated id for a (stream, state) pair, or `-1` if out of range.
";

%feature("docstring") tttrlib::HmmChannelMap::compressed_for "
Compressed id for an original source channel, or `-1` if unknown.
";

%feature("docstring") tttrlib::HmmChannelMap::highest_channel "
Highest id the split will write; `-1` for an empty map.
";

%feature("docstring") tttrlib::HmmChannelMap::allocate "
Build a map from a bare list of source channels.

The allocation itself, without an `HMM` engine — for callers that assembled
their photon streams some other way (several source files, a burst table, a
nanotime-split stream set) and still want *this* id layout rather than a second,
subtly different one. `HMM::build_channel_map` is a thin wrapper over it.

Parameters
----------
* `used_channels` :
    Routing-channel ids present in the source data (duplicates and order do not
    matter).
* `n_streams` :
    Number of photon streams.
* `n_states` :
    Number of hidden states.
* `max_channel` :
    Largest id the target container's record field holds.

Exceptions
----------
* `std::runtime_error` :
    naming the numbers when the ids do not fit.
";

%feature("docstring") tttrlib::HmmConstraints "
Fixed entries of π, A and B for an `(n_states, p)` model.

NaN means \"free\", so the mask and the values are one object rather than two
that can disagree.
";

%feature("docstring") tttrlib::HmmConstraints::fix_emission "
Pin one emission probability, e.g. a donor-only (dark acceptor) state.
";

%feature("docstring") tttrlib::HmmConstraints::is_empty "
True when nothing is pinned.
";

%feature("docstring") tttrlib::HmmConstraints::impose "
Impose the fixed entries on an already-normalised block.

Pinned entries take their exact values and each row's *free* remainder is
rescaled to whatever budget is left, so the row still sums to 1.

Static and standalone because it is needed in two places: after the M-step, and
after SQUAREM's extrapolation — which projects a parameter vector back onto the
simplex without running an M-step and would otherwise let an accepted candidate
silently violate the constraint.
";

%feature("docstring") tttrlib::HmmEmissionSpec "
A per-state, per-stream emission specification over a micro-time axis.

Row-major throughout, `[state * n_streams + stream]`, matching the `obs` layout
the engine already uses. `build()` returns an `n_states * (n_streams *
n_micro_bins)` row-stochastic table ready to drop into `HmmModel::obs`.

The parameter count is what makes this worth having: a free categorical over a
4-stream, 1024-bin alphabet carries 4095 numbers per state, and EM does not find
its good optimum. A spectrum carries a handful, and does.
";

%feature("docstring") tttrlib::HmmEmissionSpec::uniform "
A spec with flat stream splits and one mono-exponential decay everywhere.
";

%feature("docstring") tttrlib::HmmEmissionSpec::fit_counts "
M-step: re-fit the parameters from expected counts, and rebuild.

`gamma_obs` is the E-step's expected per-(state, symbol) count matrix, `n_states
* (n_streams * n_micro_bins)`, row-major. Maximises the same `Q` the free M-step
does, but over the decay parameters rather than over every column -- which is
the whole point, since a free column can go to exactly zero in the *interior* of
a decay and no exponential can.

It factorises exactly, so almost all of it stays closed-form:


The stream split keeps the categorical M-step's closed form; only the lifetime
needs a bounded search, one scalar per (state, stream), by golden section.

**Mono-exponential components only.** A (state, stream) whose spectrum has
exactly one positive lifetime has that lifetime re-fitted; anything else keeps
its spectrum and contributes only through the stream split. Fitting a full
spectrum is a separate problem -- the components are not separable and a 1-D
search does not reach it -- and is deliberately left for a later increment
rather than half-done here.

Returns
-------
the rebuilt emission table, ready for `HmmModel::obs`.
";

%feature("docstring") tttrlib::HmmEmissionSpec::sample_counts "
Gibbs counterpart of `fit_counts`: *draw* the parameters, and rebuild.

Same factorisation, same objective, one step instead of a maximisation: the
stream split stays conjugate and is drawn from its Dirichlet, and each mono-
exponential lifetime gets one univariate slice update against the very
`q_of_tau` the M-step maximises. Scoring through one kernel is the point — a
sampler and an optimiser that evaluated the decay differently would disagree in
a way no test on either alone would catch.

Parameters
----------
* `gamma_obs` :
    Per-(state, symbol) counts from the *sampled* path, not the expected counts:
    this is a Gibbs step, so it conditions on a drawn path rather than averaging
    over paths.
* `alpha_obs` :
    Dirichlet concentrations for the stream split, `n_states * n_streams`, or
    empty for flat.

Returns
-------
the rebuilt emission table.
";

%feature("docstring") tttrlib::HmmEmissionSpec::set_spectrum "
Set one (state, stream) decay; grows nothing, so the spec must be sized.
";

%feature("docstring") tttrlib::HmmEmissionSpec::set_pattern "
Use a measured decay **pattern** for one (state, stream).

Overrides that cell's spectrum; the shape is then fixed and only the stream
split is fitted or sampled. Any length is accepted and aggregated onto the
emission axis, so an instrument-resolution decay can be passed straight in.
";

%feature("docstring") tttrlib::HmmEmissionSpec::build "
The emission table, `n_states * (n_streams * n_micro_bins)`.

Each state's row is `P(stream|state) * f_{state,stream}(bin)` with the
background mixed in, then normalised. At `n_micro_bins == 1` the decay
integrates to 1 in its single bin and the result is exactly the categorical
stream table — so the classic, micro-time-free model is the degenerate case of
this one rather than a separate path.
";

%feature("docstring") tttrlib::HmmEval "
One E-step's sufficient statistics and score, for an external model.

The E-step already computes every one of these and then throws them away at the
end of each EM map. Exposing them is what lets a host — a joint structural
model, say — drive its own optimiser or sampler over an HMM submodel without
ever touching photon data again: the statistics summarise the whole dataset at
the model's dimension, not the data's.

The counts are **raw expected counts**, before any restraint or constraint. That
is deliberate: a consumer supplying its own prior needs the likelihood's
contribution alone, and anything else would double-count.
";

%feature("docstring") tttrlib::HmmLifetimeSpectrum "
One state's decay in one stream: $ \\sum_c a_c \\exp(-t/\\tau_c) $.
";

%feature("docstring") tttrlib::HmmLifetimeSpectrum::HmmLifetimeSpectrum "
The mono-exponential case, which is most of what callers want.
";

%feature("docstring") tttrlib::HmmModel "
An HMM model ( $ \\lambda = \\{\\pi, A, B\\} $) plus diagnostics.

Row-major storage:

*   `prior` — length `n_states`, initial-state probabilities.
*   `trans` — `n_states * n_states`, one-base-tick row-stochastic transition
    matrix (`trans[i*n + j] = P(state j at t+1 | state i at t)`).
*   `obs` — `n_states * n_symbols`, row-stochastic emission matrix (`obs[i*p +
    y] = P(symbol y | state i)`).

A **symbol** is a detection stream when `n_micro_bins == 1` (the classic case)
and the product `stream * n_micro_bins + micro_bin` otherwise. The recursions
read `obs[i*p + y]` and never ask which it is, so the micro-time axis costs the
engine nothing — it is a wider table, not a second code path.
";

%feature("docstring") tttrlib::HmmModel::n_symbols "
Alphabet size — the width of `obs`, i.e. `n_streams * n_micro_bins`.
";

%feature("docstring") tttrlib::HmmModel::n_streams "
Detection streams; equals `n_symbols()` unless a micro-time axis is set.
";

%feature("docstring") tttrlib::HmmModel::n_free "
Number of free parameters (used by BIC/ICL).

Counted over the **alphabet**, so a free categorical emission on a product
alphabet is charged for every column it actually estimates. A *parameterised*
emission has far fewer — a lifetime spectrum is a handful of numbers whatever
the binning — and this count does not know that, so `bic()` is valid for the
free-categorical path only.
";

%feature("docstring") tttrlib::HmmModel::bic "
Bayesian information criterion $ -2\\log L + k\\ln N_{phot} $.
";

%feature("docstring") tttrlib::HmmModel::normalize "
Renormalise `prior` and the rows of `trans` and `obs` in place.
";

%feature("docstring") tttrlib::HmmPosterior "
Draws from the posterior over $(\\pi, A, B)$, plus diagnostics.

`draws` is packed `[chain][draw][prior | trans | obs]` and left **exactly as
sampled**. Everything else — summaries *and* diagnostics — re-labels first,
because states are exchangeable: a chain that swaps state 0 and state 1 is
sampling the same posterior, but averaging its raw draws component-wise averages
two different states together and returns something that is not a posterior mean
of anything.

par: Diagnostics must relabel too
    This is not obvious, and getting it wrong looks like a broken sampler.
    Measured here: two chains that each held a *stable* labelling — but opposite
    ones — gave a raw split- $\\hat R$ of **15.2** and a relabelled one of
    **1.75**. Both chains were correct; the raw statistic was comparing \"state
    0\" in one against a different state in the other. For an exchangeable
    model, chains sitting in different label permutations is the expected
    outcome, not a failure, so relabelling first is what makes $\\hat R$ mean
    anything.

**Warning**: What relabelling cannot fix is an *ambiguous* canonical order. The
    rule here sorts by the emission of symbol 0, so two states with nearly equal
    values there get sorted by noise, and the diagnostics become noisy with
    them. If that happens the states are barely identified and the posterior is
    genuinely multimodal — a wide interval is the honest answer, not a bug.
";

%feature("docstring") tttrlib::HmmPosterior::mean "
Posterior mean of every parameter, after canonical relabelling.
";

%feature("docstring") tttrlib::HmmPosterior::sd "
Posterior standard deviation, after canonical relabelling.
";

%feature("docstring") tttrlib::HmmPosterior::quantile "
Posterior quantile `q` in [0,1], after canonical relabelling.
";

%feature("docstring") tttrlib::HmmPosterior::rhat "
Split- $\\hat R$ per parameter (relabelled draws; ArviZ
`rhat(method=\"split\")`).

Each chain is halved first, so a single chain still yields a comparison and a
slowly drifting one is caught — plain between-chain R-hat cannot see drift that
every chain shares. Values near 1 indicate mixing;

> 1.01 is the usual line for \"not converged\".
";

%feature("docstring") tttrlib::HmmPosterior::ess "
Split-chain effective sample size per parameter (relabelled draws).

Vehtari et al. 2021 as Stan / ArviZ (`ess(method=\"mean\")`) compute it: chains
halved, autocorrelation against the pooled variance (n−1)/n·W + B/n so
disagreeing chains give a small ESS, Geyer's initial positive then monotone
truncation. Report this, not the draw count: 2000 draws at ESS 40 carry the
information of 40, and a credible interval quoted from the former is about five
times narrower than the data support.
";

%feature("docstring") tttrlib::HmmPosterior::draw "
One draw's parameter block (unrelabelled).
";

%feature("docstring") tttrlib::HmmRestraints "
Scored priors for an `(n_states, p)` model.

All arrays are row-major. A concentration of 1 everywhere restrains nothing:
`is_flat()` reports that, and MAP is then required to be *bit-identical* to
plain EM.
";

%feature("docstring") tttrlib::HmmRestraints::set_decay_prior "
Prior on a decay parameter, indexed by `(state, parameter)`.
";

%feature("docstring") tttrlib::HmmRestraints::decay_log_prior "
Log-density of the decay priors at `values` for one state; 0 when none set.
";

%feature("docstring") tttrlib::HmmRestraints::is_flat "
True when nothing is restrained; MAP is then identical to MLE, bit for bit.
";

%feature("docstring") tttrlib::HmmRestraints::add_pseudocounts "
Add the Dirichlet pseudo-counts to one block of raw expected counts.

Leaves the block **unnormalised** — normalisation and any hard constraint are
applied by the caller afterwards, in that order, so a pinned entry is never
perturbed by a later rescale.
";

%feature("docstring") tttrlib::HmmRestraints::log_prior "
`sum (alpha - 1) log theta` — the parameter-dependent log prior.

Dirichlet normalising constants do not depend on the parameters, so they cannot
change which model is preferred and are dropped. **This is what the convergence
test and the SQUAREM accept test must compare**; using the marginal log-
likelihood instead climbs a different hill.
";

%feature("docstring") tttrlib::HmmRestraints::sticky "
Diagonal-dominant transition restraint — states persist.

The \"sticky\" idea from the sticky HDP-HMM as a user knob: `strength` pseudo-
counts on each self-transition against `off` on each escape. It earns its keep
exactly when the data are too short for EM to resolve slow dynamics, which is
when EM invents spurious fast switching.
";

%feature("docstring") tttrlib::HmmStateSidecar "
A decoded per-photon state assignment, persisted as a msgpack sidecar.

Path B of persisting a decoded assignment: the source file is left untouched and
the assignment travels beside it. What is stored is the per-photon state
**array**, not N masks — an assignment is a partition, so one `uint8` per photon
holds everything N bitmasks would. `mask_for_state` materialises a `TTTRMask` on
demand to feed the existing selection machinery.

The payload is msgpack rather than JSON because the arrays are one entry per
photon: nlohmann's `json::binary` values survive the msgpack round trip as a
native `bin` field, so a 10 M-photon assignment is 10 MB of bytes instead of ~20
MB of decimal text.
";

%feature("docstring") tttrlib::HmmStateSidecar::set_arrays "
Fill `states` and `streams` from plain arrays.

`HMM::state_sidecar` is the usual way in; this is for callers that derived the
assignment themselves — from several source files, or from a decode the engine
did not perform — so that they still write *this* format rather than inventing a
parallel one. The two arrays must be the same length (one entry per photon of
the source file).
";

%feature("docstring") tttrlib::HmmStateSidecar::count_state "
Number of photons assigned to `state`.
";

%feature("docstring") tttrlib::HmmStateSidecar::mask_for_state "
Mask selecting exactly the photons in `state`.

`TTTRMask` bits mark **excluded** events, so every photon outside `state` is
masked and `get_indices(true)` returns the state's photons.
";

%feature("docstring") tttrlib::HmmVB "
A variational posterior over $(\\pi, A, B)$.

Unlike a point estimate this carries uncertainty (`std`, `mean`) and a model-
selection score (`elbo`). The posterior is factorised as three independent
Dirichlet distributions, one per parameter row.
";

%feature("docstring") tttrlib::HmmVB::mean "
Posterior mean parameters, packaged as a model.
";

%feature("docstring") tttrlib::HmmVB::std "
Marginal posterior standard deviations, packed as `[prior | trans | obs]`.

Each entry's marginal is $\\mathrm{Beta}(a_k, a_0 - a_k)$, so $\\mathrm{sd} =
\\sqrt{a_k(a_0 - a_k) / (a_0^2 (a_0+1))}$.
";

%feature("docstring") tttrlib::cli::InputPath "
A path to open, holding a temporary file alive when the input was stdin.

`-` means stdin for every subcommand that takes an input TTTR file, so one
command's output feeds the next without the user managing an intermediate file.
It is **spooled to a temporary file**, not streamed: every container reader in
this library seeks -- a PTU reads its header, then jumps to the record block; a
PTO reads a directory at the end -- and a pipe cannot seek. Pretending otherwise
would mean either a second decoder per format or a silent failure on the formats
that jump.

The temporary is removed when this goes out of scope, including on the error
paths, which is the whole reason it is a type rather than two calls.
";

%feature("docstring") tttrlib::cli::InputPath::resolve "
Resolve `spec`. `-` spools stdin; anything else is returned unchanged and
nothing is created. False on failure, with *err filled.
";

%feature("docstring") tttrlib::cli::InputPath::display_name "
What to call this input in output that names its source: the path as given, or
`stdin` when it came down a pipe. Not the literal `-`, which would land in a
burst table's \"First File\" column and in the container's object names as a
filename nobody can resolve later.
";

%feature("docstring") tttrlib::cli::InputPath::is_spooled "
True when the input came from stdin and is being held in a temporary.
";

%feature("docstring") tttrlib::IORegistry "
The formats tttrlib currently knows about.

A function-local static behind an accessor, not a namespace-scope table:
registration has to be able to happen from another translation unit -- an io_*
module, or a plugin -- and a namespace-scope table could still be unconstructed
when the first of those runs. The decay-fit factory and TTTR::container_names()
take the same approach for the same reason.
";

%feature("docstring") tttrlib::IORegistry::formats "
Every known format, in ascending container_type order.
";

%feature("docstring") tttrlib::IORegistry::by_name "
The format called `name`, or nullptr.
";

%feature("docstring") tttrlib::IORegistry::by_container_type "
The format with this container id, or nullptr.
";

%feature("docstring") tttrlib::IORegistry::by_extension "
Every format claiming `extension`, in ascending container_type.

The order is load-bearing: it is what makes \".spc\" try SPC-130 (2) before SPC-
QC (9), which is the order the hand-written dispatcher used and which decides
what an ambiguous file is detected as.
";

%feature("docstring") tttrlib::IORegistry::add "
Add a format. Returns false if the name is already taken.

Refused rather than shadowed, deliberately: a plugin that silently replaced the
built-in \"PTU\" reader would be a supply-chain problem, not a feature.
";

%feature("docstring") tttrlib::IORegistry::remove "
Remove the format called `name`. Returns false if there is none.

Exists for one purpose: a plugin whose initialisation fails partway must leave
no trace, so the host rolls back each row it added. Not a general \"unregister\"
-- removing a format other code is holding a container id for would be a way to
make that id mean something else later.
";

%feature("docstring") tttrlib::IORegistry::generation "
Bumped on every add and remove.

Anything that caches a view of this table -- the container name map is one --
compares this to know its copy is stale. Without it, a table built before the
plugins loaded stays authoritative forever, and a plugin format is registered
but unnameable.
";

%feature("docstring") tttrlib::IORegistry::set_sniffer "
Attach a content sniffer to an already-registered format.

The predicates that recognise a PTU or an HT3 by its bytes are public API in
their own right and live with the readers, a layer above this table. Rather than
have the table reach up for them -- which would put the photon-stream data model
underneath a plain description of a format -- that layer hands them down here on
first use.
";

%feature("docstring") tttrlib::IORegistry::set_reader "
Attach a reader to an already-registered format.

See also: FileFormat::read_into.

For a container whose reader lives above core. Returns false if there is no
format of that name.
";

%feature("docstring") tttrlib::IORegistry::set_writer "
Attach a writer, and mark the format writable.

See also: FileFormat::write_from.

Sets can_write, so the two cannot disagree: a format that advertises writing
without a writer, or the reverse, is a bug that surfaces as a silent no-op at
the call site. Returns false if there is no format of that name.
";

%feature("docstring") tttrlib::IORegistry::set_stream_writer "
Attach a stream-writer factory.

See also: FileFormat::make_stream_writer

Separate from set_writer because the two capabilities are genuinely separate: a
format can be writable and not streamable (most vendor formats), and answering
\"can I acquire into this?\" with `can_write` would say yes and then fail at the
first checkpoint.
";

%feature("docstring") tttrlib::IORegistry::infer_container_type "
Identify the format of `filename:` extension, then contents.

Candidates are tried in ascending container_type order, which is not an
arbitrary choice -- it is what makes \".spc\" try SPC-130 (2) before SPC-QC (9),
reproducing the hand-written dispatcher exactly instead of by coincidence.
Returns the container id, or -1.
";

%feature("docstring") tttrlib::IORegistry::container_type_from_extension "
Container id for `filename's` extension alone, without reading it. -1 if none.
";

%feature("docstring") tttrlib::IORegistry::undetectable_claimants "
Why detection failed for `filename`, in a sentence a caller can act on.

Detection answers yes or no; this answers \"and what should I do\". Two cases it
separates, which look identical from a failed open and need different responses:

*   **Formats claim the extension but cannot be identified from content.**
    `SPC-600_256` and `SPC-600_4096` are deliberately `detectable = false` —
    four formats claim `.spc` and only two can be told apart by their bytes — so
    a caller must name one. Guessing between them on record-size divisibility is
    precisely the weak heuristic that makes a small `.png` look like a photon
    stream. Naming the candidates costs nothing and is the one thing the caller
    needs.
*   **Nothing claims the extension at all**, which is a different problem with a
    different fix.

Empty when the extension is unknown to every format.
";

%feature("docstring") tttrlib::IORegistry::extension_of "
Lowercased extension of `filename` without the dot, or \"\".
";

%feature("docstring") tttrlib::KalmanBurstSettings "
Parameters of the Kalman burst search.
";

%feature("docstring") tttrlib::KDTree "
A static k-d tree over a row-major (n_samples x n_features) table.

Built once and queried many times. The tree keeps its own copy of the data, so
the array it was built from can be changed or dropped afterwards.
";

%feature("docstring") tttrlib::KDTree::KDTree "
Build the tree over a copy of `data`. `leaf_size` is the point count below which
a node stops splitting; 32 keeps the traversal shallow without letting the
linear scan inside a leaf dominate.

The copy is deliberate: the tree outlives the call that built it, and the array
it is built from is routinely a temporary owned by a language binding.
";

%feature("docstring") tttrlib::KDTree::n_samples "
Gives the number of points in the tree.

Returns
-------
number of rows of the table the tree was built from
";

%feature("docstring") tttrlib::KDTree::n_features "
Gives the number of coordinates of every point.

Returns
-------
number of columns of the table the tree was built from; a point given to a query
must have as many values
";

%feature("docstring") tttrlib::KDTree::query "
Squared distances and indices of the `k` nearest neighbours of `point`,
including the point itself when it is part of the data. Both output buffers must
hold `k` entries; results come back sorted ascending.
";

%feature("docstring") tttrlib::KDTree::core_distances "
Distance to the `k`-th nearest neighbour of every point in the tree. `k` counts
the point itself, so `k == 1` gives zeros.

The `k` neighbours themselves are kept, because `mutual_reachability_mst` needs
a cheap upper bound on each point's shortest outgoing edge and its own nearest
neighbours are the best one available. Calling this before the MST is therefore
not just the natural order, it is the fast path.
";

%feature("docstring") tttrlib::KDTree::mutual_reachability_mst "
Minimum spanning tree of the mutual-reachability graph, as `3 * (n-1)` doubles
laid out row-major as `[source, target, weight]` with `source < target`, sorted
in the total edge order (`edge_less`) -- which is what the linkage downstream
requires and what makes the result reproducible under ties.

`core` must hold one core distance per point (typically from `core_distances`);
`alpha` divides the plain distance before the inflation, so values above one
make the hierarchy more conservative.

Borůvka over the tree, `O(n log n)` while the tree prunes. This is the kernel to
use; `mst_prim` returns the same tree and exists to check it.
";

%feature("docstring") tttrlib::KDTree::mst_prim "
The same tree, in the same order, by Prim's algorithm: `O(n^2 d)`, no tree, no
pruning, nothing clever. It is kept because it is *obviously* correct, which
makes it the thing the Borůvka above is checked against — the two must return
the same tree edge for edge, and that is what proves the total edge order is
doing its job. It was also the faster of the two above about ten dimensions
until the tie comparison moved into distance space; that is no longer true at
any dimension measured, so nothing dispatches to it.
";

%feature("docstring") tttrlib::KDTree::query_radius "
Indices of every point within distance `r` of `point` in the Minkowski `p`-norm
(`p >= 1`, `inf` allowed), the boundary included: scipy's
`cKDTree.query_ball_point` test, `sum |dx|^p <= r^p` (for `p = 2` squared
distances against `r * r`, for `inf` the largest coordinate gap against `r`).
Appended to `out` in no particular order.
";

%feature("docstring") tttrlib::KDTree::query_pairs "
Every pair `(i, j)`, `i < j`, no farther apart than `r` in the `p`-norm, flat as
`[i0, j0, i1, j1, ...]` and sorted by `(i, j)`.
";

%feature("docstring") tttrlib::KDTree::default_leaf_size "
Leaf size to build with when the caller has no opinion.

Small leaves pay off only while the bounding boxes are tight enough to prune: in
two or three dimensions a 16-point leaf beats a 128-point one by a third, and by
sixteen dimensions the ranking has reversed, because every box is visited anyway
and only the per-node overhead is left.
";

%feature("docstring") tttrlib::bimap::LeftViewProxy "
Left view accessor proxy.
";

%feature("docstring") tttrlib::LifetimeGamma "
Per-population gamma from the donor lifetime and a static FRET line.

For each label with at least `min_population` bursts whose lifetime, F_dd and
F_da are finite, E_line = line(<tau_f>) (linear interpolation of the tabulated
line, clamped at its ends) and gamma = (<F_da>/<F_dd>) (1 - E_line)/E_line, kept
when E_line lies in [e_min, e_max] and both means are positive. Populations are
combined weighted by burst count; `sigma` is the weighted spread over
sqrt(number
of populations) (NaN for a single population). `gamma` is NaN when no population
qualified. Per-population values are in the parallel vectors. A negative label
means \"in no FRET population\" (donor-only, acceptor-only, noise): these bursts
are left out. Without labels all bursts are one population.

Parameters
----------
* `line_tau_f` :
    ascending lifetimes of the line (ns).
* `line_efficiency` :
    efficiency at each lifetime.
";

%feature("docstring") pto::LinkCandidate "
A file that may be a moved link target.

See also: File::find_link_candidates
";

%feature("docstring") pto::LinkCheck "
One link, checked.

See also: File::verify_links
";

%feature("docstring") pto::LinkInfo "
What a link records.

See also: File::link
";

%feature("docstring") localization "
Functions that fit one, two or three 2D Gaussians to a small image of a spot and
give its position, width, amplitude and background.

No object is needed: all functions are called on the class. The parameters
travel in one vector of 18 values (see `fit2DGaussian`), in Python a
`tttrlib.VectorDouble`, which the fit overwrites with the result: `v =
tttrlib.VectorDouble(start)`, `tttrlib.localization.fit2DGaussian_numpy(v,
image)`, then `list(v)`. `model2DGaussian_numpy(v, rows, cols)` draws the image
of one Gaussian for given parameters. x counts the columns and y the rows of the
image, both from 0 (pixels). `tttrlib.ImageLocalizer` wraps these calls with
named results.
";

%feature("docstring") localization::fit2DGaussian "
fit2DGaussian initializes optimisation routine

Parameters
----------
* `vars` :
    vars contains the parameters that are optimized and has length 18! 0: x0, 1:
    y0, 2: A0, 3: sigma, 4: ellipticity, 5: bg, 6: x1, 7: y1, 8: A1, 9: x2, 10:
    y2, 11: A2, 12: info, contains information from the fitting algorithm 13:
    wi_nowi, outdated 14: fit_bg, asks if background is fitted. 0 -> bg is
    fitted 15: ellipt_circ, determines if elliptical fits are allowed. 1-> eps
    is fixed. 16: model, determines the model to be used: 0: model2DGaussian 1:
    modelTwo2DGaussian 2: modelThree2DGaussian 17: reserved for 2I* of the
    optimised solution
* `data` :
    the image, one vector per line

Returns
-------
the state in which the optimizer stopped
";

%feature("docstring") LogNormalPrior "
Log-normal on $x > 0$ — the natural prior for a rate or a lifetime.

Scale-free in the sense that it treats a factor-of-two error the same whether
the parameter is 0.1 ns or 10 ns, which a Gaussian does not.
";

%feature("docstring") LogNormalPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") LogNormalPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") LogNormalPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") LogNormalPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") LogNormalPrior::residuals "
Residual entries appended to the data residuals for MAP fitting.

The generic form is the signed deviance
$\\mathrm{sign}(x-\\theta^*)\\sqrt{-2[\\ln p(x) - \\ln p(\\theta^*)]}$. Outside
the support it returns one large but *finite* penalty rather than a NaN, so the
optimiser is pushed back toward the feasible region instead of losing its search
direction entirely.
";

%feature("docstring") LogNormalPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::Mat::Mat "
Copy `n_rows * n_cols` values from `src` (row-major) into a new owning matrix.
This is the zero-copy-to-owning bridge for data that arrives as a bare `const
double*` from NumPy, SWIG, or tttrlib's own flat arrays.
";

%feature("docstring") tttrlib::Mat::at "
Linear (row-major) index.
";

%feature("docstring") tttrlib::io::MatFile "
A Level-5 MAT-file as a flat tree of arrays.

Reading: construct from a path (or call read()), then walk top_level() and
node_children(). Writing: add_node() each array, attach children in MATLAB's
order (column-major elements; per struct element, the fields in field order),
mark the variables with add_top_level(), save().

Numeric and char payloads are kept as the bytes of their *storage* type
(node_real_type()), in native byte order and column-major element order: a
MATLAB double that MATLAB chose to store as miUINT8 comes back as uint8 bytes,
exactly as scipy's `mat_dtype=False` reports it.
";

%feature("docstring") tttrlib::io::MatFile::MatFile "
Read `filename`.

Exceptions
----------
* `std::runtime_error` :
    on a file that is not a Level-5 MAT-file or is truncated.
";

%feature("docstring") tttrlib::io::MatFile::read "
Read `filename`, replacing the current contents.
";

%feature("docstring") tttrlib::io::MatFile::read_buffer "
Parse a whole file already in memory.
";

%feature("docstring") tttrlib::io::MatFile::save "
Write the file. Each variable becomes one miCOMPRESSED element when `compress`
is set, a plain miMATRIX otherwise.
";

%feature("docstring") tttrlib::io::MatFile::save_buffer "
The whole file as bytes, as save() would write it.
";

%feature("docstring") tttrlib::io::MatFile::header_text "
The 116-byte descriptive text, trailing blanks and NULs removed.
";

%feature("docstring") tttrlib::io::MatFile::set_header_text "
Sets the descriptive text that save() writes at the start of the file.

The file holds 116 bytes of text: a longer text is cut, a shorter one is filled
with blanks. With an empty text save() writes \"MATLAB 5.0 MAT-file Platform:
tttrlib, Created on: \" and the local date and time.

Parameters
----------
* `text` :
    the text; default empty
";

%feature("docstring") tttrlib::io::MatFile::version "
The header's version word (0x0100 for every Level-5 writer).
";

%feature("docstring") tttrlib::io::MatFile::big_endian "
True when the file was written big-endian (\"MI\").
";

%feature("docstring") tttrlib::io::MatFile::n_nodes "
Number of nodes, top-level and nested.
";

%feature("docstring") tttrlib::io::MatFile::top_level "
The variables, in file order.
";

%feature("docstring") tttrlib::io::MatFile::node_name "
Name of an array.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
the name stored with the array; for a variable of the file (top_level) this is
the variable name
";

%feature("docstring") tttrlib::io::MatFile::node_class "
MATLAB class of an array, as a number of MatClass.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
1 cell, 2 struct, 3 object, 4 char, 6 double, 7 single, 8 int8, 9 uint8, 10
int16, 11 uint16, 12 int32, 13 uint32, 14 int64, 15 uint64 (in Python
tttrlib.MAT_CELL and so on); -1 (MAT_UNREADABLE) for a variable that could not
be read, see node_error()
";

%feature("docstring") tttrlib::io::MatFile::node_complex "
Says whether an array has an imaginary part (node_imag).

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
true for a complex array
";

%feature("docstring") tttrlib::io::MatFile::node_logical "
Says whether an array is a MATLAB logical array (true/false values).

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
true for a logical array
";

%feature("docstring") tttrlib::io::MatFile::node_global "
Says whether a variable is marked as global in the file.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
true for a global variable; always false for an array inside a cell or a struct
that was read from a file
";

%feature("docstring") tttrlib::io::MatFile::node_dims "
Dimensions of an array, as MATLAB counts them (rows, columns, ...).

The values of the array are stored column by column: the first index runs
fastest.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
the size along each dimension (elements)
";

%feature("docstring") tttrlib::io::MatFile::node_real_type "
Storage type of the bytes of the real (or only) part, as a number of
MatDataType.

This is the type the bytes of node_real() have. It can be smaller than the
class: MATLAB may store a double array of small whole numbers as uint8.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
1 int8, 2 uint8, 3 int16, 4 uint16, 5 int32, 6 uint32, 7 single, 9 double, 12
int64, 13 uint64, 16 UTF-8, 17 UTF-16, 18 UTF-32 (in Python tttrlib.MI_INT8 and
so on); 0 for a cell, a struct and an object read from a file
";

%feature("docstring") tttrlib::io::MatFile::node_imag_type "
Storage type of the bytes of the imaginary part, as a number of MatDataType.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
the type of the bytes of node_imag(), numbered as in node_real_type(). For an
array read from a file it is 0 unless the array is complex; for a node made with
add_node() it is the real type when no other type was given
";

%feature("docstring") tttrlib::io::MatFile::node_n_fields "
Number of struct/object fields.
";

%feature("docstring") tttrlib::io::MatFile::node_field_name "
Name of field `k` (fields are exposed one at a time so no binding needs a
string-vector type).
";

%feature("docstring") tttrlib::io::MatFile::node_class_name "
Name of the MATLAB class of an object (array class 3, MAT_OBJECT).

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
the class name; empty for every array that is not an object
";

%feature("docstring") tttrlib::io::MatFile::node_children "
The arrays inside a cell, a struct or an object, as node indices.

A cell has one child per element, column by column. A struct or object has, for
each of its elements column by column, one child per field, in the order of the
fields.

Parameters
----------
* `i` :
    index of the node, 0 to n_nodes() - 1; another index raises an error

Returns
-------
indices of the child nodes; empty for a numeric or char array
";

%feature("docstring") tttrlib::io::MatFile::node_error "
Why an MAT_UNREADABLE node could not be read.
";

%feature("docstring") tttrlib::io::MatFile::node_real "
Payload bytes of the real (or only) part.
";

%feature("docstring") tttrlib::io::MatFile::node_imag "
Payload bytes of the imaginary part (empty unless complex).
";

%feature("docstring") tttrlib::io::MatFile::add_node "
Append an array; returns its index. `real_type` / `imag_type` are miTYPEs
(ignored for cells and structs).
";

%feature("docstring") tttrlib::io::MatFile::set_node_real "
Sets the bytes of the real (or only) part of a numeric or char array.

The bytes are the values in the storage type given to add_node() as real_type,
in the byte order of this machine, column by column. Their number is not checked
against the dimensions. In Python the call takes the node index and one numpy
array of uint8, for example values.astype('f8).ravel(order='F').view('u1')` for
a node with the real type double.

Parameters
----------
* `i` :
    index of the node, as add_node() returned it; another index raises an error
* `in_data` :
    the bytes
* `n_data` :
    number of bytes
";

%feature("docstring") tttrlib::io::MatFile::set_node_imag "
Sets the bytes of the imaginary part of a complex array.

The bytes are the values in the storage type imag_type of the node, laid out as
for set_node_real(). save() writes them only for a node that was added as
complex. In Python the call takes the node index and one numpy array of uint8.

Parameters
----------
* `i` :
    index of the node, as add_node() returned it; another index raises an error
* `in_data` :
    the bytes
* `n_data` :
    number of bytes
";

%feature("docstring") tttrlib::io::MatFile::add_node_field_name "
Adds a field to a struct or object node; the fields keep the order of the calls.

save() needs one child for every element and field of a struct (add_child) and
raises an error otherwise.

Parameters
----------
* `i` :
    index of the struct or object node; an unknown index raises an error
* `name` :
    name of the field
";

%feature("docstring") tttrlib::io::MatFile::set_node_class_name "
Sets the name of the MATLAB class of an object node (array class 3, MAT_OBJECT).

save() writes the name only for an object node.

Parameters
----------
* `i` :
    index of the node; an unknown index raises an error
* `name` :
    the class name
";

%feature("docstring") tttrlib::io::MatFile::add_child "
Puts one array inside another: appends a node to the children of a cell, struct
or object node.

The order of the calls is the order in the file: for a cell its elements column
by column; for a struct, element after element, the fields in the order of the
field names.

Parameters
----------
* `parent` :
    index of the cell, struct or object node; an unknown index raises an error
* `child` :
    index of the node to put inside; an unknown index raises an error
";

%feature("docstring") tttrlib::io::MatFile::add_top_level "
Makes a node a variable of the file.

save() writes the variables in the order of these calls, each with everything
inside it. A node that is neither a variable nor inside one is not written.

Parameters
----------
* `i` :
    index of the node; an unknown index raises an error
";

%feature("docstring") tttrlib::MaxTreeBurstSettings "
Parameters of the max-tree burst search.

The defaults target a dilute confocal single-molecule measurement with
millisecond transits. Note that there is no rate threshold among them: the level
at which each burst is detected is chosen per burst by the stability criterion.
";

%feature("docstring") tttrlib::MaxTreeNode "
A node of the 1D max-tree, exposed for diagnostics and testing.

In 1D a connected component is an interval, so the node is fully described by
its level and its sample range; `parent` indexes into the same node vector (-1
for the root).
";

%feature("docstring") MicrotimeLinearization "
Microtime linearization.

This module provides functionality to linearize microtimes (TAC values) from
time-resolved fluorescence measurements. The linearization corrects for non-
linear response of Time-to-Amplitude Converters (TAC) using lookup tables.

Supports per-channel linearization tables and shift corrections for up to
TTTRLIB_MAX_ROUTING_CHANNELS channels. Can be used with any time-resolved
measurement system that requires microtime correction (e.g., Becker & Hickl SPC
cards, etc.).

Based on the Seidel taclin algorithm (version 2008-01-28).

See also: TTTR
";

%feature("docstring") MicrotimeLinearization::MicrotimeLinearization "
Constructor.
";

%feature("docstring") MicrotimeLinearization::MicrotimeLinearization "
Copy constructor.
";

%feature("docstring") MicrotimeLinearization::~MicrotimeLinearization "
Destructor.
";

%feature("docstring") MicrotimeLinearization::linearize "
Linearize microtimes using configured LUTs and shifts.

Applies linearization lookup tables and channel-specific shifts to microtime
data. Uses linear interpolation between LUT entries with optional random
dithering to reduce quantization artifacts.

Parameters
----------
* `microtimes` :
    Array of microtime values to linearize (modified in-place)
* `channels` :
    Array of channel numbers (0-TTTRLIB_MAX_ROUTING_CHANNELS)
* `n_photons` :
    Number of photons to process
* `seed` :
    Random seed (default: 0 for time-based seed)
* `use_dithering` :
    Whether to apply random dithering (default: true)

Returns
-------
1 on success, 0 on failure
";

%feature("docstring") MicrotimeLinearization::set_channel_lut "
Set linearization LUT for a specific routing channel.

Parameters
----------
* `routing_channel` :
    Routing channel number (0-TTTRLIB_MAX_ROUTING_CHANNELS)
* `linearization_table` :
    Linearization table for this channel
";

%feature("docstring") MicrotimeLinearization::set_channel_shift "
Set shift value for a specific routing channel.

Parameters
----------
* `routing_channel` :
    Routing channel number (0-TTTRLIB_MAX_ROUTING_CHANNELS)
* `shift` :
    Shift value to add to linearized microtimes
";

%feature("docstring") MicrotimeLinearization::get_channel_lut "
Get linearization LUT for a specific routing channel.

Parameters
----------
* `routing_channel` :
    Routing channel number (0-TTTRLIB_MAX_ROUTING_CHANNELS)

Returns
-------
Linearization table for the channel, or empty vector if not set
";

%feature("docstring") MicrotimeLinearization::get_channel_shift "
Get shift value for a specific routing channel.

Parameters
----------
* `routing_channel` :
    Routing channel number (0-TTTRLIB_MAX_ROUTING_CHANNELS)

Returns
-------
Shift value for the channel (default: 0 if not set)
";

%feature("docstring") MicrotimeLinearization::has_luts "
Check if any channels have LUTs configured.

Returns
-------
true if at least one channel has a LUT, false otherwise
";

%feature("docstring") MicrotimeLinearization::set_channel_luts_from_array "
Set all channel LUTs from a 2D array.

Parameters
----------
* `luts` :
    2D array of LUTs [n_channels x lut_size]
* `n_channels` :
    Number of channels (first dimension)
* `lut_size` :
    Size of each LUT (second dimension)
";

%feature("docstring") MicrotimeLinearization::set_channel_shifts_from_array "
Set all channel shifts from a 1D array.

Parameters
----------
* `shifts` :
    1D array of shift values [n_channels]
* `n_channels` :
    Number of channels
";

%feature("docstring") MicrotimeLinearization::get_channel_luts_as_array "
Get all channel LUTs as a 2D array.

Parameters
----------
* `luts` :
    Output 2D array [n_channels x lut_size]
* `n_channels` :
    Number of channels (output)
* `lut_size` :
    Size of each LUT (output)
";

%feature("docstring") MicrotimeLinearization::get_channel_shifts_as_array "
Get all channel shifts as a 1D array.

Parameters
----------
* `shifts` :
    Output 1D array [n_channels]
* `n_channels` :
    Number of channels (output)
";

%feature("docstring") tttrlib::MixtureNdResult "
A fitted diagonal-covariance Gaussian mixture.

`means` and `sigmas` are row-major (n_components, n_dims) in the units of the
input; components are sorted by the mean of the first dimension.
`responsibilities` is row-major (n_rows, n_components) and `labels` the most
likely component, for every input row. A non-finite value is missing and
marginalised (the diagonal density factorises), so a row takes part with the
dimensions it has -- a donor-only burst has no acceptor lifetime; rows without
any finite value have NaN responsibilities and label -1. `bic_k`/`bic_values`
list every component number tried by `best_gaussian_mixture_nd`.
";

%feature("docstring") tttrlib::MixtureResult "
A fitted one-dimensional Gaussian mixture, components sorted by mean.

`responsibilities` is row-major `(n_samples, n_components)` over the finite
samples in input order; `labels` is the most likely component per finite sample.
`bic_k` / `bic_values` list the BIC of every component number tried by
`best_gaussian_mixture_1d` (empty for a single fit).
";

%feature("docstring") tttrlib::image_stat::Moments "
Intensity-weighted image moments, computed about the pixel-corner origin (row
index r, column index c): m00 = sum(v), m10 = sum(v*c), m01 = sum(v*r), m11 =
sum(v*r*c), m20 = sum(v*c^2), m02 = sum(v*r^2). Centroid is (m10/m00, m01/m00)
in (x=column, y=row). Values of any numeric type, optional boolean mask;
accumulation double.
";

%feature("docstring") pto::NaRange "
A run of rows that were never measured, and why.

The form a concat leaves behind: a column absent from one of twenty files is
missing for that file's whole contribution, which is one contiguous run, so a
bit per row would store a million copies of one fact. Half-open, `[first,
last)`.

`why` is the part a bit cannot carry. \"Not measured because that file did not
have this column\" is information; a zero bit is the absence of it.

At namespace scope rather than inside Column, where it belongs by meaning: a
nested class does not reach three of the four bindings, so it would have been an
opaque pointer everywhere but C++.
";

%feature("docstring") NormalPrior "
Gaussian $\\mathcal{N}(\\mu, \\sigma^2)$ — the Tikhonov/ridge prior.
";

%feature("docstring") NormalPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") NormalPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") NormalPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") NormalPrior::residuals "
Exactly $(x-\\mu)/\\sigma$ — the closed form of the generic deviance.
";

%feature("docstring") NormalPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::OptimizationStepResult "
What one step attempt did.
";

%feature("docstring") tttrlib::PairEsResult "
Pairwise corrected efficiencies of an N-chromophore measurement.

Pair p is donor `donor[p]` to acceptor `acceptor[p]` (0-based). `E` and `fc` are
row-major `(n_pairs, n_bursts)`: the value of pair p for burst b is at `p *
n_bursts + b`. Pairs are ordered by donor, in the order each donor first appears
in the requested pair list, then by the requested acceptor order.
";

%feature("docstring") tttrlib::PatternFitResult "
Result of a pattern-mixture fit.
";

%feature("docstring") Pda "
Photon Distribution Analysis class for computing histograms.

par: Matrix index convention
    Every (Nmax+1) x (Nmax+1) photon-count matrix produced or consumed by this
    class -- the model matrix from evaluate()/get_S1S2_matrix(), the
    experimental matrix from compute_experimental_histograms(), and the optional
    `s1s2` input of get_1dhistogram() -- is stored row-major with

        M[ch1 * (Nmax + 1) + ch2] == p(S1 == ch1, S2 == ch2)
     so the ROW index is channel 1 (green in a FRET experiment) and the COLUMN
    index is channel 2 (red). Feeding a transposed matrix in still runs and
    still produces a plausible-looking histogram -- it simply mirrors the
    projected axis (E <-> 1 - E), which is why the convention is spelled out
    here rather than left implicit.
";

%feature("docstring") Pda::evaluate "
Computes the S1S2 histogram.

This function computes the S1S2 histogram based on the specified parameters,
such as the maximum and minimum number of photons, background levels, and the
probability distribution.
";

%feature("docstring") Pda::Pda "
Constructor for creating a new Pda object.

Initializes a Pda object for computing Photon Distribution Analysis histograms.

Parameters
----------
* `hist2d_nmax` :
    The maximum number of photons.
* `hist2d_nmin` :
    The minimum number of photons considered.
* `background_ch1` :
    Background level in the first channel (green channel).
* `background_ch2` :
    Background level in the second channel (red channel).
* `pF` :
    Probability distribution of having a certain number of photons.
* `implementation` :
    The PdaImplementation to use (default or optimized).
";

%feature("docstring") Pda::Pda "
Pda owns _histogram_function and a PdaCallback cannot be cloned, so a copy would
double-free it.
";

%feature("docstring") Pda::append "
Appends a species to the Pda object.

A species is defined by the amplitude (fraction) and the probability of
detecting a photon in the first detection channel.

Parameters
----------
* `amplitude` :
    The amplitude (fraction) of the species.
* `probability_ch1` :
    The probability of detecting the species in the first detection channel.
";

%feature("docstring") Pda::clear_probability_ch1 "
Clears the model and removes all species from the Pda object.
";

%feature("docstring") Pda::get_amplitudes "
Returns the amplitudes of the species.

Parameters
----------
* `output_view` :
    A C type array containing the amplitude of the species.
* `n_output` :
    The number of species.
";

%feature("docstring") Pda::set_amplitudes "
Sets the amplitudes of the species.

Parameters
----------
* `input` :
    A C type array that contains the amplitude of the species.
* `n_input` :
    The number of species.
";

%feature("docstring") Pda::set_callback "
Set the callback (cb) for the computation of a 1D histogram.

The cb function reduces two-dimensional values, i.e., the intensity in channel
(ch1) and ch2, to a one-dimensional number. The cb is used to compute either
FRET efficiencies, etc.

Parameters
----------
* `cb` :
    Object that computes the value on a 1D histogram.
";

%feature("docstring") Pda::get_implementation "
Get the current PDA implementation.

Returns
-------
The current PdaImplementation.
";

%feature("docstring") Pda::set_implementation "
Set the PDA implementation.

Parameters
----------
* `impl` :
    The PdaImplementation to use.
";

%feature("docstring") Pda::get_S1S2_matrix "
Returns the S1S2 matrix that contains the photon counts in the two channels.

The matrix is recomputed first if any model parameter changed since the last
evaluate(). Row is channel 1, column is channel 2 -- see the class documentation
for the index convention.

Parameters
----------
* `output` :
    the S1S2 matrix
* `n_output1` :
    dimension 1 of the matrix (channel 1)
* `n_output2` :
    dimension 2 of the matrix (channel 2)
";

%feature("docstring") Pda::set_probability_spectrum_ch1 "
Set the theoretical probability spectrum of detecting a photon in the first
channel

The probability spectrum is an interleaved array of the amplitudes and the
probabilities of detecting a photon in the first channel

Parameters
----------
* `input` :
    a C type array containing the probability spectrum
* `n_input` :
    the number of array elements
";

%feature("docstring") Pda::get_probabilities_ch1 "
Returns the amplitudes of the species.

Parameters
----------
* `output_view` :
    A C type array containing the amplitude of the species.
* `n_output` :
    The number of species.
";

%feature("docstring") Pda::set_probabilities_ch1 "
Sets the theoretical probabilities for detecting a species in the first channel.

Parameters
----------
* `input` :
    A C type array that contains the probabilities of the species.
* `n_input` :
    The number of species.
";

%feature("docstring") Pda::get_probability_spectrum_ch1 "
Get the theoretical probability spectrum of detecting a photon in the first
channel.

The probability spectrum is an interleaved array of the amplitudes and the
probabilities of detecting a photon in the first channel.

Parameters
----------
* `output` :
    Array containing the probability spectrum.
* `n_output` :
    Number of elements in the output array.
";

%feature("docstring") Pda::setPF "
Set the probability P(F).

Parameters
----------
* `input` :
    A C type array containing the probability P(F).
* `n_input` :
    The number of elements in the input array.
";

%feature("docstring") Pda::getPF "
Get the probability P(F).

Parameters
----------
* `output_view` :
    A C type array containing the probability P(F).
* `n_output` :
    The number of elements in the output array.
";

%feature("docstring") Pda::get_1dhistogram "
Computes a 1D histogram from the 2D counting array of the two channels.

This method calculates a 1D histogram based on the 2D counting array of the two
channels.

Parameters
----------
* `histogram_x` :
    Histogram X-axis.
* `n_histogram_x` :
    Dimension of the X-axis.
* `histogram_y` :
    Array containing the computed histogram.
* `n_histogram_y` :
    Dimension of the histogram.
* `x_max` :
    Maximum x-value of the histogram.
* `x_min` :
    Minimum x-value of the histogram.
* `n_bins` :
    Number of histogram bins.
* `log_x` :
    If set to true (default is true), x-axis values are logarithmically spaced;
    otherwise, linear spacing.
* `s1s2` :
    Optional input for the S1S2 matrix. If empty (default), the Pda object's own
    S1S2 matrix is used, re-evaluating the model first if any parameter changed
    since the last evaluate(). If non-empty, this matrix is projected instead
    and the model is left untouched. The matrix must be square and laid out row-
    is-channel-1 (see the class documentation); passing its transpose mirrors
    the resulting axis.
* `n_min` :
    Minimum number of photons in the histogram. If -1 (default), the number set
    when the Pda object was instantiated is used.
* `skip_zero_photon` :
    When true, only s1s2 matrix elements i,j (i>0 and j>0) are considered.
* `amplitudes` :
    Species amplitudes (optional). Updates the s1s2 matrix of the object.
* `probabilities_ch1` :
    Theoretical probabilities of detecting the species in channel 1 (optional).
    Updates the s1s2 matrix of the object.
";

%feature("docstring") Pda::get_1dhistogram_per_species "
One projected 1D histogram per species, each at amplitude 1.

The projection is a fixed linear map and the model is linear in the species
amplitudes, so the full histogram is just `amplitudes @ rows`. For a fit that
varies only the amplitudes -- the usual species-fraction fit -- that turns an
O(hist2d_nmax^2) re-evaluation per iteration into an O(n_species * n_bins) dot
product. Call this once, then reweight; recall it when `probabilities_ch1`,
`pF`, the background or the binning change.

Parameters
----------
* `histogram_x` :
    Histogram X-axis, `n_bins` long.
* `n_histogram_x` :
    Dimension of the X-axis.
* `output` :
    Row-major `(n_species, n_bins)` matrix of projections.
* `n_output1` :
    Number of species.
* `n_output2` :
    Number of bins.
* `x_max`, `x_min`, `n_bins`, `log_x`, `n_min`, `skip_zero_photon` :
    As get_1dhistogram.
";

%feature("docstring") Pda::get_max_number_of_photons "
Get the maximum number of photons in the S1S2 matrix.

This method returns the maximum number of photons that the S1S2 matrix can
accommodate.

Returns
-------
The maximum number of photons in the S1S2 matrix.
";

%feature("docstring") Pda::set_max_number_of_photons "
Set the maximum number of photons in the S1S2 matrix.

This method sets the maximum number of photons that the S1S2 matrix can
accommodate. It also resizes the internal S1S2 matrix accordingly.

Note: The size of the pF array must agree with the maximum number of photons.

Parameters
----------
* `nmax` :
    The maximum number of photons.
";

%feature("docstring") Pda::get_min_number_of_photons "
Get the minimum number of photons in the S1S2 matrix.

This method retrieves the minimum number of photons that the S1S2 matrix can
have.

Returns
-------
The minimum number of photons.
";

%feature("docstring") Pda::set_min_number_of_photons "
Set the minimum number of photons in the S1S2 matrix.

This method sets the minimum number of photons that the S1S2 matrix can have. It
also invalidates the current S1S2 matrix to ensure it is recomputed with the new
minimum number of photons.

Parameters
----------
* `nmin` :
    The minimum number of photons to set.
";

%feature("docstring") Pda::get_ch1_background "
Get the background in the green channel.

This method returns the background value in the green channel.

Returns
-------
The background value in the green channel.
";

%feature("docstring") Pda::set_ch1_background "
Set the background in the first channel.

This method sets the background value in the green channel.

Parameters
----------
* `bg` :
    The background value to be set in the green channel.
";

%feature("docstring") Pda::get_ch2_background "
Get the background in the second channel.

This method returns the background value in the second channel.

Returns
-------
The background value in the second channel.
";

%feature("docstring") Pda::set_ch2_background "
Set the background in the second channel.

This method sets the background value in the second channel.

Parameters
----------
* `br` :
    The background value to be set.
";

%feature("docstring") Pda::is_valid_sgsr "
Check if the S1S2 histogram is valid.

This method returns true if the S1S2 histogram is considered valid, meaning that
it provides correct output for the given input parameters. The validity is set
to true after calling the evaluate method.

Returns
-------
True if the S1S2 histogram is valid, false otherwise.
";

%feature("docstring") Pda::set_valid_sgsr "
Set the S1S2 histogram validity (for testing purposes).

This method allows setting the validity of the S1S2 histogram explicitly,
primarily intended for testing purposes.

Parameters
----------
* `v` :
    True to set the S1S2 histogram as valid, false otherwise.
";

%feature("docstring") Pda::compute_experimental_histograms "
Computes experimental histograms.

This static method computes experimental histograms based on the provided TTTR
data.

Parameters
----------
* `tttr_data` :
    TTTR data input.
* `s1s2` :
    Output S1S2 matrix.
* `dim1` :
    Output dimension 1 of the S1S2 matrix.
* `dim2` :
    Output dimension 2 of the S1S2 matrix.
* `ps` :
    Output PS matrix.
* `dim_ps` :
    Output dimension of the PS matrix.
* `tttr_indices` :
    Interleaved start/stop event indices of the time windows that were counted,
    i.e. [start_0, stop_0, start_1, stop_1, ...]. Window w covers the half-open
    event range [start_w, stop_w).
* `n_tttr_indices` :
    Length of `tttr_indices` (twice the number of accepted time windows).
* `channels_1` :
    Routing channel numbers used for the first channel in the S1S2 matrix.
    Photons with this channel number are counted and increment values in the
    S1S2 matrix.
* `channels_2` :
    Routing channel numbers used for the second channel in the S1S2 matrix.
    Photons with this channel number are counted and increment values in the
    S1S2 matrix.
* `maximum_number_of_photons` :
    Maximum number of photons in the computed S1S2 matrix.
* `minimum_number_of_photons` :
    Minimum number of photons in a time window and in the S1S2 matrix.
* `minimum_time_window_length` :
    Minimum length of a time window (seconds: the unit of the macro time
    resolution of the TTTR header).

note: The returned matrix uses the same row-is-channel-1 layout as the model
    matrix, so it can be handed straight to get_1dhistogram().
";

%feature("docstring") Pda::S1S2_pF "
Calculates p(G,R) for several ratios using the same P(F).

This static method calculates p(G,R) for several ratios using the same P(F).

Parameters
----------
* `S1S2` :
    See sgsr_pN.
* `pF` :
    Input P(F).
* `Nmax` :
    Maximum number of photons.
* `background_ch1` :
    Background in the green channel.
* `background_ch2` :
    Background in the red channel.
* `p_ch1` :
    Input probabilities for channel 1.
* `amplitudes` :
    Corresponding amplitudes.
";

%feature("docstring") Pda::S1S2_pF_optimized "
Calculates p(G,R) for several ratios using the same P(F) (optimized).

This is an optimized version that uses OpenMP parallelization and dynamic
thresholding.

Parameters
----------
* `S1S2` :
    See sgsr_pN.
* `pF` :
    Input P(F).
* `Nmax` :
    Maximum number of photons.
* `background_ch1` :
    Background in the green channel.
* `background_ch2` :
    Background in the red channel.
* `p_ch1` :
    Input probabilities for channel 1.
* `amplitudes` :
    Corresponding amplitudes.
";

%feature("docstring") Pda::conv_pF "
Convolves the fluorescence matrix F1F2 with the background to yield the signal
matrix S1S2.

This static method convolves the fluorescence matrix F1F2 with the background to
produce the signal matrix S1S2.

Parameters
----------
* `S1S2` :
    Output signal matrix.
* `F1F2` :
    Input fluorescence matrix.
* `Nmax` :
    Maximum number of photons.
* `background_ch1` :
    Background in the green channel.
* `background_ch2` :
    Background in the red channel.
";

%feature("docstring") Pda::poisson_0toN "
Writes a Poisson distribution with an average lam for 0..N into a vector
starting at a specified index.

This static method generates a Poisson distribution with an average lam for
values 0 to N and writes it into the vector starting at the specified index.

Parameters
----------
* `return_p` :
    Vector to store the Poisson distribution.
* `start_idx` :
    Starting index in the vector.
* `lam` :
    Average lambda for the Poisson distribution.
* `return_dim` :
    Dimension of the vector.
";

%feature("docstring") PdaBurstLikelihood "
Burst-wise photon-partition likelihood for K-channel PDA.

The observable is a burst's photon counts split across detection channels. For a
molecule with fixed transfer efficiencies the signal photons partition
multinomially, and each channel additionally collects uncorrelated Poisson
background:

\\[
  L(F \\mid p, B) = \\sum_{b \\le F} \\Big[\\prod_c \\mathrm{Pois}(b_c;
B_c)\\Big]
                   P(n)\\, \\mathrm{Multinom}(F - b;\\, p),
  \\qquad n = N - \\textstyle\\sum_c b_c .
\\]

par: Why this is not Pda
    Pda builds a dense $(N_{max}+1)^2$ count matrix and fits a binned 1-D
    projection of it. That representation does not generalise: a dense three-
    channel simplex at $N_{max}=300$ is 217 MB and a four-channel one is 65 GB.
    This class never forms a matrix -- it evaluates the likelihood per burst, so
    it is defined for any K, has no photon cap, and is a maximum likelihood
    objective rather than a chi-square on a histogram. With K = 2 it is an
    alternative to Pda's histogram fit that stays correct where a bin holds a
    handful of bursts.

par: Evaluation
    Only the multinomial's leading $n!$ couples the channels, and it depends on
    the total background count $m=\\sum_c b_c$ rather than on how the background
    is distributed. Grouping by $m$ turns the nested sum into a one-dimensional
    sum whose coefficients are the discrete convolution of the per-channel
    series -- so the cost is $O(K\\,b\\,m_{max})$ rather than the $O(\\prod_c
    b_c)$ of summing over the background box, and no box is ever materialised.
    At $K=2$ the two are the same work; past that the box grows as the $K$-th
    power of the cutoff and the convolution does not.

Everything that depends only on the bursts -- falling factorials, the Poisson
series, the multinomial constant -- is computed once and reused for every model
point and every fit iteration. Both it and the model-side $p_c^{-b}$ table are
peak-shifted onto $(0,1]$ per channel, which leaves the per burst-and-point
inner loop free of transcendentals: there are $\\sum_c b_c$ exponentials per
burst rather than $\\prod_c b_c$.

par: Truncation
    The per-channel series may NOT be truncated on Poisson tail mass. The
    summand behaves like $\\mathrm{Pois}(b;B_c)\\,(F_c/(N p_c))^b$, which is
    order one near the optimum but grows for many steps wherever a channel
    collected far more photons than the model allows -- and there the background
    is the whole likelihood. The cutoff is taken at an effective rate $B_c
    \\max_j (F_{jc}/(N_j p_c))$, capped at the largest count the channel
    actually saw. log_background_correction() is deliberately untruncated and
    exists as the oracle for the fast path.
";

%feature("docstring") PdaBurstLikelihood::PdaBurstLikelihood "
Parameters
----------
* `counts` :
    Per-burst per-channel photon counts, row-major.
* `n_bursts` :
    Number of bursts.
* `n_channels` :
    Number of detection channels K.
* `background` :
    Mean background counts per channel (length K). Empty or all-zero takes the
    fast multinomial-only path.
* `photon_number_pmf` :
    P(n) for the signal photon number. Empty means flat.
* `tolerance` :
    Poisson tail mass discarded per channel.
";

%feature("docstring") PdaBurstLikelihood::log_likelihood "
log L of every burst under one set of channel probabilities.

Parameters
----------
* `input` :
    Channel probabilities, length K.
* `n_input` :
    Must equal the number of channels.
* `output` :
    log likelihood per burst.
* `n_output` :
    Number of bursts.
";

%feature("docstring") PdaBurstLikelihood::total_log_likelihood "
Sum over bursts of log L, for a grid of probability vectors.

The reduction is fused into the matrix product, so the (points x bursts) grid is
never materialised.

Parameters
----------
* `input` :
    Channel probabilities, row-major (n_points x K).
* `n_input1` :
    Number of model points.
* `n_input2` :
    Must equal the number of channels.
* `output` :
    Summed log likelihood per model point.
* `n_output` :
    Number of model points.
";

%feature("docstring") PdaBurstLikelihood::log_likelihood_grid "
The full (n_points x n_bursts) grid of log likelihoods.

Parameters
----------
* `input` :
    Channel probabilities, row-major (n_points x K).
* `n_input1`, `n_input2[in]` :
    Grid shape; n_input2 must equal K.
* `output` :
    Row-major (n_points x n_bursts).
* `n_output1`, `n_output2[out]` :
    Output shape.
";

%feature("docstring") PdaBurstLikelihood::get_n_bursts "
Gives the number of bursts the object was made with.

Returns
-------
number of rows of the count table given to the constructor; the likelihood
arrays have one value per burst
";

%feature("docstring") PdaBurstLikelihood::get_n_channels "
Gives the number of detection channels of every burst.

Returns
-------
number of columns of the count table given to the constructor; the background
and every point of the model must have as many values
";

%feature("docstring") PdaBurstLikelihood::get_boxes "
Background box currently in use, one entry per channel.
";

%feature("docstring") PdaBurstLikelihood::log_multinomial_pmf "
Log multinomial probability of `counts` under probabilities `p`.

The zero-background term, and on its own the whole likelihood when the
background is negligible.
";

%feature("docstring") PdaBurstLikelihood::log_background_correction "
Exact, untruncated log background correction for one burst.

Convolves the per-channel series directly in log space. This is the oracle the
truncated fast path is checked against, and the fallback wherever the fast
path's shifted sum underflows.
";

%feature("docstring") PdaCallback "
The function that `Pda.get_1dhistogram` uses to turn the photon counts of two
channels into the x value of the 1D histogram.

A plain `PdaCallback()` gives the ratio ch1 / ch2; every `Pda` starts with one.
For another quantity make a subclass in Python, write its `run(ch1, ch2)` and
give an object to `Pda.set_callback`; call `__disown__()` on the object first,
because the `Pda` deletes its callback. Shorter: `pda.histogram_function =
lambda ch1, ch2: ch2 / (ch1 + ch2)` does all of this for a Python function.
";

%feature("docstring") PdaCallback::run "
Gives the x value of the 1D histogram for one pair of photon counts.

`Pda.get_1dhistogram` calls it once for every pair of counts and keeps the
answers as long as the range and the bins of the histogram stay the same.

Parameters
----------
* `ch1` :
    number of photons in channel 1 (photons)
* `ch2` :
    number of photons in channel 2 (photons)

Returns
-------
ch1 / ch2 in this class, without a check for ch2 = 0; a subclass returns its own
quantity, for example ch2 / (ch1 + ch2)
";

%feature("docstring") tttrlib::io::PhotonHdf5Meta "
The mandatory fields a Photon-HDF5 file must carry, for writing.

Defaults describe a single-spot lifetime measurement. A caller that read a
Photon-HDF5 file should pass back what that file said, so a round trip does not
quietly re-describe the instrument.

One metadata value on its way into a file.

A tagged union rather than a variant so the header stays C++11-plain and SWIG-
free: is_text picks which of the two payloads is live.
";

%feature("docstring") tttrlib::io::PhotonHdf5Photons "
The photon arrays of `/photon_data`.

The three datasets are independently optional in practice -- files in the wild
omit any of them -- so each is flagged rather than silently returned as zeros. A
caller that needs to distinguish \"all detector 0\" from \"no detectors
recorded\" can.
";

%feature("docstring") tttrlib::PhotonMLE "
Photon-by-photon micro-time maximum-likelihood fit of bursts (lifetime,
rotation, background fraction, scatter), one detector per object.

**Model.** For a photon in polarisation `p` with micro-time interval `[a, b)`
inside the window of `p`,

    P = (1 - gamma - sigma) F_p(a, b) / Z_F + gamma B_p(a, b) / Z_B + sigma
S_p(a, b) / Z_S
    F_VV = IRF_VV (x) [exp(-k1 t) + r0 (2 - 3 l1) exp(-k2 t)]
    F_VH = IRF_VH (x) [exp(-k1 t) - r0 (1 - 3 l2) exp(-k2 t)] / G
    k1 = 1 / tau,  k2 = 1 / tau + 1 / rho
 — DecayFit23's convention. `(x)` is the exact convolution of the IRF taken as
piecewise constant per bin with the periodically summed exponential (period
`T`). `F(a, b)` is a mass over the interval and `Z_F` the mass over both
windows, so the model is normalised over the fit window. `B` is the background
pattern and `S` the IRF as the scatter shape, both piecewise constant per bin. A
one-channel detector (`mirror`) has unlabelled photons, scored by the sum of
both polarisations.

**Table.** Once per detector, for each polarisation, on a grid uniform in `log
k` (spacing `du`): the window CDF and the density at every table edge and their
`d/dlog k`. A likelihood evaluation interpolates in `log k` (cubic Hermite,
which also gives the gradient and Hessian) and in time (cubic Hermite of the CDF
from its values and slopes), so a photon's own micro-time is scored. The time
step of the table is `m` IRF bins, `m = max(1, floor(FWHM_IRF / (coarsen_n *
dt)))` unless `coarsen` sets it: nothing is coarsened when the bins are already
coarse relative to the IRF.

**Fit.** Start values from the photons (mean arrival time through the table's
window first moment; the corrected anisotropy; background rate x duration when
known), then a bounded Levenberg–Marquardt-damped Newton on `(log tau, log rho,
gamma, r0, sigma)` with the analytic gradient and Hessian, then Newton steps
with the exact model's gradient toward a stationary point. The reported
likelihood is the exact model's.

`convolution_mode: \"continuous\"` (the default) uses the piecewise-constant IRF
and fit-window normalization described above. `convolution_mode: \"fit23\"` uses
fit23's native-bin discrete convolution and full fitted-range fluorescence
normalization, and retains the supplied background bin values without
renormalizing them. For valid physical parameters and sigma=0 its per-photon
emissions equal fit23's forward-model bin values. Windows select photons without
renormalizing that full-range model. Raw TAC sub-bins share their native IRF-bin
mass uniformly; table coarsening is disabled in this mode. If the supplied
background does not sum to one, the fit23-compatible mixture does not sum to one
either. Normalize it before using it as a conditional emission distribution in a
rate-based kinetic model.

Both modes retain the per-photon API for coupling to BurstML. Neither turns
fit23's grouped P+2S objective into independent photon log probabilities, and
this Newton optimizer need not reproduce fit23's optimization trajectory.

**Configuration** (JSON, one detector; the keys of a fused-pipeline fit entry
are accepted as they are):

*   `dt` (ns per IRF bin), `period` (ns), `binning` (raw TAC channels per IRF
    bin, 1), `n` (bins per polarisation of the photon histogram; default the
    IRF's half length).
*   `irf` (`2 * nf` values, VV then VH), `background` (same, optional).
*   `polarization_resolved: false` selects a scalar decay observation: no
    anisotropy component, no G/leakage correction, every event counted once.
    With explicit `n`, scalar `n`-bin IRF/background arrays are also accepted;
    paired arrays are summed. Scalar results report NaN for anisotropy and rho.
*   `g`, `l1`, `l2`, or `setup` (fit23's setup vector,
    `setup_vector(\"photonmle\", ...)`; an entry of the configuration with the
    same name goes first).
*   Windows in bins: `sb`, `eb` (VV), `vh_sb`, `vh_eb` (VH), `fit_start`,
    `fit_stop`; `shift` (VH bins, applied to the photons as the pipeline rolls
    the VH half); `mirror`; `channels` (routing channels, even positions VV, odd
    VH, for `fit_tttr`).
*   `x0`: `[tau, gamma, r0, rho]` (fit23 order), optional fifth `sigma`; `link`:
    fit23's `-1` = held, per slot; `rho_mode`: `\"fit\"` (default), `\"perrin\"`
    (fit23's derived rho), `\"fixed\"`; `free_r0`, `free_sigma` (false).
*   Bounds: `tau_min` (1e-3), `tau_max` (the period), `rho_min` (0.01),
    `rho_max` (1e3), `gamma_max` (0.999), `sigma_max` (0.5), `r0_min` (-0.2),
    `r0_max` (0.6).
*   Table: `du` (0.1), `coarsen` (0 = from the IRF), `coarsen_n` (8).
*   `convolution_mode`: `\"continuous\"` or `\"fit23\"`; the latter preserves
    the discrete native-bin forward model and the supplied background pattern.
*   `min_photons` (0), `max_iter` (50), `exact_final` (true), `n_threads` (0 =
    OpenMP's), `background_rate_khz` (counts per ms in the detector's fitted
    windows), `background_duration_likelihood` (false): include the Poisson rate
    likelihood of the N-1 intervals between the first and last selected photons.
    This requires a measured background rate and positive duration; it assumes a
    stationary Poisson rate and does not correct for burst-search selection or
    background-rate uncertainty. A zero rate holds gamma at zero. Signal and
    background probabilities are normalized over the selected detector windows,
    and gamma is the fraction in those windows. This differs from fit23's full-
    range normalization if the windows omit model mass. `macro_time_resolution`
    (s, for durations in `fit_tttr`), `two_istar_channels` (2I*'s divisor;
    default `fit_stop`), `reject_lo`, `reject_hi` (window for reason 5).
*   `background_count_prior` (false): soft BIFL of the photon fit, with the
    expected count per burst. The gamma*N background photons of a burst are
    Poisson with mean `background_rate_khz` x burst duration: the fit adds `mu -
    gamma N ln mu + lnGamma(gamma N + 1)` to the negative log likelihood.
    Without it gamma is free and trades off against tau when the background
    pattern resembles the fluorescence (a pattern taken from out-of-burst
    photons of a sample with free dye), which inflates gamma and with it
    `r_scatter`. Needs a duration per burst (`fit_photons`' `durations`,
    `fit_csr`'s, or the TTTR in `fit_tttr`); a burst without one gets reason 3.
    Columns `expected_background` (mu) and `background_count_nll` (the term
    relative to gamma N = mu; about half a photon below mu it dips under zero).
    Not combined with the duration likelihood, and not with fit23 mode, whose
    own `soft_bifl` scores fit23's term.

Throws `std::invalid_argument` for an inconsistent configuration (an IRF of odd
length or no counts, a window outside the IRF, a TAC range longer than the
period).
";

%feature("docstring") tttrlib::PhotonMLE::fit_photons "
Fit bursts given as concatenated photons.

Parameters
----------
* `micro` :
    raw micro-times (TAC channels; `binning` of them make one IRF bin).
* `pol` :
    per photon: 0 VV, 1 VH, 2 unlabelled (both polarisations).
* `offsets` :
    `n_bursts + 1` boundaries into the photon arrays.
* `durations` :
    burst durations in ms (for the gamma start), or empty. With
    `background_duration_likelihood`, provide one positive first-to-last
    selected-photon duration per burst.
";

%feature("docstring") tttrlib::PhotonMLE::fit_tttr "
Fit bursts read from a TTTR in place: burst `b` is photons `[first[b], last[b]]`
(inclusive), classified by `channels`. No copy.
";

%feature("docstring") tttrlib::PhotonMLE::fit_csr "
Fit bursts from CSR decay rows (the fused pipeline's): row `b` holds `(column,
count)` pairs, `column = role * n_columns_per_role + bin`. Each bin is one
interval of the IRF grid, scored with its count as the weight. `durations` (ms,
one per row) are the burst durations `background_count_prior` needs.
";

%feature("docstring") tttrlib::PhotonMLE::fit23_objective "
Log-likelihood of one burst at `params = [tau, gamma, r0, rho, sigma]`.

Same photon convention as `fit_photons`. `exact` scores the closed-form model,
otherwise the table. Photons outside the windows are not scored.

Fit23's configured target at held parameters, scored from the supplied photons.
";

%feature("docstring") tttrlib::PhotonMLE::log_likelihood "
Gives the log likelihood of the photons of one burst for given model parameters.

It is the sum of `photon_log_prob` over the photons inside the fit windows;
photons outside the windows and photons with a detector code other than 0, 1 or
2 are left out. Nothing is fitted.

Parameters
----------
* `params` :
    [tau, gamma, r0, rho] and, optional, sigma as fifth value (default 0):
    lifetime (nanoseconds), fraction of background, fundamental anisotropy,
    rotational correlation time (nanoseconds), fraction of scattered light.
    Fewer than 4 values raise an error
* `micro` :
    micro time of every photon (raw TAC channels; `binning` of them make one IRF
    bin); in Python one numpy array of int32
* `n_micro` :
    number of photons; not given in Python
* `pol` :
    detector of every photon: 0 VV, 1 VH, 2 not known (scored with the sum of VV
    and VH); in Python one numpy array of int8 as long as `micro`, another
    length raises an error
* `n_pol` :
    length of `pol`; not given in Python
* `exact` :
    True (default): the model is computed in closed form; False: it is read from
    the table of the detector, which is faster and approximate

Returns
-------
the log likelihood (natural logarithm); 0 when no photon is inside the windows
";

%feature("docstring") tttrlib::PhotonMLE::photon_log_prob "
Per-photon log-probability at `params` (`-inf`-free: a photon outside the
windows gets NaN). For combining with a macro-time model (`BurstML`).
";

%feature("docstring") tttrlib::PhotonMLE::table_step "
IRF bins per table cell (the coarsening `m`).
";

%feature("docstring") tttrlib::PhotonMLE::table_nodes "
Nodes of the `log k` grid.
";

%feature("docstring") tttrlib::PhotonMLE::table_du "
Spacing of the `log k` grid.
";

%feature("docstring") tttrlib::PhotonMLE::table_bytes "
Bytes of the table.
";

%feature("docstring") tttrlib::PhotonMLE::irf_fwhm "
The IRF's full width at half maximum, ns.
";

%feature("docstring") tttrlib::PhotonMLE::table_seconds "
Seconds the table took to build.
";

%feature("docstring") tttrlib::PhotonMLE::info_json "
The resolved configuration and table geometry, as JSON.
";

%feature("docstring") tttrlib::PhotonMLEResult "
Per-burst results of a `PhotonMLE` batch, one column per quantity.

Float columns (`column`): `tau`, `rho`, `gamma`, `r0`, `sigma` (the fitted or
held parameters, ns and fractions), `r` (the model's steady-state anisotropy `r0
/ (1 + tau / rho)`), `r_scatter` (the anisotropy of the photon counts corrected
for the fitted background, DecayFit23's `r_scatter`), `r_experimental` (of the
raw counts), `log_likelihood` (exact model at the solution),
`log_likelihood_table` (the table's at the same parameters), `two_istar`
(DecayFit23's 2I* from the photons grouped per bin), `tau_start`. When the
duration likelihood is enabled, `duration_nll` is its nonnegative count
contribution relative to its own optimum, and `log_likelihood_joint` is photon
log likelihood minus that contribution. Both columns are NaN when the duration
likelihood is disabled.

Integer columns (`index_column`): `n_vv`, `n_vh` (photons scored per
polarisation; unlabelled photons of a one-channel detector count as VV),
`n_photons`, `iterations`, `converged` (1/0), `reason` (0 fitted; 1 under the
photon floor, not fitted, every float NaN; 2 not converged; 3 not finite, or no
lifetime: the fit went to one that sends no light into the window, which has its
pulse outside, and tau is NaN; 4 tau at or below half a bin; 5 tau longer than
the window; 6 gamma at its bound — the codes of the fused pipeline's fits).

The buffers do not move after the call that filled them returns, so a view stays
valid for the lifetime of this object.
";

%feature("docstring") tttrlib::PhotonMLEResult::n_bursts "
Gives the number of bursts of the fit (in Python also `len(result)`).

Returns
-------
number of bursts; every column has one value per burst
";

%feature("docstring") tttrlib::PhotonMLEResult::column_names "
Gives the names of all columns of the result.

Returns
-------
the names of the float columns in alphabetical order, then the names of the
integer columns in alphabetical order; in Python a tuple of str.
`column_view(name)` gives the values of one column
";

%feature("docstring") tttrlib::PhotonMLEResult::has_column "
Tells whether the result has a float column of this name.

Parameters
----------
* `name` :
    name of the column, for example \"tau\"

Returns
-------
True for a float column; False for an integer column and for an unknown name
";

%feature("docstring") tttrlib::PhotonMLEResult::has_index_column "
Tells whether the result has an integer column of this name.

Parameters
----------
* `name` :
    name of the column, for example \"n_photons\"

Returns
-------
True for an integer column; False for a float column and for an unknown name
";

%feature("docstring") tttrlib::PhotonMLEResult::column "
Zero-copy view of a float column (`std::invalid_argument` if unknown).
";

%feature("docstring") tttrlib::PhotonMLEResult::index_column "
Zero-copy view of an integer column (`std::invalid_argument` if unknown).
";

%feature("docstring") tttrlib::PhotonMLEResult::stats_json "
Wall seconds of the batch, threads used, and table use, as JSON.
";

%feature("docstring") tttrlib::io::PhotonSink "
Anything that ingests photons as they arrive.

One source, one buffer, many consumers: a live acquisition is written to a file
*and* correlated *and* burst-searched *and* drawn, from the same photons,
without anybody copying the stream or reading it back. This is the one interface
all of those implement, so a source knows nothing about what is downstream of it
and a consumer knows nothing about where the photons came from.

par: Events, not records
    A sink is handed decoded events — the four columns — rather than a vendor
    record stream. Decoding once at the source is what lets an FCS correlator
    and a `.spc` writer sit side by side on the same acquisition.

par: What an implementation owes
    *   submit **must not block for long.** Every sink on a hub is fed from the
        same call, so a slow one delays the others and, eventually, the
        instrument. A consumer that needs to do real work should buffer and do
        it on its own thread — which is what TTTRStreamWriter does.
    *   Returning false means *this sink has failed*, not that the photons were
        bad. A hub keeps feeding the others and reports which one broke.
    *   set_header is called once, before any events. A consumer that needs the
        clocks (a correlator's lag axis, a decay histogram's bin width) takes
        them there.
";

%feature("docstring") tttrlib::io::PhotonSink::submit "
Take `n` events. The four arrays are parallel and equal length.

The pointers are borrowed and valid only for the duration of the call: a sink
that needs to keep the events copies them. Borrowing is deliberate — with
several sinks on one hub, handing each its own copy would multiply the largest
allocation in the process by the number of consumers.
";

%feature("docstring") tttrlib::io::PhotonSink::set_header "
The clocks and the instrument header. Called once, before any events.
";

%feature("docstring") tttrlib::io::PhotonSink::flush "
Finish whatever is pending. A hub calls this on every sink at the end.
";

%feature("docstring") tttrlib::io::PhotonSink::sink_name "
What to call this sink when something goes wrong with it.
";

%feature("docstring") tttrlib::io::PhotonSink::submit_events "
submit with a length per array, for callers that pass arrays.

Not virtual and not a second path: it checks the four lengths agree and
forwards. It exists because a binding hands over four arrays that each know
their own size, and the check that they match belongs here rather than in every
language's wrapper.

Returns
-------
false, without submitting anything, if the lengths disagree.
";

%feature("docstring") tttrlib::io::PhotonStreamHub "
One photon stream, many consumers.

A hub is itself a PhotonSink, so it attaches wherever a single consumer would
and can be nested. Submitting to it submits to every attached sink, in
attachment order, from the caller's thread.

par: Why the fan-out does not buffer, and why that is not a shortcut
    The obvious design gives every sink its own queue and its own thread. This
    one does not, because the buffering belongs to whichever consumer actually
    needs it: a file writer must decouple from the disk and owns a queue for
    exactly that (TTTRStreamWriter), while a correlator or a burst search is
    arithmetic on the events and is *faster* without a hand-off. Giving
    everything a queue would add a copy and a thread hop per consumer to pay for
    a problem only one of them has.

par: No sink is dropped, and no photon is
    A slow consumer slows the hub, and the hub slows the source. That is a
    deliberate choice against the other option — discarding events for whoever
    cannot keep up — which turns a performance problem into missing data that
    nothing downstream can detect. If an acquisition cannot afford to be slowed,
    the answer is a consumer that buffers, not a hub that forgets.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::add_sink "
Attach a consumer. Not owned; it must outlive the hub.

Borrowed rather than owned so a caller can keep a typed handle to its correlator
and read the result out of it — which is the whole point of attaching one.

See also: add_owned_sink
";

%feature("docstring") tttrlib::io::PhotonStreamHub::add_owned_sink "
Attach a consumer and take ownership of it.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::remove_sink "
Detach a consumer. Safe to call for one that was never attached.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::n_sinks "
Number of consumers attached to the hub.

Returns
-------
number of sinks; a sink attached twice with add_sink() counts twice and gets
every batch of events twice
";

%feature("docstring") tttrlib::io::PhotonStreamHub::n_events "
Events handed to this hub.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::submit "
Feed every attached sink.

Every sink is offered the batch even if an earlier one failed: a broken file
writer must not silently stop the correlator that is still working. The return
is false if any sink failed, and error names the first.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::set_header "
The clocks and the instrument header. Called once, before any events.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::flush "
Finish whatever is pending. A hub calls this on every sink at the end.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::sink_name "
What to call this sink when something goes wrong with it.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::error "
Why the last submit or flush returned false.
";

%feature("docstring") tttrlib::io::PhotonStreamHub::failed_sinks "
Sinks that have failed, by name, in the order they failed.
";

%feature("docstring") tttrlib::PluginHost "
The loaded plugins, and the capabilities they contributed.

A namespace of statics rather than an injectable object: the tables it feeds --
the format registry, the container name map -- are process-wide statics
themselves, and a second host would mean two answers to \"what formats exist\".
";

%feature("docstring") tttrlib::PluginHost::ensure_loaded "
Load every plugin, once. Safe and cheap to call repeatedly.

Every entry point that could need a plugin calls this first. The work happens on
the first call; later calls are one atomic load.
";

%feature("docstring") tttrlib::PluginHost::plugins "
Every candidate found, in discovery order, whatever became of it.
";

%feature("docstring") tttrlib::PluginHost::container_for "
The container table for `container_type`, or nullptr.

How the reader path reaches a plugin format: `TTTR::read_file` asks for the
container id it was given, and if a plugin owns it, reads through this instead
of the built-in dispatch. Keeps the format description (`FileFormat`) free of
function pointers into somebody else's binary.
";

%feature("docstring") tttrlib::PluginHost::last_error "
Report a plugin's failure the way the plugin itself would.

Exposed so the read path can attribute an error to the plugin that caused it,
rather than to tttrlib.
";

%feature("docstring") tttrlib::PluginHost::set_decay_fit_registrar "
Accept decay fit models from plugins, using `registrar`.

This module sits below the fitting code -- deliberately, because that is what
lets a plugin register a *format* without dragging the fitting stack beneath the
format table. So it cannot construct a fit model itself, and the layer that can
hands down the means to, exactly as the readers hand down their content
sniffers.

Until a registrar is installed, a plugin calling `register_decay_fit` gets
TTTRLIB_UNSUPPORTED and a message saying the fitting module is not loaded --
which is an honest answer rather than a silent failure.

Parameters
----------
* `registrar` :
    Returns false if it rejects the model (a taken name).
";

%feature("docstring") tttrlib::PluginHost::decay_fits "
Every decay fit model registered by a plugin, in registration order.
";

%feature("docstring") tttrlib::PluginHost::burst_search "
The burst search registered under `name`, or nullptr.
";

%feature("docstring") tttrlib::PluginHost::burst_searches "
Every burst search a plugin registered, in registration order.
";

%feature("docstring") tttrlib::PluginHost::operation "
The operation registered under `name`, or nullptr.
";

%feature("docstring") tttrlib::PluginHost::operations "
Every operation a plugin registered, in registration order.
";

%feature("docstring") tttrlib::PluginHost::registry_entries "
Everything the loaded plugins declared for the registry, in registration order.

The registry lives in core, above this module, and pulls these into its one
table (`register_algorithm_json`, refusing a key a built-in owns). A plugin
whose init failed has none here: they are dropped with the journal before
loading returns.
";

%feature("docstring") tttrlib::PluginHost::correlation_method "
The correlation kernel registered under `name`, or nullptr.
";

%feature("docstring") tttrlib::PluginHost::correlation_methods "
Every correlation kernel a plugin registered, in registration order.
";

%feature("docstring") tttrlib::PluginHost::decay_prior "
The prior kind registered under `kind`, or nullptr.
";

%feature("docstring") tttrlib::PluginHost::decay_priors "
Every prior kind a plugin registered, in registration order.
";

%feature("docstring") tttrlib::PluginRecord "
One candidate plugin and what became of it.
";

%feature("docstring") tttrlib::PopulationSplit "
Donor-only, acceptor-only and FRET bursts and FRET sub-population labels.

Masks are per burst (1 = member). `fret_labels` is the FRET sub-population index
per burst, -1 for every burst outside the FRET class. `threshold_lo` and
`threshold_hi` are the stoichiometry cuts of the FRET class; `method` is
\"mixture\", \"threshold\", \"none\" or \"mixture_nd\". The `component_*`
vectors describe the stoichiometry mixture that placed the cuts (empty for
\"threshold\"); for \"mixture_nd\" `component_means`/`component_sigmas` are row-
major (n_components, n_dimensions) in the units of `dimensions`.
`fret_probabilities` is row-major (n_bursts, n_fret_populations): each FRET
burst's probability of belonging to each FRET sub-population (rows of other
bursts are 0). The multidimensional gating fills it from the mixture's
responsibilities; the stoichiometry gating with one-hot rows.

`acceptor_cut` is the stoichiometry below which a burst was taken as acceptor-
only (NaN when the class was not chosen by a cut in S): delta needs it, see
`direct_excitation_below_stoichiometry`.

Density-based gating (`method` \"hdbscan\") also fills `noise` (bursts HDBSCAN
left unclaimed: in no class, excluded from the factors), `cluster_labels`
(cluster per burst, -1 for noise, outliers and bursts without a declared value)
and `membership` (HDBSCAN membership strength, a rank within the cluster, 0 for
noise). The multidimensional gating of `auto_calibrate` pre-cleans its
dimensions (`flag_dimension_outliers`): `outlier` marks the bursts it removed
(also in no class, and not counted as noise), and `outlier_dimensions` /
`outlier_range` / `outlier_fence` / `outlier_lo` / `outlier_hi` give, per
dimension, the bursts outside the physical range, the bursts outside the robust
fence and the fence itself. All of these are empty when the step did not run.
";

%feature("docstring") pq_ht3_Header_t "
The following represents the readable ASCII file header portion in a HT3 file.
";

%feature("docstring") pto::Problem "
One thing File::verify found.
";

%feature("docstring") ProductPrior "
Product of independent priors on the same parameter.

How two separate beliefs about one parameter are merged: the log density is the
sum, the support is the intersection, and the residuals are the concatenation —
so a parameter can be simultaneously bounded and softly pulled toward a measured
value.
";

%feature("docstring") ProductPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") ProductPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") ProductPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") ProductPrior::residuals "
Residual entries appended to the data residuals for MAP fitting.

The generic form is the signed deviance
$\\mathrm{sign}(x-\\theta^*)\\sqrt{-2[\\ln p(x) - \\ln p(\\theta^*)]}$. Outside
the support it returns one large but *finite* penalty rather than a NaN, so the
optimiser is pushed back toward the feasible region instead of losing its search
direction entirely.
";

%feature("docstring") ProductPrior::components "
Gives the priors whose product this prior is.

Returns
-------
the priors in the order given to the constructor, in Python a tuple of
DecayFitPrior; an entry can be None
";

%feature("docstring") ProductPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::cli::Progress "
Progress event sink: mechanical bar to a tty, machine events to a JSON stream.
The counting and timing live in tttrlib::ProgressTicker.
";

%feature("docstring") tttrlib::cli::Progress::open "
Pick the channel. \"\" uses the human bar (stderr, tty only); \"none\" silences;
\"-\" or \"stderr\" writes JSONL to stderr; \"stdout\" to stdout; anything else
is a file path that gets truncated.
";

%feature("docstring") tttrlib::cli::Progress::set_job "
Name of the job (subcommand) shown in events and the bar.
";

%feature("docstring") tttrlib::cli::Progress::set_phase "
Human-readable sub-phase, shown in the bar and in events.
";

%feature("docstring") tttrlib::cli::Progress::set_total "
Total units of this job. A total of zero means \"unknown yet\"; the bar shows an
unbounded count until update(total) exceeds it.
";

%feature("docstring") tttrlib::cli::Progress::begin "
Mark the whole job started. Emits the begin event.
";

%feature("docstring") tttrlib::cli::Progress::tick "
Advance the done counter by one.
";

%feature("docstring") tttrlib::cli::Progress::update "
Set the done counter to an absolute value.
";

%feature("docstring") tttrlib::cli::Progress::finish "
Finish: emit the finish event and clear the bar line.
";

%feature("docstring") ProgressMonitor "
A reusable progress monitoring class for long-running operations.

This class provides efficient progress reporting without the overhead of
printing every iteration. It uses configurable update intervals and provides
both percentage and rate information.
";

%feature("docstring") ProgressMonitor::ProgressMonitor "
Constructor.

Parameters
----------
* `total` :
    Total number of items to process
* `operation_name` :
    Name of the operation (e.g., \"Filling pixels\")
* `update_interval` :
    How often to print updates (default: every 1% or 10000 items, whichever is
    smaller)
* `enabled` :
    Whether to enable progress monitoring (default: true)
";

%feature("docstring") ProgressMonitor::start "
Start monitoring (resets counters and timer)
";

%feature("docstring") ProgressMonitor::update "
Update progress by one item.

Returns
-------
true if progress was printed, false otherwise
";

%feature("docstring") ProgressMonitor::update "
Update progress by N items.

Parameters
----------
* `count` :
    Number of items processed

Returns
-------
true if progress was printed, false otherwise
";

%feature("docstring") ProgressMonitor::force_update "
Force print current progress regardless of interval.
";

%feature("docstring") ProgressMonitor::finish "
Finish monitoring and print final statistics.
";

%feature("docstring") ProgressMonitor::get_percentage "
Get current progress percentage.

Returns
-------
Progress as percentage (0.0 to 100.0)
";

%feature("docstring") ProgressMonitor::get_rate "
Get processing rate (items per second)

Returns
-------
Items processed per second
";

%feature("docstring") ProgressMonitor::get_eta_seconds "
Get estimated time remaining in seconds.

Returns
-------
Estimated seconds remaining, or -1 if cannot estimate
";

%feature("docstring") ProgressMonitor::is_enabled "
Check if monitoring is enabled.

Returns
-------
true if enabled
";

%feature("docstring") ProgressMonitor::set_enabled "
Enable or disable monitoring.

Parameters
----------
* `enable` :
    true to enable, false to disable
";

%feature("docstring") tttrlib::ProgressTicker "
Counter + reporter for a long-running job. Not copyable.
";

%feature("docstring") tttrlib::ProgressTicker::set_sink "
Where events go. Default: nowhere. Replace at any time.
";

%feature("docstring") tttrlib::ProgressTicker::set_job "
Job name shown in every event.
";

%feature("docstring") tttrlib::ProgressTicker::set_phase "
Sub-phase label; calling this re-reports the current fraction.
";

%feature("docstring") tttrlib::ProgressTicker::set_total "
Expected total. Setting it (re)starts the clock implicitly if begin() has not
been called yet.
";

%feature("docstring") tttrlib::ProgressTicker::begin "
Start the job: resets done to zero, starts the clock, emits \"begin\".
";

%feature("docstring") tttrlib::ProgressTicker::tick "
One more unit done; emits \"tick\" (throttled by the sink, not here).
";

%feature("docstring") tttrlib::ProgressTicker::update "
Absolute progress; emits \"tick\". Never reports past total.
";

%feature("docstring") tttrlib::ProgressTicker::finish "
Done at 100%, clock stopped, emits \"finish\".
";

%feature("docstring") tttrlib::ProgressTicker::fraction "
clamped [0,1]
";

%feature("docstring") tttrlib::ProgressTicker::eta_seconds "
-1 when unknown
";

%feature("docstring") pto::PtoAnnotation "
A note somebody wrote down. Prose for people, as against PtoTag, which is values
for programs.
";

%feature("docstring") pto::PtoCue "
One entry of a cue table: where an event ordinal sits in a payload.

Advisory, always. A cue that is wrong must cost a slower decode and never a
wrong answer, which is why a reader seeks to the nearest cue *at or before* what
it wants and decodes forward from there.
";

%feature("docstring") pto::PtoExtent "
A run of free space inside the file.

See also: File::free_extents.
";

%feature("docstring") tttrlib::io::PtoFile "
A PTO file, open for reading or for writing, with tttrlib's photon knowledge.

Everything a container does is inherited from `pto::File`; see that class for
the contract (commit, update in place, compact, tags, cues, the lock). This
class adds the members that need a photon library behind them, and overrides the
hook the container leaves open for format knowledge: classify, so that attach
and pto_bundle_files recognise a photon file by its bytes. External payloads are
ptolib file links (`pto::File::add_link`), which the container itself resolves
-- including the `_mmfdb_artifact.file_path` references of files written before
links.
";

%feature("docstring") tttrlib::io::PtoFile::create "
Create an empty container, replacing anything already at `filename`.

`pto::File::create` with tttrlib's banner: the decoding note, and where a reader
for photon containers is found.
";

%feature("docstring") tttrlib::io::PtoFile::add_inspection_trace "
Embed cheap inspection data (time trace, fluorescence decays, TTTR metadata)
into the PTO container.
";

%feature("docstring") tttrlib::io::PtoFile::add_inspection_decay "
Stores the decay histogram of one detection channel in the container, for a
quick look at a measurement without reading its photons.

The counts become an object of the kind \"decay\" with the encoding \"uint32\"
and the name \"decay_ch\" followed by the channel number. It carries three tags:
decay_channel, decay_bins and microtime_resolution_ns. A second call for the
same channel adds a second object with the same name; find() gives the last one.
Call commit() afterwards: without it the object is not part of the file.

Parameters
----------
* `channel` :
    number of the detection channel, 0 or more; a negative number is stored in
    the tag decay_channel as a very large number
* `counts` :
    counts per micro time bin; in Python a list or a numpy array of uint32
* `microtime_ns` :
    width of one micro time bin (nanoseconds)

Returns
-------
true when the object was added; false when the container is not open, is open
read-only (see error()) or counts is empty
";

%feature("docstring") tttrlib::io::PtoFile::add_inspection_metadata "
Stores the metadata of a measurement as JSON text in the container.

The text becomes an object of the kind \"metadata\" with the encoding \"json\"
and the name \"tttr_metadata\". It is stored as given and is not checked. Call
commit() afterwards: without it the object is not part of the file.

Parameters
----------
* `metadata_json` :
    the JSON text

Returns
-------
true when the object was added; false when the container is not open, is open
read-only (see error()) or the text is empty
";

%feature("docstring") tttrlib::io::PtoFile::add_inspection_data "
Stores an intensity trace, a decay histogram and metadata in one call.

Calls add_inspection_trace(), add_inspection_decay() with channel 0 and
add_inspection_metadata(), and leaves out each part that is empty. Call commit()
afterwards: without it the objects are not part of the file.

Parameters
----------
* `trace_counts` :
    counts per time bin of the intensity trace; in Python a list or a numpy
    array of uint32
* `trace_dt_s` :
    width of one time bin of the trace (seconds)
* `decay_counts` :
    counts per micro time bin; stored as the decay of channel 0
* `microtime_ns` :
    width of one micro time bin (nanoseconds)
* `metadata_json` :
    metadata as JSON text; default empty

Returns
-------
true when every part that is not empty was added; also true when all parts are
empty and nothing was added
";

%feature("docstring") tttrlib::io::PtoFile::add_sidecar_file "
Add a measurement that stays in its own file beside the container.

A ptolib file link (`pto::File::add_link`: relative path, size, SHA-256,
followed by every read), plus the mmfdb vocabulary a deposit record carries --
`_mmfdb_artifact.file_path` (the link's relative path) and
`_mmfdb_artifact.is_sidecar = \"true\"`. Kept for callers of the mmfdb profile;
anything else calls `add_link`.

Returns
-------
the uid, or 0 if the file is missing or unreadable (error).
";

%feature("docstring") tttrlib::io::PtoFile::build_cues "
Index a photon payload: where every `every_n_events`-th event is.

A pass over the payload's records, decoding nothing into memory but a chunk at a
time, that records the byte offset and macro time of every n-th event. Written
into the container's `Cues` element on the next commit.

Not done on every write, and never automatically: a container with no cues is
fully valid and a reader that finds none decodes from the start, exactly as
before this existed.

Spacing is the caller's. One cue per 10 $^6$ events on a 10 $^9$-event stream is
a thousand cues, a few tens of kilobytes, and bounds any subsequent decode to 10
$^6$ records.

Returns
-------
how many cues were built; 0 if the object holds no record stream this build can
decode, or on failure -- see error.
";

%feature("docstring") tttrlib::io::PtoFile::classify "
pto_classify_path: the sniffers first, then the extension table.
";

%feature("docstring") pto::PtoFileType "
What a file on disk would become inside a container.

The three things an object needs before its bytes: what it is for, how to decode
it, and what to call it when it leaves again.

See also: pto_classify_path.
";

%feature("docstring") pto::PtoObject "
What the container knows about one payload without decoding it.
";

%feature("docstring") tttrlib::io::PtoPhotonStream "
Photons into a container as they are measured.

See also: PtoFile::Mode::Stream
`TTTR::write` stores a measurement that is already finished. An acquisition is
the other case, and it is not the same problem: the photon count is unknown when
the file is opened, the run may last hours, and the process may be killed. That
is the case this sink exists for.

par: How the growth actually happens, and why it is not one object
    A `dstore` payload writes its column blobs and *then* a directory describing
    them, so appending rows to a column would overwrite the next column and move
    the directory. It cannot grow in place, and pretending otherwise would mean
    rewriting the whole payload per checkpoint -- O(total) work every second, on
    a file that is measured for an hour.

So a stream writes a **sequence of committed chunk objects** under one name,
`name/000000`, `name/000001`, … Nothing about the format changes, because the
reader already stacks several photons objects into one measurement in name
order, and the zero padding is what makes that order numeric. Each chunk is
complete and committed the moment it is written, which is what gives the crash
behaviour for free rather than by protocol:

*   **a killed writer keeps every checkpointed photon** -- an uncommitted chunk
    lies outside the `Segment` and is invisible, per the format's abandoned-
    write rule, and a later writer reclaims it as `Void`;
*   **a reader may open the file mid-acquisition** -- a read-only open takes no
    lock and sees the committed prefix, a consistent shorter measurement rather
    than an error or a torn read.

par: Fresh files only
    create refuses a path that exists. Appending a live stream to a container
    somebody else assembled means writing chunk objects between their objects,
    and the \"several photons objects are one measurement\" rule would then
    silently absorb theirs into the acquisition.
";

%feature("docstring") tttrlib::io::PtoPhotonStream::n_chunks "
How many chunk objects have been committed.

See also: PtoPhotonStream
";

%feature("docstring") pto::detail::PtoStoreStream "
A `dstore` object being written at a container's tail: its header goes down
first with wide, zero sizes, the store streams after it, and finish patches the
sizes. Behind pto_add_store and the container form of StoreWriter.
";

%feature("docstring") pto::detail::PtoStoreStream::handle "
positioned at payload
";

%feature("docstring") pto::detail::PtoStoreStream::payload "
where the store begins in the file
";

%feature("docstring") pto::detail::PtoStoreStream::finish "
The store took `n` bytes; returns the object's uid, or 0.
";

%feature("docstring") pto::PtoTag "
One piece of typed metadata, and what it is about.

par: What PTO guarantees, and what it does not
    A tag names its subject with target, and may name another object as its
    value with PtoType::UID. That is a labelled edge, and it is the whole of
    what the container provides. PTO does not define `derived_from`, does not
    check that a referenced UID exists, and does not detect cycles: applications
    disagree about all three, and a container that picks a winner is wrong for
    everyone else.
";

%feature("docstring") tttrlib::Random "
Centralized counter-based RNG with pluggable engines.

The counter-based `deterministic(seed, index)` is a pure function: the same
arguments always return the same value, regardless of thread count or call
order. This is the property that makes deterministic parallel sampling possible
— no locks, no per-thread state divergence, reproducible bit-for-bit across
serial and OpenMP runs.

The streaming interface (`next_u32` / `random` / `normal`) advances internal
state and is NOT thread-safe for shared instances; use one `Random` per thread,
or use the static `deterministic` draws in parallel regions.
";

%feature("docstring") tttrlib::Random::seed "
Position the stream.

Parameters
----------
* `base_seed` :
    Master seed (becomes key[0]).
* `stream_id` :
    Sub-stream id (becomes key[1]); use to get independent parallel streams from
    one master seed.
";

%feature("docstring") tttrlib::Random::seek "
Jump to draw `draw_index` of the current stream, in O(1).

Philox is a *counter-based* generator: its output is a pure function of (key,
counter), so an arbitrary position is reachable by setting the counter rather
than by generating everything up to it. This is the whole reason to choose it
for parallel work, and it is what makes a per-molecule, per-window reseed
affordable.

Equivalent to `seed(...)` followed by `draw_index` calls to `next_u32()`,
exactly — not merely statistically. The state is reproduced bit for bit, which
is what lets `SimEngine` reseed mid-run without perturbing a stream, and what
the round-trip test pins.

The two cases mirror `next_u32`'s own bookkeeping: it refills from `ctr_` and
*then* increments, so draw `n` lives in block `n/4` at offset `n%4`. Landing on
a block boundary means \"refill on the next call\" (`idx_ = 4`, counter left
*at* the block); landing mid-block means the refill has already happened, so the
buffer must be filled here and the counter left one past it.
";

%feature("docstring") tttrlib::Random::next_u32 "
Next raw 32-bit value (Philox streaming).
";

%feature("docstring") tttrlib::Random::random "
Uniform in [0, 1).
";

%feature("docstring") tttrlib::Random::random_open "
Uniform in (0, 1) — excludes both endpoints.
";

%feature("docstring") tttrlib::Random::normal "
Symmetric standard normal (Leva ratio-of-uniforms).

Same algorithm as the original SimCounterRandom — preserved so that simulation
results do not change when migrating to the shared core.
";

%feature("docstring") tttrlib::Random::selected_engine "
The engine selected by TTTR_RNG_ENGINE (or default).

Read once lazily; subsequent calls return the cached value. If
TTTR_RNG_DETERMINISTIC is off and no engine is named, PCG is chosen (faster,
non-deterministic-friendly).
";

%feature("docstring") tttrlib::Random::deterministic "
Deterministic uniform [0, 1) from (seed, index).

Pure function: two calls with the same arguments always return the same value,
regardless of thread count or call order. This is what parallel code (photon
reassignment, per-molecule simulation) must use instead of a shared mutable
generator.

Dispatches on the engine selected by TTTR_RNG_ENGINE. For Philox, PCG, and
SplitMix64 the draw is truly counter-based. For MT19937 (which is not counter-
based) it falls through to Philox so parallel determinism is never silently
lost.

Parameters
----------
* `seed` :
    Key component 0.
* `index` :
    Logical draw index (maps to the engine counter).

Returns
-------
Uniform double in [0, 1).
";

%feature("docstring") tttrlib::Random::deterministic_u32 "
Deterministic raw 32-bit value from (seed, index).

Evaluates the selected engine at the position implied by (seed, index).
";

%feature("docstring") tttrlib::io::RecordStreamWriter "
Streaming into any vendor container that is a header plus records.

PTU, HT3, SPC-130, SPC-600, SPC-QC, Confocor3, `.sm` — the formats that store a
photon as a fixed-width record appended to a file. Everything they have in
common is here; what differs is one encoder call, chosen from the record type.

par: Why this was not simply possible before
    The encoders (`TTTR::write_hht3v2_events` and its ten siblings) each kept
    `MT_ov` — the cumulative macro-time overflow counter — as a **local**
    starting at zero. That is right for writing a whole measurement and wrong
    for writing it in pieces: a second call re-emits every overflow record from
    the beginning, the reader accumulates those on top of the first chunk's, and
    every macro time after the first chunk comes back too large. The count still
    matches, which is what makes it worth stating. They now take the counter by
    pointer and this class carries it across chunks; passing null keeps the
    whole-file behaviour every existing caller relies on.

par: The record count in the header
    A vendor header states how many records follow, and it has to be written
    before any of them. This writes a placeholder, then **patches it in place**
    at each checkpoint, so a file abandoned mid-acquisition still names the
    number of records actually on disk. That is the one thing a record stream
    does worse than a container: there is no commit, so a reader has only the
    count in the header to go on, and a writer killed *between* the last record
    and the patch leaves a file claiming fewer records than it holds. The extra
    records are ignored rather than misread, which is the safe direction.
";

%feature("docstring") tttrlib::io::RecordStreamWriter::RecordStreamWriter "
Parameters
----------
* `container_type` :
    which vendor container to write.
* `record_type` :
    the record encoding, or -1 for the container's canonical one. A container
    and a record type that do not go together are refused at create rather than
    producing a file whose header disagrees with its records.
";

%feature("docstring") tttrlib::io::RecordStreamWriter::n_records "
Records written so far.

See also: n_committed for events.
";

%feature("docstring") ReferenceDecayLinearization "
TAC code widths from reference-dye decays, for when no flat-light measurement
exists.

The usual TAC linearisation (Felekyan et al., Rev. Sci. Instrum. 76, 083104,
2005) histograms uncorrelated light: every code then collects photons in
proportion to its width. This class obtains the same widths from decays of a
reference dye of unknown single lifetime, recorded with the same TAC settings,
and optionally from flat histograms (buffer, dark counts).

Model. For routing channel $ch$ the width of code $c$ (in units of the nominal
code width $\\Delta$) is \\[ w_c = S(t_c)\\, d_c, \\qquad S(t) =
\\exp\\Big(\\sum_{j=1}^{p} \\kappa_j P_j(x)\\Big), \\] with $P_j$ the Legendre
polynomials of the position $x\\in[-1,1]$ in the usable range. $S$ is the slow
(integral) non-linearity, smooth across the codes under the instrument response;
$d$ is the fast differential non-linearity, normalised to a local mean of one
over a Hann window. A decay histogram $k$ is Poisson with mean $\\Delta\\,
w_c\\, (a_k e^{-t'/\\tau} + b_k)$, where $t_c$ is the corrected time of the code
centre and $t' = t_c$ after the pulse or $t' = t_c + T$ in the pre-pulse block,
which holds the tail of the previous pulse. A flat histogram has $a_k = 0$. One
lifetime $\\tau$ is shared by every decay (one dye); $S$, $\\tau$, $a_k$ and
$b_k$ are fitted jointly by Poisson maximum likelihood (Fisher scoring), then
$d$ is updated from the data, until $d$ moves by less than a fraction of its
Poisson error.

What is identifiable. The pre-pulse block, tied to the tail by the laser period,
and flat histograms are what fix the slow part: with the tail alone, an
exponential-shaped integral non-linearity is degenerate with $\\tau$ and is
absorbed by it. The fast part is identified on scales shorter than the curvature
of the decay. Codes under the instrument response are not covered by any decay:
there $d = 1$ and only $S$ is known, unless another reference whose peak sits
elsewhere, or a flat histogram, covers them. A covered code without counts has
width zero (a missing ADC code), as does an uncovered code with no counts where
its neighbours expect more than twenty.

The widths are normalised to a mean of one over the usable range [range_start,
range_stop): the nominal code width holds for the range as a whole, and
normalising over the covered codes only would rescale the time axis whenever $S$
has a slope. Codes outside the range get width one.

Synthetic validation (3e8 photons, tau = 4 ns, IRF sigma 80 ps, 4.069 ps codes,
period 13.596 ns): sinusoidal ripple, every 16th code missing and random +-5 %
widths are recovered at chi2/n 1.0-1.5 of their Poisson errors with p = 0; an
exponential INL with p = 1 and tail + pre-pulse at chi2/n 1.5 with tau within
0.7 %; missing codes come out at exactly zero. A given code pattern also
projects onto the lifetime: over four random +-5 % patterns the lifetime
scattered by -0.026..+0.007 ns (half that at +-2 %), whatever the photon draw,
so the lifetime this returns is a by-product, not a calibration.
";

%feature("docstring") ReferenceDecayLinearization::ReferenceDecayLinearization "
Parameters
----------
* `n_codes` :
    number of raw TAC codes of every histogram
* `code_width` :
    nominal width of one code, in the unit of `period`
* `period` :
    laser period (same unit)
";

%feature("docstring") ReferenceDecayLinearization::add_decay "
Add the decay histogram of a reference dye.

Parameters
----------
* `channel` :
    routing channel; each channel gets its own widths
* `counts` :
    photons per raw code (length n_codes)
* `tail_start`, `tail_stop` :
    codes after the instrument response, where only the decay and the background
    remain
* `pre_start`, `pre_stop` :
    codes before the rise (the previous pulse's tail); -1 when the TAC window
    has none

Returns
-------
index of the histogram
";

%feature("docstring") ReferenceDecayLinearization::add_flat "
Add a flat histogram (uncorrelated light: buffer, dark counts, room light) of
the same channel and TAC settings over [start, stop).
";

%feature("docstring") ReferenceDecayLinearization::set_range "
Usable range [start, stop): Legendre coordinate and normalisation. Default: all
codes.
";

%feature("docstring") ReferenceDecayLinearization::set_free_edges "
Free widths in the first `start_codes` and the last `end_codes` of the range.

The ends of a TAC often widen steeply (the decay curves up over the last few
hundred codes of an SPC-130), faster than S can follow and too broad for d,
which is held to local mean 1. In these zones every width is estimated alone,
counts over the decay the rest of the range predicts there: w_c = sum_k y_kc /
sum_k dt lambda_k(t_c). They are left out of the lifetime / INL fit -- a free
width per code carries no information on tau -- so they cannot pull it, and S
and its Legendre coordinate cover the core between them. The widths are still
normalised over the whole range. Default 0, 0.
";

%feature("docstring") ReferenceDecayLinearization::set_gap_window "
Half-width (codes) of the local fit that gives the widths between the windows.

Between the pre-pulse window and the tail the instrument response is not
modelled, but it is smooth on a longer scale than most of the differential non-
linearity. There d is the counts over a count-weighted local quadratic of
log(counts) over +-`codes`, normalised to local mean 1. Structure slower than
about the half-width stays in the response there: from one measurement it cannot
be told from an instrumental ripple locked to the pulse, which must not go into
a LUT (okf/design/tac-ripple-vs-code-widths.md). Where the response is steep the
window is halved until the residual is what DNL and Poisson noise explain. These
widths are not flagged in get_covered. Default 16 (65 ps at 4 ps codes); 0
leaves the gap at d = 1.
";

%feature("docstring") ReferenceDecayLinearization::set_inl_order "
Order p (0..3) of the slow non-linearity S. Default 1.

0 corrects the differential non-linearity only. 1 adds an exponential-shaped
INL, identified through the pre-pulse window (without one it is degenerate with
the lifetime and the fit returns the lifetime of the uncorrected data). Higher
orders are fitted by continuation from the order below; on real Rh110 data (BH
SPC-130, three days) p = 1 was stable across days and usable-range stops, p >= 2
was not.
";

%feature("docstring") ReferenceDecayLinearization::set_window "
Half-width of the Hann window that defines the local mean of d, in codes.
Default 128 (64 aliases against a missing code every 16 codes: chi2/n 3.8
instead of 1.2).
";

%feature("docstring") ReferenceDecayLinearization::set_fixed_lifetime "
Fix the lifetime (an external input, used as given); a value <= 0 fits it.
";

%feature("docstring") ReferenceDecayLinearization::set_initial_lifetime "
Starting value of the lifetime fit. Default 3 (unit of the period).
";

%feature("docstring") ReferenceDecayLinearization::set_iterations "
Iteration limit and the convergence threshold on d in units of its Poisson
error.
";

%feature("docstring") ReferenceDecayLinearization::compute "
Run the estimate; throws std::invalid_argument on inconsistent input.
";

%feature("docstring") ReferenceDecayLinearization::get_channels "
Gives the routing channels that have at least one histogram.

Returns
-------
the channel numbers given to `add_decay` and `add_flat`, each once, in rising
order; in Python a tuple of int
";

%feature("docstring") ReferenceDecayLinearization::get_widths "
Code widths w (mean one over the usable range).
";

%feature("docstring") ReferenceDecayLinearization::get_width_errors "
Poisson error of w; zero where the code is not covered.
";

%feature("docstring") ReferenceDecayLinearization::get_covered "
1 where a decay or flat histogram covers the code, else 0.
";

%feature("docstring") ReferenceDecayLinearization::get_inl "
The slow non-linearity S per code.
";

%feature("docstring") ReferenceDecayLinearization::get_inl_coefficients "
Legendre coefficients kappa_1..kappa_p of S.
";

%feature("docstring") ReferenceDecayLinearization::get_ntac_fract "
Cumulative widths scaled to `ntac_required` bins: the NTAC_fract table the
stochastic re-binning of a flat-light LUT takes.
";

%feature("docstring") ReferenceDecayLinearization::get_time_lut "
The NTAC_fract table on a time axis: `ntac_required` bins span one laser period,
each period / ntac_required wide, and the first code of the range starts bin 0.
The recorded part of the TAC then lies at its true times from bin 0, and the
part of the period it did not record is the empty bins at the end, so a model
that wraps at ntac_required bins wraps at the period. Codes below the range map
to 0; a range longer than one period throws (the code width is wrong).
`smooth_window` > 0 builds it from the widths smoothed with a Hann window of
that half-width (codes): stage 1 of a two-stage correction (see
get_linearization).
";

%feature("docstring") ReferenceDecayLinearization::get_linearization "
Stage 2 of a two-stage correction: the linearization table on the bins of
get_time_lut(channel, ntac_required, smooth_window). A decay model multiplied by
it gives the expected counts of photons re-binned with that LUT: it is the part
of the widths the smoothed LUT left out (code-to-code DNL, waves), w / smoothed
w, carried to the corrected bins and smoothed with a Hann window of half-width
`lin_window` bins (the reference's counting noise). Mean one over the recorded
bins, one elsewhere. The photons then carry only the smooth LUT's noise; the
rest goes into the model, where it adds no noise to the data.
";

%feature("docstring") ReferenceDecayLinearization::get_lifetime "
Gives the fluorescence lifetime of the reference dye that `compute` used.

Returns
-------
the lifetime fitted together with the code widths, or the value of
`set_fixed_lifetime` when one was set (in the unit of the period); 0 before
`compute`
";

%feature("docstring") ReferenceDecayLinearization::get_lifetime_error "
Fisher standard error of the lifetime, from the last joint fit (the widths held
fixed: a lower bound).
";

%feature("docstring") ReferenceDecayLinearization::get_amplitudes "
a_k per histogram (zero for flat ones).
";

%feature("docstring") ReferenceDecayLinearization::get_backgrounds "
b_k per histogram, counts per unit time.
";

%feature("docstring") ReferenceDecayLinearization::get_iterations "
Gives the number of iterations the last `compute` needed.

Returns
-------
number of iterations, summed over the steps of the estimate (one step per order
of the slow width polynomial, at least one); 0 before `compute`. The limit of
`set_iterations` (default 60) holds for every step
";

%feature("docstring") tttrlib::PluginHost::RegistryEntry "
One declaration a plugin made for the registry: the capability (`burst_search`,
`fit`, `operation`, `correlation_method`, `prior`), the key, and the complete
JSON entry.
";

%feature("docstring") tttrlib::RidgeProjector "
Ridge (Tikhonov) least squares against one design matrix, factored once.

For an `m x n` row-major `A`, `project(y, x)` returns `x = (A^T A + lambda I)^-1
A^T y` -- the least-squares coefficients of `y` on the columns of `A`, damped
where columns are nearly collinear so that the coefficients stay bounded. The
factorisation is done once, so projecting many targets onto one basis costs one
factorisation. `lambda` is absolute, or with `relative` a multiple of the mean
diagonal of `A^T A` (`lambda = r trace(A^T A) / n`), which makes it invariant to
the scale of `A`. Hoerl & Kennard, Technometrics 12, 55 (1970).

**Two solvers, one answer, different accuracy.** `cholesky` factors `A^T A +
lambda I` (`CholeskyFactor`): cheap, but forming `A^T A` squares the
conditioning, so the coefficients carry `cond(A^T A + lambda I) * eps` of error.
`qr` factors the augmented `(m + n) x n` matrix `[A; sqrt(lambda) I]` by
Householder reflections and solves `R x = Q^T [y; 0]` (Golub & Van Loan, Matrix
Computations, 4th ed., 5.2 and 5.3): the error scales with the conditioning of
the augmented matrix, its square root. On a lifetime basis with `cond(A^T A +
lambda I)` 2.7e9 the coefficients went from 3e-7 to 4e-13 of a 50-digit
reference.
";

%feature("docstring") tttrlib::RidgeProjector::factor "
Factor for `A` (`m x n`, row-major); false if the system is singular (or, for
`cholesky`, `A^T A + lambda I` is not positive definite).
";

%feature("docstring") tttrlib::RidgeProjector::project "
`x` (n values) for the target `y` (m values).
";

%feature("docstring") tttrlib::bimap::RightViewProxy "
Right view accessor proxy.
";

%feature("docstring") tttrlib::ScaledGradVec "
`scalar * grad`, not evaluated yet.

`Dual` never uses that product on its own -- every occurrence is immediately
accumulated: `grad += val * aux` in the product rule, `grad -= val * other.grad`
in the quotient rule. Returning a plain GradVec would materialise an N-double
temporary per operation and then run a second loop to add it. This proxy is the
smallest thing that lets the multiply and the accumulate fuse into one pass,
which is the part of Eigen's expression-template machinery that actually matters
here. It holds a reference and must not outlive the expression it appears in --
which is exactly the guarantee an operand of `+=` has.
";

%feature("docstring") pto::SegmentInfo "
One segment of a column's values, as StoreReader::segment reports it.
";

%feature("docstring") tttrlib::SimCounterRandom::reset "
Position the stream: key = (base_seed, molecule_id), at draw `counter_start`.

O(1) in `counter_start`. It used to walk there by *burning* that many draws,
which is O(n) — and since `SimEngine` reseeds every molecule every window at
`window * kWindowStride`, the burn grew with the window index and made a run
quadratic in window count. At a few thousand molecules that reached ~1e10 draws
and simply never finished, which is why the Philox and Mt19937 paths appeared to
hang while Xoshiro and Pcg (whose resets were already O(1)) ran the same
workload in well under a second.

Seeking rather than burning is not an optimisation of a counter-based generator,
it is the point of one: the output is a pure function of (key, counter).
`Random::seek` reproduces the burned state bit for bit, so streams are
unchanged.
";

%feature("docstring") tttrlib::SimCounterRandom::randomNorm "
Symmetric standard normal (Leva ratio-of-uniforms; v uses signed int32).
";

%feature("docstring") tttrlib::SimDecay "
A decay pattern: the probability of each micro time bin, from which the
simulation draws the micro times of the photons.

Make one with SimDecay.from_pattern(pattern, dt, t0) from any array (values
below 0 count as 0), with SimDecay.multi_exponential(amplitudes, lifetimes,
n_bins, dt) or, with an instrument response, with
SimDecay.multi_exponential_with_irf(...). Give it to a species
(SimSpecies.decay) or to the background (SimSystem.set_background_decay). pdf()
gives the pattern scaled to the sum 1 and n_bins() its length. The bin width dt
and the start t0 are in nanoseconds. The engine wraps a drawn time at the laser
period and puts it on the micro time channels of SimIntegrator. An object made
without a pattern is empty: its photons get the micro time 0.
";

%feature("docstring") tttrlib::SimDecay::n_bins "
Number of bins of the pattern.

Returns
-------
number of bins, each dt wide (dt in nanoseconds); 0 for an empty decay
";

%feature("docstring") tttrlib::SimDecay::pdf "
Normalised probability of micro-time bin `bin` (0 outside the axis).

The alias table samples in O(1) but cannot be read back as a density, so the
normalised pattern is kept beside it. That is what makes one `SimDecay` both
*draw* a micro-time and *score* one, which is the point: a simulator and a
likelihood that share an object cannot drift apart the way two implementations
of the same decay silently do.
";

%feature("docstring") tttrlib::SimDecay::pdf "
The whole normalised density, summing to 1 (empty when the pattern was).
";

%feature("docstring") tttrlib::SimDecay::sample_ns "
Draw a micro-time (ns) from the pattern (alias sampling + sub-bin jitter).
";

%feature("docstring") tttrlib::SimDecay::multi_exponential_pattern "
Unnormalised multi-exponential density Σ a_c·exp(-t/τ_c) over `n_bins`.
";

%feature("docstring") tttrlib::SimDecay::gaussian_irf "
A Gaussian IRF pattern (one convenient IRF shape; any array works as an IRF).
";

%feature("docstring") tttrlib::SimDecay::convolve "
Full (linear) convolution of a decay with an IRF pattern, truncated to `sig`'s
length.
";

%feature("docstring") tttrlib::SimDecay::from_pattern "
Build from an arbitrary (unnormalised) density over micro-time bins.
";

%feature("docstring") tttrlib::SimDecay::multi_exponential "
Multi-exponential decay (no IRF).
";

%feature("docstring") tttrlib::SimDecay::multi_exponential_with_irf "
Multi-exponential convolved with an arbitrary IRF pattern (bin width `dt`,
starts at bin 0).
";

%feature("docstring") tttrlib::SimEmitter "
A single point fluorophore instance.
";

%feature("docstring") tttrlib::SimEncodedRecords "
Raw encoded record bytes plus the running macro-time-overflow counter.
";

%feature("docstring") tttrlib::SimEngine "
Assembles a sample, an excitation grid and per-channel detection grids, and runs
the simulation, accumulating abstract photon records.
";

%feature("docstring") tttrlib::SimEngine::SimEngine "
Parameters
----------
* `sample` :
    species/kinetics/background/box + fluorophore population.
* `excitation` :
    excitation intensity fields, one per ALEX laser (size == n_lasers). A single
    grid ⇒ one laser (no alternation, current behavior).
* `detection` :
    detection efficiency grid per channel (size == n_channels); empty ⇒ uniform
    detection (efficiency 1 everywhere).
* `settings` :
    time-step, seeds, stopping condition.
";

%feature("docstring") tttrlib::SimEngine::SimEngine "
Back-compat single-excitation-grid constructor (delegates to the vector form).
";

%feature("docstring") tttrlib::SimEngine::set_dipole_tensors "
Dipole-orientation tensors of the fields, from a vectorial optics model
(Richards-Wolf focus, dipole-resolved detection through a pinhole and
polarizers). `exc6`: 6 grids, the components xx yy zz xy xz yz of the
photoselection tensor M = Re(E E*) per voxel. `det6`: n_channels x 6 grids
(channel-major), the collection tensors C_j. When set, a species with anisotropy
(r0, D_rot, l1 or l2 non-zero) under laser 0 is excited at rate 3 o.M.o
(isotropic mean tr M) and each photon goes to channel j with weight q_j 3
e.C_j.e (isotropic mean tr C_j); unassigned weight is lost (exact thinning). The
l1/l2 factors are not used then: the polarization mixing of the objective, its
dependence on the pupil fill and the pinhole, and the polarizer leakage are in
the tensors. The scalar excitation / detection grids should be tr M and tr C_j
(isotropic species use them).
";

%feature("docstring") tttrlib::SimEngine::has_dipole_tensors "
Says whether dipole tensors are set (set_dipole_tensors).

Returns
-------
true when tensors are set; false at the start and after set_dipole_tensors()
with two empty lists
";

%feature("docstring") tttrlib::SimEngine::run "
Advance the simulation until `n_ph_max` (or `max_windows`) is reached.
";

%feature("docstring") tttrlib::SimEngine::step "
Advance exactly `n_windows` time windows (streaming/stepwise use).
";

%feature("docstring") tttrlib::SimEngine::run_independent "
Independent single-molecule execution over a fixed horizon of `n_windows`: each
molecule's whole timeline is simulated on its own (coasting far from the focus,
fine-stepping near it) and the photon streams are merged. Embarrassingly
parallel across molecules. `run()` dispatches here when `independent_molecules`
is set.
";

%feature("docstring") tttrlib::SimEngine::run_independent_budgeted "
Independent mode under a **photon budget**. The independent engine is inherently
fixed-duration — every molecule's birth count `Poisson(rate_in·W)` and birth
time `U[0,W)` are functions of the horizon `W`, so a short run cannot be
extended without changing the realization. Instead the horizon is *searched*:
simulate a cheap pilot, extrapolate the horizon needed for `n_ph_max` photons,
re-simulate, and truncate the merged stream at exactly the budget. Every attempt
reseeds the global streams, so the surviving realization is a pure function of
(seeds, horizon) and does not depend on how many attempts preceded it. Stops at
whichever of `n_ph_max` / `max_windows` binds first, matching the fixed-`dt`
engine. Returns the horizon actually simulated.
";

%feature("docstring") tttrlib::SimEngine::run_scan "
Run a CLSM raster scan: for each pixel, position the fields and dwell, emitting
photons + frame/line/pixel markers into the record stream (event_type 1 =
marker). The resulting records build a marker-annotated TTTR consumable by
CLSMImage.
";

%feature("docstring") tttrlib::SimEngine::set_trajectory_reporter "
Record all molecules' positions/state every `stride` windows (0 = off). Set
before run().
";

%feature("docstring") tttrlib::SimEngine::trajectory_frame "
Window index of every row of the recorded molecule trajectory.

The trajectory has one row for every snapshot and every molecule alive in it. A
snapshot is taken at the start of each time window whose index is a multiple of
the stride given to set_trajectory_reporter(). The six trajectory arrays have
the same length and belong together row by row. Nothing is recorded in a run
with independent_molecules, and no snapshot is taken in the windows that
per_molecule_skip jumps over.

Returns
-------
window indices, one per row; the time of a row is the index x SimIntegrator.dt
";

%feature("docstring") tttrlib::SimEngine::trajectory_id "
Molecule id of every row of the recorded molecule trajectory (see
trajectory_frame).

Returns
-------
molecule ids, one per row; ids count from 0 in the order the molecules were made
";

%feature("docstring") tttrlib::SimEngine::trajectory_species "
Species (state) of the molecule in every row of the recorded molecule trajectory
(see trajectory_frame).

Returns
-------
species indices, one per row
";

%feature("docstring") tttrlib::SimEngine::trajectory_x "
x position of the molecule in every row of the recorded molecule trajectory (see
trajectory_frame).

A molecule that is skipped far from the focus (per_molecule_skip) keeps the
position at which it was put to sleep until it wakes.

Returns
-------
x positions (µm), one per row
";

%feature("docstring") tttrlib::SimEngine::trajectory_y "
y position of the molecule in every row of the recorded molecule trajectory (see
trajectory_frame and trajectory_x).

Returns
-------
y positions (µm), one per row
";

%feature("docstring") tttrlib::SimEngine::trajectory_z "
z position of the molecule in every row of the recorded molecule trajectory (see
trajectory_frame and trajectory_x).

Returns
-------
z positions (µm), one per row
";

%feature("docstring") tttrlib::SimEngine::set_state_log "
Record the state trajectory: every species/state change, exactly when it
happens.

Complementary to `set_trajectory_reporter`, which samples every molecule on a
fixed stride. A stride cannot see a state that is entered and left between two
samples, so it biases any time-average of a state-dependent observable whenever
the exchange is fast compared with the stride — which is the regime that is
usually interesting. This log is *event-based* instead: nothing is written while
a molecule sits in a state, and a transition is written with the time it
occurred, so occupation times are exact and the cost is proportional to the
number of transitions rather than to the run length.

The log is self-contained: a birth (`from == -1`) records a molecule's initial
state and a death (`to == -1`) records it leaving the box, so a reader never has
to guess what a molecule was doing before its first transition. Off by default;
set before run().

See also: state_occupancy (Python) for the time-averaged occupancy this is
    usually reduced to. Enabling records every live molecule's current state as
    a birth, so the log describes the whole population from the moment it is
    switched on rather than only the molecules that happen to be created later.
";

%feature("docstring") tttrlib::SimEngine::state_log "
Says whether the state log is on (set_state_log).

Returns
-------
true when every change of state is recorded; default false
";

%feature("docstring") tttrlib::SimEngine::state_window "
macro-window
";

%feature("docstring") tttrlib::SimEngine::state_time "
within-window time
";

%feature("docstring") tttrlib::SimEngine::state_molecule "
Molecule id of every row of the state log.

The log has one row per birth, change of state and death of a molecule.
state_window(), state_time(), state_from() and state_to() give the other values
of the same row.

Returns
-------
molecule ids, one per row, in the order of recording
";

%feature("docstring") tttrlib::SimEngine::state_from "
-1 = birth
";

%feature("docstring") tttrlib::SimEngine::state_to "
-1 = death
";

%feature("docstring") tttrlib::SimEngine::n_state_events "
Number of rows of the state log.

Returns
-------
number of recorded births, changes of state and deaths; 0 when the log was never
on
";

%feature("docstring") tttrlib::SimEngine::write_trajectory_hdf5 "
Write the recorded trajectory to an HDF5 file (group /trajectory). Requires
HDF5.
";

%feature("docstring") tttrlib::SimEngine::settings "
The integrator settings this engine was built with (dt, channel count, laser
period, ...). Read-only: the precomputed per-species tables depend on them, so
they are fixed at construction.
";

%feature("docstring") tttrlib::SimEngine::system "
The simulated sample (species, kinetics, background, box).
";

%feature("docstring") tttrlib::SimEngine::set_num_threads "
Cap worker threads (0 = hardware concurrency; one where no thread can be
started). Set before run()/step().
";

%feature("docstring") tttrlib::SimEngine::set_parallel_threshold "
Parallelise a window only when this many molecules are alive (0 keeps the
default).
";

%feature("docstring") tttrlib::SimEngine::macro_window "
data_T
";

%feature("docstring") tttrlib::SimEngine::arrival_time "
data_t (within window)
";

%feature("docstring") tttrlib::SimEngine::channel "
detector ch (or marker ch)
";

%feature("docstring") tttrlib::SimEngine::emitting_species "
Species (state) the emitting molecule was in, for every record of the stream.

Returns
-------
one value per record: the species index for a photon of a molecule, the number
of species (SimSystem.n_species) for a background photon, -1 for a marker
";

%feature("docstring") tttrlib::SimEngine::emitting_molecule "
Id of the molecule that emitted, for every record of the stream.

Returns
-------
one value per record: the molecule id for a photon of a molecule, 0 for a
background photon (emitting_species() tells it from molecule 0), -1 for a marker
";

%feature("docstring") tttrlib::SimEngine::event_type "
0 = photon, 1 = marker
";

%feature("docstring") tttrlib::SimEngine::micro_time "
FLIM micro-time channel
";

%feature("docstring") tttrlib::SimEngine::n_photons "
Number of records in the stream so far: photons and markers together.

This is the length of the record arrays (macro_window, arrival_time, channel,
micro_time, event_type, emitting_species, emitting_molecule). The limit n_ph_max
counts photons only.

Returns
-------
number of records
";

%feature("docstring") tttrlib::SimEngine::current_window "
Index of the time window that is simulated next: the number of windows done so
far.

Returns
-------
window index; the simulated time is the index x SimIntegrator.dt
";

%feature("docstring") tttrlib::SimEngine::n_molecules "
Number of molecules that are alive at this moment.

Returns
-------
number of molecules; 0 after a run with independent_molecules, which keeps no
molecules
";

%feature("docstring") tttrlib::SimEngine::alex_period "
macro-time units (0 = off)
";

%feature("docstring") tttrlib::SimEngine::n_lasers "
number of excitation lasers
";

%feature("docstring") tttrlib::SimEngine::get_state "
Immutable snapshot of the live molecules + counters (OpenMM-style `State`). Not
meaningful in independent-molecule mode (which keeps no live pool).
";

%feature("docstring") tttrlib::SimEngine::encode "
Encode the accumulated records with `enc` (no array marshalling needed across
the language boundary — convenience for the bindings).
";

%feature("docstring") tttrlib::SimEngine::diffusion_state "
State of the random generator that makes the molecules: start positions, entries
through the surface of the box and dipole orientations.

The random numbers of the single molecules (motion, emission, changes of state)
are not part of it: they start anew in every window from the two seeds, the
window index and the molecule id (the worker thread with rng_scope PerThread).

Returns
-------
the state as SimRngState: 624 state words, left and pos
";

%feature("docstring") tttrlib::SimEngine::emission_state "
State of the random generator that draws the background photons and their micro
times.

Returns
-------
the state as SimRngState: 624 state words, left and pos
";

%feature("docstring") tttrlib::SimEngine::from_json "
Build a fully-configured engine from a JSON config string. Seeds, RNG backend
and scope, species, kinetics, background, box, population, excitation and per-
channel detection fields, and discrete emitters are all JSON-driven. (Large
multi-channel emitter TIFFs are still loaded via set_emitter_grid.) Returns a
heap-allocated engine; the caller owns it (SWIG: newobject).
";

%feature("docstring") tttrlib::SimEngine::default_json "
A documented default configuration as a JSON string (template for editing).
";

%feature("docstring") tttrlib::SimGrid "
A regular 3D scalar grid in physical (µm) coordinates.

Storage is row-major with x fastest: `data[((iz*ny)+iy)*nx + ix]`. `(x0,y0,z0)`
is the physical position of voxel-centre `[0,0,0]`; `(dx,dy,dz)` the spacing.
Sampling outside the grid returns 0.
";

%feature("docstring") tttrlib::SimGrid::index "
Position of a voxel in the flat array `data`: (iz x ny + iy) x nx + ix.

The indices are not checked. A grid made by a radial builder or by
analytic_gaussian3d has no voxels (nx, ny and nz are 0), so there is nothing to
index.

Parameters
----------
* `ix` :
    voxel index along x, 0 to nx - 1
* `iy` :
    voxel index along y, 0 to ny - 1
* `iz` :
    voxel index along z, 0 to nz - 1

Returns
-------
index into `data`
";

%feature("docstring") tttrlib::SimGrid::at_voxel "
Value stored in one voxel, without interpolation.

The indices are not checked: an index outside the grid reads outside the data.
Use at() for the value at a position in µm.

Parameters
----------
* `ix` :
    voxel index along x, 0 to nx - 1
* `iy` :
    voxel index along y, 0 to ny - 1
* `iz` :
    voxel index along z, 0 to nz - 1

Returns
-------
the stored value (in the unit of the field)
";

%feature("docstring") tttrlib::SimGrid::set_voxel "
Sets the value of one voxel.

The indices are not checked: an index outside the grid writes outside the data.

Parameters
----------
* `ix` :
    voxel index along x, 0 to nx - 1
* `iy` :
    voxel index along y, 0 to ny - 1
* `iz` :
    voxel index along z, 0 to nz - 1
* `v` :
    the value to store (in the unit of the field)
";

%feature("docstring") tttrlib::SimGrid::build_bbox "
Build the reject box around voxels with value > `threshold_frac`·peak (abs).
`threshold_frac <= 0` bounds only strictly-nonzero voxels (exact early-out). A
grid with no qualifying voxels, or `threshold_frac >= 1`, disables the box.
";

%feature("docstring") tttrlib::SimGrid::clear_bbox "
Disable the two-step reject (restore exact `at()`).
";

%feature("docstring") tttrlib::SimGrid::has_bbox "
Says whether a reject box is in use (build_bbox).

With a box, at() gives 0 for every position outside the box without looking at
the voxels.

Returns
-------
true after build_bbox() found voxels above its threshold; false at the start,
after clear_bbox() and always for a grid without voxels (radial or analytic)
";

%feature("docstring") tttrlib::SimGrid::radial_extent "
Physical half-extents of the radial table (rho_max, |z|max); false when not
radial.
";

%feature("docstring") tttrlib::SimGrid::at "
Trilinearly interpolated value at physical position (x,y,z); 0 outside the grid
(or the analytic Gaussian value when in analytic mode).
";

%feature("docstring") tttrlib::SimGrid::radial_from "
Build the radial table by sampling `f(rho, z)` over the requested extents.
";

%feature("docstring") tttrlib::SimGrid::analytic_gaussian3d "
Analytic 3D-Gaussian excitation field A·exp(-2((x²+y²)/w0² + z²/z0²)) —
evaluated on the fly, no voxels. Drop-in replacement for `gaussian3d` in the
engine.
";

%feature("docstring") tttrlib::SimGrid::gaussian3d "
Fill a grid from a 3D-Gaussian intensity `A·exp(-2((x²+y²)/w0² + z²/z0²))`.

Convenience only (matches the legacy `focus_3dgauss` shape, amplitude `A`). The
grid spans ±extent about the origin at the given isotropic `spacing`.
";

%feature("docstring") tttrlib::SimGrid::gaussian_lorentzian "
Fill a grid from the Gaussian–Lorentzian confocal MDF.

The lateral profile is Gaussian with a beam waist that expands along z as `w(z)
= w0·sqrt(1 + (z/zR)²)` (Rayleigh range `zR`), giving the standard FCS molecule-
detection function `A·(w0/w(z))²·exp(-2·(x²+y²)/w(z)²)`. This is the physically-
motivated confocal focus (vs. the separable 3D Gaussian above); for `zR → ∞` it
reduces to a cylinder, and near the focus it matches `gaussian3d`.
";

%feature("docstring") tttrlib::SimGrid::from_radial "
Fill a 3D grid from a radially-symmetric numeric/measured PSF sampled on the
half-plane `(r, z)` with `r = sqrt(x²+y²) ≥ 0` (PyBroMo `NumericPSF`
convention).

`rz` is row-major `[iz*nr + ir]`, `nr`×`nz`, with spacings `r_step`/`z_step`
(µm) and `z` centred (`z ∈ [-(nz-1)/2·z_step, …]`). Each output voxel is filled
by bilinear interpolation of `rz` at `(sqrt(x²+y²), z)` (cylindrical symmetry),
so a measured or vectorial-diffraction PSF becomes a `SimGrid` usable as
excitation or detection. Values outside the tabulated range clamp to 0.
";

%feature("docstring") tttrlib::SimGrid::gaussian3d_radial "
Cylindrically symmetric variants: store the field on a `(rho, z)` table.

Same physics as the builders above **when the PSF really is symmetric about the
optical axis**, and much cheaper: the azimuth carries no information, so
dropping it shrinks an 81x81x161 lattice (8.5 MB) to 41x161 (53 kB) and replaces
the trilinear interpolation with a bilinear one. On a 400k-window run the fine-
grid PSF cost falls from 11.4 s to about 4 s, because the table stops missing
cache on every lookup.

These are **opt-in and less general**. A radial table cannot represent an
astigmatic focus, a tilted or comatic PSF, or anything else that varies with
azimuth -- for those the full lattice above is required, and is still the
default. Choose the radial form when the symmetry is real; choose the lattice
when it is not, or when unsure.
";

%feature("docstring") tttrlib::SimGrid::gaussian_lorentzian_radial "
Makes the Gaussian-Lorentzian focus of gaussian_lorentzian() as a table over the
distance from the optical axis and z.

The value at (x, y, z) is amplitude x (w0/w(z))^2 x exp(-2 (x^2 + y^2) / w(z)^2)
with w(z)^2 = w0^2 (1 + (z/zR)^2). The table runs from 0 to extent_xy in the
distance from the axis and from -extent_z to +extent_z in z; at() interpolates
in it and gives 0 outside. The grid has no voxels: nx, ny, nz are 0 and `data`
is empty.

Parameters
----------
* `w0` :
    beam waist in the focal plane, the 1/e^2 radius (µm)
* `zR` :
    Rayleigh range (µm); 0 or less gives a beam of the same width at every z
* `extent_xy` :
    largest distance from the optical axis in the table (µm)
* `extent_z` :
    half length of the table along z (µm)
* `spacing` :
    step of the table in both directions (µm)
* `amplitude` :
    value at the centre of the focus; default 1.0

Returns
-------
the grid, for use as an excitation or detection field
";

%feature("docstring") tttrlib::SimGrid::from_radial_table "
Keep a measured `(r,z)` PSF in its own coordinates instead of expanding it to a
lattice. The input is already cylindrically symmetric, so this loses nothing.
";

%feature("docstring") tttrlib::SimGrid::uniform "
A grid of constant value (e.g. a uniform detection profile / CEF = 1).
";

%feature("docstring") tttrlib::SimIntegrator "
Engine time-step, stopping condition, RNG seeds, and RNG backend.
";

%feature("docstring") tttrlib::SimMarkerConfig "
Marker channel/type conventions (defaults match tttrlib::CLSMSettings).
";

%feature("docstring") tttrlib::SimMicrotimeEncoder "
Configurable encoder from abstract simulated photons to TCSPC records.

Fields mirror the legacy `data2spc_tac` parameters. The CW path
(`pulsed_exc==0`) derives the micro-time (TAC) deterministically from the sub-
period phase and uses no RNG; the pulsed path samples the TAC from an inverse-
CDF (`F`/`lookup`).

`reverse_tac` selects whether the TAC is written in B&H reverse start-stop
order; set it to `true` to reproduce the legacy `data2spc_tac` output byte-for-
byte.
";

%feature("docstring") tttrlib::SimMicrotimeEncoder::encode "
Encode photon records into the configured `format`'s hardware records.

Parameters
----------
* `mt_overflow_in` :
    initial overflow counter (for streaming continuation).

Exceptions
----------
* `std::invalid_argument` :
    for formats produced via `TTTR::write` (PTU/HT3).

Parameters
----------
* `data_micro` :
    optional simulated micro-time channel per photon. When non-null the TAC is
    taken directly from it (faithfully preserving the FLIM/lifetime axis and any
    micro-time filters); when null the TAC is derived (pulsed inverse-CDF or CW
    phase).
";

%feature("docstring") tttrlib::SimMicrotimeEncoder::file_bytes "
Prepend the configured format's file header to a raw record byte stream.
";

%feature("docstring") tttrlib::SimPcgRandom::reset "
Position the stream: sequence (stream id) = molecule id; seed folds base+window.
";

%feature("docstring") tttrlib::SimRandom "
MT19937 generator matching the legacy simulator stream (integers) with a
corrected symmetric normal variate.
";

%feature("docstring") tttrlib::SimRandom::SimRandom "
deterministic default seed
";

%feature("docstring") tttrlib::SimRandom::seed "
(re)initialise from a seed
";

%feature("docstring") tttrlib::SimRandom::init_by_array "
Seeds the generator from several numbers, as init_by_array of the MT19937
reference code does.

The same key gives the same random numbers. In Python the call takes one
argument, a numpy array of uint32, in place of key and key_length. The key needs
at least one value.

Parameters
----------
* `key` :
    the seed values (unsigned 32 bit integers)
* `key_length` :
    number of values in key
";

%feature("docstring") tttrlib::SimRandom::reset "
Uniform per-molecule RNG interface: seed from hash(base, id, counter_start).
Note: MT seeding runs a 624-word init loop — expensive when reseeded per draw
batch.
";

%feature("docstring") tttrlib::SimRandom::getState "
snapshot for resume
";

%feature("docstring") tttrlib::SimRandom::setState "
restore a snapshot
";

%feature("docstring") tttrlib::SimRandom::randomUInt "
Raw 32-bit output on [0, 0xffffffff].
";

%feature("docstring") tttrlib::SimRandom::next_u32 "
Alias for the raw 32-bit output, matching the other RNG backends' interface (so
the shared ziggurat sampler is generic over the backend).
";

%feature("docstring") tttrlib::SimRandom::random0e1e "
(0,1) open interval — used for `-log(u)` exponential sampling.
";

%feature("docstring") tttrlib::SimRandom::random0i1e "
[0,1) half-open interval.
";

%feature("docstring") tttrlib::SimRandom::random0i1i "
[0,1] closed interval.
";

%feature("docstring") tttrlib::SimRandom::random4nrm "
Symmetric raw variate in (-sqrt(2/e), sqrt(2/e)).

Corrected vs legacy: the 32-bit output is reinterpreted as a **signed** int32
(portable), so the value is symmetric about 0 on all platforms.
";

%feature("docstring") tttrlib::SimRandom::random_res53 "
53-bit resolution real on [0,1).
";

%feature("docstring") tttrlib::SimRandom::randomNorm "
Standard normal via Leva's ratio-of-uniforms (now symmetric — see random4nrm).
";

%feature("docstring") tttrlib::SimRandomV "
`kSimdLanes` independent xoshiro128+ generators advanced together.

Lane `k` is its own generator with its own state, so lanes may be seeded from
whatever key the caller uses (per molecule, per window) exactly as the scalar
engine does. What differs from the scalar path is only the normal *transform*,
not the notion of a per-molecule stream.
";

%feature("docstring") tttrlib::SimRandomV::seed_lane "
Seed lane `k` with SplitMix32, so nearby keys decorrelate.
";

%feature("docstring") tttrlib::SimRandomV::seed "
Seeds all lanes from one number: lane k gets the key base + k x 0x85EBCA6B (see
seed_lane).

Call it before the first draw(): a generator that was never seeded does not give
random numbers. The same base gives the same numbers. draw() computes two sets
of normals and keeps the second for its next call; seed() does not drop a set
that is kept. So after an odd number of draw() calls, the first draw() after
seed() still gives numbers of the old seed.

Parameters
----------
* `base` :
    the seed, 0 to 2^32 - 1
";

%feature("docstring") tttrlib::SimRandomV::next "
One xoshiro128+ step across all lanes.
";

%feature("docstring") tttrlib::SimRandomV::next_scalar "
Scalar reference for one lane -- the definition the vector step must match.
";

%feature("docstring") tttrlib::SimRandomV::draw "
`kSimdLanes` normals, for bindings and tests.
";

%feature("docstring") tttrlib::SimRngState "
Opaque, copyable MT19937 state (624 words + position) for save/restore.

`pos` (the offset of the next word to emit) is stored explicitly rather than
reconstructed from `left`: the decrement-then-refill-then-read ordering makes
`left` alone ambiguous by one word at a twist boundary, so a naive `next = state
+ N - left` (as in the legacy code) does not round-trip.
";

%feature("docstring") tttrlib::SimScanner "
A discrete raster scan: geometry + per-pixel dwell times + marker convention.
";

%feature("docstring") tttrlib::SimScanner::none "
Stationary focus (no scanning).
";

%feature("docstring") tttrlib::SimScanner::raster "
Raster with an explicit per-pixel dwell array (length ny*nx).
";

%feature("docstring") tttrlib::SimScanner::uniform "
Raster with a single uniform dwell time for every pixel (convenience).
";

%feature("docstring") tttrlib::SimSpecies "
Photophysical properties of one species/state.
";

%feature("docstring") tttrlib::SimState "
An immutable snapshot of the live simulation (OpenMM-style `State`).

Captures the current macro-window, the photon count so far, and the
position/state of every alive molecule (parallel arrays, one entry per
molecule). Obtained from `SimEngine::get_state()`; useful for inspection,
plotting the instantaneous configuration, or checkpointing alongside the RNG
state (`diffusion_state()`/`emission_state()`).
";

%feature("docstring") tttrlib::SimSystem "
Defines what is in the simulated volume.

State/species transitions use N×N (row-major, i→j) rate matrices: `k_rad` is
intensity-dependent (scaled by excitation at runtime — FRET/photo-induced) and
`k_nrad` is spontaneous. `n_species()` must equal the matrix dimension.
";

%feature("docstring") tttrlib::SimSystem::add_species "
Adds a species, that is one state a molecule can be in, and gives its index.

The population, the emitters and the rate matrices name a species by this index.
The species is copied: a later change of `s` does not reach the system.

Parameters
----------
* `s` :
    the species: diffusion coefficient, brightness per channel, decay pattern,
    anisotropy

Returns
-------
index of the species, counted from 0 in the order of the calls
";

%feature("docstring") tttrlib::SimSystem::n_species "
Number of species added so far.

Returns
-------
number of species; the rate matrices have this many rows and columns
";

%feature("docstring") tttrlib::SimSystem::species "
The species in the order they were added.

Returns
-------
list of SimSpecies; in Python a tuple of copies, so a change of an element does
not reach the system
";

%feature("docstring") tttrlib::SimSystem::set_rate_matrices "
N×N transition rate matrices (row-major, i→j). Sizes must be n_species²·.
";

%feature("docstring") tttrlib::SimSystem::k_rad "
Rates of the transitions that the excitation light drives, as given to
set_rate_matrices().

The value at i x n_species() + j is the rate from species i to species j. The
engine multiplies it by the excitation intensity at the place of the molecule.

Returns
-------
n_species() x n_species() rates, row after row (per time unit of
SimIntegrator.dt, at the excitation intensity 1); empty when not set, and then
there are no such transitions
";

%feature("docstring") tttrlib::SimSystem::k_nrad "
Rates of the transitions that happen by themselves, with and without light, as
given to set_rate_matrices().

The value at i x n_species() + j is the rate from species i to species j.

Returns
-------
n_species() x n_species() rates, row after row (per time unit of
SimIntegrator.dt); empty when not set, and then there are no such transitions
";

%feature("docstring") tttrlib::SimSystem::set_background "
Background count rate per detection channel.
";

%feature("docstring") tttrlib::SimSystem::background "
Background count rate of each detection channel, as given to set_background().

Returns
-------
one rate per channel (counts per time unit of SimIntegrator.dt; kHz when that
unit is the millisecond); empty when not set. A channel without a value has no
background
";

%feature("docstring") tttrlib::SimSystem::set_background_decay "
Micro-time (FLIM) decay pattern for background photons (e.g. scatter/IRF or a
flat \"dark\" distribution) so background carries a realistic micro-time instead
of 0. `set_background_decay` broadcasts one pattern to all channels;
`set_background_decays` gives one per channel. Empty vector => background micro-
time 0.
";

%feature("docstring") tttrlib::SimSystem::set_background_decays "
Sets the decay patterns from which the micro times of background photons are
drawn, one per detection channel.

A list with exactly one pattern is used for all channels. A channel without a
pattern, or with an empty one, gets the micro time 0 for its background photons.

Parameters
----------
* `d` :
    list of SimDecay; element j belongs to channel j
";

%feature("docstring") tttrlib::SimSystem::background_decays "
The decay patterns of the background photons, as given to set_background_decay()
or set_background_decays().

Returns
-------
list of SimDecay: one pattern for all channels, or one per channel; empty when
not set, and then background photons have the micro time 0
";

%feature("docstring") tttrlib::SimSystem::set_box "
Sets the size of the simulated volume: an ellipsoid around the origin, where the
focus is.

The molecules of a population (set_population) start inside the ellipsoid, new
ones enter through its surface, and a molecule that leaves it is removed.
Without a population the box is not used: emitters at given positions are not
held inside it.

Parameters
----------
* `box_xy` :
    half axis of the ellipsoid along x and y (µm); default 2.0
* `box_z` :
    half axis of the ellipsoid along z (µm); default 4.0
";

%feature("docstring") tttrlib::SimSystem::box_xy "
Half axis of the simulated volume along x and y (see set_box).

Returns
-------
half axis (µm); default 2.0
";

%feature("docstring") tttrlib::SimSystem::box_z "
Half axis of the simulated volume along z (see set_box).

Returns
-------
half axis (µm); default 4.0
";

%feature("docstring") tttrlib::SimSystem::set_population "
Open-volume FCS: expected number of molecules of a species (surface-flux
injection).
";

%feature("docstring") tttrlib::SimSystem::population "
Mean number of molecules in the box for each species, as given to
set_population().

Returns
-------
one mean number per species index, up to the largest index that was set
(molecules); 0 for a species in between that was not set; empty when no
population is set
";

%feature("docstring") tttrlib::SimSystem::add_fluorophore "
Add one explicit discrete emitter.
";

%feature("docstring") tttrlib::SimSystem::set_positions "
Add many discrete emitters (xyz length 3n; species/mobile length n, mobile may
be null).
";

%feature("docstring") tttrlib::SimSystem::set_emitter_grid "
Populate discrete emitters from a multi-channel INT grid (\"single emitters\").

Channel semantics: `ch0` = emitter count in the voxel, `ch1` = species index
(default 0 if absent), `ch2` = mobile flag (default 0/static if absent). Voxels
expand into `count` point emitters at the voxel centre; the grid spacing/origin
set the µm frame. Data is row-major with x fastest within a channel, channels
outermost: `data[(c*nz + iz)*ny*nx + iy*nx + ix]`.
";

%feature("docstring") tttrlib::SimSystem::set_emitter_grid "
Binding-friendly overload taking a flat (channel-outermost) int vector.
";

%feature("docstring") tttrlib::SimSystem::emitters "
The fluorophores with a given start position, as added with add_fluorophore() or
set_emitter_grid().

Each one has x, y, z (µm), the index of its species and the flag mobile. Python
cannot read this list.

Returns
-------
list of SimEmitter, in the order they were added
";

%feature("docstring") tttrlib::SimSystem::set_flow_field "
Sets the velocity field that carries the mobile molecules along, on top of
diffusion.

A species follows the field multiplied by its v_scale. A field on a grid must
cover the whole box when a population is set, and the fastest step per time
window must stay below a quarter of the grid spacing; SimEngine raises an error
otherwise.

Parameters
----------
* `f` :
    the field (µm per time unit of SimIntegrator.dt); an empty field means no
    flow
";

%feature("docstring") tttrlib::SimSystem::flow_field "
The velocity field, as given to set_flow_field().

Returns
-------
the field (µm per time unit of SimIntegrator.dt); an empty field when none is
set
";

%feature("docstring") tttrlib::SimSystem::has_flow "
Says whether a velocity field is set.

Returns
-------
true when a field is set that is not empty, also when its velocity is 0
everywhere
";

%feature("docstring") tttrlib::SimSystem::set_occlusion "
Occlusion mask: 0 = freely accessible, 1 = impermeable. Stored as *occlusion*
(not accessibility) because SimGrid::at returns 0 outside the lattice, so
\"outside the mask\" must read as free — the inverted spelling would put an
invisible wall around the mask.
";

%feature("docstring") tttrlib::SimSystem::occlusion "
The occlusion mask, as given to set_occlusion().

Where the mask is 0 a molecule moves freely; where it is 1 or more a molecule
cannot go. A value between 0 and 1 stops a step with that probability. Outside
the grid the mask is 0.

Returns
-------
the mask (positions in µm); an empty grid when none is set
";

%feature("docstring") tttrlib::SimSystem::has_occlusion "
Says whether an occlusion mask is set.

Returns
-------
true after set_occlusion() was called, also with an empty grid
";

%feature("docstring") tttrlib::SimThreadPool::parallel_for "
Run body(begin,end,worker_index) over `n` items, split into `n_` contiguous
ranges.
";

%feature("docstring") tttrlib::SimVectorGrid "
A velocity field for flow: the velocity (vx, vy, vz) at every place of the
sample.

The field is either one velocity everywhere or three components on a regular
grid. Between the grid points the velocity is interpolated linearly; outside the
grid it is 0. Make a field with SimVectorGrid.uniform(vx, vy, vz),
SimVectorGrid.poiseuille(...), SimVectorGrid.rotation(...),
SimVectorGrid.from_components(...) or, in Python, SimVectorGrid.from_numpy(vx,
vy, vz, ...), and give it to SimSystem.set_flow_field(). Positions are in µm,
velocities in µm per time unit of SimIntegrator.dt. An object made without one
of these builders is empty: no flow.
";

%feature("docstring") tttrlib::SimVectorGrid::at "
Velocity at a physical position; zero outside the lattice (SimGrid::at
semantics).

Defined inline on purpose: this is called once (twice with the midpoint scheme)
per molecule per window, and an out-of-line call into another translation unit
cannot be inlined into the engine's step loop. The uniform branch in particular
collapses to three loads once it is visible to the optimiser.
";

%feature("docstring") tttrlib::SimVectorGrid::max_speed "
Largest |v| anywhere in the field (the coast bound and the dt guard need it).
";

%feature("docstring") tttrlib::SimVectorGrid::is_uniform "
Says whether the field is one velocity everywhere, as uniform() makes it.

Returns
-------
true for a uniform field, which has no grid; false for a field on a grid and for
an empty field
";

%feature("docstring") tttrlib::SimVectorGrid::bounds "
Physical AABB of the lattice; false for the uniform (lattice-free) field.
";

%feature("docstring") tttrlib::SimVectorGrid::min_spacing "
Smallest voxel spacing; 0 for the uniform field.
";

%feature("docstring") tttrlib::SimVectorGrid::uniform "
Constant field, evaluated analytically — exact everywhere, no lattice, no
guards.
";

%feature("docstring") tttrlib::SimVectorGrid::poiseuille "
Poiseuille (Hagen–Poiseuille) flow: v_axis = v_max·(1 − rho²/radius²) with rho
the distance from the axis, clamped to 0 outside the pipe. axis: 0=x, 1=y, 2=z.
Divergence-free and reproduced exactly by trilinear interpolation.
";

%feature("docstring") tttrlib::SimVectorGrid::rotation "
Rigid-body rotation about `axis` with angular velocity omega (rad / macro-time).
Divergence-free and linear, so interpolation is exact.
";

%feature("docstring") tttrlib::SimVectorGrid::from_components "
Arbitrary field from three same-shaped component arrays (row-major, x fastest).
NOT checked for divergence: a compressible field will concentrate molecules.
";

%feature("docstring") tttrlib::SimXoshiroRandom::reset "
Position the stream: state = splitmix64-expansion of hash(base, id,
counter_start).
";

%feature("docstring") tttrlib::SimXoshiroRandom::randomNorm "
Symmetric standard normal (Leva ratio-of-uniforms; v uses signed int32).
";

%feature("docstring") tttrlib::SpeciesFactors "
Result of `species_factors`.

Per population (parallel vectors of length `n_populations`): effective burst
count `n_eff`, model E and S at the adopted factors, mean donor lifetime `tau_d`
and E_line (NaN without lifetimes), mean acceptor lifetime `tau_a` (NaN
without), and the adopted `gamma`/`sigma_gamma` (the shared value everywhere
when the shared model is selected). `gamma_shared`/`beta_shared` and
`gamma_species`/`beta_species` are the two fits with their standard errors (from
the curvature of chi^2); `selected` is \"shared\" or \"species\". `E`/`S` are
per burst: FRET bursts are corrected with their populations' gammas weighted by
the assignment probabilities, all other bursts with the input factors.
";

%feature("docstring") pto::StoreOptions "
How a store is written: which codec, if any, and how hard.

With `codec` empty the file is what it always was, version 3, every blob raw and
mappable. With a codec named, blobs of at least `min_bytes` are compressed and
the file is version 4; a reader without that codec refuses it, naming the codec.
Columns are transformed first when `transform` is on -- integers of 16 bits and
wider are delta-coded, so a monotonic macro time becomes a run of small numbers,
and floats are byte-shuffled, so the exponents and the mantissas each sit
together -- which is most of the ratio on measurement data. A column overrides
all of this with a `codec` attribute: a codec name, or `none` to stay raw.
";

%feature("docstring") pto::StoreReader "
Reads a store once and then serves columns from a memory map.

Opens the file, checks and parses the directory once, and maps the file read-
only. Every accessor is `const` and safe to call from many threads at once. Raw
segments are served zero-copy (view, row_view, segment_data); a compressed
segment is decoded into the caller's buffer, and only that segment. Root-level
columns of any store version.
";

%feature("docstring") pto::StoreReader::StoreReader "
A store embedded in another file, at `size` bytes from `offset`.
";

%feature("docstring") pto::StoreReader::StoreReader "
A container's `dstore` object. The container may be closed afterwards.
";

%feature("docstring") pto::StoreReader::levels "
The child levels by path (\"clusters/members\"); each is also an extent column.
";

%feature("docstring") pto::StoreReader::extent "
The rows of `level` that row `parent_row` of its parent owns: [first, end).
";

%feature("docstring") pto::StoreReader::parent "
The parent row that owns row `row` of `level` (a binary search).
";

%feature("docstring") pto::StoreReader::zone_map "
Each data segment's {min, max}, when the writer recorded a zone map; else empty.
";

%feature("docstring") pto::StoreReader::segments_where "
The data segments that may hold a value in [lo, hi]: by the zone map, or every
segment without one.
";

%feature("docstring") pto::StoreReader::metadata "
The column's description as JSON text; \"\" when it has none.
";

%feature("docstring") pto::StoreReader::read "
Values `[first, first + n)` of a column (of a ragged column's values), decoded
into `out`.
";

%feature("docstring") pto::StoreReader::view "
The same in place, or null when the range is not inside one raw segment.
";

%feature("docstring") pto::StoreReader::offsets "
Ragged: offsets `[first, first + n]` into the values (`n + 1` of them).
";

%feature("docstring") pto::StoreReader::row_size "
Ragged: the number of values in row `row`.
";

%feature("docstring") pto::StoreReader::row "
Ragged: row `row`'s values, decoded into `out` (resized to fit, in bytes).
";

%feature("docstring") pto::StoreReader::row_view "
Ragged: row `row` in place, or null when it is not raw; `n` gets its length.
";

%feature("docstring") pto::StoreReader::n_segments "
Segments of a column's values, for streaming.
";

%feature("docstring") pto::StoreReader::segment_data "
Segment `k`'s values: in place when raw, else decoded into `scratch`.
";

%feature("docstring") pto::StoreReader::advise_sequential "
Hint the operating system that a column is about to be read front to back.
";

%feature("docstring") pto::StoreWriter "
Writes a store column by column, in memory bounded by one segment per open
column.

The large-data counterpart of write_store: the table never exists in memory.
Each column buffers up to `segment_bytes` and then writes that as one
**segment** -- raw, or transformed and compressed on its own -- so any number of
columns can be filled interleaved (residues and their headers, say, one record
at a time). The file is format version 5; the directory follows the last segment
and the header is completed at close, which renames a temporary into place, as
write_store does.

A **ragged** column holds variable-length rows: append_row adds one row of `n`
values, and the file stores the values back to back plus `rows + 1` u64 offsets.
A segment of a ragged column never splits a row (a row larger than a segment
gets one of its own), so a reader can stream whole rows segment by segment.

Columns are root-level; there are no groups, masks or text columns (a text
column is a ragged UInt8 one). One thread appends; the file is ptolib's ordinary
store, and the DataStore readers read its fixed-width columns.
";

%feature("docstring") pto::StoreWriter::StoreWriter "
Stream the store into an open, writable container, as a new `dstore` object of
`kind` called `name`.

The object is laid down at the container's tail and sized at close, so the store
never exists anywhere else: no temporary, no copy. Until then the container
takes no other writes, and it must outlive the writer. uid names the object
after close.
";

%feature("docstring") pto::StoreWriter::~StoreWriter "
an unclosed writer removes its temporary (or abandons its object)
";

%feature("docstring") pto::StoreWriter::add_column "
A new column; returns its index.

Parameters
----------
* `codec` :
    \"\" for the file's StoreOptions codec, \"none\" for raw, else a codec name
* `segment_bytes` :
    this column's segment size; 0 for the writer's. A compressed column read row
    by row at random wants small ones: a row costs its segment's decode.
";

%feature("docstring") pto::StoreWriter::add_level "
A level of rows under the rows of `parent` (0: the root); returns its id.

Hierarchy without per-row parent ids: the parent level gets an extent column of
this name (compact offsets, no values), and its row i owns the child rows
append_children gave it, in order -- clusters > members, model > chain > residue
> atom. Columns join a level through add_column's `level`; a level's columns
must end with as many rows as its extent gives it. The level is the group of
this name (StoreReader names its columns \"level/column\"). Format 6.
";

%feature("docstring") pto::StoreWriter::append_children "
The next row of `level's` parent owns the next `n` rows of `level`.
";

%feature("docstring") pto::StoreWriter::set_zone_map "
Record each data segment's smallest and largest value (format 6).

A zone map: 16 bytes a segment, and StoreReader::segments_where then names the
segments a range query must read -- with cut aligning the segments of a level's
columns, a box query over x, y, z reads only the chunks whose bounds meet the
box. Numeric columns; ask before the first append.
";

%feature("docstring") pto::StoreWriter::set_huffman "
Huffman-code a UInt8 column's values, segment by segment (format 6).

Canonical codes of at most 12 bits, a bit position sampled every 1024 values:
any range still decodes alone, after at most 1023 values skipped. For small,
skewed alphabets -- residue codes at ~4.2 bits instead of 5. A segment Huffman
does not shrink is stored as it would be otherwise (set_bit_width, or bytes).
Set before appending.
";

%feature("docstring") pto::StoreWriter::set_reference "
Store `column's` rows against the rows of `reference` (format 6).

Both ragged UInt8; `reference` in the parent level of `column's`. A row given
with append_row_against is stored as a script against its parent row of
`reference:` the reference span it covers and the differences -- substitutions,
deletions, insertions at Rice-coded gaps, literals of `literal_bits` bits -- or
literally, whichever is smaller. Members stored against their cluster's
representative, instances against a template. Reading resolves the reference:
StoreReader::row returns the row itself. Set before appending.
";

%feature("docstring") pto::StoreWriter::append_row_against "
Append a row of a referencing column, given its parent's reference row and an
alignment to it.

`alignment` spells the two rows' alignment with 'M' (a column of both, equal or
a substitution), 'I' (a value of this row only) and 'D' (a value of the
reference only); leading and trailing 'D' skip the reference's ends. Empty:
store the row literally. `reference` must be what the parent row holds in the
referenced column -- or, with `sibling` > 0, the row of this column that many
rows earlier under the same parent (a member closer to another member than to
their representative). A row resolves through at most 8 references; a deeper
chain throws.
";

%feature("docstring") pto::StoreWriter::set_literal_frequencies "
Huffman-code the literals of `column's` scripts, by these 256 frequencies (codes
of at most 12 bits); set before appending.
";

%feature("docstring") pto::StoreWriter::set_dictionary "
Compress a ragged column's segments with a shared dictionary (format 6; codecs
that train one: zstd).

Trained once, from the rows of the column's first segment, and stored with the
column: small segments of short, similar rows (sequence headers) then compress
like one large one, and a row still costs only its segment. Set before
appending, with the column's codec.
";

%feature("docstring") pto::StoreWriter::cut "
End the current segment of every column here, so segment k of columns written in
step covers the same rows (a chunk).
";

%feature("docstring") pto::StoreWriter::set_metadata "
The column's description (JSON), as Column::set_metadata takes it.
";

%feature("docstring") pto::StoreWriter::set_bit_width "
Store a UInt8 column's values in `bits` bits each (1..7), packed.

For small alphabets: 21 residue codes take 5 bits, 62.5 % of a byte. The width
is fixed, so any range still decodes alone -- a row is read without its segment
-- and the column is served decoded (view returns null; read, row and
segment_data decode). Set before the first append; a value that does not fit
throws.
";

%feature("docstring") pto::StoreWriter::set_compact_offsets "
Ragged columns' offsets compact (the default) or raw.

Compact offsets (format 6) take about 1.5 bytes a row instead of 8 and still
decode per 64-row block; raw ones read in place and keep the file at format 5
for older readers.
";

%feature("docstring") pto::StoreWriter::append "
Append `n` values to a fixed-width column.
";

%feature("docstring") pto::StoreWriter::append_row "
Append one row of `n` values to a ragged column.
";

%feature("docstring") pto::StoreWriter::close "
Flush, write the directory, rename into place (or size the container's object).
False on an I/O error.
";

%feature("docstring") pto::StoreWriter::uid "
The container object written, after close; 0 for a file.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer "
Live burst analysis for any detection scheme: burst table, ratios, accurate
FRET, anisotropy, histograms, traces and decays, updated per chunk of photons
and equal to the batch burst table.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_detector "
Declares a detector: a name, its routing channels and, if wanted, the micro
times it accepts.

A photon belongs to the detector when its routing channel is listed and its
micro time lies in one of the ranges; without ranges every micro time counts.
Each detector makes the stream \"<name>\" and, with every window, the stream
\"<window> <name>\". Call it before the first photon; after that it raises an
error until clear(). At most 32 detectors.

Parameters
----------
* `name` :
    name of the detector; it appears in the stream names and in the table
    columns
* `channels` :
    routing channels of the detector (0 to 255)
* `micro_time_ranges` :
    pairs lo, hi in one flat list (micro time channels); a micro time t is
    accepted when lo <= t < hi. Empty: every micro time is accepted
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_window "
A micro-time window [lo, hi) (PIE: prompt, delayed).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_phase_window "
A macro-time phase window (µs-ALEX): photons with (macro mod period) in [lo,
hi), all in macro-time ticks.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_search "
The burst rule: at least `min_photons` photons; m photons within T [s].
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_search_mode "
\"all_photons\" (the default) or \"dcbs\" (not implemented yet: raises).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_block_search "
Search blocks of `block` seconds, seen with `context` seconds of photons on both
sides, with `search`. The bursts still need `min_photons` (set_search); the
window rule is not used. An empty function returns to the sliding window.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::has_block_search "
Says whether a block search is used in place of the sliding window.

Returns
-------
true after a block search was set (Python: set_block_search), false for the
sliding window
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_search_channels "
The routing channels the search runs on. Default (empty): every detector
channel, or every photon when no detector is declared.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_ratio "
sum(numerator streams) / sum(denominator streams), 0 where the denominator is 0;
with `subtract_background` each stream contributes its counts minus rate x burst
duration.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_corrected_fret "
Accurate FRET (Hellenkamp 2018), `corrected_es` with a per-burst background
(rate x duration): E into `name_e`, S into `name_s` (S only when `aa` is given).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_anisotropy "
Steady-state anisotropy (DecayFit::r / rs): r = (Fp - g Fs) / (Fp (1 - 3 l2) +
(2 - 3 l1) g Fs), 0 where the denominator is 0.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_mean_microtime "
Mean micro time of a stream's burst photons, in ns (sentinel -1 for none).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_photon_mle "
Configure photon-by-photon lifetime fitting for a detector before streaming. The
JSON must contain a measured IRF and its time geometry; no synthetic response is
substituted. A model is built once and reused for every burst.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::photon_mle_count "
Number of detectors with a photon-by-photon lifetime fit (add_photon_mle).

Returns
-------
number of detectors; each one adds four \"PhotonMLE ...\" columns to the burst
table
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_background_rate "
Fix a stream's background rate (counts / s) instead of the live estimate; a
negative rate returns to the live estimate.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::add_histogram "
A histogram of table column `x` (1-D) or of `x` against `y` (2-D, `y` non-
empty), half-open bins. Returns its index.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_trace "
A per-stream count-rate trace: bins of `bin_width` [s], aligned to macro time 0,
the newest `max_bins` kept.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::set_decays "
Per-stream micro-time decays of `n_bins` bins over micro times [0, micro_range):
of all photons, of burst photons, and, with `per_burst`, one decay per burst and
stream (the lifetime hook).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::push_photon "
Feed one photon. Macro times must not decrease.

Returns
-------
true iff this photon closed a burst that was recorded.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::push_photons "
Feed a chunk; `micro_times` and `channels` may be null (0 / channel 0).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::flush "
Close a burst still open at the end of the stream (block search: search the
photons that still wait for theirs).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::clear "
Forget every photon and burst; the setup is kept (and reopens for edits).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::burst_count "
Number of bursts recorded so far (the rows of the burst table).

Returns
-------
number of bursts
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::photon_count "
Number of photons taken in so far.

A photon is taken in when its routing channel belongs to a detector or to the
search channels; all other photons are ignored. The photon indices of the burst
table count these photons, from 0.

Returns
-------
number of photons
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::revision "
Counter that goes up whenever the results change.

It goes up at the first photon, with every recorded burst, with add_histogram()
and with clear(). A viewer keeps the last value and draws again only when the
value differs.

Returns
-------
the counter
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::elapsed_seconds "
Time from the first to the last photon taken in.

Returns
-------
time (seconds); 0 before the first photon
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::burst_rate_hz "
Recorded bursts per second of the stream: burst_count() / elapsed_seconds().

Returns
-------
rate (Hz); 0 while the elapsed time is 0
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::stream_names "
Streams in index order: every \"<window> <detector>\", then every
\"<detector>\".
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::background_rate "
Live (or fixed) background rate of a stream, counts / s.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::stream_photons "
Photons of a stream so far (all photons, not only bursts).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_count "
Number of histograms added with add_histogram().

Returns
-------
number of histograms; their indices run from 0 to this number minus 1
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_x "
Name of the table column on the x axis of a histogram.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
column name
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_y "
Name of the table column on the y axis of a histogram.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
column name; empty for a 1-D histogram
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_nx "
Number of bins along x of a histogram.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
number of bins
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_ny "
Number of bins along y of a histogram.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
number of bins; 0 for a 1-D histogram
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_x_edges "
Bin edges along x of a histogram.

A bin holds the values from its lower edge up to, not including, its upper edge.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
the nx + 1 edges, evenly spaced from x_min to x_max (in the unit of the column)
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram_y_edges "
Bin edges along y of a histogram.

A bin holds the values from its lower edge up to, not including, its upper edge.

Parameters
----------
* `i` :
    index of the histogram, as add_histogram() returned it; an unknown index
    raises an error

Returns
-------
the ny + 1 edges, evenly spaced from y_min to y_max (in the unit of the column);
empty for a 1-D histogram
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::histogram "
Row-major (nx, ny) for a 2-D histogram, length nx for a 1-D one.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::trace_bin_width "
Bin width of the count trace, as given to set_trace().

A bin holds a whole number of clock ticks: bin width / macro time resolution,
rounded down, at least 1. When the width is not a whole number of ticks, the
bins are shorter than this value.

Returns
-------
bin width (seconds); 0 when no trace is set
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::trace_first_bin "
Absolute index (macro time 0 = bin 0) of the first retained trace bin.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::trace "
Count trace of a stream: the photons per bin in the bins that are kept, oldest
first.

The values are counts, not rates. Every photon of the stream counts, inside and
outside bursts. Element 0 is the bin with the index trace_first_bin(); bin k
starts k bin widths after macro time 0.

Parameters
----------
* `stream` :
    stream name, \"<window> <detector>\" or \"<detector>\"; an unknown name
    raises an error

Returns
-------
counts per bin, at most max_bins values (set_trace); empty when no trace is set
or before the first photon
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::decay_bins "
Number of bins of the decays, as given to set_decays().

Returns
-------
number of bins; 0 when no decays are set
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::decay_range "
Micro time range that the decays cover, as given to set_decays().

The decays cover the micro times 0 to decay_range() - 1 in decay_bins() bins of
equal width. A photon with a larger micro time is left out of the decays.

Returns
-------
range (micro time channels); 0 when no decays are set
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::decay "
Micro-time decay of a stream: every photon, or burst photons only.
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::burst_decay "
The decay of one recorded burst in one stream (needs per_burst decays).
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::table_names "
Names of the columns of the burst table, in the order of the table.

First the whole burst: \"First Photon\", \"Last Photon\", \"Duration (ms)\",
\"Mean Macro Time (ms)\", \"Number of Photons\", \"Count Rate (KHz)\". Then the
same six values for every detector, with the name of the detector in the column
name. Then for every window and detector three columns, \"S <window> <detector>
(kHz) | lo:hi\", \"... (photons) | lo:hi\" and \"... (ms) | lo:hi\", where lo:hi
is the range of the window. Then \"Mean Microtime (<detector>) (ns)\" for every
detector, the quantities in the order they were added, and four \"PhotonMLE
...\" columns for every detector with a lifetime fit.

Returns
-------
the column names
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::table_column "
One column of the burst table: one value for every recorded burst, oldest burst
first.

The units are in the column names (ms, kHz, ns). Photon indices count the
photons taken in, from 0, and the last photon belongs to the burst. \"Mean Macro
Time\" is the middle between the first and the last photon, not the average over
the photons. Where a detector or a stream has no photon in a burst, its indices,
duration, mean times and rate are -1 and its count is 0. A rate is NaN when the
duration is 0. In Python, table() gives all columns as numpy arrays.

Parameters
----------
* `name` :
    column name, one of table_names(); an unknown name raises an error

Returns
-------
the values of the column
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::last_table_value "
Value of one table column for the burst that was recorded last.

Parameters
----------
* `name` :
    column name, one of table_names(); an unknown name raises an error

Returns
-------
the value (in the unit of the column); NaN while no burst is recorded
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::min_photons "
Smallest number of search photons a burst needs to be recorded, as given to
set_search().

Returns
-------
number of photons; default 20
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::window_photons "
Number of photons in the sliding window, as given to set_search().

This many photons in a row that span no more than window_time() are in a burst.

Returns
-------
number of photons; default 10
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::window_time "
Longest time the photons of the sliding window may span, as given to
set_search().

The search compares in whole clock ticks: window time / macro time resolution,
rounded down.

Returns
-------
time (seconds); default 5e-4
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::macro_time_resolution "
Length of one clock tick of the macro time, as given to the constructor.

Returns
-------
length (seconds); default 1.0
";

%feature("docstring") tttrlib::StreamingBurstAnalyzer::micro_time_resolution "
Width of one micro time channel, as given to the constructor.

It turns the mean micro times of the burst table into nanoseconds. With the
default 0 these columns hold -1.

Returns
-------
width (seconds); default 0.0
";

%feature("docstring") tttrlib::StreamingBurstDetector "
Live sliding-window burst search; finds the bursts
TTTR::burst_search_sliding_window finds.
";

%feature("docstring") tttrlib::StreamingBurstDetector::push_photon "
Feed a single photon by macro time.

Returns
-------
true iff this photon closed a burst that was recorded.
";

%feature("docstring") tttrlib::StreamingBurstDetector::push_photons "
Feeds a chunk of photons, one macro time per photon.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy array, uint64); both hand the whole chunk over in one call.

Parameters
----------
* `macro_times` :
    macro times (clock ticks); they must not decrease
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingBurstDetector::flush "
Close a burst still open at the end of the stream.
";

%feature("docstring") tttrlib::StreamingBurstDetector::get_bursts "
The recorded bursts, oldest first.

Each burst has start_idx and end_idx (photon indices, the end included),
start_time and end_time (macro times of its first and last photon, in clock
ticks) and count (photons). Python cannot read this list; use
get_burst_indices() or the property bursts there.

Returns
-------
the bursts
";

%feature("docstring") tttrlib::StreamingBurstDetector::get_burst_indices "
First and last photon index of every recorded burst, in one flat list.

Photon indices count the photons pushed, from 0; the last photon belongs to the
burst. A burst that is still open is not in the list; flush() closes it. In
Python the property bursts gives the same list.

Returns
-------
start0, end0, start1, end1, ... (photon indices), two values per burst
";

%feature("docstring") tttrlib::StreamingBurstDetector::photon_count "
Number of photons pushed since the start, the last clear() or the last
set_window_photons().

Returns
-------
number of photons
";

%feature("docstring") tttrlib::StreamingBurstDetector::window_photons "
Number of photons in the sliding window.

This many photons in a row that span no more than window_time() are in a burst.

Returns
-------
number of photons; default 10
";

%feature("docstring") tttrlib::StreamingBurstDetector::window_time "
Longest time the photons of the sliding window may span.

Returns
-------
time (seconds); default 5e-6
";

%feature("docstring") tttrlib::StreamingBurstDetector::set_window_photons "
Sets the number of photons in the sliding window and starts the search anew.

The photon counter goes back to 0 and an open burst is dropped. Bursts that are
already recorded stay, with their old indices; the indices of later bursts count
from the next photon.

Parameters
----------
* `m` :
    number of photons, at least 1, else an error is raised; default 10
";

%feature("docstring") tttrlib::StreamingBurstDetector::set_window_time "
Sets the longest time the photons of the sliding window may span.

It holds from the next photon on. The search compares in whole clock ticks: t /
macro time resolution, rounded down.

Parameters
----------
* `t` :
    time (seconds), larger than 0, else an error is raised; default 5e-6
";

%feature("docstring") tttrlib::StreamingBurstDetector::set_min_photons "
Sets the smallest number of photons a burst needs to be recorded.

A burst with fewer photons is dropped when it closes.

Parameters
----------
* `n` :
    number of photons; default 1
";

%feature("docstring") tttrlib::StreamingCLSMImage "
Live scanned image: the frame being scanned, the last complete frame, or the sum
of all frames.
";

%feature("docstring") tttrlib::StreamingCLSMImage::push_event "
Feeds one event of the stream: a photon or a marker.

A frame marker closes the open frame, adds it to the sum and opens the next
frame. Events before the first frame marker are dropped. The events of the open
frame are kept until the frame closes.

Parameters
----------
* `macro_time` :
    macro time of the event (clock ticks)
* `micro_time` :
    micro time of the event (micro time channels)
* `routing_channel` :
    routing channel of the event
* `event_type` :
    event type of the event, as a TTTR object holds it (photon or marker)
";

%feature("docstring") tttrlib::StreamingCLSMImage::push_events "
Feeds a chunk of events; the four arrays hold one value per event.

This is the C++ entry for a chunk. From Python use push_tttr with a TTTR object
that holds the chunk.

Parameters
----------
* `macro_times` :
    macro times of the events (clock ticks)
* `micro_times` :
    micro times of the events (micro time channels)
* `routing_channels` :
    routing channels of the events
* `event_types` :
    event types of the events, as a TTTR object holds them
* `n` :
    number of events
";

%feature("docstring") tttrlib::StreamingCLSMImage::push_tttr "
Feed every event of a TTTR chunk, as an acquisition would deliver it.
";

%feature("docstring") tttrlib::StreamingCLSMImage::flush "
Close the frame still being filled. The last frame of an acquisition has no
following frame marker, so without this it is never reconstructed.
";

%feature("docstring") tttrlib::StreamingCLSMImage::get_mode "
The mode that decides which image get_intensity() gives.

Returns
-------
0 (LIVE): the frame being scanned; 1 (INTEGRATING): the sum over the completed
frames. Default 0
";

%feature("docstring") tttrlib::StreamingCLSMImage::set_mode "
Chooses which image get_intensity() gives; allowed at any time, also between
chunks.

The switch drops nothing: the sum over the completed frames grows in both modes.

Parameters
----------
* `mode` :
    1 (INTEGRATING) for the sum over the completed frames; every other value
    means 0 (LIVE), the frame being scanned
";

%feature("docstring") tttrlib::StreamingCLSMImage::clear "
Drop the accumulated sum, the current frame, and the frame count.
";

%feature("docstring") tttrlib::StreamingCLSMImage::frames_completed "
Number of frames that were completed and added to the sum since the start or the
last clear().

A frame is complete when the next frame marker arrives or when flush() is
called. A frame with another number of lines or pixels than the first completed
frame is dropped: it is not counted and not added.

Returns
-------
number of frames
";

%feature("docstring") tttrlib::StreamingCLSMImage::n_lines "
Number of lines of the image, taken from the first completed frame.

Returns
-------
number of lines; 0 before the first frame is complete
";

%feature("docstring") tttrlib::StreamingCLSMImage::n_pixel "
Number of pixels in a line of the image, taken from the first completed frame.

Returns
-------
number of pixels per line; 0 before the first frame is complete
";

%feature("docstring") tttrlib::StreamingCLSMImage::events_in_current_frame "
Events buffered for the frame currently being scanned.
";

%feature("docstring") tttrlib::StreamingCLSMImage::get_intensity "
The image for the current mode: the frame being scanned (LIVE) or the sum over
completed frames (INTEGRATING). Shape (n_lines, n_pixel).
";

%feature("docstring") tttrlib::StreamingCLSMImage::get_current_frame "
The frame currently being scanned, partially filled. This is what a live viewer
draws between frame markers; it falls back to the last completed frame when no
events have arrived for a new one yet.
";

%feature("docstring") tttrlib::StreamingCLSMImage::get_last_frame "
The most recently completed frame, whatever the mode.
";

%feature("docstring") tttrlib::StreamingCLSMImage::get_integrated "
The sum over completed frames, whatever the mode.
";

%feature("docstring") tttrlib::StreamingCorrelator "
Live multi-tau correlator with the lag axis and the normalisation of the batch
Correlator.
";

%feature("docstring") tttrlib::StreamingCorrelator::push_photon "
Feed one photon to both channels — the autocorrelation.
";

%feature("docstring") tttrlib::StreamingCorrelator::push_photon "
Feed one photon to a single channel. The lag runs 0 -> 1.
";

%feature("docstring") tttrlib::StreamingCorrelator::push_photons "
Feeds a chunk of photons to both channels: the autocorrelation.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy arrays); both hand the whole chunk over in one call. A photon
older than the bin that is being filled is counted in that bin. After flush() a
push raises an error until clear().

Parameters
----------
* `macro_times` :
    macro times of the photons (clock ticks); they must not decrease
* `weights` :
    weight of every photon; a null pointer means 1 for every photon
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingCorrelator::push_photons "
Feeds a chunk of photons, each to one of the two channels: the cross-
correlation.

The lag runs from channel 0 to channel 1. This is the C++ entry for a chunk;
from Python use push_np or push_arrays with the channels. The macro times must
not decrease, over both channels.

Parameters
----------
* `macro_times` :
    macro times of the photons (clock ticks)
* `weights` :
    weight of every photon; a null pointer means 1 for every photon
* `channels` :
    channel of every photon: 0 is the first channel, every other value the
    second; a null pointer puts every photon in channel 0
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingCorrelator::flush "
Emit every bin up to and including the one holding the last photon. Idempotent:
calling it twice does not append empty bins.
";

%feature("docstring") tttrlib::StreamingCorrelator::photon_count "
Number of photons pushed since the start or the last clear().

A photon counts once, whether it went to one channel or to both.

Returns
-------
number of photons
";

%feature("docstring") tttrlib::StreamingCorrelator::n_bins "
Number of lag times in each cascade, as given to the constructor.

Returns
-------
number of lag times; default 16
";

%feature("docstring") tttrlib::StreamingCorrelator::n_casc "
Number of cascades, as given to the constructor.

The lag times of a cascade are twice as far apart as those of the cascade
before.

Returns
-------
number of cascades; default 25
";

%feature("docstring") tttrlib::StreamingCorrelator::n_corr "
Number of correlation channels: n_casc * n_bins + 1, as in the batch correlator
(index 0 is lag zero and is never filled).
";

%feature("docstring") tttrlib::StreamingCorrelator::get_x_axis "
Lag times of the correlation curve, the axis of the batch Correlator.

In the first cascade the lags are 1, 2, ... n_bins() clock ticks; from cascade
to cascade the step doubles. Element 0 is the lag 0, where the correlation is
always 0. In Python the property x_axis gives the same values as a numpy array.

Returns
-------
n_casc() x n_bins() + 1 lag times: the lag in clock ticks x the macro time
resolution of the constructor (seconds when the resolution was given in seconds
per tick; clock ticks for the default 1.0)
";

%feature("docstring") tttrlib::StreamingCorrelator::get_correlation "
Unnormalised pair sums, one per lag on the axis above.
";

%feature("docstring") tttrlib::StreamingCorrelator::get_correlation_normalized "
Normalised correlation, matching `Correlator::normalize_ccf_wahl`: divide by the
coarse bin width, the two count rates, and the overlap T - tau.
";

%feature("docstring") tttrlib::StreamingDecayHistogram "
Live micro-time histogram per routing channel.
";

%feature("docstring") tttrlib::StreamingDecayHistogram::push_photon "
Adds one photon to the histogram of its channel.

A photon with a channel outside 0 to n_channels() - 1, or with a micro time of
n_bins() or more, is ignored and not counted. In Python the channel and the
weight may be left out.

Parameters
----------
* `microtime` :
    micro time of the photon (micro time channels); it is the index of the bin
* `channel` :
    index of the histogram, 0 to n_channels() - 1; default 0
* `weight` :
    value that is added to the bin; default 1.0
";

%feature("docstring") tttrlib::StreamingDecayHistogram::push_photons "
Adds a chunk of photons, each with the weight 1.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy arrays); both hand the whole chunk over in one call.

Parameters
----------
* `microtimes` :
    micro times of the photons (micro time channels)
* `channels` :
    channel of every photon; a null pointer puts every photon in channel 0
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingDecayHistogram::get_channel "
Pointer to the histogram of one channel, without a copy (for C++).

In Python the result is a bare pointer that cannot be read; use
get_histogram(channel) there.

Parameters
----------
* `channel` :
    index of the histogram, 0 to n_channels() - 1

Returns
-------
pointer to n_bins() values; a null pointer (None in Python) for a channel out of
range
";

%feature("docstring") tttrlib::StreamingDecayHistogram::get_histogram "
The histograms of all channels in one flat list.

The values of channel 0 come first, then those of channel 1 and so on: the value
of channel c and bin b is at c x n_bins() + b. In Python the property histogram
gives the same values as a numpy array of the shape (n_channels, n_bins).

Returns
-------
n_channels() x n_bins() values: the sum of the weights in each bin (counts for
the weight 1)
";

%feature("docstring") tttrlib::StreamingDecayHistogram::get_histogram "
The histogram of one channel.

Parameters
----------
* `channel` :
    index of the histogram, 0 to n_channels() - 1

Returns
-------
n_bins() values: the sum of the weights in each bin (counts for the weight 1);
empty for a channel out of range
";

%feature("docstring") tttrlib::StreamingDecayHistogram::get_count "
Number of photons that were added to one channel.

Every photon that was added counts 1, whatever its weight.

Parameters
----------
* `channel` :
    index of the histogram, 0 to n_channels() - 1; default 0

Returns
-------
number of photons; 0 for a channel out of range
";

%feature("docstring") tttrlib::StreamingDecayHistogram::total_count "
Number of photons that were added to all channels together.

Every photon that was added counts 1, whatever its weight; ignored photons do
not count.

Returns
-------
number of photons
";

%feature("docstring") tttrlib::StreamingDecayHistogram::n_bins "
Number of micro time bins of each histogram, as given to the constructor.

Returns
-------
number of bins; default 4096
";

%feature("docstring") tttrlib::StreamingDecayHistogram::n_channels "
Number of channels, each with its own histogram, as given to the constructor.

Returns
-------
number of channels; default 1
";

%feature("docstring") tttrlib::StreamingIntensityTrace "
Live intensity trace on the bins of compute_intensity_trace, optionally only the
newest bins.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::push_photon "
Adds one photon to the bin of its macro time.

The index of the bin is macro_time / clocks_per_bin(), rounded down. Bins
between the last bin and this one are filled with 0. A photon older than the
oldest bin that is kept raises an error. In Python the weight may be left out.

Parameters
----------
* `macro_time` :
    macro time of the photon (clock ticks)
* `weight` :
    value that is added to the bin; default 1.0
";

%feature("docstring") tttrlib::StreamingIntensityTrace::push_photons "
Adds a chunk of photons, each with the weight 1.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy arrays); both hand the whole chunk over in one call.

Parameters
----------
* `macro_times` :
    macro times of the photons (clock ticks)
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingIntensityTrace::push_photons "
Adds a chunk of photons, each with its own weight.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy arrays); both hand the whole chunk over in one call.

Parameters
----------
* `macro_times` :
    macro times of the photons (clock ticks)
* `weights` :
    value that each photon adds to its bin; a null pointer means 1 for every
    photon
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingIntensityTrace::set_max_bins "
Keep at most `m` bins, dropping the oldest. 0 = unbounded.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::max_bins "
Largest number of bins that are kept, as set with set_max_bins().

Returns
-------
number of bins; default 0, which keeps every bin
";

%feature("docstring") tttrlib::StreamingIntensityTrace::counts "
The counts of the retained bins, oldest first.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::get_time_axis "
Bin-start times of the retained bins, in seconds.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::first_bin_index "
Absolute index of the first retained bin — the bins dropped by the rolling
window are counted, not forgotten.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::n_bins "
Number of bins currently retained.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::bin_width "
Bin width in seconds.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::clocks_per_bin "
Bin width in macro-time clocks.
";

%feature("docstring") tttrlib::StreamingIntensityTrace::photon_count "
Number of photons pushed since the start or the last clear().

Every photon counts 1, whatever its weight, also when its bin is no longer kept.

Returns
-------
number of photons
";

%feature("docstring") tttrlib::StreamingPhasor "
Live phasor (g, s) of the micro times for one modulation frequency.
";

%feature("docstring") tttrlib::StreamingPhasor::push_photon "
Adds one photon to the phasor.

The phase of a photon is 2 pi x f x t. f is the frequency of the constructor
(given in MHz) and t the micro time x the micro time resolution of the
constructor (seconds per micro time channel). The photon adds weight x
cos(phase) to g and weight x sin(phase) to s. In Python the weight may be left
out.

Parameters
----------
* `microtime` :
    micro time of the photon (micro time channels)
* `weight` :
    weight of the photon; default 1.0. g and s are divided by the number of
    photons, not by the sum of the weights
";

%feature("docstring") tttrlib::StreamingPhasor::push_photons "
Adds a chunk of photons, each with the weight 1.

This is the C++ entry for a chunk. From Python use push_np (any array-like) or
push_arrays (numpy array, uint16); both hand the whole chunk over in one call.

Parameters
----------
* `microtimes` :
    micro times of the photons (micro time channels)
* `n` :
    number of photons
";

%feature("docstring") tttrlib::StreamingPhasor::get_phasor "
The phasor and the number of photons behind it.

g is the mean of cos(phase) and s the mean of sin(phase) over the photons
pushed, for photons of the weight 1. In Python the property phasor gives the
same values.

Returns
-------
three values: g, s and the number of photons; 0, 0, 0 before the first photon
";

%feature("docstring") tttrlib::StreamingPhasor::g "
The g coordinate of the phasor: the sum of weight x cos(phase) over the number
of photons.

Returns
-------
g (no unit); 0 before the first photon
";

%feature("docstring") tttrlib::StreamingPhasor::s "
The s coordinate of the phasor: the sum of weight x sin(phase) over the number
of photons.

Returns
-------
s (no unit); 0 before the first photon
";

%feature("docstring") tttrlib::StrictBackground "
The strict background selection, kept so the caller can tighten it.

`select()` runs the iteration of `strict_background_mask` (local-rate threshold
from the Poisson tail of the inter-photon gaps, until the rate converges). The
caller's acceptance test then looks at the returned histograms;
`keep_at(threshold)` recomputes the selection at a tightened threshold, and
`gap_rate(fallback)` is the rate from the gaps inside the current selection, or
`fallback` when it has fewer than 20. That is the whole of the original's accept
loop, so the loop itself can stay with the acceptance test.
";

%feature("docstring") tttrlib::StrictBackground::StrictBackground "
Parameters
----------
* `tttr` :
    the measurement.
* `first` :
    first photon of every burst (inclusive).
* `last` :
    last photon of every burst (inclusive).
* `config` :
    JSON: `channels` (the selected channels, empty = all), `histogram_channels`,
    `margin_ms` (2.0), `margin_fraction` (0.5), `photon_window` (10),
    `false_alarm` (0.01), `iterations` (4), `rate_khz` (0 = estimate),
    `macro_time_resolution` (0 = header).
";

%feature("docstring") tttrlib::StrictBackground::select "
Run the iteration; returns the selection it settled on.
";

%feature("docstring") tttrlib::StrictBackground::keep_at "
The selection at local-rate threshold `threshold_khz` (kHz).
";

%feature("docstring") tttrlib::StrictBackground::gap_rate "
Rate (kHz) from the gaps inside the current selection, or `fallback`.
";

%feature("docstring") tttrlib::StrictBackground::factor "
`(m - 1) / Gamma(m - 1).quantile(false_alarm)`: rate to threshold factor.
";

%feature("docstring") tttrlib::StrictBackground::rate_scale_at "
`rate_scale` of the current selection at `rate_khz`.
";

%feature("docstring") tttrlib::StrictBackgroundResult "
Result of the strict background-photon selection.

The fields of ChiSurf's `StrictBackground` (seconds kept, total seconds, rate,
threshold, photons kept, iterations, rate scale), plus the raw micro-time
histogram of the kept photons per routing channel of `histogram_channels`.
";

%feature("docstring") tttrlib::StrictBackgroundResult::histogram_channels "
Routing channels of the histogram rows.
";

%feature("docstring") tttrlib::StrictBackgroundResult::histogram_view "
Kept-photon histogram view, `channels.size() * length`, row-major.
";

%feature("docstring") tag_head "
A Header Tag entry of a PTU file.
";

%feature("docstring") tttrlib::TiffInfo "
Header description of a TIFF file seen as an (n_frames, height, width) stack.
";

%feature("docstring") TruncatedNormalPrior "
Gaussian restricted to `[lb, ub]`.

Inherits the Gaussian residual: the truncation is carried by `support()`,
matching the Python implementation exactly.
";

%feature("docstring") TruncatedNormalPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") TruncatedNormalPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") TruncatedNormalPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") TruncatedNormalPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") TruncatedNormalPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::io::TtrCalibration "
A measured conversion from TDC codes to picoseconds.

The delay line's taps are not equally wide, and the widths differ per channel,
so the conversion is a table rather than a factor. It is recovered by code
density: over one sample-clock period the arrival phase is uniform, so the
number of counts falling in a tap is proportional to that tap's width.
Integrating the normalised widths gives the time at the centre of each code.

This is an estimate from the data, with all that implies. Rare channels get
noisy tables, and a channel whose codes are not uniformly illuminated -- a
strongly pulsed source at a harmonic of the sample clock -- gets a biased one.
It is nonetheless the conversion the instrument's own toolchain uses.
";

%feature("docstring") tttrlib::io::TtrData "
One decoded `.ttr` stream.

Laid out as tttrlib's four per-event arrays, so it drops into the same model as
every other container: macro time, micro time, routing channel, event type (0
photon, 1 marker).
";

%feature("docstring") tttrlib::io::TtrParams "
What a `.ttr` file cannot tell you about itself.

Defaults match the firmware v2.0 hardware and the published datasets, but a
default is a guess: if the instrument differs, the times are wrong rather than
absent, which is the failure mode worth being explicit about.
";

%feature("docstring") tttrlib::io::TtrStats "
Summary of a `.ttr` stream, without decoding it into events.

Cheap enough to run over a whole file and answer the questions a caller actually
has before committing to a decode: how many records, which detector IDs are
present (so whether n_channels is plausible), how often the scanner clocks fire.
";

%feature("docstring") TTTR "
Time-Tagged Time-Resolved (TTTR) data class.

The TTTR class represents Time-Tagged Time-Resolved data, which is commonly used
in time-correlated single-photon counting (TCSPC) experiments. It inherits from
std::enable_shared_from_this to facilitate shared ownership through
std::shared_ptr.

The class includes friend declarations for CLSMImage, TTTRRange, TTTRMask, and
CorrelatorPhotonStream classes, allowing these classes to access the private and
protected members of TTTR.

TTTR data typically consists of time-tagged events, and this class provides
functionality to work with and analyze such data.

note: This class is designed to be used in conjunction with other classes such
    as CLSMImage, TTTRRange, TTTRMask, and CorrelatorPhotonStream.

See also: CLSMImage

See also: TTTRRange

See also: TTTRMask

See also: CorrelatorPhotonStream
";

%feature("docstring") TTTR::data "
The columnar table the events live in.

The photons ARE a data store: four typed columns of the same length. This hands
it over so the same things that work on a burst table work on a photon stream --
a selection, an extra computed per-photon column, a histogram over any of it --
without a conversion step.

The reference is into this object. A Python caller gets the lifetime chain
enforced for them; a C++ caller must not outlive the TTTR.
";

%feature("docstring") TTTR::get_used_memory "
Bytes the event arrays occupy.
";

%feature("docstring") TTTR::apply_container_channels "
Apply the channel conventions a container keeps outside its records.

Two of the containers that can be read in pieces do not put the whole routing
channel in the record. A Carl Zeiss ConfoCor3 record has no channel field at all
-- the header names the single channel the file holds. An SPC-QC record splits
the detector across a router signal and a module input, and how wide the router
signal actually is, is in the header (see compact_spcqc_routing_channels).

read_file does this itself. A caller that decoded the records by hand
(decode_records) has to, or its channels are the raw ones: 0, 16, 32 rather than
0, 1, 2 for a three-input QC measurement, and 0 rather than the ConfoCor3's
channel. Every other container puts the channel in the record and this is a no-
op for them.

Call it **once, over the whole stream, after the last chunk**. The QC width is
settled by looking at every photon, and a second call would shift channels that
have already been compacted.

Needs a header for the container --

See also: set_header, and the `TTTRHeader(filename, container_type)` constructor
    that produces one.

Parameters
----------
* `container_type` :
    The container the records came from.
";

%feature("docstring") TTTR::allocate_memory_for_records "
Allocates memory for storing time-tagged records.

This method allocates memory to store a specified number of time-tagged records.
The number of records to be allocated is specified by the parameter `n_rec`.

Parameters
----------
* `n_rec` :
    Number of records to allocate memory for.

note: Call this method to allocate memory before storing time-tagged records.

**Warning**: Ensure to free the allocated memory when it is no longer needed.

See also: deallocate_memory_for_records
";

%feature("docstring") TTTR::reallocate_memory_for_records "
Reallocates memory for storing time-tagged records with capacity management.

This method reallocates memory to store a specified number of time-tagged
records, using a growth factor to reduce the number of reallocations.

Parameters
----------
* `n_rec` :
    Number of records to allocate memory for.
* `exact_size` :
    If true, allocate exactly n_rec; if false, use growth factor.
";

%feature("docstring") TTTR::compress_macro_times "
Compresses macro times using delta encoding.

Converts 64-bit macro times to 32-bit deltas relative to a base value. This
reduces memory usage by 50% for macro times.
";

%feature("docstring") TTTR::decompress_macro_times "
Decompresses macro times from delta encoding.

Converts 32-bit deltas back to 64-bit absolute macro times.
";

%feature("docstring") TTTR::get_macro_time_at "
Gets a macro time value at a specific index (transparent compression).

Uses keyframe-based decompression for reliable access to arbitrarily long time
spans.

Parameters
----------
* `index` :
    Index of the event.

Returns
-------
The macro time value at the specified index.
";

%feature("docstring") TTTR::set_macro_time_at "
Sets a macro time value at a specific index (transparent compression).

Uses keyframe-based compression for reliable storage of arbitrarily long time
spans.

Parameters
----------
* `index` :
    Index of the event.
* `value` :
    The macro time value to set.
";

%feature("docstring") TTTR::get_micro_time_at "
Gets a micro time value at a specific index.

Parameters
----------
* `index` :
    Index of the event.

Returns
-------
The micro time value at the specified index.
";

%feature("docstring") TTTR::set_micro_time_at "
Sets a micro time value at a specific index.

Parameters
----------
* `index` :
    Index of the event.
* `value` :
    The micro time value to set.
";

%feature("docstring") TTTR::get_routing_channel_at "
Gets a routing channel value at a specific index.

Parameters
----------
* `index` :
    Index of the event.

Returns
-------
The routing channel value at the specified index.
";

%feature("docstring") TTTR::set_routing_channel_at "
Sets a routing channel value at a specific index.

Parameters
----------
* `index` :
    Index of the event.
* `value` :
    The routing channel value to set.
";

%feature("docstring") TTTR::get_event_type_at "
Gets an event type value at a specific index.

Parameters
----------
* `index` :
    Index of the event.

Returns
-------
The event type value at the specified index.
";

%feature("docstring") TTTR::set_event_type_at "
Sets an event type value at a specific index.

Parameters
----------
* `index` :
    Index of the event.
* `value` :
    The event type value to set.
";

%feature("docstring") TTTR::deallocate_memory_of_records "
Deallocates memory used for storing time-tagged records.

This method frees the memory that was previously allocated for storing time-
tagged records. Call this method when the memory is no longer needed to prevent
memory leaks.

note: Ensure to call this method only when the records are no longer in use.

See also: allocate_memory_for_records
";

%feature("docstring") TTTR::read_hdf_file "
Reads the essential content from a Photon HDF file.

Reads the micro time, macro time, and routing channel number from the specified
Photon HDF file. This method only processes the fundamental data, excluding meta
data.

Parameters
----------
* `fn` :
    Filename pointing to the Photon HDF file.

Returns
-------
0 on success, 1 on failure.

note: The polarity is the opposite of every sibling reader -- read_ttr_file(),
    read_ps_file(), read_flimlabs_file() and read_records_file() all return 1
    for success. It is written down here rather than quietly corrected because
    this is a public method and the doc never said which way round it was, so
    anyone who got it working got it working against the behaviour, not the
    contract. read_file() ignores the value, so nothing inside tttrlib depends
    on it either way.
";

%feature("docstring") TTTR::read_sm_file "
Reads the essential content from a SM file.

Reads the macro time, and routing channel number from the specified Photon SM
file.

Parameters
----------
* `fn` :
    Filename pointing to the SM file, or to the container that holds it.
* `base` :
    Offset of the SM file in `fn`, 0 for a file of its own.
* `bytes` :
    Size of the SM file in `fn`, 0 for \"up to the end\".

Returns
-------
0 if the photons were read, 1 if not.
";

%feature("docstring") TTTR::read_ps_file "
Reads a Photonscore LINCam \".photons\" (D7) file into a flat photon stream.

Decodes the temporal datasets of the position-sensitive \".photons\" container
and maps them onto the TTTR model: the TCSPC micro time (/photons/dt) becomes
the micro time, the millisecond macro-time marker (/photons/ms) becomes the
macro time and, when present, /photons/channel becomes the routing channel. The
per-photon (x, y) positions are not part of the flat stream; use
CLSMImage::read_photonscore to build an image from them.

Parameters
----------
* `fn` :
    Filename pointing to the \".photons\" file.

Returns
-------
Returns 1 on success, 0 on failure.
";

%feature("docstring") TTTR::read_ttr_file "
Read a BrightEyes-TTM raw (.ttr) stream. See io_be.h.
";

%feature("docstring") TTTR::read_flimlabs_file "
Read a FLIM LABS time-tagger (.bin) file. See io_fl.h.

Both time-tagger flavours come through here: `STT1` carries a micro time and
`ITT1` does not, which is the only difference at this level.

The one thing worth knowing is that the file's times are floating-point
nanoseconds and tttrlib's are integer ticks, so reading one means picking a
tick. For `STT1` it is the laser period, making the container behave like a T3
file; for `ITT1` it is one picosecond. The choice is written into the header,
since the file does not record it.

Parameters
----------
* `fn` :
    Filename of the \".bin\" file.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") TTTR::read_plugin_file "
Read through a container contributed by a plugin.

The plugin decodes into buffers this object allocates and owns, a batch at a
time. See PluginHost.h for what a plugin is and how one is found.

Parameters
----------
* `fn` :
    Filename.
* `container_type` :
    The plugin container's session-local id (>= 1000).

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") TTTR::read_embedded "
Read a record-stream container that begins partway into a file.

For a container embedded in something bigger -- a PTU inside a PTO -- so that
opening it costs no copy, no temporary file and no unpacking. The header is
parsed at `base` and the records stop after `bytes` rather than at the end of
the file, which is what keeps the reader from walking on into whatever the outer
container put next.

Applies to the record-stream formats: PTU, HT3, SPC-130/600/QC, CZ-RAW, SM. The
rest -- Photon-HDF5, Photonscore, BrightEyes, FLIM LABS, plugins -- read by path
and cannot yet be read in place.

Parameters
----------
* `set_text` :
    a Becker & Hickl .set sidecar, for an embedded .spc that cannot look for one
    on disk. Ignored by every other format.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") TTTR::read_embedded_range "
Decode only part of an embedded record stream.

read_embedded starts at the header's end and runs to the end of the region. This
starts and stops wherever a caller says, which is what makes a PTO cue worth
having: the cue names a byte offset, and decoding from it costs the records
after it rather than every record before it.

The header is still parsed at `base` -- it is a few kilobytes and it is what
says how wide a record is -- so the only thing skipped is the decode.

Macro times come back relative to `records_at`, because the overflow count at
that point is not in the records. A caller that knows the true macro time there
(a cue's `time`) adds the difference.

Parameters
----------
* `records_at` :
    absolute file offset of the first record to decode.
* `records_end` :
    absolute file offset to stop at, or 0 for the end.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") TTTR::open_embedded "
Parse an embedded stream's header and decode none of it.

Leaves fp_records_begin, tttr_record_type and n_records_in_file filled and the
event arrays empty -- everything needed to walk the records by hand, which is
what the PTO cue builder does rather than materialising a stream in order to
index it.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") TTTR::get_records_begin "
Absolute file offset of the first record, i.e. where the header ended.

See also: open_embedded, which is how a caller gets one worth having.
";

%feature("docstring") TTTR::get_tttr_record_type "
Which record layout the header settled on, including the ones only the record
stream reveals (a HydraHarp v1 HT3 that turns out to be SF-compressed).

See also: open_embedded. Not every reader sets the member (a .pto file only
    fills the header), so the header answers when it is unset.
";

%feature("docstring") TTTR::write_ps_file "
Writes the TTTR data to a Photonscore \".photons\" (D7) file.

Reconstructs the position/photon datasets from the flat stream: each photon's
(x, y) is taken from the two position-marker events that precede it (see
read_ps_file), the micro time becomes /photons/dt, the macro time becomes
/photons/ms and the routing channel becomes /photons/channel. When the stream
carries no position markers, only the temporal datasets are written.

Parameters
----------
* `filename` :
    Output filename.
* `header` :
    Header providing the micro time / position calibration (uses this object's
    header when nullptr).

Returns
-------
true on success, false on failure.
";

%feature("docstring") TTTR::write_ttr_file "
Write a BrightEyes-TTM raw (.ttr) stream. See io_be.h.

There is no header to write, so the parameter exists only to match the other
writers; nothing is read from it. What survives the round trip, and what does
not, is documented on tttrlib::io::write_ttr.

Parameters
----------
* `filename` :
    Output filename.
* `header` :
    Ignored; a .ttr has nowhere to put it.

Returns
-------
true on success, false on failure.
";

%feature("docstring") TTTR::read_records "
Reads a specified number of records from the file.

Reads 'n_rec' records from the file. If 'n_rec' is not specified, all records in
the file are read. If 'rewind' is true (default behavior), the file is read from
the beginning of the records until the end of the file or until 'n_rec' records
have been read. If 'rewind' is false, the records are read from the current
location of the file pointer until the end of the file.

Parameters
----------
* `n_rec` :
    Number of records to read. If not specified, all records in the file are
    read.
* `rewind` :
    If true (default), the file is read from the beginning; if false, reads from
    the current position.
* `chunk` :
    The size of the chunk to read at a time.
";

%feature("docstring") TTTR::read_records "
Reads a specified number of records from the file.

Reads 'n_rec' records from the file. If 'n_rec' is not specified, all records in
the file are read.

Parameters
----------
* `n_rec` :
    Number of records to read. If not specified, all records in the file are
    read.
";

%feature("docstring") TTTR::read_records "
Reads records from the current file position to the end.

Reads records from the current file position to the end of the file. No specific
number of records is specified.

Uses optimized template-dispatched processing for maximum performance.
";

%feature("docstring") TTTR::find_used_routing_channels "
Traverses the routing channel array and identifies used routing channel numbers.

Traverses the routing channel array and populates the protected attribute
used_routing_channels with the routing channel numbers that are in use.

Public because `set_routing_channel_at` is: rewriting channels (as the HMM state
split does) invalidates the cache that `get_used_routing_channels` reads, and
without a way to refresh it that accessor silently returns the channels the file
had before the edit.
";

%feature("docstring") TTTR::Get "
Returns a shared pointer to the current instance of TTTR.

This function is used to create a shared pointer to the current instance of the
TTTR class. It allows managing the ownership of the object using shared
pointers.

Returns
-------
A shared pointer to the current instance of TTTR.
";

%feature("docstring") TTTR::copy_from "
Copies information from another TTTR object.

This function allows copying information from another TTTR object, including
optional components based on the specified parameters.

Parameters
----------
* `p2` :
    The TTTR object from which the information is copied.
* `include_big_data` :
    If true, macro time, micro time, etc., are also copied. Otherwise, only
    essential information is copied.
";

%feature("docstring") TTTR::read_file "
Reads TTTR data from a file into the TTTR object.

This function reads TTTR data from the specified file into the TTTR object. If
the filename is not provided (default is nullptr), the filename attribute of the
TTTR object is used. The container_type parameter specifies the type of
container used in the file.

Parameters
----------
* `fn` :
    The filename to read. If nullptr (default), the TTTR object's filename is
    used.
* `container_type` :
    The container type.

Returns
-------
Returns 1 if the file is read without errors; otherwise, returns 0.
";

%feature("docstring") TTTR::append_events "
Appends events to the TTTR object.

Appends events represented by macro_times, micro_times, routing_channels, and
event_types to the TTTR object. The sizes of the input arrays (n_macrotimes,
n_microtimes, n_routing_channels, n_event_types) must be equal.

Parameters
----------
* `macro_times` :
    Array of macro time values.
* `n_macrotimes` :
    Number of elements in the macro_times array.
* `micro_times` :
    Array of micro time values.
* `n_microtimes` :
    Number of elements in the micro_times array.
* `routing_channels` :
    Array of routing channel values.
* `n_routing_channels` :
    Number of elements in the routing_channels array.
* `event_types` :
    Array of event type values.
* `n_event_types` :
    Number of elements in the event_types array.
* `shift_macro_time` :
    Flag indicating whether to shift macro times.
* `macro_time_offset` :
    Offset applied to macro times if shift_macro_time is true.
";

%feature("docstring") TTTR::decode_records "
Decode a buffer of undecoded records and append the events.

The entry point for records that are not in a file: a buffer read off an SPC
card, arrived over a socket, or lifted out of a container the caller unpacked
itself. Every decoder in this library was reachable only through read_file
before this, so anyone holding a buffer had to write the decoder a second time
-- and a second decoder with nothing holding it to this one is how two
implementations come to disagree about an overflow run months later, on
somebody's data, with no error anywhere.

The same RecordProcessor specialisations the file readers dispatch to, so every
record type is covered by construction rather than one at a time.


Parameters
----------
* `records` :
    Raw record bytes. Not interpreted beyond `record_type`.
* `n_bytes` :
    How many bytes; a trailing partial record is ignored, and the caller is
    expected to hand it back at the head of the next buffer.
* `record_type` :
    One of the record-type constants in TTTRHeaderTypes.h.
* `state` :
    Carried across chunks. nullptr decodes `records` as a stream of its own,
    which is right for a single buffer and wrong for the second chunk of one.

Returns
-------
The number of events appended.

Exceptions
----------
* `std::invalid_argument` :
    if `record_type` cannot be decoded from a buffer alone. The message names
    the type; see record_type_is_decodable for which those are and why.

note: Appending grows the event store by a factor rather than exactly, so
    afterwards it holds more rows than there are events. Every accessor reports
    n_valid_events and is unaffected; data, which hands over the columns
    themselves, would show the slack as a tail of zeros. Call shrink_to_fit
    once, after the last chunk, if the table is what you want -- doing it per
    chunk is what the growth factor exists to avoid.
";

%feature("docstring") TTTR::alex_to_microtime "
Assigns a microtime based on the alternating-laser excitation (ALEX) period.

This method replaces each microtime with a circular phase in macrotime units. It
supports the complete unsigned 64-bit macrotime range and signed shifts,
including a shift larger than an early photon's macrotime. Macro times, routing
channels, event types and the header are unchanged.

microtime = (macrotime - period_shift) modulo alex_period

Parameters
----------
* `alex_period` :
    The ALEX period in units of macrotime, from 1 through 65536. Phases must fit
    the existing unsigned 16-bit microtime storage.
* `period_shift` :
    An optional shift applied to the macrotime before computing the microtime.
    Default is 0.

Exceptions
----------
* `std::invalid_argument` :
    If the period is zero or exceeds storage capacity, before any microtime is
    changed, even for an empty stream.

A valid in-memory period does not guarantee lossless file export. The target
record type can have fewer microtime bits, or no microtime field at all; callers
must validate that output contract separately. This method does not rescale
clocks or manufacture higher-precision microtime storage.
";

%feature("docstring") TTTR::get_alternation_period "
The alternation period the micro times are phases of, or 0.

After an ALEX conversion (alex_to_microtime plus a header whose micro-time
resolution equals the macro-time resolution and whose number of micro-time
channels is the period, as ChiSurf's ALEX converters write it) the micro time of
every photon is its alternation phase. This reads that contract from the header:
it returns the number of micro-time channels when the two resolutions agree to
1e-9 relative and there are at least two channels, and 0 otherwise (TCSPC/PIE
data, or no header).
";

%feature("docstring") TTTR::get_folded_macro_times "
Macro times with the µs-ALEX laser alternation folded out.

Maps every alternation period onto one excitation slot and overlays the slots,
so that time-resolved analyses (photon-by-photon HMMs, BVA, short correlation
lags, burst-wise time windows) no longer see the alternation as a property of
the molecule. The mapping, its time scale (one folded tick is
AlternationFold::get_tick_scale macro ticks of real time) and what should and
should not be computed on it are described at AlternationFold. Burst search,
burst durations and count rates keep the real clock.

The result is in event order and is not sorted: within one period a late photon
of the first slot folds after an early one of the second. Sort per burst
(stably) where an analysis needs ordered times.

Parameters
----------
* `output` :
    Folded macro times, one per valid event (numpy array in Python).
* `n_output` :
    Number of events.
* `fold` :
    Slot layout. A default-constructed (invalid) fold means two equal slots
    starting at phase 0 of get_alternation_period, the layout of a 50/50 duty
    cycle whose windows do not straddle half a period; pass
    AlternationFold::from_windows with the excitation windows when they are
    known.
* `phase_from_micro_time` :
    true: the micro time is the alternation phase (data after
    alex_to_microtime). false: the phase is (macro_time - period_shift) mod
    period.
* `period_shift` :
    Phase shift for phase_from_micro_time = false.

Exceptions
----------
* `std::invalid_argument` :
    when no period is known (default fold and get_alternation_period is 0, or it
    is odd), or a micro time is outside [0, period) with phase_from_micro_time.
";

%feature("docstring") TTTR::append_event "
Appends a single event to the TTTR object.

Appends a single event represented by macro_time, micro_time, routing_channel,
and event_type to the TTTR object.

Parameters
----------
* `macro_time` :
    Macro time value for the event.
* `micro_time` :
    Micro time value for the event.
* `routing_channel` :
    Routing channel value for the event.
* `event_type` :
    Event type value for the event.
* `shift_macro_time` :
    Flag indicating whether to shift macro time.
* `macro_time_offset` :
    Offset applied to macro time if shift_macro_time is true.
";

%feature("docstring") TTTR::append "
Appends events from another TTTR object to the current TTTR object.

Appends events from another TTTR object (`other`) to the current TTTR object.
Optionally shifts macro times and applies an offset to the macro times.

Parameters
----------
* `other` :
    Pointer to the TTTR object containing events to append.
* `shift_macro_time` :
    Flag indicating whether to shift macro times.
* `macro_time_offset` :
    Offset applied to macro times if shift_macro_time is true.
";

%feature("docstring") TTTR::shift_micro_time_by_channel "
Shift the micro‐time of all events on a given routing channel.

Wraps around modulo the number of micro‐time channels.

Parameters
----------
* `channel` :
    The routing channel to apply the shift to.
* `shift_value` :
    Number of micro‐time bins to add (can be larger than the number of bins).
";

%feature("docstring") TTTR::size "
Returns the number of valid events in the TTTR data.

This function is a wrapper for the get_n_valid_events() method and returns the
total number of valid events in the TTTR data.

Returns
-------
The number of valid events.
";

%feature("docstring") TTTR::burst_search "
Sliding window burst search.

Finds bursts in the macro time array. A burst starts when the photon rate is
above a minimum threshold, and ends when the rate falls below the same
threshold. The rate-threshold is defined by the ratio `m`/`T` (`m` photons in a
time interval `T`). A burst is discarded if it has less than `L` photons.

Arguments: L (int): minimum number of photons in a burst. Bursts with size (or
counts) < L are discarded. m (int): number of consecutive photons used to
compute the rate. T (double): max time separation of `m` photons to be inside a
burst (in seconds). mode (string): \"sliding_window\", \"cusum_sprt\" or
\"maxtree\" (default: \"sliding_window\"). For \"maxtree\", `T` is reinterpreted
as the background window in seconds; see burst_search_maxtree(). alpha (double):
SPRT alpha parameter (default: 0.05) beta (double): SPRT beta parameter
(default: 0.05)

Returns: vector<int64_t>: A vector of interleaved start and stop indices.
";

%feature("docstring") TTTR::burst_search_sliding_window "
Defaults mirror the burst-search registry, which is what `burst_search_by_name`
and any UI built on it advertise; a test asserts the two stay in step.
";

%feature("docstring") TTTR::burst_search_lee "
Lee-filtered inter-photon-time search (the burstwise search of the legacy
Seidel-lab \"Paris\" software). Every inter-photon time is replaced by mu + var
/ (var + s0^2) * (dt - mu), mu and var over the 2m+1 inter-photon times around
it (edge-padded); a burst is a run of filtered times below `threshold`, kept
when its core holds at least `L` photons, then widened by `plus_minus` photons
on each side. `threshold` and `s0` in seconds.
";

%feature("docstring") TTTR::burst_search_cusum_sprt "
Finds bursts with a cumulative sum test (CUSUM) and a sequential probability
ratio test (SPRT).

The search compares two count rates on the times between photons: the background
and the rate in a burst (background times the signal to background ratio). A
CUSUM finds where a burst starts, the SPRT finds where the rate is back at the
background, and a CUSUM that runs backwards from the next start places the last
photon. A burst is stored only when a further start follows it: the last burst
of a measurement is not in the result.

Parameters
----------
* `min_photons` :
    smallest number of photons of a burst; smaller bursts are dropped (default
    20)
* `background_cps` :
    count rate of the background (counts per second). 0 or less (default 0.0):
    the median count rate of blocks of 100 photons is used
* `signal_to_background_ratio` :
    count rate in a burst divided by the count rate of the background (default
    4.0). 0 or less: taken from the highest count rate of blocks of 30 photons
* `alpha` :
    probability to accept a burst where there is none (default 0.05)
* `beta` :
    probability to miss a burst (default 0.05)

Returns
-------
in Python a numpy array (int64) of photon indices [start, stop, start, stop,
...]; the stop photon belongs to the burst. Empty for a TTTR without events
";

%feature("docstring") TTTR::burst_search_kalman "
Threshold-free burst search by max-tree attribute filtering.

Builds the component tree of the local log count-rate — every connected
component at every level — and keeps the components that are *maximally stable*
(their extent barely changes as the level is varied) and whose photon count,
duration and contrast are plausible. Because each burst is detected at its own
level, a dim and a bright burst in the same trace are both found, which no
single rate threshold can do. Overlapping transits are deblended by the tree
structure rather than by a separate splitting step.

See include/BurstSearchMaxTree.h for the algorithm.

Arguments: L (int): minimum number of photons in a burst. m (int): number of
consecutive photons used to compute the local rate (same meaning as in the
sliding-window search). delta (double): MSER stability offset in log2 rate
units; 0.15 probes a rate change of ~1.11x. Lower is the more permissive
setting, and measured markedly better than the 0.5 this once defaulted to.
max_variation (double): reject components whose relative extent growth over
`delta` exceeds this. Larger accepts less well-defined bursts. background_window
(double): rolling-ball background window in seconds, which must be much longer
than a burst. 0 disables it. min_contrast (double): minimum burst-to-background
rate ratio. 0 disables. min_duration, max_duration (double): burst duration
bounds in seconds. 0 disables the respective bound. n_levels (int): quantization
levels of the log-rate signal. min_significance (double): minimum Poisson
significance (in sigma) of the photon excess over the local background. This is
what rejects shot-noise clumps, which stability alone accepts. 0 disables.
significance_mode (int): which statistic computes that significance. 0 Gaussian
(k-mu)/sqrt(mu), the default, kept so existing results reproduce exactly; 1
exact Poisson; 2 Li & Ma (1983), which also accounts for the background being
measured rather than known. The Gaussian form is unreliable at the counts this
library operates at (~20 photons over ~2 expected), so 2 is the better choice
for new work. max_false_alarm_rate (double): expected spurious bursts per
second. When > 0 this overrides `min_significance` with a post-trials threshold,
so one setting means the same thing on a 10 s and a 1 h acquisition. See
include/BurstSignificance.h on how approximate the calibration is.
background_off_ratio (double): t_off/t_on for the Li & Ma test. 0 derives it
from `background_window`.

Returns: vector<long long>: interleaved, non-overlapping start and stop indices.
Burst search by Kalman-filtered count rate with a Mahalanobis test.

Bins the stream and tracks the count rate with a Kalman filter whose measurement
noise comes from Poisson statistics, then marks bins whose innovation is large
compared with the filter's own uncertainty. Unlike the threshold searches it
responds to a *change* in rate, so a drifting background is tracked and ignored
rather than detected; unlike them its resolution is limited by the bin width
rather than by the photons.

With `per_channel` and more than one routing channel, one state dimension is
tracked per detector, so a simultaneous rise across detectors scores higher than
an uncorrelated one of the same size.

See include/BurstSearchKalman.h.

Arguments: L (int): minimum number of photons in a burst. dt (double): bin width
in seconds. q (double): process-noise variance; larger tracks bursts instead of
flagging them, so it makes the search less sensitive. r_scale (double): scale on
the Poisson measurement noise. z_thresh (double): Mahalanobis distance above
which a bin is in a burst. min_len (int): minimum consecutive bins over
threshold. merge_gap (int): merge bursts separated by at most this many bins.
per_channel (bool): track one rate per routing channel. warmup_bins (int): seed
the filter from the mean rate of this many leading bins and report no burst
inside them; 0 (default) is the legacy zero start, which produces one or two
spurious bursts at t ~ 0 (see KalmanBurstSettings::warmup_bins).

Returns: vector<long long>: interleaved, non-overlapping start and stop indices.
";

%feature("docstring") TTTR::burst_search_bocpd "
Bayesian Online Changepoint Detection burst search.

Bins the photon stream and maintains a run-length posterior with a Gamma-Poisson
conjugate model. A burst is a segment between two detected changepoints that
contains at least L photons.

See include/BurstSearchBOCPD.h.

Arguments: L (int): minimum number of photons in a burst. dt (double): bin width
in seconds. prior_count (double): Gamma shape prior (pseudo-count).
prior_duration (double): Gamma rate prior (prior duration in bins).
changepoint_prob (double): hazard rate — probability of a changepoint in any
bin. max_run (int): maximum run length to track. per_channel (bool): track one
Gamma pair per routing channel.

Returns: vector<long long>: interleaved, non-overlapping start and stop indices.
";

%feature("docstring") TTTR::burst_confidence "
How strongly the data supports each burst, in sigma.

Computed after the fact from the burst boundaries and the photon stream, so it
applies to the output of *any* burst search — including ones added later — and
means the same thing across all of them. An algorithm's own internal score does
not: an MSER variation and a Mahalanobis distance are not comparable, so bursts
from different searches could not be ranked together. The background is measured
from the photons flanking each burst.

See include/BurstConfidence.h.

Arguments: bursts: interleaved, inclusive start/stop indices from a burst
search. background_window (double): seconds of context around each burst used to
measure the background; the burst's own photons are excluded. significance_mode
(int): 0 Gaussian, 1 exact Poisson, 2 Li & Ma. Li & Ma by default, since the
background is measured, not known.

Returns: vector<double>: one value per burst, in sigma. 0 where a burst fills
its own context window, leaving no flank to measure a background from.
";

%feature("docstring") TTTR::burst_search_plugin "
Run a burst search a plugin provided.

The built-in searches are methods, and `burst_search_by_name` reaches them by
attribute. A plugin has no attribute to reach -- the bindings are generated at
build time -- so a search it contributed is dispatched by name instead, through
here. Its registry entry says which it is: a plugin entry carries `provider:
\"plugin\"` and no `method`.

Parameters
----------
* `name` :
    The registered search name.
* `parameters_json` :
    Its parameters as a JSON object, or \"\".

Returns
-------
Flat [start, stop, start, stop, ...] photon indices, stop exclusive -- the same
shape every other burst search returns.

Exceptions
----------
* `std::invalid_argument` :
    if no plugin provides `name`.
* `std::runtime_error` :
    if the search fails.
";

%feature("docstring") TTTR::burst_search_maxtree "
Finds bursts without a count rate threshold, from the tree of all count rate
levels (max-tree).

The local count rate is computed from m consecutive photons. Every stretch of
photons whose rate stays above a level is a candidate, for every level. A
candidate is kept when its extent changes little as the level is lowered, and
when its photon count, duration, contrast and significance pass the limits
below. Of overlapping candidates the most stable one wins. A dim and a bright
burst of the same trace are each found at their own level.

Parameters
----------
* `L` :
    smallest number of photons of a burst (default 20)
* `m` :
    number of consecutive photons for the local count rate (default 10)
* `delta` :
    step down in level that tests the stability (log2 of the count rate, default
    0.15, a rate change by a factor of about 1.11). Smaller accepts more
* `max_variation` :
    largest relative growth of the extent over delta (default 0.5). Larger
    accepts less sharply bounded bursts
* `background_window` :
    window of the rolling background (seconds, default 0.05); must be much
    longer than a burst. 0: no rolling background, the contrast is taken against
    the median count rate
* `min_contrast` :
    smallest ratio of the count rate of a burst to the background (default 2.0).
    0 switches the limit off
* `min_duration` :
    shortest burst (seconds, default 0.0). 0 switches the limit off
* `max_duration` :
    longest burst (seconds, default 0.0). 0 switches the limit off
* `n_levels` :
    number of levels of the log count rate (default 1024)
* `min_significance` :
    smallest significance of the photons above the local background (sigma,
    default 4.0). 0 switches the test off
* `significance_mode` :
    statistic of the significance: 0 Gaussian (k - mu) / sqrt(mu) (default), 1
    exact Poisson, 2 Li and Ma, which treats the background as measured
* `max_false_alarm_rate` :
    false bursts expected per second (default 0.0). Above 0 it replaces
    min_significance by a threshold that counts the number of trials
* `background_off_ratio` :
    time off the burst divided by the time on it, for the Li and Ma test
    (default 0.0). 0 takes it from background_window

Returns
-------
in Python a numpy array (int64) of photon indices [start, stop, start, stop,
...], sorted, without overlap; the stop photon belongs to the burst
";

%feature("docstring") TTTR::burst_search_bayesian_blocks "
Burst search by Bayesian Blocks behind a two-stage trigger.

Instead of asking whether the rate around each photon exceeds a threshold, this
finds the single most probable partition of the photon stream into intervals of
constant rate, by dynamic programming. There is no binning, no window duration
and no phase, so burst edges are placed optimally rather than snapped to a
window boundary. The method is Scargle's, developed for time-tagged photon
events from BATSE and Fermi -- the same data model as a TTTR file.

The dynamic program is O(N^2), so it runs behind a trigger, mirroring how Fermi
GBM and Swift BAT are built: a cheap loose sliding-window pass proposes
candidate regions, and the exact segmentation runs only inside them. Cost is
roughly `f * n_bar * N` for candidate fraction `f` and mean region size `n_bar`.

See include/BurstSearchBayesianBlocks.h for the algorithm and references.

Arguments: L (int): minimum number of photons in a burst. m (int): photons per
trigger window. Affects only which regions are examined, never where the burst
boundaries end up. p0 (double): false-alarm probability for accepting a change
point. This replaces the rate threshold and is instrument-independent. The
default is deliberately strict: it measured better on purity, completeness and
detection limit together than a looser value. trigger_contrast (double): stage-1
trigger rate as a multiple of the measured background rate. Below ~2 the
segmentation ends up covering the whole stream and the trigger stops filtering
anything; above ~3 the dim end starts to suffer. pad_photons (long long):
background context added each side of a candidate run. The segmentation needs
flanks to place an edge against. This is the dominant cost knob: lowering it to
16 roughly 2.5x the speed for ~0.03 less completeness. max_region_photons (long
long): cap on one region's size, bounding the quadratic cost. Oversized regions
split at their sparsest point. min_significance (double): minimum significance
of a block over the local background, in sigma. max_false_alarm_rate (double):
expected spurious bursts per second. When > 0 this overrides `min_significance`,
and unlike a bare sigma it means the same thing on a 10 s and a 1 h acquisition.
significance_mode (int): 0 Gaussian, 1 exact Poisson, 2 Li & Ma. Defaults to Li
& Ma, which accounts for the background being measured rather than known.
trials_model (int): 0 independent windows, 1 tested components.

Returns: vector<long long>: interleaved, non-overlapping start and stop indices.
";

%feature("docstring") TTTR::merge "
Adds the events of another TTTR object to this one.

Macro time, micro time, routing channel and event type of every event of `other`
are copied. The header of this object stays as it is; the time resolutions of
the two objects are not compared.

Parameters
----------
* `other` :
    TTTR object whose events are added; it is not changed
* `offset_macro_time` :
    added to every macro time of `other` (macro time clock ticks)
* `channel_offset` :
    added to every routing channel number of `other`; the sum is limited to -128
    ... 127
* `strategy` :
    0 (default): the events of `other` follow the events of this object, not
    sorted by time. 1: all events are sorted by macro time; at equal times the
    events of this object come first. Other values raise an error
";

%feature("docstring") TTTR::get_used_routing_channels "
Retrieves the used routing channel numbers from the TTTR data.

This function populates the provided output array with the routing channel
numbers that are used in the TTTR file. The number of elements in the output
array is stored in the n_output parameter.

Parameters
----------
* `output` :
    Pointer to the output array to be populated.
* `n_output` :
    Pointer to the number of elements in the output array.
";

%feature("docstring") TTTR::get_macro_times "
Retrieves the macro times of valid TTTR events.

This function populates the provided output array with the macro times of the
valid TTTR events. The number of elements in the output array is stored in the
n_output parameter. Unsigned 64-bit values retain their full range, including
values above the signed 64-bit maximum. The cached display offset is added
without changing stored event times; negative results are clamped to zero.

Parameters
----------
* `output` :
    Pointer to the output array to be populated.
* `n_output` :
    Pointer to the number of elements in the output array.

Exceptions
----------
* `std::overflow_error` :
    If a positive display offset exceeds unsigned 64-bit capacity, before output
    memory is allocated.
";

%feature("docstring") TTTR::get_micro_times "
Retrieves the micro times of valid TTTR events.

This function populates the provided output array with the micro times of the
valid TTTR events. The number of elements in the output array is stored in the
n_output parameter.

Parameters
----------
* `output` :
    Pointer to the output array to be populated.
* `n_output` :
    Pointer to the number of elements in the output array.
";

%feature("docstring") TTTR::get_intensity_trace "
Computes and returns an intensity trace for a specified integration window.

The intensity trace is calculated based on the integration time windows, and the
result is stored in the output array. The number of points in the intensity
trace is returned through the n_output parameter.

Parameters
----------
* `output` :
    Pointer to the array to store the intensity trace.
* `n_output` :
    Pointer to the number of points in the intensity trace.
* `time_window_length` :
    The length of the integration time windows in units of seconds.
";

%feature("docstring") TTTR::get_routing_channel "
Returns an array containing the routing channel numbers of the valid TTTR
events.

The routing channel numbers are stored in the output array, and the number of
elements in the array is returned through the n_output parameter.

Parameters
----------
* `output` :
    Pointer to the array to store the routing channel numbers.
* `n_output` :
    Pointer to the number of elements in the output array.
";

%feature("docstring") TTTR::set_routing_channel "
Replaces the routing channel of every event.

The bulk companion to `set_routing_channel_at`: relabelling a whole measurement
(as an HMM state split does) through the per-event setter costs a Python-level
call per photon, which at photon scale is the dominant cost of the operation.
`used_routing_channels` is refreshed, so `get_used_routing_channels` cannot go
stale behind this.

Parameters
----------
* `input` :
    Array of routing channel numbers, one per event.
* `n_input` :
    Number of elements; must equal the number of events.
";

%feature("docstring") TTTR::get_event_type "
Returns an array containing the event types of the valid TTTR events.

The event types are stored in the output array, and the number of elements in
the array is returned through the n_output parameter.

Parameters
----------
* `output` :
    Pointer to the array to store the event types.
* `n_output` :
    Pointer to the number of elements in the output array.
";

%feature("docstring") TTTR::get_number_of_micro_time_channels "
Returns the number of micro time channels that fit between two macro time
clocks.

This function calculates and returns the maximum valid number of micro time
channels that fit between two macro time clocks.

Returns
-------
Maximum valid number of micro time channels.
";

%feature("docstring") TTTR::get_n_valid_events "
Returns the number of valid events in the TTTR file.

This function retrieves and returns the total number of valid events present in
the TTTR (Time-Tagged Time-Resolved) file.

Returns
-------
Number of valid events in the TTTR file.
";

%feature("docstring") TTTR::shrink_to_fit "
Shrinks the allocated memory to fit exactly the number of valid events.

This function reallocates memory to match exactly the number of valid events,
freeing any excess capacity. Useful after a series of operations that may have
over-allocated memory.
";

%feature("docstring") TTTR::reserve "
Reserves memory for a specified number of events.

This function pre-allocates memory for the specified number of events, which can
improve performance when the final size is known in advance. Does nothing if the
current capacity is already sufficient.

Parameters
----------
* `n` :
    Number of events to reserve memory for.
";

%feature("docstring") TTTR::get_capacity "
Returns the current memory capacity in number of events.

This function returns the total allocated capacity, which may be larger than the
number of valid events.

Returns
-------
Current capacity in number of events.
";

%feature("docstring") TTTR::get_memory_usage_bytes "
Returns the memory usage in bytes.

This function calculates and returns the total memory used by the TTTR data
arrays. Takes into account whether macro time compression is enabled.

Returns
-------
Memory usage in bytes.
";

%feature("docstring") TTTR::enable_macro_time_compression "
Enables keyframe-based delta compression for macro times.

Uses periodic 64-bit keyframes with 32-bit deltas between them. This allows
compression of arbitrarily long time spans.

Parameters
----------
* `keyframe_interval` :
    Number of events between keyframes (default: 1000000) Smaller = more
    keyframes = more memory but safer Larger = fewer keyframes = less memory but
    requires longer monotonic segments
* `force` :
    If true, recompresses even if already compressed.

Returns
-------
True if compression succeeded, false on error.
";

%feature("docstring") TTTR::disable_macro_time_compression "
Disables delta compression for macro times.

Converts 32-bit deltas back to 64-bit absolute macro times.
";

%feature("docstring") TTTR::is_macro_time_compression_enabled "
Checks if macro time compression is enabled.

Returns
-------
True if compression is enabled, false otherwise.
";

%feature("docstring") TTTR::get_macro_time_compression_ratio "
Returns the compression ratio for macro times.

Returns
-------
Compression ratio (e.g., 0.5 means 50% of original size).
";

%feature("docstring") TTTR::get_tttr_container_type "
Returns the container type used to open the TTTR file.

This function retrieves and returns the container type that was used to open the
TTTR (Time-Tagged Time-Resolved) file.

Returns
-------
Container type used to open the TTTR file.
";

%feature("docstring") TTTR::set_container_parameters "
Tell the reader what the file does not say about itself.

`parameters` is a JSON object, and the properties it may carry are declared per
container by the `params_schema` of the `file_container` registry category -- so
a caller discovers them rather than being told them, and no language binding has
to know that any particular format exists. Almost every container needs nothing
here; the one that does is BrightEyes-TTM, whose `.ttr` is a bare word stream
carrying neither its sample clock nor its laser rate nor its detector count.


Set this before reading; on an object that has already read a file, call
read_file again for it to take effect.

An unknown property is an error rather than a silent no-op: a misspelled
parameter that quietly does nothing gives a plausible-looking wrong answer,
which for these formats is the failure worth preventing. The error surfaces when
the file is read.

Parameters
----------
* `parameters` :
    JSON object, or \"\" for none.
";

%feature("docstring") TTTR::get_container_parameters "
The reader parameters set by set_container_parameters, or \"\".
";

%feature("docstring") TTTR::select "
Creates a new TTTR object by selecting specific events based on the provided
indices.

This function creates a new TTTR (Time-Tagged Time-Resolved) object by selecting
specific events from the current TTTR object based on the provided indices.

Parameters
----------
* `selection` :
    Pointer to an array containing the indices of selected events.
* `n_selection` :
    Number of elements in the selection array.

Returns
-------
Shared pointer to the newly created TTTR object containing selected events.
";

%feature("docstring") TTTR::TTTR "
Default constructor for the TTTR (Time-Tagged Time-Resolved) class.

This constructor initializes a TTTR object with default values.
";

%feature("docstring") TTTR::TTTR "
Copy constructor for the TTTR (Time-Tagged Time-Resolved) class.

This constructor creates a new TTTR object by copying the information from
another TTTR object.
";

%feature("docstring") TTTR::TTTR "
Constructor that can read a file.

Parameters
----------
* `filename` :
    TTTR filename.
* `container_type` :
    Container type as int:

    *   0: PicoQuant PTU Container (PQ_PTU_CONTAINER)
    *   1: PicoQuant HT3 Container (PQ_HT3_CONTAINER)
    *   2: Becker & Hickl SPC-130 Container (BH_SPC130_CONTAINER)
    *   3: Becker & Hickl SPC-600 with 256 channels Container
        (BH_SPC600_256_CONTAINER)
    *   4: Becker & Hickl SPC-600 with 4096 channels Container
        (BH_SPC600_4096_CONTAINER)
    *   5: Photon-HDF5 Container (PHOTON_HDF5_CONTAINER)
    *   6: Carl Zeiss ConfoCor3 (CZ_CONFOCOR3_CONTAINER)
    *   7: Single-molecule SM Container (SM_CONTAINER)
    *   8: Photonscore LINCam Container (PS_PHOTONS_CONTAINER)
    *   9: Becker & Hickl SPC-QC Container (BH_SPCQC_CONTAINER)
* `read_input` :
    If true, reads the content of the file.
";

%feature("docstring") TTTR::TTTR "
Constructs a TTTR object based on the provided filename by inferring the file
type.

This constructor initializes a TTTR object by automatically determining the file
type from the given filename. It utilizes the `inferTTTRFileType` function to
identify the type of TTTR file and then calls the existing constructor with the
inferred container type. The internal state related to the container type is
initialized based on the file type inference.

The constructor performs the following actions:

*   Infers the container type from the filename using `inferTTTRFileType`.
*   Initializes the TTTR object using the existing constructor `TTTR(const char
    *fn, int container_type, bool some_flag)`.
*   Sets the container type string based on the inferred container type.
*   Handles cases where the inferred container type is not supported by setting
    the container type string to `\"Unknown\"` and logging an error message.

Parameters
----------
* `filename` :
    The path to the TTTR file to be analyzed. The file type is inferred based on
    this filename.
";

%feature("docstring") TTTR::TTTR "
Constructor for TTTR object that reads the content of the file and applies
LUTs/shifts.

Parameters
----------
* `filename` :
    TTTR filename.
* `container_type` :
    Container type as int:

    *   0: PicoQuant PTU Container (PQ_PTU_CONTAINER)
    *   1: PicoQuant HT3 Container (PQ_HT3_CONTAINER)
    *   2: Becker & Hickl SPC-130 Container (BH_SPC130_CONTAINER)
    *   3: Becker & Hickl SPC-600 with 256 channels Container
        (BH_SPC600_256_CONTAINER)
    *   4: Becker & Hickl SPC-600 with 4096 channels Container
        (BH_SPC600_4096_CONTAINER)
    *   5: Photon-HDF5 Container (PHOTON_HDF5_CONTAINER)
    *   6: Carl Zeiss ConfoCor3 (CZ_CONFOCOR3_CONTAINER)
    *   7: Single-molecule SM Container (SM_CONTAINER)
    *   8: Photonscore LINCam Container (PS_PHOTONS_CONTAINER)
    *   9: Becker & Hickl SPC-QC Container (BH_SPCQC_CONTAINER)
* `channel_luts` :
    Map of routing channel -> LUT vector for microtime linearization
* `channel_shifts` :
    Map of routing channel -> microtime shift value (bins to add, modulo
    wraparound)
* `read_input` :
    If true, reads the content of the file and applies LUTs/shifts (default:
    true).
";

%feature("docstring") TTTR::TTTR "
Constructor for TTTR object.

Parameters
----------
* `filename` :
    TTTR filename.
* `container_type` :
    Container type as string:

    *   \"PTU\": PicoQuant PTU Container
    *   \"HT3\": PicoQuant HT3 Container
    *   \"SPC-130\": Becker & Hickl SPC-130 Container
    *   \"SPC-600_256\": Becker & Hickl SPC-600 with 256 channels Container
    *   \"SPC-600_4096\": Becker & Hickl SPC-600 with 4096 channels Container
    *   \"PHOTON-HDF5\": Photon-HDF5 Container
    *   \"CZ-RAW\": Carl Zeiss ConfoCor3 Container
    *   \"SM\": Single-molecule SM Container
    *   \"PHOTONS\": Photonscore LINCam Container
    *   \"SPC-QC\": Becker & Hickl SPC-QC Container
* `read_input` :
    If true, reads the content of the file.
";

%feature("docstring") TTTR::TTTR "
Constructor for a container that needs to be told something the file does not
contain.

The only built-in one is BrightEyes-TTM, whose `.ttr` is a bare word stream: no
header, no magic, and no record of the instrument that wrote it. `parameters` is
a JSON object whose accepted properties are declared by the container's
`params_schema` in the `file_container` registry category, and an unrecognised
property is an error rather than a silent no-op. See set_container_parameters.


Parameters
----------
* `filename` :
    TTTR filename.
* `container_type` :
    Container type as string, or \"auto\".
* `parameters` :
    JSON object of reader parameters.
* `read_input` :
    If true, reads the content of the file.
";

%feature("docstring") TTTR::TTTR "
As above, with the container given as an integer.
";

%feature("docstring") TTTR::TTTR "
Constructor for TTTR object using arrays of TTTR events.

If arrays of different sizes are used to initialize a TTTR object, the shortest
array among all provided arrays is used to construct the TTTR object.

Parameters
----------
* `macro_times` :
    Array containing the macro times.
* `n_macrotimes` :
    Number of macro times.
* `micro_times` :
    Array containing the microtimes.
* `n_microtimes` :
    Length of the micro time array.
* `routing_channels` :
    Routing channel array.
* `n_routing_channels` :
    Length of the routing channel array.
* `event_types` :
    Array of event types.
* `n_event_types` :
    Number of elements in the event type array.
* `find_used_channels` :
    If set to true (default), searches all indices to find the used routing
    channels.
";

%feature("docstring") TTTR::TTTR "
Constructor for creating a new TTTR object containing records specified in the
selection array.

The selection array is an array of indices. The events with indices in the
selection array are copied in the order of the selection array to a new TTTR
object.

Parameters
----------
* `parent` :
    Parent TTTR object from which to select records.
* `selection` :
    Array of indices specifying the selected records.
* `n_selection` :
    Number of elements in the selection array.
* `find_used_channels` :
    If set to true (default), searches all indices to find the used routing
    channels.
";

%feature("docstring") TTTR::~TTTR "
Destructor for TTTR class. Releases any allocated resources and cleans up the
TTTR object.
";

%feature("docstring") TTTR::get_filename "
Getter for the filename of the TTTR file.

Returns
-------
The filename of the TTTR file.
";

%feature("docstring") TTTR::get_tttr_by_selection "
Get a pointer to a TTTR object that is based on a selection on the current TTTR
object. A selection is an array of indices of the TTTR events.

Parameters
----------
* `selection` :
    Array of indices of TTTR events.
* `n_selection` :
    Number of elements in the selection array.

Returns
-------
A shared pointer to a new TTTR object based on the specified selection.
";

%feature("docstring") TTTR::get_ranges_by_time_window "
Returns time windows (tw), i.e., the start and the stop indices for a minimum tw
size, a minimum number of photons in a tw.

Parameters
----------
* `output` :
    Array containing the interleaved start and stop indices of the tws in the
    TTTR object.
* `n_output` :
    Length of the output array
* `minimum_window_length` :
    Minimum length of a tw (mandatory).
* `maximum_window_length` :
    Maximum length of a tw (optional).
* `minimum_number_of_photons_in_time_window` :
    Minimum number of photons a selected tw contains (optional)
* `maximum_number_of_photons_in_time_window` :
    Maximum number of photons a selected tw contains (optional)
* `macro_time_calibration` :
    Macro time calibration in units of the macro time resolution. If negative,
    the macro time resolution from the TTTR header is used.
* `invert` :
    If set to true, the selection criteria are inverted.
";

%feature("docstring") TTTR::get_selection_by_channel "
Get events indices by the routing channel number.

This method retrieves an array containing the event/ photon indices of events
with routing channel numbers found in the selection input array.

Parameters
----------
* `output` :
    Indices of the selected events
* `n_output` :
    Number of selected events
* `input` :
    Routing channel numbers for selecting events
* `n_input` :
    Number of routing channels for selection
";

%feature("docstring") TTTR::get_tttr_by_channel "
Get a TTTR object based on a selection by routing channel numbers.

This method creates and returns a shared pointer to a TTTR object that contains
only the events with routing channel numbers specified in the input array.

Parameters
----------
* `input` :
    Routing channel numbers for selecting events
* `n_input` :
    Number of routing channels for selection

Returns
-------
Shared pointer to the new TTTR object based on the specified selection
";

%feature("docstring") TTTR::get_selection_by_count_rate "
Get indices where the count rate is below a specified maximum.

This method returns an array of indices where the count rate, calculated within
a sliding time window, is below a specified maximum.

Parameters
----------
* `output` :
    Array containing the selected indices
* `n_output` :
    Number of elements in the output array
* `time_window` :
    Length of the time window in seconds (macro times are converted with the
    header's macro time resolution)
* `n_ph_max` :
    Maximum number of photons within a time window
* `invert` :
    If set to true, the selection criteria are inverted
* `make_mask` :
    If set to true, the output array will be a boolean mask
";

%feature("docstring") TTTR::get_tttr_by_count_rate "
Get a TTTR object filtered by count rate criteria.

This method returns a TTTR object filtered based on count rate criteria.

Parameters
----------
* `time_window` :
    Length of the time window in seconds
* `n_ph_max` :
    Maximum number of photons within a time window
* `invert` :
    If set to true, the count rate criteria are inverted
* `make_mask` :
    If set to true, the output array will be a boolean mask

Returns
-------
A shared pointer to the filtered TTTR object
";

%feature("docstring") TTTR::get_time_window_ranges "
Cut the photon stream into time windows and give those that pass the limits.

The windows follow one another without a gap. A window starts at a photon and
ends before the first photon that comes `minimum_window_length` or more later.
In Python the method returns one integer array, interleaved (start0, stop0,
start1, stop1, ...): the index of the first photon of every selected window and
the index one behind its last photon, so that `stop - start` is its number of
photons.

Parameters
----------
* `output` :
    The interleaved start and stop indices of the windows.
* `n_output` :
    Length of the output array.
* `minimum_window_length` :
    Minimum length of a window (seconds, when the calibration is the one of the
    header; in general the unit of `macro_time_calibration`).
* `minimum_number_of_photons_in_time_window` :
    Fewest photons a selected window holds (counts).
* `maximum_number_of_photons_in_time_window` :
    Most photons a selected window holds (counts); -1: no limit.
* `maximum_window_length` :
    Maximum length of a window (same unit as the minimum); -1: no limit.
* `macro_time_calibration` :
    Duration of one macro time tick (seconds). Negative: the macro time
    resolution of the header.
* `invert` :
    If true, the windows that fail the limits are returned.
";

%feature("docstring") TTTR::get_header "
Get the header as a map of strings.

Returns
-------
Pointer to the TTTRHeader object representing the header information. If no
header is present, returns nullptr.
";

%feature("docstring") TTTR::set_header "
Set the header for the TTTR object.

Parameters
----------
* `v` :
    Pointer to the TTTRHeader object containing the header information.
";

%feature("docstring") TTTR::get_n_events "
Returns the number of events in the TTTR file, or the number of selected events
if a selection is applied.

Returns
-------
Number of events in the TTTR file or the number of selected events.
";

%feature("docstring") TTTR::write "
Writes the contents of an opened TTTR file to a new TTTR file.

The output container (file format) is chosen with the following priority:

1.  An explicit `container_type` argument (>= 0).
2.  The extension of `filename` (e.g. `.ptu`, `.spc`, `.ht3`, `.hdf5`/`.h5`,
    `.raw`, `.sm`) via inferTTTRContainerTypeFromExtension.
3.  The container type stored in `header`.
4.  The container type of this TTTR object.

This mirrors the read side, where the container type is inferred from the
filename, so `tttr.write(\"out.spc\")` writes a Becker & Hickl SPC file and
`tttr.write(\"out.ptu\")` writes a PicoQuant PTU file without any further
arguments. When records need to be transcoded to fit the target container, the
container's canonical record type is used.

Parameters
----------
* `filename` :
    The filename for the new TTTR file.
* `header` :
    Optional TTTRHeader to be written. If set to nullptr, the object's own
    header is used (default is nullptr).
* `container_type` :
    Optional container type to force the output format. Use one of the
    `*_CONTAINER` constants; -1 (default) infers the type from `filename` /
    `header`.

Returns
-------
True if the write operation is successful, false otherwise.
";

%feature("docstring") TTTR::write "
Writes the TTTR data to a new file, selecting the container by name.

Convenience overload of write that accepts a container-type name (e.g. \"PTU\",
\"HT3\", \"SPC-130\", \"PHOTON-HDF5\", \"CZ-RAW\", \"SM\") instead of the
numeric container id. The recognised names are those returned by
get_supported_container_names.

Parameters
----------
* `filename` :
    The filename for the new TTTR file.
* `container_type` :
    Container-type name selecting the output format.
* `header` :
    Optional TTTRHeader to be written (default is nullptr).

Returns
-------
True if the write operation is successful, false otherwise.
";

%feature("docstring") TTTR::write_spc132_events "
Write events from the TTTR object to a file as SPC-132.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_spcqc_events "
Write events from the TTTR object to a file as SPC-QC.

Micro times are clipped to 12 bit. The decoded channel is split back into a
4-bit router signal (bits 3-0) and an input channel (bits 6-4, clipped to 2 bit
for QC-x04 and 3 bit for QC-x06), mirroring how the reader combines them.
Markers are written as marker records with their type in the routing field.

Note that the macro time overflow record of the QC modules carries no count, so
one word is written per 4096 macro time units of idle time.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
* `six_channel` :
    Use the QC-x06 layout (SPC-QC-106/006) instead of the QC-x04 one (SPC-
    QC-104/004).
";

%feature("docstring") TTTR::write_hht3v2_events "
Write events from the TTTR object to a file as HHT3v2.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_hht3v1_events "
Write events from the TTTR object to a file as HHT3v1.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_sf_ht3_events "
Write events from the TTTR object to a file as SF-compressed HT3.

SF compression (Suren Felekyan's HT3 conversion): HydraHarp T3 photon/marker
records; runs of macro time overflows are collapsed into a single overflow
record carrying a 24-bit overflow count.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_hht2v2_events "
Write events from the TTTR object to a file as HHT2v2 (T2 mode).

T2 records carry no micro time; the micro times are dropped.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_hht2v1_events "
Write events from the TTTR object to a file as HHT2v1 (T2 mode).

T2 records carry no micro time; the micro times are dropped.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_pht3_events "
Write events from the TTTR object to a file as PicoHarp T3.

Markers are encoded with dtime = 0 (PicoHarp convention); photon micro times are
clipped to the range [1, 4095].

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_pht2_events "
Write events from the TTTR object to a file as PicoHarp T2.

T2 records carry no micro time; the micro times are dropped. Markers are stored
in the lowest 4 bits of the time tag.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_spc600_256_events "
Write events from the TTTR object to a file as SPC-600 (256 channel mode).

Micro times are clipped to 8 bit, routing channels to 3 bit.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_spc600_4096_events "
Write events from the TTTR object to a file as SPC-600 (4096 channel mode).

6 bytes per record; micro times are clipped to 12 bit.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
";

%feature("docstring") TTTR::write_cz_events "
Write events from the TTTR object to a file as CZ ConfoCor3 raw records.

Records store 32-bit macro time deltas only. Micro times, per-event routing
channels (the header carries a single channel number) and event types are
dropped.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
* `previous` :
    the macro time the last record was written against. A CZ record holds a
    DELTA, so a writer emitting records in several calls must carry this across
    them -- starting from zero again makes the first record of every block
    absolute, and the times after it jump. Null means a single self-contained
    block.
";

%feature("docstring") TTTR::write_sm_events "
Write events from the TTTR object to a file as SM records.

Big-endian records of 8-byte macro time and 4-byte channel, followed by the
26-byte SM file trailer. Micro times are dropped.

Parameters
----------
* `fp` :
    The FILE pointer for the output file.
* `tttr` :
    The TTTR object containing the events to be written.
* `with_trailer` :
    write the 26-byte end-of-file trailer after the records. It belongs to the
    FILE, not to a block of records, so a writer that emits records in several
    calls must pass false for every one but the last -- a trailer in the middle
    of the stream shifts everything after it and the file no longer divides by
    the record size.
";

%feature("docstring") TTTR::write_hdf_file "
Writes the content of the TTTR object to a Photon-HDF5 file.

Writes /photon_data/{timestamps,detectors,nanotimes} together with the
timestamps_specs and nanotimes_specs groups so the file can be read back
including its resolutions.

Parameters
----------
* `fn` :
    The filename of the Photon-HDF5 file.
* `header` :
    Optional TTTRHeader providing resolutions (default: the header of this TTTR
    object).

Returns
-------
True if the write operation is successful, false otherwise.
";

%feature("docstring") TTTR::write_header "
Writes the header information to a TTTR file.

Parameters
----------
* `fn` :
    The filename to write the header to.
* `header` :
    Pointer to the TTTRHeader object containing header information.
";

%feature("docstring") TTTR::shift_macro_time "
Shifts the macro time by adding an integer value to each macro time entry.

Parameters
----------
* `shift` :
    The integer value added to each macro time entry.
";

%feature("docstring") TTTR::get_microtime_histogram "
Computes and returns a histogram of the TTTR data's micro times.

Parameters
----------
* `histogram` :
    Pointer to which the histogram will be written (memory is allocated by the
    method).
* `n_histogram` :
    Pointer to the number of points in the histogram.
* `time` :
    Pointer to the time axis of the histogram (memory is allocated by the
    method).
* `n_time` :
    Pointer to the number of points in the time axis.
* `micro_time_coarsening` :
    A factor by which the micro times in the TTTR object are divided (default
    value is 1).
* `channels` :
    Optional list of routing channels to filter photons.
* `minlength` :
    Minimum number of bins in the returned histogram (default -1 disables the
    check). The special value -2 instead clips the histogram to the number of
    micro time channels that fit within one excitation period,
    floor((1/rep_rate) / micro_time_resolution), falling back to the full TAC
    range when the header lacks rep-rate info.
";

%feature("docstring") TTTR::mean_lifetime "
Computes the mean lifetime by moments of decay and instrument response.

Parameters
----------
* `tttr_irf` :
    TTTR object used as IRF.
* `m0_irf` :
    Counts in the IRF (used if no TTTR object for IRF provided).
* `m1_irf` :
    First moment of the IRF (used if no TTTR object for IRF provided).
* `tttr_indices` :
    Optional indices for selecting a subset of the TTTR.
* `dt` :
    Time resolution of the micro time. If not provided, extracted from the
    header (slow).
* `min_ph` :
    Minimum number of photons. If fewer photons are in the dataset, returns -1
    as computed lifetime.

Returns
-------
Computed mean lifetime.
";

%feature("docstring") TTTR::get_count_rate "
Gets the count rate.

Parameters
----------
* `tttr_indices` :
    Optional indices for selecting a subset of the TTTR.
* `macrotime_resolution` :
    If negative (default), reads macrotime resolution from header (slow).

Returns
-------
Count rate.
";

%feature("docstring") TTTR::get_mean_microtime "
Gets the mean microtime.

Parameters
----------
* `tttr_indices` :
    Optional indices for selecting a subset of the TTTR.
* `microtime_resolution` :
    If negative (default), reads microtime resolution from header (slow).
* `minimum_number_of_photons` :
    Minimum number of photons. If less, returns -1 as computed mean microtime.

Returns
-------
The computed mean microtime.
";

%feature("docstring") TTTR::apply_channel_luts "
Configure channel LUTs and shifts for existing TTTR data.

Configures microtime correction LUTs and shifts for an already loaded TTTR
object. The LUTs are stored in the class MicrotimeLinearization member for later
application. Use apply_luts_and_shifts() to actually apply the configured
corrections.

Parameters
----------
* `channel_luts` :
    Map of routing channel -> LUT vector for microtime linearization
* `channel_shifts` :
    Map of routing channel -> microtime shift value (bins to add, modulo
    wraparound)

Returns
-------
1 on success, 0 on failure

note: Actual application of LUTs and shifts is done by calling
    apply_luts_and_shifts()
";

%feature("docstring") TTTR::apply_luts_and_shifts "
Apply LUTs and microtime shifts per routing channel to the loaded TTTR data.

This method applies the stored LUTs and shifts to the microtime data after
loading. LUTs are applied per routing channel, and shifts are applied per
channel.

Parameters
----------
* `seed` :
    Random seed for dithering (-1 to use TTTR_RND_SEED environment variable)
* `use_dithering` :
    Whether to apply random dithering (default: true)
";

%feature("docstring") TTTR::get_mt_linearizer "
Get the MicrotimeLinearization instance.

Returns
-------
Pointer to the MicrotimeLinearization instance
";

%feature("docstring") TTTR::set_mt_linearizer "
Set the MicrotimeLinearization instance (copied; the caller keeps ownership of
the object passed in, so a binding's proxy may delete it freely). Null resets to
an empty linearizer.

Parameters
----------
* `mt_linearizer` :
    Pointer to the MicrotimeLinearization instance to copy
";

%feature("docstring") TTTR::set_channel_luts "
Set channel LUTs from a 2D numpy array.

Convenience method that sets LUTs on the internal MicrotimeLinearization object.

Parameters
----------
* `luts` :
    2D numpy array [n_channels x lut_size]
* `n_channels` :
    Number of channels
* `lut_size` :
    Size of each LUT
";

%feature("docstring") TTTR::set_channel_shifts "
Set channel shifts from a 1D numpy array.

Convenience method that sets shifts on the internal MicrotimeLinearization
object.

Parameters
----------
* `shifts` :
    1D numpy array [n_channels]
* `n_channels` :
    Number of channels
";

%feature("docstring") TTTR::get_channel_luts "
Get channel LUTs as a 2D numpy array.

Convenience method that gets LUTs from the internal MicrotimeLinearization
object.

Parameters
----------
* `luts` :
    Output 2D numpy array [n_channels x lut_size]
* `n_channels` :
    Number of channels (output)
* `lut_size` :
    Size of each LUT (output)
";

%feature("docstring") TTTR::get_channel_shifts "
Get channel shifts as a 1D numpy array.

Convenience method that gets shifts from the internal MicrotimeLinearization
object.

Parameters
----------
* `shifts` :
    Output 1D numpy array [n_channels]
* `n_channels` :
    Number of channels (output)
";

%feature("docstring") TTTR::update_microtime_resolution_after_lut "
Update microtime resolution after LUT application.

Calculates the effective resolution change based on LUT range transformations
and updates the microtime resolution in the header accordingly.
";

%feature("docstring") TTTR::get_number_of_records_by_file_size "
Determines the number of records in a TTTR file (not for use with HDF5).

Calculates the number of records in the file based on the file size. If the
offset is passed, the number of records is calculated using the file size,
offset, and bytes_per_record. If the offset is not specified, the current
location of the file pointer is used. If bytes_per_record is not specified, the
attribute value bytes_per_record of the class instance is used.

Parameters
----------
* `fp` :
    The file pointer to the TTTR file.
* `offset` :
    The offset for calculating the number of records.
* `bytes_per_record` :
    The number of bytes per record.
* `end_bound` :
    Where the records stop, or 0 for the end of the file. Not the same thing
    once the container is embedded in something bigger: a PTU inside a PTO is
    followed by the rest of the PTO, and reading to EOF would take the container
    apart as if it were data.

Returns
-------
Returns the calculated number of records.
";

%feature("docstring") TTTR::burst_search_algorithms_json "
Machine-readable description of every available burst search, as JSON.

Mirrors what `container_names` does for file containers, but carries enough
detail for a caller to build a user interface for a search it knows nothing
about: per algorithm a label, a summary, the name of the method to call, and an
ordered list of parameters with type, default, range and unit.

See src/BurstSearchRegistry.cpp. In Python prefer the parsed form,
`TTTR.burst_search_algorithms()`, and `TTTR.burst_search_by_name()` to dispatch
on a name.
";

%feature("docstring") TTTR::set_auto_compress_on_read "
Sets whether to automatically compress macro times when reading files.

Parameters
----------
* `enable` :
    If true, files will be automatically compressed after reading (default
    behavior).
";

%feature("docstring") TTTR::get_auto_compress_on_read "
Checks if automatic compression on read is enabled.

Returns
-------
True if files will be automatically compressed after reading.
";

%feature("docstring") TTTR::get_supported_container_names "
Retrieves a list of supported container names.

This function returns a list of supported container names, e.g. 'PTU',
'SPC-130', etc..

Returns
-------
std::vector<std::string> A list of supported container names.
";

%feature("docstring") TTTR::write_sm_trailer "
The 26 zero bytes an .sm file ends with.

See also: write_sm_events.
";

%feature("docstring") TTTR::compute_microtime_histogram "
Computes a histogram of the TTTR data's micro times.

Parameters
----------
* `tttr_data` :
    Pointer to the TTTR object containing the data.
* `output` :
    Pointer to which the histogram will be written (memory is allocated by the
    method).
* `n_output` :
    Pointer to the number of points in the histogram.
* `time` :
    Pointer to the time axis of the histogram (memory is allocated by the
    method).
* `n_time` :
    Pointer to the number of points in the time axis.
* `micro_time_coarsening` :
    A factor by which the micro times in the TTTR object are divided (default
    value is 1).
* `tttr_indices` :
    Optional pointer to store the indices of TTTR events used in the histogram.
* `channels` :
    Optional list of routing channels to filter photons.
* `minlength` :
    Minimal length of output array (optional)
";

%feature("docstring") TTTR::compute_mean_lifetime "
Computes the mean lifetime by the moments of the decay and the instrument
response function.

The computed lifetime is the first lifetime determined by the method of moments
(Irvin Isenberg, 1973, Biophysical journal).

Parameters
----------
* `tttr_data` :
    TTTR object for which the lifetime is computed.
* `tttr_irf` :
    TTTR object that is used as IRF.
* `m0_irf` :
    Number of counts in the IRF (used if no TTTR object for IRF provided).
* `m1_irf` :
    First moment of the IRF (used if no TTTR object for IRF provided).
* `tttr_indices` :
    Optional list of indices for selecting a subset of the TTTR.
* `dt` :
    Time resolution of the micro time. If not provided, extracted from the
    header (slow).
* `minimum_number_of_photons` :
    Minimum number of photons. If fewer photons are in the dataset, returns -1
    as computed lifetime.
* `background` :
    Background pattern.
* `m0_bg` :
    Sum of background photons (overwritten if the background pattern is not
    empty).
* `m1_bg` :
    First moment of the background pattern (overwritten if the background
    pattern is not empty).
* `background_fraction` :
    Background fraction (if negative, the background is not scaled).

Returns
-------
The computed lifetime.
";

%feature("docstring") TTTR::compute_count_rate "
Computes the count rate.

Parameters
----------
* `tttr_data` :
    TTTR object for which the count rate is computed.
* `tttr_indices` :
    Optional indices for selecting a subset of the TTTR.
* `macrotime_resolution` :
    If negative (default), reads macrotime resolution from header (slow).

Returns
-------
Count rate.
";

%feature("docstring") TTTR::compute_mean_microtime "
Computes the mean microtime.

Parameters
----------
* `tttr_data` :
    TTTR object for which the mean microtime is computed.
* `tttr_indices` :
    Optional indices for selecting a subset of the TTTR.
* `microtime_resolution` :
    If negative (default), reads microtime resolution from header (slow).
* `minimum_number_of_photons` :
    Minimum number of photons. If less, returns -1 as computed mean microtime.

Returns
-------
The computed mean microtime.
";

%feature("docstring") TTTRDecodeState "
What a record stream carries from one chunk of it to the next.

A record stream is not a sequence of independent records. Every format in this
library counts macro time overflows in records of their own, so the macro time
of an event depends on every record before it -- and a caller decoding a stream
in pieces has to hand that count back in, or every event after the first chunk
boundary is wrong by however many overflows were dropped. Nothing fails when it
goes wrong: the times are simply short.

A default-constructed state decodes a buffer standalone. The state returned by
one TTTR::decode_records continues the same stream in the next.

Cheap to copy on purpose: it is three integers and a caller may want to keep one
per stream, or snapshot one to rewind to.
";

%feature("docstring") TTTRDecodeState::reset "
Forget the stream and start again.
";

%feature("docstring") TTTRHeader "
The header of a TTTR file: a list of tags (name, index, value, type) with the
settings of the measurement.

Every TTTR object has one: `header = tttrlib.TTTR(\"measurement.ptu\").header`.
`tttrlib.TTTRHeader(filename, container_type)` reads the header of a file alone
(the container type is a number, 0 for PTU) and `tttrlib.TTTRHeader()` makes an
empty header.

First calls: `header.macro_time_resolution` and `header.micro_time_resolution`
(seconds, for every file format), `header.number_of_micro_time_channels`,
`header.tag(name)` for one tag, `header.tags` for all tags and `header.json` for
the whole header as a JSON string. `set_float_tag`, `set_int_tag`,
`set_string_tag` and `set_tag` change a tag.
";

%feature("docstring") TTTRHeader::get_tttr_record_type "
Returns
-------
The TTTR container type of the associated TTTR file as a char
";

%feature("docstring") TTTRHeader::set_tttr_record_type "
Parameters
----------
* `v` :
    record type
";

%feature("docstring") TTTRHeader::get_tttr_container_type "
The container type

Returns
-------
";

%feature("docstring") TTTRHeader::set_tttr_container_type "
Parameters
----------
* `v` :
    container type
";

%feature("docstring") TTTRHeader::get_bytes_per_record "
Stores the bytes per TTTR record of the associated TTTR file This attribute is
changed when a header is read
";

%feature("docstring") TTTRHeader::size "
Number of meta data entries
";

%feature("docstring") TTTRHeader::get_number_of_micro_time_channels "
The total (possible) number of micro time channels.

The number of TAC channels (TAC - Time to analog converter) refers to the number
of micro time channels.
";

%feature("docstring") TTTRHeader::get_macro_time_resolution "
Resolution for the macro time in seconds (e.g. 2.5e-8 for a 40 MHz sync)
";

%feature("docstring") TTTRHeader::get_micro_time_resolution "
Resolution for the micro time in seconds (the value of the tag
MeasDesc_Resolution); -1 if the header has no such tag
";

%feature("docstring") TTTRHeader::set_micro_time_resolution "
Set the micro time resolution in seconds (the value of the tag
MeasDesc_Resolution)
";

%feature("docstring") TTTRHeader::set_macro_time_resolution "
Set the macro (global) time resolution in seconds.
";

%feature("docstring") TTTRHeader::set_number_of_micro_time_channels "
Set the total number of micro time channels.
";

%feature("docstring") TTTRHeader::set_float_tag "
Set an arbitrary floating-point metadata tag by name.
";

%feature("docstring") TTTRHeader::set_int_tag "
Set an arbitrary integer metadata tag by name.
";

%feature("docstring") TTTRHeader::set_blob_tag "
Set an arbitrary binary-blob metadata tag by name (e.g. the HT3 ImgHdr
scan/marker configuration vector)
";

%feature("docstring") TTTRHeader::set_string_tag "
Set an arbitrary ANSI-string metadata tag by name.
";

%feature("docstring") TTTRHeader::get_pixel_duration "
Duration of a pixel in LSM in units of macro time clock.
";

%feature("docstring") TTTRHeader::get_line_duration "
Duration of a line in LSM in units of macro time clock.
";

%feature("docstring") TTTRHeader::get_effective_number_of_micro_time_channels "
The number of micro time channels that fit between two macro times.

The total (possible) number of TAC channels can exceed the number that fit
between two macro time channels. This function returns the effective number,
i.e., the number of micro time channels between two macro times. The micro time
channels that are outside of this bound should (usually) not be filled.

Returns
-------
effective_tac_channels (that fit between to macro times)
";

%feature("docstring") TTTRHeader::TTTRHeader "
Default constructor
";

%feature("docstring") TTTRHeader::TTTRHeader "
Copy constructor.
";

%feature("docstring") TTTRHeader::TTTRHeader "
Constructor of the header that takes a file pointer and the container type of
the file represented by the file pointer. The container type refers either to a
PicoQuant (PQ) PTU or HT3 file, or a BeckerHickl (BH) spc file. There are three
different types of BH spc files SPC130, SPC600_256 (256 bins in micro time) or
SPC600_4096 (4096 bins in micro time). PQ HT3 files may contain different TTTR
record types depending on the counting device (HydraHarp, PicoHarp) and firmware
revision of the counting device. Similarly, PTU files support a diverse set of
TTTR records.

Parameters
----------
* `fpin` :
    the file pointer to the TTTR file
* `tttr_container_type` :
    the container type
* `base` :
    where the container starts in the file. Zero for a file that is the
    container; non-zero when it is embedded in something bigger, such as a PTO.
    The header readers seek to it rather than to the start of the file, and
    `header_end` comes back absolute either way.
";

%feature("docstring") TTTRHeader::~TTTRHeader "
Out of line: `json_data_` points at an incomplete type here.
";

%feature("docstring") TTTRHeader::read_photon_hdf5_setup "
Reads the description of the measurement of a Photon-HDF5 file into the tags of
this header.

Every number and text of the file, but not the photon arrays, becomes a tag with
the name \"group.name\": group is the group that holds the value, and a value at
the root of the file has its name alone. Every element of a short array is a tag
of its own with its position as index. Three values also set what the library
works with: `timestamps_specs.timestamps_unit` the macro time resolution
(seconds), `nanotimes_specs.tcspc_unit` the micro time resolution (seconds) and
`nanotimes_specs.tcspc_num_bins` the number of micro time channels. The
container type of the header becomes Photon-HDF5. A file that cannot be opened
adds no tags; a message goes to the error output.

Parameters
----------
* `fn` :
    path of the Photon-HDF5 file

Returns
-------
0 when done, -1 when the library was built without Photon-HDF5 support
";

%feature("docstring") TTTRHeader::read_bh_set_file "
Reads a Becker & Hickl .set file and extracts imaging parameters.

Parses the BH .set file to extract SP_IMG_X (pixels per line), SP_IMG_Y (lines
per frame), and SP_PIX_CLK (pixel clock mode). These values are stored in
json_data under tags:

*   ImgHdr_PixX
*   ImgHdr_PixY
*   BH_UsePixelClock

For SPC-QC containers SP_TAC_R (TAC range) and SP_ADC_RE (ADC resolution) are
read in addition and define the micro time resolution (TTTRTagRes), which the 4
byte .spc header of those modules cannot carry.

Parameters
----------
* `filename` :
    Path to the .set file

Returns
-------
true if parsing succeeded, false otherwise
";

%feature("docstring") TTTRHeader::parse_bh_set "
See also: read_bh_set_file, for a sidecar supplied as bytes.
";

%feature("docstring") TTTRHeader::get_json "
Get a representation of the TTTRHeader meta data as a JSON string

Parameters
----------
* `tag_name` :
    name of requested tag (if no name is provided) the entire information in the
    TTTRHeader is returned
* `idx` :
    index of the tag
* `indent` :
    an integer that controls the indent in the returned JSON string

Returns
-------
";

%feature("docstring") TTTRHeader::set_json "
Set / update the TTTRHeader meta data using a JSON string

Parameters
----------
* `json_string` :
";

%feature("docstring") TTTRHeader::get_tag "
Get a tag / entry from the meta data list in a JSON dict

Parameters
----------
* `json_data` :
* `name` :
* `idx` :

Returns
-------
";

%feature("docstring") TTTRHeader::find_tag "
Find the index of a tag in the JSON data by name and index

Parameters
----------
* `json_data` :
* `name` :
* `idx` :

Returns
-------
";

%feature("docstring") TTTRHeader::add_tag "
Add a meta data tag. If the tag already exists the value of the meta data tag is
replaced.

Parameters
----------
* `json_data` :
* `name` :
* `value` :
* `type` :
* `idx` :
";

%feature("docstring") TTTRHeader::read_ptu_header "
Reads the header of a PTU file and sets the reading routing.

Parameters
----------
* `fpin` :
    File pointer to the PTU file.
* `tttr_record_type` :
    Output parameter for the TTTR record type.
* `json_data` :
    Output parameter for JSON data.
* `rewind` :
    Flag to indicate whether to rewind the file (default is true).

Returns
-------
The position of the file pointer at the end of the header.
";

%feature("docstring") TTTRHeader::read_ht3_header "
Reads the header of an HT3 file and sets the reading routing.

Parameters
----------
* `fpin` :
    File pointer to the HT3 file.
* `data` :
    Output parameter for JSON data.
* `rewind` :
    Flag to indicate whether to rewind the file (default is true).

Returns
-------
The position of the file pointer at the end of the header.
";

%feature("docstring") TTTRHeader::read_sm_header "
Reads and parses the header of an SM (Single molecule) record from the given
file. The parsed information is stored in the provided JSON object `j`.

This function performs the following tasks:

1.  Adds a tag to the JSON object `j` for the record type.
2.  Reads and processes the header information from the file.

Parameters
----------
* `file` :
    A pointer to the file from which the header is read.
* `j` :
    A reference to a nlohmann::json object where parsed information will be
    stored.

Returns
-------
The file position after reading the header.
";

%feature("docstring") TTTRHeader::read_bh132_header "
Reads the header of a Becker & Hickl SPC132 file and sets the reading routing.

Parameters
----------
* `fpin` :
    File pointer to the SPC132 file.
* `data` :
    Output parameter for JSON data.
* `rewind` :
    Flag to indicate whether to rewind the file (default is true).

Returns
-------
The position of the file pointer at the end of the header.
";

%feature("docstring") TTTRHeader::read_bh_spcqc_header "
Reads the header of a Becker & Hickl SPC-QC file.

The header is the same 4 byte word as in an SPC-130 file, but the macro time
clock is stored in femtoseconds (see bh_spcqc_header_t). The micro time
resolution cannot be derived from it because the QC modules run their TAC
independently of the macro time clock; a default TAC range is assumed and
replaced from the \".set\" sidecar when present (see read_bh_set_file).

Parameters
----------
* `fpin` :
    File pointer to the SPC-QC file.
* `data` :
    Output parameter for JSON data.
* `rewind` :
    Flag to indicate whether to rewind the file (default is true).

Returns
-------
The position of the file pointer at the end of the header.
";

%feature("docstring") TTTRHeader::read_bh_spc600_header "
SPC-600/630 first frame (macro time clock, routing bits); see io_bh.h.
";

%feature("docstring") TTTRHeader::write_bh_set_file "
Writes a Becker & Hickl .set sidecar file with imaging parameters.

The BH SPC record file cannot store the CLSM imaging geometry, which BH software
keeps in a companion `.set` file next to the `.spc`. This method writes such a
file from the imaging tags in `header`, i.e. the inverse of read_bh_set_file:

*   ImgHdr_PixX -> SP_IMG_X
*   ImgHdr_PixY -> SP_IMG_Y
*   BH_UsePixelClock -> SP_PIX_CLK

Only the parameters present in the header are written. If the header carries no
imaging geometry (no ImgHdr_PixX/PixY), nothing is written and the method
returns false, so non-imaging measurements do not get a meaningless sidecar.

Parameters
----------
* `filename` :
    Path to the .set file to write.
* `header` :
    Header providing the imaging tags.

Returns
-------
true if a .set file was written, false otherwise.
";

%feature("docstring") TTTRHeader::read_cz_confocor3_header "
Reads the header of a Carl Zeiss (CZ) Confocor3 file and sets the reading
routing.

Parameters
----------
* `fpin` :
    File pointer to the Confocor3 file.
* `data` :
    Output parameter for JSON data.
* `rewind` :
    Flag to indicate whether to rewind the file (default is true).

Returns
-------
The position of the file pointer at the end of the header.
";

%feature("docstring") TTTRHeader::write_spc132_header "
Write a spc132 header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'w+b')
";

%feature("docstring") TTTRHeader::write_spc600_header "
Write the SPC-600/630 first frame (macro time clock, routing bits) to `fn`.
";

%feature("docstring") TTTRHeader::write_spcqc_header "
Write a Becker & Hickl SPC-QC header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'w+b')
";

%feature("docstring") TTTRHeader::ensure_minimal_tags "
Ensure the header carries the minimal metadata a container needs.

When a TTTR object is transcoded into a different container (or was built from
scratch) its header may lack tags that the target format's writer or downstream
readers require. This method fills in the essential metadata -- macro/micro time
resolution, micro-time channel count, record encoding and the record count --
from the best information already available in the header, deriving sane
fallbacks only when a value is genuinely missing.

Existing tags are never overwritten, so metadata that survives a transcode is
preserved verbatim; only gaps are filled. This keeps written files valid
regardless of the source container.

Parameters
----------
* `header` :
    The header to complete in place.
* `container_type` :
    The target container type (`*_CONTAINER`).
* `n_records` :
    The number of records that will be written.
";

%feature("docstring") TTTRHeader::write_ptu_header "
Write a PTU header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'wb')
";

%feature("docstring") TTTRHeader::write_ht3_header "
Write a HT3 header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'wb')
";

%feature("docstring") TTTRHeader::write_sm_header "
Write a SM header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'wb')
";

%feature("docstring") TTTRHeader::write_cz_confocor3_header "
Write a Carl Zeiss ConfoCor3 raw-data header to a file

WARNING: If the default write mode is \"wb\". Existing files are overwritten.

Parameters
----------
* `fn` :
    filename
* `header` :
    pointer to the TTTRHeader object that is written to the file
* `modes` :
    the writing modes (default 'wb')
";

%feature("docstring") tttrlib_burst_search_v1 "
A burst search contributed by a plugin.

A burst search reads a photon stream's arrival times and returns the index
ranges of the transits it found. That is the whole of it, which is why this is
the smallest of the three capability tables: no lifetime, no handle, one call.

Registering one makes it reachable by name --
`tttr.burst_search_by_name(\"mysearch\", **params)` -- and puts it in the
`burst_search` registry category, so a UI builds its parameter form from the
schema without knowing the search exists.
";

%feature("docstring") tttrlib_container_v1 "
A file format contributed by a plugin.

Registering one makes it reachable everywhere a container name is: it can be
named in `TTTR(filename, \"MYLAB\")`, it appears in the container name list and
in the `file_container` registry category, and -- if detectable and sniff are
set -- it takes part in content detection.

The integer container id is assigned by the host at registration, from 1000 up,
in load order. That makes it **session-local**: for a plugin format the *name*
is the stable identifier, and the registry says so via its `stable` field.
Built-in formats keep 0-999 permanently.
";

%feature("docstring") tttrlib_correlation_method_v1 "
A correlation kernel contributed by a plugin.

The fifth capability. `Correlator.set_correlation_method(name)` (and the
`method=` argument everywhere a correlation is requested) accepts the name once
the plugin is loaded, `Correlator.correlation_method_names()` lists it, and
`run()` calls correlate instead of a built-in kernel. The host owns the streams
and the lag axis; the plugin fills the curve.

Appended after tttrlib_operation_v1, same struct_size rule.
";

%feature("docstring") tttrlib_decay_fit_v1 "
A decay fit model contributed by a plugin.

Registering one makes it constructible by name everywhere a fit is:
`make_decay_fit(\"mymodel\", setup, irf)` in C++, `DecayFit2(\"mymodel\", …)`
from Python, and it appears in `registry(\"fit\")` alongside the built-ins.

The host builds one instance per fit through create and destroys it through
destroy, so a model may precompute from its setup and IRF and keep that between
evaluations -- which is the whole reason the interface has a lifetime rather
than being one function.
";

%feature("docstring") tttrlib_decay_prior_v1 "
A prior over one fit parameter, contributed by a plugin.

The sixth capability. A prior is named by the `kind` in its JSON state
(`{\"kind\": \"laplace\", \"mu\": 1.0, \"b\": 0.5}`); once the plugin is loaded
`DecayFitPrior.from_json` builds this kind through create and
`DecayFitPrior.kinds()` lists it. One prior is one create handle; the host calls
destroy when it lets go of the last reference.

Appended after tttrlib_correlation_method_v1, same struct_size rule.
";

%feature("docstring") tttrlib_events_v1 "
The event arrays, host-allocated. See contract 3.

tttrlib's whole data model is these four parallel arrays, so this struct is the
hot path and mirrors the internal decode loop's arguments exactly.

The host sets every pointer, sets capacity, and sets size to 0. The plugin
writes up to capacity events and sets size to how many it actually wrote.
Writing past capacity corrupts the host's heap; the plugin must stop and return
what fits, and the host will call again.

A pointer may be NULL when the host does not want that column -- check before
writing. In practice all four are provided for a read.
";

%feature("docstring") tttrlib_fit_problem_v1 "
A fitting problem, as the plugin sees it.

The host's own problem object is a set of `std::vector`s; this is a view over
them, valid only for the duration of the call it was passed to. The plugin must
not keep the pointers, and must not resize anything -- the host owns every
buffer here, including model, which is the one the plugin writes into.

Layout is channel-major: bin `b` of channel `c` is at `c * n_bins + b`. irf and
background are either `n_bins` long, shared across channels, or `n_channels *
n_bins`; irf_is_per_channel says which, because a polarisation-resolved setup
may or may not have measured the two detectors' responses separately.
";

%feature("docstring") tttrlib_host_v1 "
What the host offers the plugin. Valid for the process lifetime.

Handed to tttrlib_plugin_init_v1. A plugin may keep the pointer.

Every function here is `noexcept` and safe to call from any thread after init
returns, except the `register_*` functions, which may only be called from inside
init -- registration happens once, under the host's lock, and the host rolls
back everything a plugin registered if its init later fails.
";

%feature("docstring") tttrlib_operation_v1 "
A generic pipeline operation contributed by a plugin.

The fourth capability type (after container, decay_fit, burst_search). Unlike
those, an operation is not a single C function call — it is a self-describing
analysis step with a category, settings schema, and declared inputs/outputs.
This is what the .pto provenance system reads and what the burst pipeline
dispatches through.

A plugin that registers an operation provides an `execute` function that
receives a JSON settings string and opaque input/output buffer pointers. The
host wraps it into the registry and the pipeline calls it by name — no
recompilation of tttrlib required.

Appended after tttrlib_burst_search_v1, following the same struct_size forward-
compatibility rule.
";

%feature("docstring") tttrlib_plugin_info_v1 "
What the plugin tells the host about itself.

The host allocates this, zeroes it, sets struct_size, and passes it to init for
the plugin to fill in.
";

%feature("docstring") TTTRMask "
A mask over the events of a TTTR object: one entry per event, 1 for masked (left
out), 0 for selected.

`mask = tttrlib.TTTRMask(tttr)` makes a mask with one entry per event of `tttr`,
all selected. `select_microtime_ranges(tttr, [(start, stop)])` masks the events
outside the micro time ranges (micro time channels; start belongs to the range,
stop does not). `select_channels(tttr, channels, mask)` sets the entries of the
events of the given routing channels to `mask`. Entries that a call does not set
stay as they are, so the calls add up.

`get_indices()` gives the indices of the selected events, `mask.mask` the
entries as a numpy array, `flip()` exchanges masked and selected, `to_json()`
stores the mask.
";

%feature("docstring") TTTRMask::tttrlib::BurstFilter "
TTTRMask::BurstFilter
";

%feature("docstring") TTTRMask::flip "
Exchanges masked and selected: every masked event becomes selected and every
selected event masked.

The number of entries stays the same.
";

%feature("docstring") TTTRMask::set_mask "
Sets the mask from a list of booleans, one per event.

The mask takes the length of the list.

Parameters
----------
* `mask` :
    True masks the event (leaves it out), False selects it
";

%feature("docstring") TTTRMask::set_mask "
Sets the mask from an array, one entry per event (in Python
`set_mask_array(array)`, also `mask.mask = array`).

The mask takes the length of the array; entries from before are dropped.

Parameters
----------
* `input` :
    array (uint8 or bool) with one entry per event: a value other than 0 masks
    the event (leaves it out), 0 selects it
* `n_input` :
    in Python not given: the length of the array
";

%feature("docstring") TTTRMask::get_mask "
Gives the mask as an array, one entry per event (in Python `get_mask_array()`,
also `mask.mask`).

Python gets the two output arguments as the returned numpy array. The array
shows memory of the mask that is written anew by the next call, and it does not
follow later changes of the mask. Copy it if you keep it.

Parameters
----------
* `output` :
    in Python not given: the returned array
* `n_output` :
    in Python not given: the length of the returned array

Returns
-------
in Python a numpy array (uint8) with one entry per event: 1 masked (left out), 0
selected
";

%feature("docstring") TTTRMask::set_tttr "
Gives the mask the length of a TTTR object: one entry per event.

Only the number of events is taken; the mask keeps no link to the TTTR object.
Entries that are there stay as they are, added entries are 0 (selected), and
entries beyond the number of events are dropped.

Parameters
----------
* `tttr` :
    TTTR object whose number of events sets the length of the mask
";

%feature("docstring") TTTRMask::select_channels "
Selects a subset of indices by a list of routing channel numbers.

The returned set of indices will have routing channel numbers that are in the
list of the provided routing channel numbers.

Parameters
----------
* `tttr` :
    Pointer to TTTR object.
* `routing_channels` :
    Array of routing channel numbers. A subset of this array will be selected by
    the input.
* `n_routing_channels` :
    Length of the routing channel number array.
* `mask` :
    Default value if a channel is selected.
";

%feature("docstring") TTTRMask::select_count_rate "
Selects a subset of indices a count rate of a sliding time-window

Parameters
----------
* `tttr` :
    pointer to TTTR object
* `time_window` :
    time window size in units of seconds
* `n_ph_max` :
    maximum number of photons in time window
* `invert` :
    boolean used to invert selection
";

%feature("docstring") TTTRMask::select_microtime_ranges "
Masks every photon outside the micro-time ranges: a photon stays selected when
`start <= micro_time < stop` for one of the half-open ranges (a detector setup's
windows and gates); no ranges masks nothing.

Parameters
----------
* `tttr` :
* `micro_time_ranges` :
    half-open [start, stop) micro-time channel ranges
";

%feature("docstring") TTTRMask::get_indices "
Parameters
----------
* `selected` :
    if selected is true returns selected (unmasked) indices otherwise masked
    indices are returned

Returns
-------
";

%feature("docstring") TTTRMask::to_json "
Serialize TTTRMask to JSON string.

**Warning**: One JSON integer **per event**: a 10 M-photon mask is ~20 MB of
    decimal text. Use `to_msgpack` for anything at photon scale; this stays for
    small masks and for compatibility with existing payloads.

Returns
-------
JSON string containing TTTRMask data
";

%feature("docstring") TTTRMask::from_json "
Load TTTRMask from JSON string.

Parameters
----------
* `payload` :
    JSON string containing TTTRMask data
";

%feature("docstring") TTTRMask::to_msgpack "
Serialize to msgpack, carrying the bit-packed words verbatim.

The mask is already stored 64 events to a word; msgpack's `bin` type lets those
bytes travel as bytes, so the payload is `size/8` bytes plus a small header
rather than the ~2 bytes *per event* `to_json` costs.

Parameters
----------
* `msgpack_out` :
    msgpack byte buffer (caller-owned).
* `n_msgpack_out` :
    Length of the buffer.
";

%feature("docstring") TTTRMask::from_msgpack "
Load from a msgpack buffer produced by `to_msgpack`.

Parameters
----------
* `input` :
    msgpack byte buffer.
* `n_input` :
    Length of the buffer.
";

%feature("docstring") TTTRMask::write_msgpack "
Write `to_msgpack` straight to a file.
";

%feature("docstring") TTTRMask::read_msgpack "
Load a mask written by `write_msgpack`.
";

%feature("docstring") TTTRRange "
Represents a range of TTTR indices.
";

%feature("docstring") TTTRRange::TTTRRange "
Constructs a TTTRRange with the specified start and stop indices.

Parameters
----------
* `start` :
    The start index of the range.
* `stop` :
    The stop index of the range.
";

%feature("docstring") TTTRRange::TTTRRange "
Constructs a TTTRRange.

If both `start` and `stop` are non-negative, inserts them into the
`_tttr_indices` set. If `other` is not nullptr, inserts its start and stop
indices into the set.

Parameters
----------
* `start` :
    The start index of the range.
* `stop` :
    The stop index of the range.
* `other` :
    Pointer to another TTTRRange (optional).
";

%feature("docstring") TTTRRange::TTTRRange "
Copy constructor.

Parameters
----------
* `p2` :
    Reference to another TTTRRange to copy.
";

%feature("docstring") TTTRRange::TTTRRange "
Move constructor.
";

%feature("docstring") TTTRRange::size "
Returns the size of the `tttr_indices` set.

Returns
-------
The size of the `tttr_indices` set.
";

%feature("docstring") TTTRRange::~TTTRRange "
Virtual destructor.
";

%feature("docstring") TTTRRange::get_tttr_indices "
Gets the vector of TTTR indices assigned to the range.

Returns
-------
A vector containing the TTTR indices in the set.
";

%feature("docstring") TTTRRange::get_tttr_indices "
Gets TTTR indices as a raw pointer and size.

Allocates a copy of the internal data that Python can safely own and free. The
SWIG typemap will call free() on this pointer when the numpy array is garbage
collected.

Parameters
----------
* `output` :
    Pointer to receive the data pointer (int*)
* `n_output` :
    Pointer to receive the number of elements
";

%feature("docstring") TTTRRange::accumulate_moments "
Accumulate the zeroth (count) and first (sum of micro times) moments of this
range into the given accumulators, in place and without copying the index
vector.

Adds to `count` and `sum` so callers can fold several ranges (e.g. the same
pixel across stacked frames) into one pair of accumulators.
";

%feature("docstring") TTTRRange::get_start "
Gets the start index of the TTTR range.

Returns
-------
The start index or -1 if the set is empty.
";

%feature("docstring") TTTRRange::get_stop "
Gets the stop index of the TTTR range.

Returns
-------
The stop index or -1 if the set is empty.
";

%feature("docstring") TTTRRange::get_start_stop "
Gets a vector of the start and stop TTTR indices of the range.

Returns
-------
A vector containing the start and stop indices.
";

%feature("docstring") TTTRRange::get_stop_time "
Gets the stop time of the TTTR range.

Parameters
----------
* `tttr` :
    Pointer to a TTTR object.

Returns
-------
The stop time or 0 if tttr is nullptr or the set is empty.
";

%feature("docstring") TTTRRange::get_start_time "
Gets the start time of the TTTR range.

Parameters
----------
* `tttr` :
    Pointer to a TTTR object.

Returns
-------
The start time or 0 if tttr is nullptr or the set is empty.
";

%feature("docstring") TTTRRange::get_start_stop_time "
Gets a vector of the start and stop times of the TTTR range.

Parameters
----------
* `tttr` :
    Pointer to a TTTR object.

Returns
-------
A vector containing the start and stop times.
";

%feature("docstring") TTTRRange::get_duration "
Gets the duration between the start and stop times of the TTTR range.

Parameters
----------
* `tttr` :
    Pointer to a TTTR object.

Returns
-------
The duration or 0 if tttr is nullptr or the set is empty.
";

%feature("docstring") TTTRRange::insert "
Inserts an index into the TTTR index vector in sorted order.

Parameters
----------
* `idx` :
    The index to insert.
";

%feature("docstring") TTTRRange::clear "
Clears the TTTR index set.
";

%feature("docstring") TTTRRange::shrink_to_fit "
Shrink vector capacity to fit actual size.

Call after filling is complete to eliminate capacity overhead. Reduces memory
from ~1.5-2x size to exactly size.
";

%feature("docstring") TTTRRange::strip "
Strips TTTR indices from a range starting at tttr_indices[offset].

The tttr_indices need to be sorted in ascending size.

Parameters
----------
* `tttr_indices` :
    Vector of TTTR indices.
* `offset` :
    Offset index.

Returns
-------
Updated offset index.
";

%feature("docstring") TTTRRange::get_mean_microtime "
Computes the mean microtime in units of the microtime resolution.

If there are fewer than the minimum number of photons in a TTTRRange, the
function returns zero.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `microtime_resolution` :
    Microtime resolution.
* `minimum_number_of_photons` :
    Minimum number of photons in a micro time.

Returns
-------
The mean microtime.
";

%feature("docstring") TTTRRange::get_microtime_histogram "
Gets the microtime histogram for the TTTRRange.

Parameters
----------
* `tttr` :
    Pointer to a TTTR object.
* `histogram` :
    Pointer to the histogram array.
* `n_histogram` :
    Pointer to the size of the histogram array.
* `time` :
    Pointer to the time array.
* `n_time` :
    Pointer to the size of the time array.
* `micro_time_coarsening` :
    Microtime coarsening factor.
* `minlength` :
    Minimum number of bins in the returned histogram. The special value -2
    instead clips the histogram to the number of micro time channels that fit
    within one excitation period, floor((1/rep_rate) / micro_time_resolution).
";

%feature("docstring") TTTRRange::get_mean_lifetime "
Computes the mean lifetime for the TTTRRange.

If a TTTRRange has not enough photons, returns -1.

By default, fluorescence lifetimes are computed in units of the micro time if no
dt is provided.

Parameters
----------
* `tttr_data` :
    Pointer to a TTTR object.
* `minimum_number_of_photons` :
    Minimum number of photons in a micro time.
* `tttr_irf` :
    Pointer to a TTTR object of the IRF.
* `m0_irf` :
    Zero moment of the IRF (optional, default=1).
* `m1_irf` :
    First moment of the IRF (optional, default=1).
* `dt` :
    Time resolution of the micro time.
* `background` :
    Vector of background values (optional).
* `m0_bg` :
    Zero moment of the background (optional, default=0).
* `m1_bg` :
    First moment of the background (optional, default=0).
* `background_fraction` :
    Fraction of background pattern in data (if negative, no background).

Returns
-------
The mean lifetime.
";

%feature("docstring") TTTRRange::to_json "
Serialize TTTRRange to JSON string.

Returns
-------
JSON string containing TTTRRange data
";

%feature("docstring") TTTRRange::from_json "
Load TTTRRange from JSON string.

Parameters
----------
* `payload` :
    JSON string containing TTTRRange data
";

%feature("docstring") TTTRRange::compute_mean_lifetime "
Computes the mean lifetime for a set of TTTR indices.

The average lifetimes are computed (not fitted) by the methods of moments (Irvin
Isenberg, 1973, Biophysical journal).

If a TTTRRange has not enough photons, it is filled with zeros.

By default, fluorescence lifetimes are computed in units of the micro time if no
dt is provided.

Parameters
----------
* `tttr_indices` :
    Vector of TTTR indices.
* `tttr_data` :
    Pointer to a TTTR object.
* `minimum_number_of_photons` :
    Minimum number of photons in a micro time.
* `tttr_irf` :
    Pointer to a TTTR object of the IRF.
* `m0_irf` :
    Zero moment of the IRF (optional, default=1).
* `m1_irf` :
    First moment of the IRF (optional, default=1).
* `dt` :
    Time resolution of the micro time.
* `background` :
    Vector of background values (optional).
* `m0_bg` :
    Zero moment of the background (optional, default=0).
* `m1_bg` :
    First moment of the background (optional, default=0).
* `background_fraction` :
    Fraction of background pattern in data (if negative, no background).

Returns
-------
The mean lifetime.
";

%feature("docstring") TTTRSelection "
A set of photon indices of a TTTR object, with five flags.

A selection is a range or a list. A range (sparse, the default) stores a first
and a last index and stands for every index from the first to the last, both
included. A list (dense) stores the indices themselves, sorted; with the
inverted flag it stands for the indices between its first and its last index
that are not in the list. CLSMFrame and CLSMLine are selections.

Make a range with `TTTRSelection(start, stop)`, or an empty selection with
`TTTRSelection()` and add indices with `insert` (this makes it a list). Read it
with `get_tttr_indices()` (numpy array of indices), `get_index_count()`, `start`
and `stop`.
";

%feature("docstring") TTTRSelection::get_selection_flags "
Gives the five flags of the selection as one number.

The bits are the values of `SelectionFlags`: 1 dense, 2 inverted, 4 channel
flip, 8 frame of a z-stack, 16 frame of a time series.

Returns
-------
sum of the bits that are set (0 to 31)
";

%feature("docstring") TTTRSelection::set_selection_flags "
Sets the five flags of the selection from one number.

Dense and inverted are set as `set_dense` and `set_inverted` do it: a list that
becomes a range keeps only its first and its last index.

Parameters
----------
* `flags` :
    sum of the bits to set: 1 dense, 2 inverted, 4 channel flip, 8 frame of a
    z-stack, 16 frame of a time series; higher bits are dropped
";

%feature("docstring") TTTRSelection::is_dense "
Tells whether the selection is a list of indices (dense).

Returns
-------
True for a list; False for a range from start to stop (the default)
";

%feature("docstring") TTTRSelection::is_sparse "
Tells whether the selection is a range from start to stop (sparse).

Returns
-------
True for a range (the default); False for a list of indices
";

%feature("docstring") TTTRSelection::set_dense "
Makes the selection a list of indices (dense) or a range (sparse).

A range that becomes a list has its start and its stop as the only two indices.
A list that becomes a range keeps only its first and its last index, and then
stands for every index between them.

Parameters
----------
* `dense` :
    True for a list, False for a range
";

%feature("docstring") TTTRSelection::is_inverted "
Tells whether the selection stands for the indices that are not in its list.

Only a list (dense) can be inverted. It then gives the indices between its first
and its last index that are not in the list. An inverted range gives no indices.

Returns
-------
True if the selection is inverted (default False)
";

%feature("docstring") TTTRSelection::set_inverted "
Inverts a list: the selection then gives the indices that are not in it.

The indices come from the span between the first and the last index of the list.
A range (sparse) that is inverted gives no indices.

Parameters
----------
* `inverted` :
    True to invert, False for the list as stored (the default)
";

%feature("docstring") TTTRSelection::has_channel_flip "
Tells whether a new channel starts at this selection.

A CLSMImage that is split by channel sets this mark on the first frame of every
channel block but the first; it finds the blocks by this mark.

Returns
-------
True if the mark is set (default False)
";

%feature("docstring") TTTRSelection::set_channel_flip "
Sets or removes the mark that a new channel starts at this selection.

A CLSMImage counts its channels by this mark on its frames.

Parameters
----------
* `flip` :
    True to set the mark, False to remove it (the default state)
";

%feature("docstring") TTTRSelection::is_z_stack_frame "
Tells whether the selection is marked as a frame of a z-stack.

The mark is a note for the user. No function of the library sets or reads it.

Returns
-------
True if the mark is set (default False)
";

%feature("docstring") TTTRSelection::set_z_stack_frame "
Marks the selection as a frame of a z-stack, or removes the mark.

The mark is a note for the user. No function of the library sets or reads it.

Parameters
----------
* `v` :
    True to set the mark, False to remove it (the default state)
";

%feature("docstring") TTTRSelection::is_time_series_frame "
Tells whether the selection is marked as a frame of a time series.

The mark is a note for the user. No function of the library sets or reads it.

Returns
-------
True if the mark is set (default False)
";

%feature("docstring") TTTRSelection::set_time_series_frame "
Marks the selection as a frame of a time series, or removes the mark.

The mark is a note for the user. No function of the library sets or reads it.

Parameters
----------
* `v` :
    True to set the mark, False to remove it (the default state)
";

%feature("docstring") TTTRSelection::set_range_start "
Sets the first photon index of a range and keeps its stop.

Works on a range (sparse) only; a list (dense) is left as it is. The two stored
indices are kept sorted: a start above the stop becomes the stop, and the old
stop becomes the start. A negative start removes the start, so that the range is
the stop alone.

Parameters
----------
* `start` :
    index of the first photon of the range (photon index in the TTTR)
";

%feature("docstring") TTTRSelection::set_range_stop "
Sets the last photon index of a range and keeps its start.

Works on a range (sparse) only; a list (dense) is left as it is. The two stored
indices are kept sorted: a stop below the start becomes the start, and the old
start becomes the stop. A negative stop removes the stop, so that the range is
the start alone.

Parameters
----------
* `stop` :
    index of the last photon of the range, included (photon index in the TTTR)
";

%feature("docstring") TTTRSelection::set_range "
Sets the first and the last photon index of a range.

Works on a range (sparse) only; a list (dense) is left as it is. If stop is
below start the two are swapped. The start is set first and the stored indices
are kept sorted: when the stop before the call is below the start asked for, the
range begins at that earlier stop and not at start. On an empty selection the
range is start to stop.

Parameters
----------
* `start` :
    index of the first photon (photon index in the TTTR)
* `stop` :
    index of the last photon, included (photon index in the TTTR)
";

%feature("docstring") TTTRSelection::get_range_start "
Gives the first photon index of the selection.

Returns
-------
smallest stored index (photon index in the TTTR), -1 for an empty selection
";

%feature("docstring") TTTRSelection::get_range_stop "
Gives the last photon index of the selection; it belongs to the selection.

Returns
-------
largest stored index (photon index in the TTTR), -1 for an empty selection
";

%feature("docstring") TTTRSelection::get_index_count "
Counts the photons the selection stands for.

Range: stop - start + 1. List: the number of stored indices. Inverted list: the
indices from its first to its last index that are not in it. An empty selection
and an inverted range give 0.

Returns
-------
number of photon indices that `get_tttr_indices` gives
";

%feature("docstring") TTTRSelection::get_tttr_indices "
Gets the vector of TTTR indices assigned to the range.

Returns
-------
A vector containing the TTTR indices in the set.
";

%feature("docstring") TTTRSelection::get_tttr_indices "
Gets TTTR indices as a raw pointer and size (optimized for Python/NumPy).

This zero-copy accessor provides direct access to the internal data. For
TTTRSelection, this only works efficiently for dense, non-inverted selections.
For inverted or sparse selections, use the vector-returning version. The pointer
remains valid as long as the TTTRSelection object is not modified.

Parameters
----------
* `output` :
    Pointer to receive the data pointer (const int*)
* `n_output` :
    Pointer to receive the number of elements
";

%feature("docstring") TTTRSelection::TTTRSelection "
Copy constructor.
";

%feature("docstring") TTTRSelection::to_json "
Serialize TTTRSelection to JSON string.

Returns
-------
JSON string containing TTTRSelection data
";

%feature("docstring") TTTRSelection::from_json "
Load TTTRSelection from JSON string.

Parameters
----------
* `payload` :
    JSON string containing TTTRSelection data
";

%feature("docstring") tttrlib::io::TTTRStreamWriter "
Photons to a file as they are measured, for any format that can take them.

`TTTR::write` stores a measurement that is already finished, and to do that it
needs the whole measurement in memory. An acquisition is a different problem:
the photon count is unknown when the file is opened, the run may last hours, the
process may be killed, and **the data may be larger than RAM**.

par: The producer must not wait for the disk, and must not lose a photon
    Those two pull against each other and this class is where they are
    reconciled, once, for every format:

*   append copies into a buffer and returns. It does no file I/O, so an
    instrument thread is never blocked by a slow disk, an fsync, or a filesystem
    that stalls for a second.
*   A **writer thread** drains that buffer to the format underneath. Disk
    throughput and photon arrival are therefore decoupled, which is the point:
    neither one has to be uniform.
*   When the buffer reaches buffer_limit, append **blocks until space frees**.
    It does not drop, it does not truncate, and it does not silently grow
    without bound. That is the guarantee: *photons are never lost, and memory is
    never unbounded* — if the disk cannot keep up, the producer is slowed down
    and n_stalls says so.

n_dropped exists to be asserted on rather than consulted: it is zero by
construction, and a test that watches it turns \"we never drop\" from a claim
into a checked property.

par: The contract an implementation owes
    A backend implements only the format-specific half (open_target,
    write_chunk, close_target) and inherits the rest, so no backend can get the
    buffering, the backpressure or the loss accounting subtly different.

*   **A checkpoint is durable.** Everything appended before a successful
    checkpoint is readable afterwards, by this process and by any other, and
    survives the writer being killed. n_committed counts exactly what a reader
    would get.
*   **A checkpoint with nothing buffered succeeds and writes nothing**, so a
    caller checkpointing on a timer need not ask whether photons arrived.
*   **`close()` drains and checkpoints first**, and so does the destructor.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::create "
Open `filename` and start the writer thread.

Parameters
----------
* `header` :
    supplies the clocks. Required, and not by convention: a photon stream
    without them is a column of integers with no unit, so this refuses rather
    than inventing a default.
* `name` :
    what the measurement is called, where the format has a place to put a name.
    Ignored by formats that hold one measurement.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::append "
Hand over events. Copies and returns; does no file I/O.

Blocks only when the buffer is full, and then only until the writer thread has
made room.

See also: buffer_limit
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::checkpoint "
Drain everything appended so far to disk and make it durable.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::close "
Drain, checkpoint, stop the writer thread, close. Also done by the destructor.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::is_open "
Says whether a file is open for writing.

Returns
-------
true from a successful create() until close(); false before and after
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::n_committed "
Events a reader would get from the file right now.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::n_buffered "
Events handed over but not yet on disk.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::n_dropped "
Photons lost. **Always zero**, and public so a test can say so.

There is no path that discards an event: a full buffer blocks the producer
instead. A non-zero value here is a bug in this class, not a capacity setting
somebody should tune.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::n_stalls "
How often append had to wait for the disk. The backpressure signal.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::stall_nanoseconds "
Nanoseconds append has spent waiting, in total.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::set_buffer_limit "
How many events may sit in memory before append blocks.

This is the memory bound and the loss guarantee in one number: the writer holds
at most this many events plus whatever the backend needs for one chunk, whatever
the run's length or the disk's mood. Default is 8 M events, about 96 MB of
columns. A single batch larger than the limit is taken when nothing else is
waiting.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::buffer_limit "
Largest number of events that may wait in memory before append() blocks (see
set_buffer_limit).

Returns
-------
the limit (events); default 8388608 (8 x 1024 x 1024); after set_buffer_limit(0)
it is 1
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::set_auto_checkpoint "
Write a chunk automatically once this many events are buffered.

The unit of work the writer thread takes, and for a chunked format the unit that
becomes durable. Zero means \"only on checkpoint or when the
buffer limit is reached\".
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::auto_checkpoint "
Number of waiting events from which the writer makes a batch durable by itself
(see set_auto_checkpoint).

When append() has this many events or more waiting in memory, its batch is
written the way checkpoint() writes. A format that makes every batch durable, as
the PTO stream does, is not changed by this value.

Returns
-------
the threshold (events); default 0, and then only checkpoint() and close() ask
for a durable write
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::error "
Why the last call returned false.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::submit "
Take `n` events. The four arrays are parallel and equal length.

The pointers are borrowed and valid only for the duration of the call: a sink
that needs to keep the events copies them. Borrowing is deliberate — with
several sinks on one hub, handing each its own copy would multiply the largest
allocation in the process by the number of consumers.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::flush "
Finish whatever is pending. A hub calls this on every sink at the end.
";

%feature("docstring") tttrlib::io::TTTRStreamWriter::sink_name "
What to call this sink when something goes wrong with it.
";

%feature("docstring") tttrlib::TwoCDE "
Two-Channel Kernel Density Estimator dynamics features (2CDE).

2CDE (Tomov et al., Biophys. J. 102:1163, 2012, doi:10.1016/j.bpj.2011.11.4025)
is a per-burst *feature* that quantifies within-burst kinetics without a kinetic
model, from per-photon kernel-density estimates of two photon streams. This
class only *computes* the feature; selecting bursts on the values happens
downstream.

Kernel density (eq. 4) at photon i of stream X from stream Y: $ KDE^Y_{X_i} =
\\sum_j \\exp(-|t_{X_i} - t_{Y_j}|/\\tau) $ (LAPLACE, the paper's kernel, 5 tau
cut-off; GAUSSIAN is the FRETBursts smooth variant, 3 tau cut-off). No-bias KDE
(eq. 5): the self term removed and scaled, $ nbKDE^X_{X_i} = (1 +
2/N_X)(KDE^X_{X_i} - 1) $, N_X the photons of X in the burst (Laplace only; the
Gaussian variant uses the raw KDE).

*   **FRET-2CDE** flags fluctuating FRET efficiency (eqs. 6-8): $ (E)_D =
    \\frac{1}{N_D}\\sum_{i \\in D} \\frac{KDE^A_{D_i}}{KDE^A_{D_i} +
    nbKDE^D_{D_i}} $, $ (1-E)_A = \\frac{1}{N_A}\\sum_{i \\in A}
    \\frac{KDE^D_{A_i}}{KDE^D_{A_i} + nbKDE^A_{A_i}} $, $ 110 - 100\\,[(E)_D +
    (1-E)_A] $: ~10 for a static burst, 30..100 under ms dynamics. Streams:
    donor detector(s) and acceptor detector(s) **under donor excitation only**
    (DexDem, DexAem) -- with PIE/ALEX give both the prompt / donor-laser window,
    or acceptor-excitation photons count as \"acceptor\" and bias it.
*   **ALEX-2CDE** flags acceptor blinking/bleaching and donor- or acceptor-only
    contamination (eqs. 10-12): $ BR_{Dex} = \\frac{1}{N_{Aex}}\\sum_{i \\in
    Dex} KDE^{Aex}_{i} / KDE^{Dex}_{i} $, $ BR_{Aex} =
    \\frac{1}{N_{Dex}}\\sum_{i \\in Aex} KDE^{Dex}_{i} / KDE^{Aex}_{i} $, $ 100
    - 50\\,[BR_{Dex} + BR_{Aex}] $: each ratio is ~1 when the Dex/Aex brightness
    ratio is constant, so a clean burst scores ~0 and blinking raises it (raw
    KDE). Streams: **all detectors under donor excitation** (DexDem + DexAem)
    and **acceptor detector(s) under acceptor excitation** (AexAem). The streams
    must be separated by excitation -- PIE micro-time windows or µs-ALEX
    alternation phases (set_alternation); two ungated detectors (green vs red)
    are not, and compute refuses them: that compares donor- vs acceptor-detector
    photons, which is FRET-2CDE's question, and reads FRET dynamics as
    \"blinking\".

Audit (2026-10-29) against the paper's equations as quoted by the FRETBursts
2CDE notebook (junk/FRETBursts): kernel, nbKDE, (E)_D, (1-E)_A, the 110 offset
of FRET-2CDE and the BR normalisations (BR_Dex over N_Aex, BR_Aex over N_Dex)
agree; ALEX-2CDE uses \"+\" (sign fixed 2026-09, 04d83cd29). The notebook's
markdown prints the ALEX offset as 110, its code as 100; this port uses 100
(constant ratio -> 0), so ALEX-2CDE is ~10 lower than a \"110\" reading. What
was wrong was the streams, not the formulas: nothing enforced excitation
separation for ALEX-2CDE.

KDEs are computed on the full photon stream (no burst-edge artefacts) with an
ascending-index two-pointer sliding window (FRETBursts bit-exact), then sliced
per burst. Both the global KDE and the per-burst reduction are parallelised (see
tttrlib::BurstFeature).

Usage: `TwoCDE(tttr)`; FRET-2CDE: `set_donor(channels, prompt)` +
`set_acceptor(channels, prompt)`; ALEX-2CDE (PIE):
`set_donor_excitation(all_channels, prompt)` +
`set_acceptor_excitation(acceptor_channels, delayed)`; ALEX-2CDE (µs-ALEX):
`set_alternation(period, offset)` and the same setters with empty micro ranges
and macro-phase windows; then `compute(bursts, tau_seconds, variant,
kernel)` with `bursts` an (n, 2) array of inclusive photon-index pairs.
`get_two_cde()` returns one value per burst (NaN where a required stream is
empty in the burst). Example: `examples/single_molecule/plot_two_cde.py`.
";

%feature("docstring") tttrlib::TwoCDE::set_donor "
FRET-2CDE donor stream: donor detector(s) under donor excitation (DexDem).
`micro_time_ranges`: inclusive PIE windows; `macro_phase_ranges`: µs-ALEX phase
windows [start, stop) in macro ticks (needs set_alternation).
";

%feature("docstring") tttrlib::TwoCDE::set_acceptor "
FRET-2CDE acceptor stream: acceptor detector(s) under donor excitation (DexAem).
`micro_time_ranges`: inclusive PIE windows; `macro_phase_ranges`: µs-ALEX phase
windows [start, stop) in macro ticks (needs set_alternation).
";

%feature("docstring") tttrlib::TwoCDE::set_donor_excitation "
ALEX-2CDE donor-excitation stream: every detector under donor excitation (DexDem
+ DexAem). `micro_time_ranges`: inclusive PIE windows; `macro_phase_ranges`: µs-
ALEX phase windows [start, stop) in macro ticks (needs set_alternation).
";

%feature("docstring") tttrlib::TwoCDE::set_acceptor_excitation "
ALEX-2CDE acceptor-excitation stream: acceptor detector(s) under acceptor
excitation (AexAem). `micro_time_ranges`: inclusive PIE windows;
`macro_phase_ranges`: µs-ALEX phase windows [start, stop) in macro ticks (needs
set_alternation).
";

%feature("docstring") tttrlib::TwoCDE::compute "
Compute the per-burst 2CDE feature value into get_result.

Parameters
----------
* `bursts` :
    Interleaved inclusive index ranges `[s0, e0, s1, e1, ...]` as an (n_bursts,
    2) array (as produced by every burst search).
* `tau` :
    Kernel time constant in **seconds** (converted to macro-time ticks via the
    header resolution).
* `variant` :
    FRET_2CDE or ALEX_2CDE.
* `kernel` :
    LAPLACE (Tomov original) or GAUSSIAN (smooth variant).

Bursts lacking photons in a required stream yield NaN.

Exceptions
----------
* `std::invalid_argument` :
    for ALEX_2CDE when the donor- and acceptor-excitation streams are not
    separated by excitation (see excitation_separated).
";

%feature("docstring") tttrlib::TwoCDE::compute "
Compute using the bursts of the source BurstFilter (throws if none).
";

%feature("docstring") tttrlib::TwoCDE::excitation_separated "
Whether the donor- and acceptor-excitation streams are separated by excitation:
both carry micro-time windows (PIE) and none of one overlaps one of the other,
or an alternation period is set and both carry macro-phase windows (µs-ALEX)
that do not overlap. Detector channels alone do not separate excitation.
";

%feature("docstring") tttrlib::TwoCDE::get_two_cde "
Per-burst 2CDE value (alias of get_result).
";

%feature("docstring") UniformPrior "
Flat inside `[lb, ub]`, impossible outside — a bound, expressed as a prior.

Contributes no residual at all: the constraint is carried entirely by
`support()`, which the optimiser enforces as a hard box. Adding a residual too
would penalise the interior of a region the prior considers uniform.
";

%feature("docstring") UniformPrior::kind "
Serialisation tag; must match the Python implementation's `kind`.
";

%feature("docstring") UniformPrior::lnpdf "
Log prior density at `x`, or `-inf` outside the support.
";

%feature("docstring") UniformPrior::support "
Hard `(lower, upper)` support, handed to the optimiser as box bounds. Smooth
unbounded priors return `(-inf, +inf)` and act through `residuals` instead.
";

%feature("docstring") UniformPrior::mode "
Value maximising the density — the reference point of the generic deviance
residual. Defaults to 0 for distributions without a useful mode.
";

%feature("docstring") UniformPrior::residuals "
Empty — the box is enforced through `support()`.
";

%feature("docstring") UniformPrior::to_json "
State dict, `kind` plus the distribution parameters.
";

%feature("docstring") tttrlib::cli::WindowDef "
One PIE micro-time window: a name and an inclusive micro-time range.
";

%feature("docstring") dfa::periodic_spectrum "
Half-spectrum of a periodic multiexponential decay.

Parameters
----------
* `rates` :
    Decay rates **per bin** (that is, $dt/\\tau$).
* `weights` :
    Amplitude of each rate; same length as `rates`.
* `n_bins` :
    Bins in one excitation period.
* `spectrum` :
    Output, `n_bins / 2 + 1` complex values.

The repetition is already contained in the closed form, so no wrap-around
correction is applied afterwards.
";

%feature("docstring") dfa::apply_timeshift "
Multiply a half-spectrum by the phase ramp of a sub-bin timeshift.

A shift of a whole bin is a roll; a fractional shift is not, and rounding it to
the nearest bin is a systematic error on the fitted lifetime when bins are
coarse. In frequency space any shift — fractional included — is a phase ramp.

**Warning**: **Apply this to the instrument response, not to the decay.** A
    phase ramp is *band-limited* interpolation, so it rings wherever the signal
    has a step. The decay has one: it jumps at the period boundary, when the
    next pulse arrives. Shifting the decay by half a bin makes its tail
    oscillate — measured here at roughly ±0.14 against a true value of 0.002,
    and **negative**, which a Poisson likelihood cannot take the logarithm of.
    The instrument response is a compact pulse that is near zero at both ends,
    so shifting it does not ring (verified: strictly positive, and every bin
    interpolates between the two neighbouring integer shifts).

This is also where the shift belongs physically: it describes a misalignment
between the recorded response and the data, not a property of the decay.
Convolution is commutative, so the fitted model is the same either way — only
the numerics differ, and only one of the two is usable.

Parameters
----------
* `shift_bins` :
    Shift in bins; may be fractional and may be negative.
";

%feature("docstring") dfa::inverse "
Real decay of length `n_bins` from a half-spectrum.
";

%feature("docstring") dfa::normalised_spectrum "
Forward half-spectrum of a real signal, normalised to unit sum.

Used for the instrument response: a convolution must not change the number of
photons, so the response is normalised once rather than at every evaluation.
Negative entries (which a background-subtracted response can have) are clipped,
because a negative response has no physical meaning and drives the likelihood to
nonsense.
";

%feature("docstring") dfa::convolve "
Convolve a periodic multiexponential with the instrument response.

One call, two backends, the same answer to within discretisation — see
ConvolutionMethod for which to pick and the file header for the measured
difference between them.

Parameters
----------
* `method` :
    Which backend.
* `rates` :
    Decay rates per bin.
* `weights` :
    Amplitude of each rate.
* `irf` :
    Instrument response, at least `n_bins` long.
* `n_bins` :
    Bins in one excitation period.
* `shift_bins` :
    Sub-bin shift of the response; see apply_timeshift. A non-zero shift forces
    one spectral transform of the response even under `Recursive`, because the
    recursion cannot express a fractional shift — the cost is one transform,
    independent of how many rates there are.
* `decay` :
    Output, `n_bins` values.
";

%feature("docstring") dfa::vv_vh_decay "
The VV/VH decay of a donor⊗FRET⊗anisotropy rate spectrum.

Parameters
----------
* `kd`, `pd` :
    Donor rates (per bin) and their weights.
* `kf`, `pf` :
    FRET rates and weights. A single zero rate is donor-only.
* `ka`, `pa` :
    Depolarisation rates and weights.
* `r0` :
    Fundamental anisotropy.
* `g` :
    Detection-efficiency ratio of the two channels.
* `n_bins` :
    Bins per channel (one excitation period).
* `vv`, `vh` :
    Outputs, `n_bins` each.

The decay is *not* convolved here and carries no background — those are the
caller's, so this function stays testable in isolation.
";

%feature("docstring") dfa::vv_vh_convolved "
The VV/VH decay, convolved with the instrument response.

The form a fit actually compares against data. Both rate products — the
fluorescence and the fluorescence-times-anisotropy — are convolved with the
chosen backend before the polarisation projection, which is the correct order:
the response acts on the photons, not on the anisotropy.
";

%feature("docstring") photonscore::is_photons_file "
Check whether a file is a Photonscore \".photons\" (D7) file.

Reads the first bytes and looks for the \"D7 Photons Data\" signature. Does not
throw; returns false for unreadable or non-matching files.
";

%feature("docstring") photonscore::read_header "
Read and parse the \".photons\" header.

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be read or the magic is absent.
";

%feature("docstring") photonscore::read_attributes "
Read the file attributes (string key/value metadata).

Keys include \"/photons/PositionBits\", \"/photons/TacBits\",
\"/photons/TacChannel\" (picoseconds per raw dt unit), \"/photons/TacBias\",
\"/photons/TimerFrequency\", \"/photons/DetectorGuid\" and \"Created\".
";

%feature("docstring") photonscore::has_dual_tdc "
True when the file records two TDCs (\"/start/time\" and \"/stop/time\").
";

%feature("docstring") photonscore::read_photons "
Decode the requested photon datasets.

Parameters
----------
* `path` :
    Path to the \".photons\" file.
* `wanted` :
    Dataset short names to decode (default: x, y, dt, ms). The \"/photons/\"
    prefix is added automatically. The special name \"dt\" resolves to
    \"/stop/time\" - \"/start/time\" on dual-TDC files.

Returns
-------
Map short-name -> int64 values (only present datasets are returned). All decoded
streams for a file share the same photon order.

Exceptions
----------
* `std::runtime_error` :
    if the header cannot be read.
";

%feature("docstring") photonscore::write_photons "
Write a Photonscore \".photons\" (D7) file.

Produces a byte-exact D7 container (16384-byte pages with 2-byte block headers,
protobuf Header / Data blocks / Index / Epilogue). Datasets are stored as a seed
plus zigzag-varint deltas. The output is readable both by this library and by
the public photonsfile reference decoder.

Parameters
----------
* `path` :
    Output filename.
* `datasets` :
    Datasets in file order (dataset id == position in vector).
* `attributes` :
    String key/value metadata (e.g. \"/photons/TacBits\").

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be written.
";

%feature("docstring") pto::detail::link_status_name "
pto::link_status_name
\"ok\", \"missing\", \"size changed\", \"hash changed\".
";

%feature("docstring") pto::detail::is_link_uri "
pto::is_link_uri
Whether `s` is a URI link target: `scheme://...` with a scheme of two or more
characters (so a Windows drive `C:/` is a path, not a scheme).
";

%feature("docstring") pto::detail::link_uri_scheme "
pto::link_uri_scheme
The scheme of a URI link target, lowercased; empty when `s` is not one.
";

%feature("docstring") pto::detail::register_link_resolver "
pto::register_link_resolver
Register (or replace) the resolver for `scheme` (case-insensitive). Process-
wide.
";

%feature("docstring") pto::detail::unregister_link_resolver "
pto::unregister_link_resolver
Remove the resolver for `scheme`; false if there was none.
";

%feature("docstring") pto::detail::has_link_resolver "
pto::has_link_resolver
Whether a resolver is registered for `scheme`.
";

%feature("docstring") pto::detail::link_resolver_schemes "
pto::link_resolver_schemes
The schemes with a registered resolver, sorted.
";

%feature("docstring") pto::detail::sha256_file "
pto::sha256_file
The SHA-256 of a file, lowercase hex, read in blocks. Empty if it cannot be
read.
";

%feature("docstring") pto::detail::sha256_hex "
pto::sha256_hex
The SHA-256 of a buffer, lowercase hex.
";

%feature("docstring") pto::detail::is_floating "
pto::is_floating
Whether a column type can hold a NaN or an infinity at all.
";

%feature("docstring") pto::detail::column_type_name "
pto::column_type_name
The dtype's name, as the bindings spell it. For error messages that have to say
which two types would not combine.
";

%feature("docstring") pto::detail::column_type_size "
pto::column_type_size
Bytes per element of a stored column, for reporting memory use.
";

%feature("docstring") pto::detail::metadata_to_msgpack "
pto::metadata_to_msgpack
The msgpack encoding of a column description held as JSON text.

Storage, not API: Column::metadata keeps a text face because a string crosses
four bindings with no typemap and is what a human reads in a debugger. This is
what a *file* holds, for four reasons -- types survive (JSON has one number
type, so an integer row index comes back as a double), binary values need no
base64, the description is parsed on every open whether or not anyone looks at
it, and it is about a quarter smaller.

Empty in, empty out: a column with no description costs one length prefix.

Exceptions
----------
* `std::invalid_argument` :
    if the text does not parse, matching Column::set_metadata rather than
    silently storing nothing.
";

%feature("docstring") pto::detail::metadata_from_msgpack "
pto::metadata_from_msgpack
JSON text from what metadata_to_msgpack wrote.

Returns `\"\"` for a byte range that is not msgpack. A corrupt description is
not a reason to refuse the column -- the values are still exactly what was
measured, and losing the units is the smaller loss.
";

%feature("docstring") pto::detail::datastore_index_out_of_range "
pto::datastore_index_out_of_range
A bit per row.

One eighth the size of a byte array, which matters at ten million rows, and read
a word at a time when a fill is scanning it.
";

%feature("docstring") pto::detail::live_data_stores "
pto::live_data_stores
Every store currently alive, largest first.
";

%feature("docstring") pto::detail::live_data_store_bytes "
pto::live_data_store_bytes
Total bytes held by every live store.
";

%feature("docstring") pto::detail::simd_tier "
pto::simd_tier
The SIMD instruction set that expressions and range selectors run in.

`\"avx512\"`, `\"avx2\"`, `\"avx\"`, `\"sse2\"`, `\"neon\"` or `\"scalar\"`.
Chosen once, at the first evaluation, from what the CPU and the operating system
report: the library is compiled for the baseline of its architecture and carries
the wider tiers beside it, so one binary runs everywhere and still uses AVX-512
where it exists. Every tier produces the same bits, so this is a statement about
speed and never about which rows a gate selects.

The wider tiers need GCC or Clang. MSVC cannot compile a function for another
instruction set than its file, so a build with it runs in `\"sse2\"`, or in what
`/arch` names for the whole library. macOS stops at `\"avx2\"`.
";

%feature("docstring") pto::detail::set_simd_tier "
pto::set_simd_tier
Choose the tier by name.

For tests, which check every tier against the scalar one, and for benchmarks.
Returns false, changing nothing, for a name that is not one of these or a tier
this CPU cannot run. Not for use while another thread is evaluating: the choice
is read at the start of each evaluation.
";

%feature("docstring") pto::detail::register_codec "
pto::register_codec
Register a codec, replacing one of the same name. At least one callback must be
present; a missing callback denotes an unsupported operation.
";

%feature("docstring") pto::detail::unregister_codec "
pto::unregister_codec
Forget a codec. For tests that need to see what a reader does without one.
";

%feature("docstring") pto::detail::codec_by_name "
pto::codec_by_name
A copy of the codec registered under this name -- how a caller takes a built-in
out for a refusal test and puts it back. False if unknown.
";

%feature("docstring") pto::detail::compress_bytes "
pto::compress_bytes
Compress with a registered codec. False if the codec is unknown or failed.
";

%feature("docstring") pto::detail::decompress_bytes "
pto::decompress_bytes
See also: Codec::decompress. False if the codec is unknown or the stream is bad.
";

%feature("docstring") pto::detail::compress_with_dictionary "
pto::compress_with_dictionary
See also: Codec::compress_with: compress against a dictionary. False if the
    codec is unknown, has no dictionary support, or failed.
";

%feature("docstring") pto::detail::decompress_with_dictionary "
pto::decompress_with_dictionary
See also: Codec::decompress_with: decompress a stream made against `dictionary`.
    The dictionary is matched by content, so a different dictionary at the
    address of an earlier one is never mistaken for it.
";

%feature("docstring") pto::detail::has_codec "
pto::has_codec
Whether a codec of this name is registered.
";

%feature("docstring") pto::detail::can_compress "
pto::can_compress
Whether this build or a registered codec can encode the named format.
";

%feature("docstring") pto::detail::can_decompress "
pto::can_decompress
Whether this build or a registered codec can decode the named format.
";

%feature("docstring") pto::detail::codecs "
pto::codecs
The registered codec names.
";

%feature("docstring") pto::detail::split_encoding "
pto::split_encoding
See also: Encoding
";

%feature("docstring") pto::detail::write_store "
pto::write_store
Write a store, and everything under it, to `filename`.

Goes to a temporary beside the target and is renamed into place, so a failed
write never leaves a half file where a good one was.

Returns
-------
false if the file could not be written. The reason goes to stderr.
";

%feature("docstring") pto::detail::write_store "
pto::write_store
See also: write_store, with the codec and transforms StoreOptions names. False,
    with the reason on stderr, if the codec is not registered.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
Read a store file into `out`, replacing whatever it held.

Exceptions
----------
* `std::runtime_error` :
    if the file is missing, not a store file, written by a newer version, byte-
    swapped, truncated, or corrupt in its directory. All of those are stated
    rather than guessed at: a reader that silently returns an empty table cannot
    be told apart from one that read an empty table.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
See also: read_store_into, but only the named columns of each table.

The directory says where every column is, so the ones not asked for are never
read -- two columns out of a four-gigabyte store costs two seeks. Names that are
not in the file are skipped silently; the group tree is rebuilt whole, because
it is the directory and costs nothing.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
Read a store that is already in memory.

What a store compressed as a whole inside a container comes back as, and what a
caller that fetched the bytes from somewhere that is not a file has. The same
reader, the same knobs: an empty `columns` means every column, `n_rows` of 0
means to the end, an empty `group` the root.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
Read a store that begins `base` bytes into `filename`.

Parameters
----------
* `bytes` :
    the length of the region, or 0 for \"to the end of the file\".

See also: write_store_at, and read_store_into for the whole-file case.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
Both knobs at once: a column subset of a store embedded at `base`.

The combination a container makes routine. A store inside a PTO is always the
`base`/`bytes` case, so without this a caller reading one could never ask for a
subset of its columns -- the single combination that matters was the single one
the API omitted.

See also: pto_read_store, which is the reason this exists.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
A column subset **and** a row range of an embedded store.

A row range is a projection along the other axis from a column subset, and costs
the same kind of nothing: the directory records where every column's blob begins
and how wide its elements are, so a range is an offset and a length per column.
What a table viewer needs -- paging a million-row burst table otherwise decodes
a million rows to show fifty.

Fixed-width columns are exact. A bit-packed column (bool, and every validity
mask) reads only the words its range falls in and is repacked to start at bit
zero. A dictionary-encoded text column reads its codes for the range and the
whole dictionary, which is small by construction.

The range is applied to every table in the tree, each clamped to its own length:
a group with fewer rows than `first_row` comes back empty rather than throwing.
`n_rows` of 0 means \"to the end\".

The store that comes back reports the range's length as its `n_rows`. It is a
window, not the file: writing it back would write the window.
";

%feature("docstring") pto::detail::read_store_into "
pto::read_store_into
Read ONE group as the root of `out`.

The third knob, and the cheapest of the three: the directory names every node
and every column's offset, so reaching a group is a scan of the directory -- a
few kilobytes -- and not one byte of any group stepped over, however large they
are.

A leading and a trailing separator are optional, as everywhere else a group path
is taken. The empty string is the root, which is the whole file.

The tree BELOW the group comes back with it; the tree above it does not. That is
what makes the result a store in its own right rather than a view -- it writes
straight back out as a file whose root is the group asked for.

Exceptions
----------
* `std::runtime_error` :
    if the group is not in the file. A caller who wants to ask rather than to
    read has store_has.
";

%feature("docstring") pto::detail::read_store "
pto::read_store
See also: read_store_into. Returns by value, which copies the whole tree at the
    peak -- prefer the in-place form from a binding.
";

%feature("docstring") pto::detail::is_store_file "
pto::is_store_file
Whether this file begins with the store magic. Silent on any input, including a
missing file: probing is a normal thing for a caller to do.
";

%feature("docstring") pto::detail::write_store_at "
pto::write_store_at
Write a store into an already-open file, at its current position.

Every offset the directory records is relative to where the store starts, so the
result is a self-contained store file that happens to live inside something
bigger -- a PTO container, say. Nothing is buffered and no temporary file is
used, so a multi-gigabyte table costs its own bytes.

Not exposed to the bindings: a FILE* is not something a binding can hold.

Returns
-------
bytes written, or 0 on failure.
";

%feature("docstring") pto::detail::write_store_at "
pto::write_store_at
See also: write_store_at, with StoreOptions.
";

%feature("docstring") pto::detail::store_columns "
pto::store_columns
See also: store_columns, for a store in memory.
";

%feature("docstring") pto::detail::store_columns "
pto::store_columns
The column names of the root table, in order, without reading any data. Empty
for a file that is not one of ours.
";

%feature("docstring") pto::detail::store_columns "
pto::store_columns
See also: store_columns, for a store that begins `base` bytes into `filename`.
";

%feature("docstring") pto::detail::store_groups "
pto::store_groups
See also: store_groups, for a store in memory.
";

%feature("docstring") pto::detail::store_groups "
pto::store_groups
Every group path in the file, depth first, without reading any data. Empty for a
file that is not one of ours.
";

%feature("docstring") pto::detail::store_groups "
pto::store_groups
See also: store_groups, for a store that begins `base` bytes into `filename`.
";

%feature("docstring") pto::detail::store_format_version "
pto::store_format_version
The format version word of a store file: 3 for a raw file, 4 for one with
compressed blobs. 0 for a file that is not a store.
";

%feature("docstring") pto::detail::store_has "
pto::store_has
Whether the file holds this group.

A directory read, touching no payload. Silent on any input, including files that
are not ours: probing is a normal thing to do.
";

%feature("docstring") pto::detail::store_bytes_read "
pto::store_bytes_read
How many bytes the store reader has moved since the process started.

A counter, because the claim \"the reader did not touch those bytes\" is not one
a wall clock can make: a warm page cache measures the cache. Every read the
store reader does goes through one place, and this is what that place counts.
Test scaffolding, and cheap enough to leave in.

Atomic, so concurrent readers (StoreReader) count correctly. Take a difference
around a single call and compare it to a difference around another; the absolute
value means nothing.
";

%feature("docstring") pto::detail::classify_by_extension "
pto::classify_by_extension
What a name alone says a file is.

A table of extensions: `csv` is a `table`, `png` an `image`, `pdf` an
`attachment` with its media type, and anything the table does not know is an
`attachment` encoded `raw` -- carried, named, and left alone. Nothing here opens
the file. File::classify is the hook an application overrides to look at the
bytes as well.
";

%feature("docstring") pto::detail::pto_add_store "
pto::pto_add_store
Add a DataStore as an object, encoded as `dstore`.

Serialised straight into the container with no intermediate copy and no
temporary file, so a photon stream of any size costs its own bytes and nothing
more.

Parameters
----------
* `reserve` :
    extra bytes for a later in-place File::update.

Returns
-------
the new object's UID, or 0.
";

%feature("docstring") pto::detail::pto_add_store "
pto::pto_add_store
See also: pto_add_store, written with StoreOptions: the object stays encoded
    `dstore`, and the compression is inside it, per column, so the directory and
    every partial read still work.
";

%feature("docstring") pto::detail::pto_update_store "
pto::pto_update_store
Replace a `dstore` object's payload from a store, in place where it fits.
";

%feature("docstring") pto::detail::pto_update_store "
pto::pto_update_store
See also: pto_update_store, with StoreOptions.
";

%feature("docstring") pto::detail::pto_mark_sidecar "
pto::pto_mark_sidecar
Record that `uid` accompanies `primary`.

See also: kPtoSidecarTag.
";

%feature("docstring") pto::detail::pto_read_store "
pto::pto_read_store
Read a `dstore` object back.

Exceptions
----------
* `std::runtime_error` :
    if it is not one.
";

%feature("docstring") pto::detail::pto_read_store "
pto::pto_read_store
See also: pto_read_store, but only the named columns.

The reason read_store_into grew an overload taking both a region and a column
subset. An embedded store is always a region, so before that existed a caller
reading one had to take every column of it -- which is exactly the all-or-
nothing the container exists to avoid.

Two columns out of a four-gigabyte table costs two seeks; the group tree comes
back whole either way, being the directory.
";

%feature("docstring") pto::detail::pto_read_store "
pto::pto_read_store
See also: pto_read_store, for a window of rows as well as of columns.

What a table viewer needs: paging a million-row burst table otherwise decodes a
million rows to show fifty. An empty `columns` means all of them.
";

%feature("docstring") pto::detail::pto_store_region "
pto::pto_store_region
Where a `dstore` object's payload lies, ready to be read.

The seam between the container and the `.dstore` reader, made namable: a caller
with its own reason to reach a store hands the returned `offset` and `size` to
any of the region-taking read_store_into overloads. Everything below is this
plus one call.

Exceptions
----------
* `std::runtime_error` :
    if there is no such object, or it is not a store.
";

%feature("docstring") pto::detail::pto_store_columns "
pto::pto_store_columns
An embedded store's column names, without reading a single column. Empty if the
object is not a `dstore`.
";

%feature("docstring") pto::detail::pto_store_groups "
pto::pto_store_groups
An embedded store's group paths, without reading any data.
";

%feature("docstring") pto::detail::element_name "
pto::element_name
The name of a known element id, or \"\" -- for tools that print a tree.
";

%feature("docstring") pto::detail::pto_bundle_files "
pto::pto_bundle_files
Bundle files and directories into an open container, one object each.

The way a measurement scattered over a directory becomes one file: the
instrument file, its settings sidecar, the analysis that produced the burst
table, the protocol PDF and the note somebody left. Each keeps its name, so
File::disassemble puts the directory back as it was.

par: What it does that a loop over \\ref File::attach does not
    *   **A directory means everything under it**, recursively, with each object
        named by its path relative to that directory -- `raw/m001.ptu`, not
        `m001.ptu` -- so two files of the same name in different folders stay
        two files. Entries are visited in sorted order, so the same directory
        bundles to the same object order twice running.
    *   **A `.set` is tied to the `.spc` it belongs to** with kPtoSidecarTag,
        which is what makes the pair readable afterwards: a Becker & Hickl
        reader handed the `.spc` alone silently reads half a header.

Nothing is committed. The caller decides when the container becomes visible,
because bundling is usually one step of building it -- see File::commit.

Parameters
----------
* `link_sidecars` :
    false to bundle a `.set` as a plain object, for a caller that wants to say
    what accompanies what itself.

Returns
-------
the objects made, in the order they were written. Short of `paths` if something
could not be read; File::error says what.

Exceptions
----------
* `std::runtime_error` :
    if a directory cannot be walked to the end. A walk that stopped early would
    bundle some of a directory and report that it bundled the directory, which
    is the one outcome nobody could detect afterwards.
";

%feature("docstring") pto::detail::is_pto_file "
pto::is_pto_file
True for a file that begins with an EBML header whose DocType is \"pto\". Silent
on any input, including a missing file.
";

%feature("docstring") pto::detail::split_address "
pto::split_address
Split `address` into the container file and the member path.

See also: Address
";

%feature("docstring") pto::detail::resolve_member "
pto::resolve_member
Resolve a member path inside an open container.

An object whose name is the whole member path wins (the newest, as File::find);
otherwise the shortest leading `/`-prefix of the member path that names an
object, with the remainder in AddressTarget::rest -- the same shortest-prefix
rule as split_address, one level down.

Returns
-------
false, with `why` filled when given, if no prefix names an object.
";

%feature("docstring") pto::detail::popcount64 "
Set bits in a word. The compiler's instruction where the target has one; the
parallel bit count otherwise, which is a dozen operations and no call.
";

%feature("docstring") pto::detail::pack8 "
Eight bytes to eight bits: bit k set where byte k is not zero. Branch-free, and
eight rows per step rather than one.
";

%feature("docstring") pto::detail::spread8 "
The inverse: eight bits to eight bytes of 0 or 1, byte k from bit k.
";

%feature("docstring") statistics::sswr "
Sum of squared weighted residuals.
";

%feature("docstring") statistics::chi2_counting "
Computes different chi2 measures for counting data.

Reference: https://arxiv.org/pdf/1903.07185.pdf

Parameters
----------
* `data` :
    Vector containing the data.
* `model` :
    Vector containing the model.
* `weights` :
    Vector containing the weights.
* `x_min` :
    Minimum index for computation.
* `x_max` :
    Maximum index for computation.
* `type` :
    Type of chi2 measure (default is \"neyman\").

Returns
-------
The computed chi2 value.
";

%feature("docstring") tttrlib::bitops::cholesky_solve "
tttrlib::cholesky_solve
";

%feature("docstring") tttrlib::bitops::log_det_spd "
tttrlib::log_det_spd
`log det A` of a symmetric positive-definite `A` (`n x n`, row-major), by
Cholesky; false when `A` is not positive definite.

As a sum of logarithms: the determinant of a hundred-dimensional information
matrix overflows a double long before its logarithm is large.
";

%feature("docstring") tttrlib::bitops::encode_records "
tttrlib::encode_records
Encode events straight from four arrays into vendor records.

The same encoders TTTR::write_*_events use (one encoder per record type, not a
second copy), read from the caller's arrays: RecordStreamWriter used to copy
every chunk into a TTTR first. Records go out in blocks of
TTTRLIB_WRITE_BLOCK_BYTES (default 64 KiB) and are all written when this
returns, so an ftell afterwards sees them.

Parameters
----------
* `state` :
    the record type's carried counter (macro-time overflows, or the previous
    macro time for Confocor3) -- resumable across chunks.

Returns
-------
false if the record type has no encoder (nothing written).

Internal: not part of the Python API.
";

%feature("docstring") tttrlib::bitops::register_algorithm "
tttrlib::register_algorithm
Register one algorithm.

Returns
-------
false if the descriptor is incomplete (no operation_type or no capability) or if
its key (`name`, else `operation_type`) is already registered. A duplicate is
rejected rather than overwritten: two algorithms answering to one name is not a
preference the registry can resolve, and silently keeping the last one
registered makes the result depend on load order.
";

%feature("docstring") tttrlib::bitops::register_algorithm_json "
tttrlib::register_algorithm_json
Register one algorithm from a complete JSON entry.

Every registered algorithm of one capability, as a JSON object keyed by
`operation_type`. `{}` when nothing of that capability is registered.

The entry is what `registry(\"<capability>\")[\"<key>\"]` will show: the generic
descriptor fields are read from it (`label`, `summary`, `description`,
`operation_type` (defaults to `key`), `params_schema` / `settings_schema`,
`inputs`, `outputs`, `row_grain`, `can_replay`, `method`) and the whole object
is carried as `extra_json`, so every key the entry had is emitted back exactly.
This is how the fit models, the fit-setup blocks, the objectives and the
pipeline operations declare themselves next to their code -- one registration
path for everything the registry lists, and no hand-authored registry literal
anywhere.

An entry's optional `api` array names the symbols it owns, and those names are
**Python** paths resolved from the `tttrlib` module -- `Class.method`, with a
dot, and a nested C++ type by the flat name SWIG gives it (`BurstML::FitResult`
crosses as `BurstMLFitResult`). Writing C++ notation here resolves to nothing
and leaves the entry documenting an API no caller can reach;
`test_registry_completeness.py::test_every_api_symbol_exists` fails on it and
says so.

Returns
-------
as register_algorithm; also false if `entry_json` is not a JSON object.
";

%feature("docstring") tttrlib::bitops::algorithms_json "
tttrlib::algorithms_json
";

%feature("docstring") tttrlib::bitops::algorithm_capabilities "
tttrlib::algorithm_capabilities
The capabilities that have at least one registration, in registration order.
";

%feature("docstring") tttrlib::bitops::find_algorithm "
tttrlib::find_algorithm
Look up one registration. Null when it is not registered. The descriptor
registered under `key` (`name`, else `operation_type`), or nullptr.
";

%feature("docstring") tttrlib::bitops::algorithm_operations_json "
tttrlib::algorithm_operations_json
The `can_replay` registrations, in the shape the `operation` registry category
uses, so the provenance system reads live registrations and hand-authored
entries through one accessor.
";

%feature("docstring") tttrlib::bitops::registry_json "
tttrlib::registry_json
The whole registry: `{category: {name: entry}}`, as a JSON string.

Each entry carries at least `name`, `label` and `summary`; entries describing
something callable also carry `method` and a `params_schema`.
";

%feature("docstring") tttrlib::bitops::fit_models_json "
tttrlib::fit_models_json
The lifetime fit models (`fit` category), as a JSON string.

Assembled from the entries the decay module registered about its models (the
entries in `DecayFitModelMle.cpp` / `DecayFitModelNExp.cpp`), plus a plugin's.
Each carries `params_schema` in `initial_values` order and a `setup` link to the
shared construction inputs.
";

%feature("docstring") tttrlib::bitops::fit_setup_json "
tttrlib::fit_setup_json
The shared construction inputs (`fit_setup` category), as JSON.

Referenced by each `fit` entry's `setup` link; declared next to the models.
";

%feature("docstring") tttrlib::bitops::fit_objectives_json "
tttrlib::fit_objectives_json
The selectable fit objectives (`objective` category), as a JSON string.

Which statistic a fit minimises, named rather than encoded as flags. From
declared next to the statistics (`DecayStatistics.cpp`).
";

%feature("docstring") tttrlib::bitops::operation_registry_json "
tttrlib::operation_registry_json
The pipeline operation catalog (`operation` category), as JSON.

Describes each analysis step that can appear in a burst pipeline .pto: its
operation_type (matching `_mmfdb_operation.operation_type` in PTO tags), inputs,
outputs (column names matching mmfdb.dic), data_format, row_grain and settings
schema -- the machine-readable contract between the `tttr` CLI that writes .pto
artifacts, chiSurf plugins that read/produce them, ndx that consumes the output
columns and the provenance reader that replays a pipeline. `data_format` is
**storage** and is `dstore` for every built-in (never a legacy companion suffix;
mmfdb declares none).

Every entry is a registration made next to the code that performs the operation
(burst, decay, fcs modules) or by a plugin (`tttrlib_operation_v1`); the built-
in ones are the `can_replay` registrations of the `operation` capability.
";

%feature("docstring") tttrlib::bitops::registry_category_json "
tttrlib::registry_category_json
One category of the registry, as a JSON string.

Returns
-------
`{}` when the category does not exist.
";

%feature("docstring") tttrlib::bitops::registry_categories "
tttrlib::registry_categories
Names of the available registry categories.
";

%feature("docstring") tttrlib::bitops::algorithm_key "
tttrlib::algorithm_key
The registry key of `d:` `name`, or `operation_type` when `name` is empty.
";

%feature("docstring") tttrlib::bitops::container_records "
tttrlib::container_records
Describe a container's record stream without decoding it.

Parameters
----------
* `spec` :
    A path, or a container path naming an object after a `|`.
* `container_type` :
    The container, or -1 to infer it from the file.
";

%feature("docstring") tttrlib::bitops::container_n_records "
tttrlib::container_n_records
How many records a container holds, or 0 if it cannot say.

Zero is also a legitimate answer for an empty file, so a caller that needs to
tell the two apart wants container_records and its `reason`.
";

%feature("docstring") tttrlib::bitops::container_supports_ranged_reads "
tttrlib::container_supports_ranged_reads
True if `container_type` can be read in pieces.

See also: FileFormat::ranged_reads.
";

%feature("docstring") tttrlib::bitops::container_read_records "
tttrlib::container_read_records
Records [`first`, `first` + `n`) of a container, undecoded.

The bytes as they are in the file, for TTTR::decode_records or for a caller that
wants to look at them itself. A short read at the end of the file comes back
short rather than padded, and `n` = 0 means \"to the end\".

Exceptions
----------
* `std::invalid_argument` :
    if the container cannot be read in pieces. The message names the format;
    container_records says the same thing without throwing.
";

%feature("docstring") tttrlib::bitops::container_read_events "
tttrlib::container_read_events
Records [`first`, `first` + `n`) of a container, decoded into `out`.

**Warning**: **Macro times count from record `first`, not from the start of the
    file**, unless `first` is 0. They have to: the overflow count at record
    `first` is not in the records, and finding it means reading every record
    before it, which is the cost a ranged read exists to avoid. A caller that
    needs absolute times over a whole file reads it in chunks from 0 and carries
    a TTTRDecodeState -- which is the composition at the top of this file, and
    gives times identical to a whole-file read.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") tttrlib::bitops::subfile_path "
tttrlib::subfile_path
The container part of an address -- `run.pto/m001.spc` gives `run.pto`.

Data inside a container is addressed as a path, `<path>[/<member>...]` (ptolib's
`pto::split_address`): the container is the shortest leading prefix that is an
existing regular file, a directory never is, and the rest is the member path. An
address whose container does not exist yet -- a writer about to create
`out.pto/green` -- splits at the first component that ends in `.pto` and is not
an existing directory. Anything else is a plain path and comes back whole. `|`,
the selector of earlier versions, is an ordinary file-name character.
";

%feature("docstring") tttrlib::bitops::subfile_selector "
tttrlib::subfile_selector
The member part (`/`-joined), or empty when the address names the whole file.

See also: subfile_path
";

%feature("docstring") tttrlib::bitops::subfile_join "
tttrlib::subfile_join
Join a container path and a member into an address (`path/member`, or the path
alone when the member is empty).
";

%feature("docstring") tttrlib::bitops::tiff_dtype_name "
tttrlib::tiff_dtype_name
NumPy-style name (\"uint16\", \"float32\", ...) of a TiffDType.
";

%feature("docstring") tttrlib::bitops::tiff_info "
tttrlib::tiff_info
Read only the header of `path` (no pixel decoding).

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be opened / is inconsistent.
";

%feature("docstring") tttrlib::bitops::tiff_dtype "
tttrlib::tiff_dtype
NumPy-style name (\"uint16\", \"float32\", ...) of the pixel type of `path`.
Convenience for language wrappers that dispatch on a dtype string.
";

%feature("docstring") tttrlib::bitops::read_tiff "
tttrlib::read_tiff
Read `path` into a freshly allocated, row-major (n_frames, height, width) array,
converting every pixel to T. A single-page file yields *dim1 == 1. Ownership of
*output transfers to the caller (free()); SWIG's ARGOUTVIEWM_ARRAY3 typemap
frees it from the wrapped languages. All pages must share width, height and
native pixel type.
";

%feature("docstring") tttrlib::bitops::write_tiff "
tttrlib::write_tiff
Write a row-major (n_frames, height, width) array as a (possibly multi-page)
TIFF. `compression` is one of \"none\", \"lzw\" (default), \"packbits\" or
\"deflate\"/\"zip\" (the last requires libtiff built WITH_TIFF_ZLIB).
`description`, when non-empty, is stored as the ImageDescription tag of the
first page - that is where an ImageJ hyperstack records how the flat page
sequence splits into channels / slices / frames. `x_resolution` /
`y_resolution`, when positive, are written as the resolution tags in *pixels per
unit* (so 1/pixel_size), with the resolution unit left unspecified - the ImageJ
convention, which names the unit in the description instead.
";

%feature("docstring") tttrlib::bitops::append_tiff "
tttrlib::append_tiff
Append one page to a (multi-page) TIFF file, creating the file when it does not
exist. Each page becomes its own directory, so a recording can store frames as
they arrive instead of assembling the whole stack in memory first.

`data` is one height x `width` block of `samples_per_pixel` interleaved samples
per pixel (1 grayscale, 3 RGB), so `width` counts *samples per row*, not pixels
-- the NumPy binding hands a 2-D array whose widths are exactly these rows. The
pixel type T is the same set write_tiff() supports. A file created by appending
is BigTIFF, so a growing recording cannot hit the 4 GiB classic-TIFF offset
limit; an existing file is appended to in whatever format it already has, and
every page must share the pixel type of the first. Appended pages carry no
ImageJ hyperstack description, so the stack reads back as unlabelled pages
(\"IYX\").
";

%feature("docstring") tttrlib::bitops::adam_update "
tttrlib::adam_update
Advance `state` by one step and move `p` (n parameters) against `g`.

Parameters
----------
* `p` :
    parameters
* `g` :
    gradient of the objective being minimised
* `n` :
    number of parameters
* `state` :
    moments and step count (sized by `reset(n)` first)
* `lr` :
    step size
* `beta1` :
    first-moment decay
* `beta2` :
    second-moment decay
* `eps` :
    added to the denominator
";

%feature("docstring") tttrlib::bitops::edge_less "
tttrlib::edge_less
Total order on weighted edges: weight first, then the sorted endpoint pair. Read
the header comment before changing it -- it is a compatibility surface.
";

%feature("docstring") tttrlib::bitops::core_distances "
tttrlib::core_distances
Distance from every row of `input` to its `k`-th nearest neighbour.
";

%feature("docstring") tttrlib::bitops::mutual_reachability_mst "
tttrlib::mutual_reachability_mst
Minimum spanning tree of the mutual-reachability graph of `input`. The result is
`(n_samples - 1) x 3`, each row `[source, target, weight]`, in the total order
documented at the top of this file.
";

%feature("docstring") tttrlib::bitops::hdbscan_condensed_tree "
tttrlib::hdbscan_condensed_tree
Single-linkage dendrogram from an MST, condensed at min_cluster_size.

Parameters
----------
* `sources`, `targets`, `weights` :
    the MST edge list, **ascending in weight**. Rejected otherwise: the linkage
    is order-dependent and unsorted input produces a plausible, wrong dendrogram
    rather than an error.
* `min_cluster_size` :
    a split counts only when *both* sides hold at least this many points;
    otherwise the small side is recorded as points falling out of the surviving
    cluster, at that merge's lambda.
* `out_parent`, `out_child`, `out_value`, `out_size` :
    the condensed edge list, allocated here, **in that order** -- a language
    binding returns them as a four-tuple `(parent, child, lambda, size)` and the
    order is the only thing naming them. One row per condensed edge:

    *   `parent` is always a cluster; `n_samples` is the root and cluster ids
        run upward from it without gaps.
    *   `child` is a cluster (`>= n_samples`) when the row is a split, and a
        point (`< n_samples`) when the row is that point falling out.
    *   `lambda` is `1 / merge distance`, so it *increases* with depth (infinite
        for a zero distance, i.e. duplicate points).
    *   `size` is the child's point count: 1 exactly on the point rows. Every
        point appears as a child exactly once.
";

%feature("docstring") tttrlib::bitops::hdbscan_label_points "
tttrlib::hdbscan_label_points
Collapse unselected clusters into their parents; return each point's root.

Parameters
----------
* `is_selected` :
    one byte per node id; the caller's selection.
* `n_points` :
    the point count, which is also the root cluster's id.
* `out` :
    [n_points] root node per point, allocated here. A point whose root is the
    root cluster was not claimed by any selected cluster -- the caller maps that
    to noise.
";

%feature("docstring") tttrlib::bitops::hdbscan_select_clusters "
tttrlib::hdbscan_select_clusters
Which clusters of a condensed tree to keep: the `is_selected` that
`hdbscan_label_points` expects.

The published policies, both of Campello, Moulavi & Sander, *Density-based
clustering based on hierarchical density estimates*, PAKDD 2013 (§4 for the
first), with the same defaults and the same corner cases as
`sklearn.cluster.HDBSCAN` -- which is what the A/B test pins this against:

*   `\"eom\"` excess of mass. A cluster's stability is `sum over its rows of
    (lambda - lambda_birth) * size`; walking the tree bottom-up, a cluster is
    kept when its own stability is at least that of its selected descendants,
    and taking it discards everything below it.
*   `\"leaf\"` every leaf of the cluster tree, which fragments more and follows
    the density peaks rather than the mass.

Parameters
----------
* `parents`, `children`, `lambdas`, `sizes` :
    the condensed tree, as `hdbscan_condensed_tree` returned it. The root -- and
    so the point count -- is `min(parents)`; there is no `n_points` parameter
    because it would only be a second chance to disagree with the tree.
* `method` :
    `\"eom\"` or `\"leaf\"`.
* `allow_single_cluster` :
    let the root itself be selected, i.e. admit the answer \"this is one
    cluster\". Off by default in every implementation because with it on, data
    with no structure comes back as one cluster rather than as noise.
* `cluster_selection_epsilon` :
    distance below which splits are not taken: a selected cluster is walked back
    up while its parent was born closer than this (Malzer & Baum 2020). `0.0`
    disables it.
* `max_cluster_size` :
    points; a candidate above it is rejected in favour of its descendants
    (`\"eom\"` only). `0` disables it.
* `out_selected` :
    `[max(node id) + 1]` bytes, allocated here: 1 where a node is a selected
    cluster. Sized so it covers every id in the tree, which is what
    `hdbscan_label_points` requires of it.
";

%feature("docstring") tttrlib::bitops::hdbscan_cluster_stability "
tttrlib::hdbscan_cluster_stability
Each cluster's stability: the quantity excess of mass optimises.

`sum over the cluster's rows of (lambda - lambda_birth) * size` -- the mass of
Campello, Moulavi & Sander's excess of mass, and the number the selection weighs
a cluster against its children with. Normalised (see below) it is how much of
the density range a cluster survives: near one, it exists at every scale; near
zero, only in a narrow band.

**It is not a purity signal, and it does not tell a population from a mixture.**
Two overlapping populations form *one* density mode, and that mode survives a
wide range of densities -- which is exactly why excess of mass merged them.
Measured on simulated two-population FRET tables at three separations: the
merged, 50%-pure cluster scored 0.45-0.66 and the pure single population
0.44-0.46, so the mixture was at the *top* of the ranking and no threshold
separated them. What does separate them is in the condensed tree the caller
already has: a selected cluster that is a merged mixture has *cluster children*
(rows whose parent is that cluster and whose child is `>= n_points`) and a
genuinely single one has none -- 12 of 12 in the same simulation, with the
children's share of the parent growing with separation.

Parameters
----------
* `parents`, `children`, `lambdas`, `sizes` :
    the condensed tree.
* `out_stability` :
    `[max(node id) + 1]` doubles, allocated here, indexed by absolute node id
    exactly as `hdbscan_select_clusters`' output is: zero at every point id, the
    stability at every cluster id. So the roots that `hdbscan_label_points`
    returns index straight into it.
**It scales with the cluster's size**, so it does not compare two clusters as it
stands -- a large loose group outweighs a small tight one. The comparable form
is the *persistence* the reference implementation reports: `stability / (points
in the cluster * max lambda in the tree)`, in `[0, 1]`, which `tttrlib.hdbscan`
returns. Where the tree holds duplicate points the maximum lambda is infinite
and that ratio is undefined; the convention there, ours and the reference's, is
1.0.
";

%feature("docstring") tttrlib::bitops::hdbscan_membership_strengths "
tttrlib::hdbscan_membership_strengths
How firmly each point belongs to the cluster it landed in.

`lambda_point / lambda_death`, clamped to one: the density at which the point
left its cluster over the density at which that cluster died. This is scikit-
learn's `probabilities_` (it is not a probability), and it is what one
thresholds to drop the points at a cluster's edge.

Parameters
----------
* `parents`, `children`, `lambdas` :
    the condensed tree.
* `roots` :
    `hdbscan_label_points`'s output: one node id per point.
* `out_strength` :
    `[n_roots]` doubles in `[0, 1]`, allocated here.

Every point is scored against the cluster it is rooted at, *including* points
still rooted at the root cluster. Whether those are noise is the caller's policy
-- the same policy that decided `allow_single_cluster` -- so zeroing them is
left to the caller rather than assumed here.

**It is a rank within a cluster, not a confidence across clusters.** The
denominator is each cluster's own death, so every cluster reaches one somewhere
no matter how diffuse it is, and 0.9 in a broad cluster says nothing about 0.9
in a tight one. This bites hardest when the threshold is carried between
selection policies: leaf selection's clusters are small and dense, so their
strengths pile up near one (a table where excess of mass spreads them over
0.16-1.0 gives leaf 0.92-1.0), and a cut that drops a fifth of the points under
`\"eom\"` drops none under `\"leaf\"`. The clamp also puts every point that
outlived its cluster's death at exactly one. To compare *across* clusters, use
the raw lambda a point left at -- the condensed tree's `lambda` on the row where
the point is the child -- which is a density in the data's own units.
";

%feature("docstring") tttrlib::bitops::convex_hull_2d "
tttrlib::convex_hull_2d
Hull of `n` points stored row-major as `(x, y)` pairs. Throws
`std::invalid_argument` when fewer than three non-collinear points exist, where
qhull raises QhullError.
";

%feature("docstring") tttrlib::bitops::convex_hull_2d_flat "
tttrlib::convex_hull_2d_flat
Binding facade: vertices, then equations, area and perimeter, in malloc'd
buffers.
";

%feature("docstring") tttrlib::bitops::richardson_lucy "
tttrlib::richardson_lucy
Richardson-Lucy deconvolution: Poisson maximum likelihood, iterative.

Parameters
----------
* `image` :
    Blurred image, row-major, shape `shape`. Values are counts or proportional
    to them; negatives are meaningless here.
* `shape` :
    Extent per axis, slowest-varying first. Any rank.
* `psf` :
    Point spread function, row-major, shape `psf_shape`. It is normalised
    internally, so its scale does not matter.
* `psf_shape` :
    Extent of the PSF per axis; must have the same rank.
* `n_iter` :
    Iterations. The iteration count *is* the regularisation: too few leaves the
    image blurred, too many turn noise into plausible-looking texture. Tens, not
    thousands.
* `clip` :
    Clip the result to [-1, 1], as the reference does for images scaled to that
    range. Leave false for counts.
* `filter_epsilon` :
    Where the reblurred estimate falls below this, treat the ratio as zero
    instead of dividing. Guards the dark background of a sparse image, where the
    division is 0/0-ish and amplifies nothing but noise. Zero disables it.
* `acceleration` :
    Biggs-Andrews vector extrapolation. Reaches a given likelihood in roughly a
    third of the iterations; off by default because it changes the iterate
    sequence, and the iteration count is a parameter people tune by eye.
";

%feature("docstring") tttrlib::bitops::wiener_deconvolve "
tttrlib::wiener_deconvolve
Wiener deconvolution: the linear minimum-mean-square answer.

Parameters
----------
* `balance` :
    Regularisation. Large values return the blurred image, small values return
    noise; it is the ratio of assumed noise power to signal power and is tuned
    by eye in practice.
";

%feature("docstring") tttrlib::bitops::richardson_lucy_events "
tttrlib::richardson_lucy_events
Richardson-Lucy from a photon list, without binning first.

A scanned photon-counting image is not a grid of measurements, it is a list of
detections; the grid is something the reader imposes afterwards. Binning first
throws away where in the pixel each photon actually landed and, worse, bakes in
a blur: during a pixel's dwell time the beam sweeps a whole pixel width, so a
binned pixel is a *line integral* along the scan, not a point sample.
Deconvolving that with the optical PSF alone under-corrects by a known amount --
a rectangle one pixel wide, standard deviation 1/sqrt(12) = 0.29 pixels, which
for a diffraction-limited spot sampled at Nyquist is comparable to the PSF
itself.

This entry point takes the photons with their *fractional* coordinates, which a
scanned acquisition knows from each photon's macro time within its line, and
reconstructs without ever forming that rectangle. It is the list-mode form of
the same maximum-likelihood iteration:

    f <- f / s * sum_i h(u_i - x) / (sum_x' h(u_i - x') f(x'))
 where `u_i` is the i-th photon's position and `s` the sensitivity, which is
what keeps the borders -- where part of the PSF falls outside the frame -- from
being driven up to compensate for photons that were never detectable.

Parameters
----------
* `coordinates` :
    `(n_events, rank)` row-major, in grid units. Fractional positions are the
    point; integers would be a binning.
* `weights` :
    Optional per-photon weight, or null for one each. A weight is how a caller
    applies a detection-efficiency correction, or bins coarsely in one axis
    while staying event-wise in another.
* `shape` :
    Reconstruction grid.
* `psf` :
    Point spread function, sampled `psf_oversampling` times per grid pixel and
    interpolated in between.
* `psf_oversampling` :
    Samples per grid pixel in `psf`. Pass a PSF sampled finer than the grid:
    interpolating between two taps is a convolution with a kernel of variance
    `t(1-t)`, so at one sample per pixel the reconstruction is broadened by up
    to 0.25 px^2 -- and by an amount that *varies with each photon's sub-pixel
    position*, which is precisely what working event-wise was meant to keep.
    Oversampling by `K` divides that by `K^2`; 8 makes it negligible against any
    real PSF.
";

%feature("docstring") tttrlib::bitops::scan_blur_kernel "
tttrlib::scan_blur_kernel
A one-dimensional kernel for the blur a scan adds on top of the optics.

Three contributions, and the first dominates so completely that the other two
are usually a rounding error -- which is worth knowing before anyone spends
effort on them:

dwell integration The beam sweeps one pixel while the pixel counts, so the
photon's origin is uniform across it: a rectangle of width 1 pixel, sigma =
0.289 px. timing jitter The detector's arrival-time uncertainty maps to a
position through the scan speed: sigma_t / dwell pixels. At 100 ps and a 1 us
dwell that is 1e-4 px. time quantisation The macro-time clock resolution,
likewise: a rectangle of width resolution / dwell pixels.

Parameters
----------
* `dwell_seconds` :
    Pixel dwell time.
* `jitter_seconds` :
    Detector timing jitter, as a standard deviation.
* `resolution_seconds` :
    Macro-time clock resolution.
* `oversampling` :
    Samples per pixel in the returned kernel.
* `include_dwell` :
    Set false when reconstructing event-wise, where the dwell rectangle was
    never applied.
";

%feature("docstring") tttrlib::bitops::richardson_lucy_2d "
tttrlib::richardson_lucy_2d
2-D Richardson-Lucy. See the n-D overload for what the parameters mean.
";

%feature("docstring") tttrlib::bitops::richardson_lucy_3d "
tttrlib::richardson_lucy_3d
3-D Richardson-Lucy, for an axial stack.
";

%feature("docstring") tttrlib::bitops::richardson_lucy_events_2d "
tttrlib::richardson_lucy_events_2d
2-D Richardson-Lucy from a photon list. `coordinates` is `(n_events, 2)`.
";

%feature("docstring") tttrlib::bitops::scan_blur_kernel_1d "
tttrlib::scan_blur_kernel_1d
The scan blur kernel, as a 1-D array.
";

%feature("docstring") tttrlib::bitops::wiener_deconvolve_2d "
tttrlib::wiener_deconvolve_2d
2-D Wiener deconvolution.
";

%feature("docstring") tttrlib::bitops::ad_value "
tttrlib::ad_value
The value of a scalar that may or may not carry a derivative.

A templated kernel sometimes needs a quantity that is piecewise constant in its
arguments -- the integer part of a shift, an index, a branch condition. Those
must be taken from the *value*, because their derivative is zero almost
everywhere and `floor` is not differentiable at the steps anyway. `ad_value` is
how a kernel says \"the value, whichever type I was
instantiated with\" without a branch on the type.
";

%feature("docstring") tttrlib::bitops::ad_value "
tttrlib::ad_value
";

%feature("docstring") tttrlib::bitops::min "
tttrlib::min
`min`/`max` select by value and carry the winner's derivative: the subgradient
at a tie is the second argument's, which is what `a < b ? a : b` gives and what
a branch in a templated objective would give too.
";

%feature("docstring") tttrlib::bitops::min "
tttrlib::min
Global minimum element.
";

%feature("docstring") tttrlib::bitops::max "
tttrlib::max
";

%feature("docstring") tttrlib::bitops::max "
tttrlib::max
Element-wise maximum of matrix and scalar (ReLU is `max(z, 0.0)`).
";

%feature("docstring") tttrlib::bitops::max "
tttrlib::max
Global maximum element.
";

%feature("docstring") tttrlib::bitops::exp "
tttrlib::exp
d/dx exp(x) = exp(x) -- the value is the multiplier, so it is computed first.
";

%feature("docstring") tttrlib::bitops::log "
tttrlib::log
d/dx log(x) = 1/x.
";

%feature("docstring") tttrlib::bitops::tanh "
tttrlib::tanh
d/dx tanh(x) = 1 - tanh(x)^2.
";

%feature("docstring") tttrlib::bitops::sin "
tttrlib::sin
d/dx sin(x) = cos(x).
";

%feature("docstring") tttrlib::bitops::cos "
tttrlib::cos
d/dx cos(x) = -sin(x).
";

%feature("docstring") tttrlib::bitops::sqrt "
tttrlib::sqrt
d/dx sqrt(x) = 1 / (2 sqrt(x)).
";

%feature("docstring") tttrlib::bitops::pow "
tttrlib::pow
d/dx x^p = p x^(p-1), for a constant exponent.
";

%feature("docstring") tttrlib::bitops::pow "
tttrlib::pow
";

%feature("docstring") tttrlib::bitops::tsne_joint_probabilities "
tttrlib::tsne_joint_probabilities
Joint probabilities P over all pairs (exact t-SNE): the conditional affinities
at the given perplexity, symmetrised and normalised, floored at machine epsilon.
Returns the dense `n x n` matrix (zero diagonal) that scikit-learn's
`squareform(_joint_probabilities(...))` gives.
";

%feature("docstring") tttrlib::bitops::tsne_joint_probabilities_nn "
tttrlib::tsne_joint_probabilities_nn
Joint probabilities over the `min(n-1, floor(3*perplexity+1))` nearest
neighbours (Barnes-Hut t-SNE), as a sparse symmetric matrix in COO form, entries
sorted by (row, col), summing to one.
";

%feature("docstring") tttrlib::bitops::tsne_embed "
tttrlib::tsne_embed
The t-SNE embedding.

`init` (`n_samples x n_components`) starts the optimisation; pass an empty array
for the PCA initialisation. `learning_rate <= 0` means \"auto\". `method` 0 is
exact (O(n^2) per iteration), 1 is Barnes-Hut with opening angle `angle`
(n_components 2 or 3 only). Returns the embedding (`n_samples x n_components`);
`kl_divergence` is the final KL divergence and `n_iter` the index of the last
iteration run.
";

%feature("docstring") tttrlib::bitops::umap_find_ab_params "
tttrlib::umap_find_ab_params
The `a`, `b` of the low-dimensional membership 1 / (1 + a d^(2b)), fitted by
least squares to the target curve umap-learn fits (300 points on [0, 3*spread]:
one below `min_dist`, exp(-(d - min_dist)/spread) above).
";

%feature("docstring") tttrlib::bitops::umap_fuzzy_graph "
tttrlib::umap_fuzzy_graph
The fuzzy simplicial set (the symmetric UMAP graph) over the exact `n_neighbors`
nearest neighbours, as COO entries sorted by (row, col). `set_op_mix_ratio` 1 is
the fuzzy union, 0 the intersection.
";

%feature("docstring") tttrlib::bitops::umap_spectral_layout "
tttrlib::umap_spectral_layout
UMAP's spectral initialisation of a graph (COO, both directions): the
eigenvectors 2..n_components+1 of its normalised Laplacian, as umap-learn's
`spectral_layout`, by thick-restart Lanczos. Throws when the solve does not
converge (a disconnected or degenerate graph); `umap_embed` then falls back to a
random start, as umap-learn does.
";

%feature("docstring") tttrlib::bitops::umap_embed "
tttrlib::umap_embed
The UMAP embedding.

`init` (`n_samples x n_components`) starts the optimisation; pass an empty array
for the spectral initialisation. `n_epochs <= 0` means 500 up to 10000 points
and 200 above; `a <= 0` or `b <= 0` fits both from `min_dist` and `spread`.
`seed` drives the initial jitter and the negative sampling. Returns the
embedding (`n_samples x n_components`).
";

%feature("docstring") tttrlib::bitops::embedding_trustworthiness "
tttrlib::embedding_trustworthiness
Trustworthiness (Venna & Kaski 2001), as scikit-learn's
`manifold.trustworthiness`: how far the `n_neighbors` nearest neighbours in the
embedding are from being neighbours in the data. 1 is perfect.
";

%feature("docstring") tttrlib::bitops::hierarchy_linkage "
tttrlib::hierarchy_linkage
Linkage methods by scipy's codes: 0 single, 1 complete, 2 average, 5 ward, 6
weighted. (3 centroid and 4 median are not implemented.)
";

%feature("docstring") tttrlib::bitops::hierarchy_inconsistent "
tttrlib::hierarchy_inconsistent
Inconsistency statistics `(n - 1) x 4` of a linkage matrix, `depth` levels deep.
";

%feature("docstring") tttrlib::bitops::hierarchy_fcluster "
tttrlib::hierarchy_fcluster
Flat cluster numbers (1-based) for each of the `n` observations. `criterion`:
\"distance\", \"maxclust\", \"inconsistent\", \"monocrit\",
\"maxclust_monocrit\". `R` (inconsistent) and `monocrit` may be empty when the
criterion does not use them; an empty `R` for \"inconsistent\" is computed with
`depth`.
";

%feature("docstring") tttrlib::bitops::hierarchy_linkage_flat "
tttrlib::hierarchy_linkage_flat
`hierarchy_linkage` over a condensed matrix; malloc'd `(n-1)*4` result.
";

%feature("docstring") tttrlib::bitops::hierarchy_inconsistent_flat "
tttrlib::hierarchy_inconsistent_flat
`hierarchy_inconsistent`; malloc'd `(n-1)*4` result.
";

%feature("docstring") tttrlib::bitops::hierarchy_fcluster_flat "
tttrlib::hierarchy_fcluster_flat
`hierarchy_fcluster`; `R`/`monocrit` may be empty arrays.
";

%feature("docstring") tttrlib::bitops::hmm_logsumexp "
tttrlib::hmm_logsumexp
log(sum(exp(v))) computed without overflow; -inf in, -inf out.

Exposed because it is the one place the -inf convention is decided, so it is the
one place a test can pin it.
";

%feature("docstring") tttrlib::bitops::hmm_forward_log "
tttrlib::hmm_forward_log
Fill the log forward lattice and return the log-likelihood.

`fwd[t*K + i]` is log P(x_1..x_t, z_t = i). The return is log P(x_1..x_T) =
logsumexp over the last row.

Parameters
----------
* `log_startprob` :
    [K]
* `log_transmat` :
    [K*K], row i to column j
* `log_frameprob` :
    [T*K]
* `fwd` :
    [T*K], written
";

%feature("docstring") tttrlib::bitops::hmm_backward_log "
tttrlib::hmm_backward_log
Fill the log backward lattice.

`bwd[t*K + i]` is log P(x_{t+1}..x_T | z_t = i). The E-step does not call this
-- `hmm_backward_posteriors_xi` folds the same recursion into one sweep and
keeps two rows alive instead of the whole lattice. It exists so the fused sweep
can be checked against the textbook arrangement.
";

%feature("docstring") tttrlib::bitops::hmm_backward_posteriors_xi "
tttrlib::hmm_backward_posteriors_xi
One backward sweep: state posteriors, and expected transition counts.

The backward lattice, the posteriors and the transition counts all need the same
quantity log a_ij + log b_j(x_{t+1}) + beta_{t+1}(j). Computing and
exponentiating it once -- rather than three passes over the lattice -- is what
makes this E-step cheaper than the textbook arrangement.

`xi_sum` is **accumulated into**, not overwritten: a fit sums the expected
counts over sequences. Zero it yourself before the first sequence.

A frame no state can explain gets a *uniform* posterior. Normalising its -inf
entries would otherwise produce nan, and a dead state must stay dead rather than
become undefined.

Parameters
----------
* `fwd` :
    [T*K] from hmm_forward_log
* `log_prob` :
    its return value
* `posteriors` :
    [T*K], written
* `xi_sum` :
    [K*K], accumulated
";

%feature("docstring") tttrlib::bitops::hmm_viterbi_log "
tttrlib::hmm_viterbi_log
Most probable state path, and its log-probability.

Ties go to the lowest state index, which is what a strict `>` comparison against
a running best gives. That is a contract, not an accident: a caller comparing
against another implementation sees a different path otherwise.
";

%feature("docstring") tttrlib::bitops::hmm_estep_log "
tttrlib::hmm_estep_log
A whole E-step over concatenated sequences, in one call.

Runs forward and the fused backward sweep for each sequence in `log_frameprob`,
whose rows are the sequences laid end to end in the order `lengths` gives.
Returns the summed log-likelihood; if `log_prob_per_seq` is non-null it also
receives the per-sequence values.

`lengths` may be null or empty, which means one sequence of `n_samples`; an
empty `log_prob_per_seq` means the per-sequence values are not wanted. A zero-
length array is how a binding whose array typemap cannot pass a null pointer
says either of those.

This is the entry point a fit should use. Calling forward and backward
separately per sequence from Python is correct but pays the call overhead once
per sequence for no reason.
";

%feature("docstring") tttrlib::bitops::jitter_coordinates "
tttrlib::jitter_coordinates
Dither quantised coordinates in place, uniformly across their bins.

Parameters
----------
* `coordinates` :
    `(n_events, rank)` row-major, in bin units. Modified.
* `n_events` :
    Number of photons.
* `rank` :
    Coordinates per photon.
* `widths` :
    Bin width per axis, in the same units. A width of zero leaves that axis
    alone, which is how an axis that is already continuous -- a macro time, say
    -- is passed through untouched beside one that is not.
* `seed` :
    Zero takes the library master seed, so `TTTR_RNG_SEED` governs. Any other
    value is an independent stream.
";

%feature("docstring") tttrlib::bitops::events_from_counts "
tttrlib::events_from_counts
Photons from a histogram: one coordinate per count, dithered in its bin.

The inverse of binning, as far as an inverse exists. It cannot recover where in
the bin each photon actually was -- that was destroyed -- but it restores the
*distribution*, which is what an algorithm downstream is estimating. Use it to
run the photon form of an algorithm on data that reached you already binned, and
to check the two forms against each other.

Counts are rounded to the nearest non-negative integer; a fractional histogram
is not a photon count and silently truncating it would hide that.

Parameters
----------
* `counts` :
    Histogram, row-major, shape `shape`.
* `shape` :
    Extent per axis, slowest-varying first.
* `seed` :
    Zero takes the library master seed.

Returns
-------
`(total_counts, rank)` row-major coordinates in bin units, each within +-0.5 of
its bin's index.
";

%feature("docstring") tttrlib::bitops::counts_from_events "
tttrlib::counts_from_events
Bin photons back onto a grid -- the other direction, for comparison.

Parameters
----------
* `coordinates` :
    `(n_events, rank)` in grid units.
* `shape` :
    Grid extent per axis. Photons outside are dropped.
";

%feature("docstring") tttrlib::bitops::jitter_coordinates_2d "
tttrlib::jitter_coordinates_2d
Dither `(n_events, rank)` coordinates, returning a new array.
";

%feature("docstring") tttrlib::bitops::events_from_counts_2d "
tttrlib::events_from_counts_2d
Photons from a 2-D histogram, as `(total_counts, 2)`.
";

%feature("docstring") tttrlib::bitops::counts_from_events_2d "
tttrlib::counts_from_events_2d
Bin `(n_events, 2)` photons onto a grid.
";

%feature("docstring") tttrlib::bitops::kalman_filter "
tttrlib::kalman_filter
Run the Kalman filter recursion over an entire count-rate trace.

A faithful port of ChiSurf's `_kalman_filter_loop`, including the part that
looks like a quirk: for a two-channel trace the innovation covariance is
inverted with the closed-form `_inv2x2` (which rescues a zero determinant by
nudging it to 1e-300), and only channels beyond two fall back to the general
inverse. Keeping the branch means a two-channel fit agrees with the reference
digit for digit, and two channels are the single-molecule bulk of the use.

Parameters
----------
* `y` :
    (T x dim) measured count rates, in counts per second: raw bin counts divided
    by the bin width.
* `T` :
    number of time bins.
* `dim` :
    state dimension; must be at least 1.
* `x0` :
    (dim) initial state estimate, usually one count rate.
* `n_x0` :
    length of x0; must equal dim.
* `P0` :
    (dim x dim) initial state covariance.
* `n_P1`, `n_P2` :
    extent of P0; each must equal dim.
* `Q` :
    (dim x dim) process-noise covariance, q * I in practice.
* `n_Q1`, `n_Q2` :
    extent of Q; each must equal dim.
* `dt` :
    bin width in seconds; the Poisson measurement variance is rate * r_scale /
    dt.
* `r_scale` :
    measurement-noise scale on the Poisson variance.
* `out_x_filt` :
    (T x dim) filtered state per bin, allocated here.
* `out_P_filt` :
    (T x dim x dim) filtered covariance per bin, allocated here.
* `out_D` :
    (T) Mahalanobis distance of the innovation per bin, allocated here. A burst
    is a run of bins where this exceeds a caller-chosen threshold.
";

%feature("docstring") tttrlib::bitops::kmeans "
tttrlib::kmeans
The whole k-means fit: n_init restarts of greedy k-means++ seeding followed by
Lloyd sweeps; the lowest-inertia restart wins.

A faithful port, including the parts that look like quirks:

*   Seeding is the *greedy* k-means++ variant: several candidates are drawn per
    centre (2 + floor(ln(n_clusters)) of them, from the uniforms array) and the
    one that lowers the total squared distance most is kept.
*   An emptied cluster is re-seeded on the worst-explained sample, and that
    sample is excluded from the next re-seed -- otherwise two empty clusters
    land on the same point.
*   Inertia is re-measured with a final assignment pass after convergence,
    because the sweep accumulates it against the centres the sweep *started*
    with; returning that value would rank restarts on a stale number.
*   `n_samples <= n_clusters` is degenerate-but-defined: the centres are the
    data itself padded by repeats of the mean, exactly as the reference.

Parameters
----------
* `data` :
    row-major (n_samples x n_features) table.
* `n_clusters` :
    number of centres; must be at least 1.
* `uniforms` :
    the caller's random stream, one flat array. Must hold exactly n_init *
    n_clusters * (2 + floor(ln(n_clusters))) values in [0, 1); consumed in
    order, restart by restart. Rejected otherwise, with the required length in
    the error -- a wrong-length stream is a caller bug, not a degraded fit.
* `n_init` :
    restarts; the lowest-inertia restart wins.
* `max_iter` :
    Lloyd sweeps per restart.
* `tol` :
    centre-shift (Frobenius) convergence threshold.
* `out_centers` :
    (*out_n1 x n_features) winning centres, allocated here.
* `out_labels` :
    (*out_n2) winning closest-centre index per sample.
* `out_stats` :
    2 doubles: [inertia of the returned assignment, sweeps the winning restart
    performed].
";

%feature("docstring") tttrlib::bitops::linear_sum_assignment "
tttrlib::linear_sum_assignment
Solve the assignment for the row-major `n_rows x n_cols` `cost` matrix. Returns
the matched pairs as `rows` (ascending) and `cols`, of length `min(n_rows,
n_cols)`. `+inf` marks a forbidden pair. Throws `std::invalid_argument` on NaN
or `-inf` entries and when no finite assignment exists.
";

%feature("docstring") tttrlib::bitops::lsap_solve "
tttrlib::lsap_solve
Binding facade: rows and columns concatenated, `2 * min(n_rows, n_cols)` entries
in a malloc'd buffer.
";

%feature("docstring") tttrlib::bitops::simd_dot "
tttrlib::simd_dot
SIMD dot product of two contiguous arrays.
";

%feature("docstring") tttrlib::bitops::simd_axpy "
tttrlib::simd_axpy
SIMD SAXPY: `y[0:n] += alpha * x[0:n]`.
";

%feature("docstring") tttrlib::bitops::simd_scale "
tttrlib::simd_scale
SIMD element-wise scale: `y[0:n] *= alpha`.
";

%feature("docstring") tttrlib::bitops::simd_add "
tttrlib::simd_add
SIMD element-wise add: `acc[0:n] += b[0:n]`.
";

%feature("docstring") tttrlib::bitops::zeros "
tttrlib::zeros
";

%feature("docstring") tttrlib::bitops::ones "
tttrlib::ones
";

%feature("docstring") tttrlib::bitops::TTTRLIB_MAT_ELEM_FN "
tttrlib::TTTRLIB_MAT_ELEM_FN
";

%feature("docstring") tttrlib::bitops::clamp "
tttrlib::clamp
Element-wise clamp to [lo, hi].
";

%feature("docstring") tttrlib::bitops::accu "
tttrlib::accu
Sum of all elements.
";

%feature("docstring") tttrlib::bitops::sum "
tttrlib::sum
Column-wise sum (dim 0 → 1 x n_cols) or row-wise sum (dim 1 → n_rows x 1).
";

%feature("docstring") tttrlib::bitops::mean "
tttrlib::mean
Column-wise mean (dim 0) or row-wise mean (dim 1).
";

%feature("docstring") tttrlib::bitops::row_normalize "
tttrlib::row_normalize
Rescale every row of an (rows × cols) row-major buffer to sum to 1. Zero rows
become uniform. Used by HMM propagator normalisation.
";

%feature("docstring") tttrlib::bitops::row_normalize "
tttrlib::row_normalize
";

%feature("docstring") tttrlib::bitops::mat_inverse_inplace "
tttrlib::mat_inverse_inplace
Gauss-Jordan matrix inverse of an n×n row-major buffer `a`, in place. `scratch`
must point at n*n writable doubles; its contents are ignored on entry and
undefined on exit. Returns false if the matrix is singular. Allocation-free so
callers in a per-bin/per-photon loop (Kalman burst search) can hoist the buffer
out.
";

%feature("docstring") tttrlib::bitops::mat_inverse_inplace "
tttrlib::mat_inverse_inplace
Allocating convenience overload of the above.
";

%feature("docstring") tttrlib::bitops::mat_solve "
tttrlib::mat_solve
Solve A x = b for a general square matrix A (n x n row-major) via Gaussian
elimination with partial pivoting — the Eigen PartialPivLU::solve equivalent. A
is destroyed; b is overwritten with the solution. Returns false if A is
(numerically) singular.
";

%feature("docstring") tttrlib::bitops::mat_lstsq_minnorm "
tttrlib::mat_lstsq_minnorm
Minimum-norm least-squares solve A x = b via one-sided Jacobi SVD — the Eigen
JacobiSVD::solve equivalent. A is m x n row-major, destroyed. b (length m) is
overwritten with the solution (length n).

`rcond` is *relative*: a direction is dropped when its singular value falls
below `rcond * sigma_max`, the way numpy's `lstsq` and LAPACK's `gelsd` define
it. An absolute cutoff is not a rank test — it deletes every direction of a
uniformly small matrix and keeps the null space of a large one, so the min-norm
solution it returns is neither minimum-norm nor a solution.

The working copy is column-major: one-sided Jacobi only ever touches whole
columns, which are strided in the row-major input and contiguous here, so every
rotation and inner product runs on contiguous memory. Column norms are carried
through each rotation by their closed form instead of being recomputed, which
removes two of the three length-m passes per index pair.
";

%feature("docstring") tttrlib::bitops::mat_power "
tttrlib::mat_power
Matrix power by binary exponentiation: out = a^power (n×n row-major). Uses
mat_detail::gemm_nn for the multiply so it gets SIMD for free.
";

%feature("docstring") tttrlib::bitops::nelder_mead "
tttrlib::nelder_mead
Minimise f(x) using Nelder-Mead simplex.

Parameters
----------
* `f` :
    Objective function (returns double, takes vector<double>)
* `x0` :
    Initial guess (n-dimensional)
* `lb` :
    Lower bounds (size n). Use -inf for unconstrained.
* `ub` :
    Upper bounds (size n). Use +inf for unconstrained.
* `init_step` :
    Initial simplex edge length per dimension
* `max_iter` :
    Maximum iterations (default 2000)
* `tol_x` :
    Convergence: simplex size below this (default 1e-3)
* `tol_f` :
    Convergence: function range below this (default 1e-6)

Returns
-------
NelderMeadResult with best vertex and status
";

%feature("docstring") tttrlib::bitops::nnls "
tttrlib::nnls
Solve min ||Ax - b||_2, subject to x >= 0, exactly (Lawson-Hanson).

Parameters
----------
* `A` :
    m x n design matrix, row-major.
* `b` :
    length-m target.
* `m`, `n` :
    matrix dimensions.
* `max_iter` :
    outer-loop iteration cap (default 3n, matching scipy).
* `tol` :
    dual-feasibility tolerance on the passive-set gradient (Lawson & Hanson's
    `w_j <= tol` stopping test).

Returns
-------
x, length n, x >= 0.
";

%feature("docstring") tttrlib::bitops::poisson_score "
tttrlib::poisson_score
grad = J w (y/m - 1)`and`A = J' W J` for a Poisson likelihood.

For `log L = sum_b w_b [ y_b log m_b - m_b ]` with `m = m(theta)`, the gradient
is J w (y/m - 1)`and the two standard curvature matrices differ only in`W`: the
EXPECTED information puts`w/m`there and the OBSERVED one `w y / m^2`. They agree
in expectation because`E[y] = m`, and the choice between them is Fisher scoring
against Newton-Raphson (McCullagh & Nelder, *Generalized Linear Models*, 2nd
ed., 2.5).

**Neither is an approximation to the objective.** The mode is where the gradient
vanishes either way; the choice only changes how fast the iteration walks there,
and which one is faster depends on how far from the mode you are. Both drop the
term `(y/m - 1) d2m/dtheta2`, which is what an exact Newton step would restore
-- and near the mode that term is small and random-signed, which is why scoring
converges at all.

`w` is a per-bin weight, typically a 0/1 mask restricting the likelihood to part
of a histogram. Pass null for all ones.

Parameters
----------
* `J` :
    `(n_bin, n_par)` row-major, `dm/dtheta`
* `grad` :
    `n_par` out
* `A` :
    `n_par x n_par` row-major out, the information matrix
";

%feature("docstring") tttrlib::bitops::poisson_score_blocks "
tttrlib::poisson_score_blocks
`poisson_score` for a Jacobian whose rows come in blocks, each non-zero only on
its own columns.

A model of several histograms often has rows that depend on a subset of the
parameters each: a donor-only histogram does not see the distance distribution,
a reference dye not the donor spectrum. Rows `[k * block_bins, (k + 1) *
block_bins)` are then accumulated on `block_columns[k]` only (sorted, unique),
which is where the work is: on the CBM56 global fit (136 parameters, 6 x 488
bins) half of J W J`. The arithmetic per entry
is`poisson_score`'s;`grad`and`A`are the same up to rounding.`parallel_for(n,
body)`runs`body(k)` for the blocks; pass a serial loop, or a pool.
";

%feature("docstring") tttrlib::bitops::poisson_deviance "
tttrlib::poisson_deviance
Poisson deviance, `2 sum [ m - y + y log(y/m) ]`.

**Why not chi-square.** For counting data the natural goodness-of-fit statistic
is the likelihood-ratio one, and dividing by an estimated variance is a Gaussian
approximation that fails where it matters -- in the tail, where the counts are
few and the long lifetimes live. Weighting by the OBSERVED counts (`sigma =
sqrt(y)`, Neyman) biases the fit low there; weighting by the model (Pearson)
does not, but is not the likelihood. The deviance is the likelihood ratio
against a model that fits every bin exactly, so it needs no weights at all, and
it is what \"chi-square\" should mean for photon counting.

A bin with `y = 0` contributes `2m`, which is the limit of `y log(y/m)` as `y ->
0` and not a special case to be skipped.
";

%feature("docstring") tttrlib::bitops::deviance_residuals "
tttrlib::deviance_residuals
Signed square roots of the per-bin deviance -- residuals whose sum of squares IS
the deviance, unlike `(y - m)/sqrt(y)`.
";

%feature("docstring") tttrlib::bitops::zmatmul "
tttrlib::zmatmul
C = A * B (all n*n, row-major complex)
";

%feature("docstring") tttrlib::bitops::zmatvec "
tttrlib::zmatvec
y = A * x (A is n*n row-major complex, x and y are length-n complex)
";

%feature("docstring") tttrlib::bitops::zinv "
tttrlib::zinv
inv = A^{-1} via LU decomposition with partial pivoting (complex). Returns false
if the matrix is (numerically) singular.
";

%feature("docstring") tttrlib::bitops::qr_eigendecompose "
tttrlib::qr_eigendecompose
Full eigendecomposition of a real non-symmetric matrix.

Parameters
----------
* `A_real` :
    Row-major n*n real matrix (copied internally, not modified)
* `n` :
    Matrix dimension
* `evals` :
    Output: n complex eigenvalues
* `evecs` :
    Output: n*n complex eigenvectors (column j = eigenvector j)
* `inv` :
    Output: n*n inverse of eigenvector matrix

Returns
-------
true on success, false if eigenvector matrix is too ill-conditioned
";

%feature("docstring") tttrlib::bitops::global_rng_seed "
tttrlib::global_rng_seed
The global master seed, read from TTTR_RNG_SEED.

*   If TTTR_RNG_SEED is set and non-zero, that value is used (reproducible).
*   If TTTR_RNG_SEED is \"0\" (or unset and TTTR_RNG_DETERMINISTIC is off), a
    non-deterministic seed is derived from the clock.
*   Default (no env vars): a fixed seed (20260731) for reproducible defaults.

Returns
-------
The master seed for the global RNG.
";

%feature("docstring") tttrlib::bitops::global_rng "
tttrlib::global_rng
The global RNG instance, seeded from TTTR_RNG_SEED on first use.

Use for any code that wants \"just give me random numbers\" without managing its
own generator. For deterministic parallel sampling, use
Random::deterministic(seed, index) instead — the global instance is a mutable
sequential stream and is not safe to share across threads.

Returns
-------
Reference to the process-wide Random instance.
";

%feature("docstring") tttrlib::bitops::weighted_choice "
tttrlib::weighted_choice
Draw indices in proportion to a weight vector.

Index `i` is returned with probability `weights[i] / sum(weights)`. The weights
need not be normalised and need not sum to one.

Parameters
----------
* `weights` :
    Non-negative weights, one per selectable index.
* `n_weights` :
    Number of weights.
* `out` :
    Output buffer, filled with `n_out` indices.
* `n_out` :
    Number of draws.

Implementation is the running-total plus binary search: the cumulative sum is
built once, and each draw is a `lower_bound` rather than a scan from the start,
which is what makes drawing many samples from a long weight vector affordable.

A degenerate weight vector (empty, or summing to zero) yields index 0 for every
draw. That is deliberate: it keeps the output in range for a caller that built
its weights from data that happened to be all zero, rather than returning an
index that would then be used to subscript something.
";

%feature("docstring") tttrlib::bitops::sample_from_cdf "
tttrlib::sample_from_cdf
Sample an axis by inverting a tabulated cumulative distribution.

For each draw `r` uniform on [0, 1), the returned value is `axis[i]` for the
first `i` with `cdf[i] >= r`.

Parameters
----------
* `axis` :
    Values to return, one per CDF entry; must be ascending if the samples are to
    be ordered meaningfully.
* `n_axis` :
    Number of axis points.
* `cdf` :
    Non-decreasing cumulative distribution.
* `n_cdf` :
    Number of CDF points; must equal `n_axis`.
* `out` :
    Output buffer, filled with `n_out` samples.
* `n_out` :
    Number of draws.
* `normalize` :
    Divide the CDF by its last entry before sampling.
**The** **CDF** **is** **never** **modified**. `normalize` scales a working
copy; scaling the caller's array in place is the bug this signature exists to
prevent, because it makes a second draw from the same table sample a *different*
distribution and nothing about the call site says so.

A draw above the last CDF entry -- reachable when `normalize` is false and the
table does not reach one -- yields `0.0` rather than the last axis point, which
is what an inverse-CDF scan that simply finds no match does.
";

%feature("docstring") tttrlib::bitops::kdtree_query "
tttrlib::kdtree_query
k nearest neighbours of each query row: `n_points * k` indices and Euclidean
distances, each row ascending in (distance, index). Rows past the tree's size
are padded with index `n_samples` and distance `inf`, as scipy pads them.
";

%feature("docstring") tttrlib::bitops::kdtree_query_ball_point "
tttrlib::kdtree_query_ball_point
Neighbours within `r` of each query row in CSR form: `offsets` has `n_points +
1` entries, the hits of row q are `index[offsets[q]:offsets[q+1]]`, sorted
ascending.
";

%feature("docstring") tttrlib::bitops::kdtree_query_pairs "
tttrlib::kdtree_query_pairs
All pairs `i < j` within `r`, flat `[i0, j0, i1, j1, ...]`, sorted.
";

%feature("docstring") tttrlib::bitops::watershed "
tttrlib::watershed
Flood `image` from `markers`, assigning every pixel a basin label.

A faithful port of `skimage.segmentation.watershed` for a 2D image and a scalar
connectivity, including the quirks that determine which of two equally-cheap
flood paths claims a plateau: the priority queue is ordered on `(image value,
entry age)`, markers enter at their own image value (skimage >= 0.25.1), and
labels are assigned at push time (the plain, non-compact, no-line watershed).
`mask` pixels that are zero are never flooded and keep label 0, and any marker
outside the mask is dropped rather than left as an orphan label.

Parameters
----------
* `image` :
    (rows x cols) float64 landscape to flood; low is early.
* `n_rows`, `n_cols` :
    extent of image, markers and mask.
* `markers` :
    (rows x cols) int64 label image; nonzero entries are the seeds, 0 means
    \"not a marker\".
* `mask` :
    (rows x cols) uint8, 0/1; only 1 pixels are flooded.
* `connectivity` :
    1 (faces) or 2 (faces and edges), matching
    `scipy.ndimage.generate_binary_structure(2, connectivity)`.
* `out_labels` :
    (rows x cols) int64 labels, allocated here. Values are the marker values
    that each basin grew from.

Exceptions
----------
* `std::invalid_argument` :
    if the shapes disagree, connectivity is out of range, or any input is null.
";

%feature("docstring") tttrlib::bitops::marching_squares "
tttrlib::marching_squares
Iso-level contour segments through a 2D image, by marching squares.

A faithful port of `skimage.measure._get_contour_segments`, which is the level
0.25.0 upstream runs before assembling a polygon. Each 2x2 block is classified
by which corners lie above `level` with bits `ul=1, ur=2, ll=4, lr=8`; blocks
with any NaN corner are skipped; `vertex_connect_high` resolves the two diagonal
(ambiguous) cases 6 and 9 exactly as skimage does. Endpoints are placed by
linear interpolation along the block's edges.

The segments come out in raster order -- upper-left block first, row-major over
the grid -- and that order is part of the contract, because the caller assembles
them into contours by chaining endpoints and skimage's deterministic assembly
depends on it. Each segment is four doubles `[r0, c0, r1, c1]`, one endpoint
pair.

Parameters
----------
* `image` :
    (rows x cols) float64.
* `n_rows`, `n_cols` :
    extent of image.
* `level` :
    the iso value to trace.
* `vertex_connect_high` :
    nonzero: the high-value corners are the connected set at a saddle; zero: the
    low ones.
* `out_segments` :
    (n x 4) float64 segments, allocated here.
* `out_n_segments`, `out_n_cols` :
    extent of the result; out_n_cols is 4.

Exceptions
----------
* `std::invalid_argument` :
    if image is null or smaller than 2x2.
";

%feature("docstring") tttrlib::bitops::sim_vlog "
tttrlib::sim_vlog
Branch-free vector natural logarithm for x in (0, 2], ~1e-7 relative.

Splits `x = 1.m * 2^e` by exponent extraction and evaluates a minimax polynomial
on the mantissa. No table and no branch, which is what lets Box-Muller stay in
vector registers.
";

%feature("docstring") tttrlib::bitops::sim_vsincos "
tttrlib::sim_vsincos
Branch-free vector sine and cosine, argument reduced from [0, 2*pi) to [-pi,
pi).
";

%feature("docstring") tttrlib::bitops::sim_normalv_boxmuller "
tttrlib::sim_normalv_boxmuller
Two vectors of standard normals by Box-Muller, entirely in registers.

`z0 = sqrt(-2 ln u1) * cos(2*pi*u2)`, `z1 = sqrt(-2 ln u1) * sin(2*pi*u2)`,
using the branch-free vector log and sincos above. Both outputs come from one
pair of uniform draws, and nothing about it diverges per lane.
";

%feature("docstring") tttrlib::bitops::sim_normalv "
tttrlib::sim_normalv
`kSimdLanes` standard normals into `out`.

Box-Muller, because it is the transform that suits a vector unit: exact (no
truncated tail, so no scalar fix-up), table-free (nothing to gather) and
entirely branch-free. It yields two vectors per call and the unused one is
carried to the next call rather than discarded -- that waste was a quarter of
the transform work.

The obvious alternative, a rational approximation of the normal quantile, is a
trap here. Its central branch covers only |z| < 1.97, so 4.85 % of lanes fall
outside it. Patching those scalar costs more than the vectorisation saves
(measured 0.71x against scalar), and *not* patching them truncates the
distribution at |z| = 3.22 while mean, variance and a KS test all stay clean.
Box-Muller has neither problem and measures 1.01-1.05x.
";

%feature("docstring") tttrlib::bitops::sim_simd_backend "
tttrlib::sim_simd_backend
Which vector backend this build uses: \"neon\", \"avx2\", \"sse2\" or
\"scalar\".
";

%feature("docstring") tttrlib::bitops::sim_simd_lanes "
tttrlib::sim_simd_lanes
Lanes advanced per vector step.
";

%feature("docstring") tttrlib::bitops::sim_ziggurat_tables "
tttrlib::sim_ziggurat_tables
";

%feature("docstring") tttrlib::bitops::sim_randn "
tttrlib::sim_randn
Draw one standard normal from `rng` via the ziggurat method.
";

%feature("docstring") tttrlib::bitops::burst_confidence "
tttrlib::burst_confidence
Per-burst significance over the locally measured background.

Parameters
----------
* `macro_times` :
    sorted photon macro times, in ticks.
* `bursts` :
    interleaved `[start0, stop0, ...]` **inclusive** photon indices, as every
    `TTTR::burst_search*` returns.
* `macro_time_resolution` :
    seconds per macro-time tick.
* `background_window` :
    seconds of context around each burst used to measure the background. Must be
    several times a burst duration; the photons inside the burst itself are
    excluded from the estimate.
* `mode` :
    which statistic to apply. Li & Ma by default, because the background here is
    always measured rather than known.

Returns
-------
one value per burst (half the length of *bursts*), in sigma.
";

%feature("docstring") tttrlib::bitops::bayesian_blocks_events "
tttrlib::bayesian_blocks_events
Optimal piecewise-constant segmentation of one contiguous photon block.

The Bayesian Blocks dynamic program, Scargle 2013 §2.5 in its event-data
(\"Voronoi cell\") form. Each photon owns a cell bounded by the midpoints to its
neighbours; a block spanning cells $i..R$ holds $N_k$ photons over a duration
$T_k$ and contributes the log-likelihood of a constant rate, maximised over that
rate:

\\[ \\mathrm{fitness}(N_k, T_k) = N_k\\,(\\ln N_k - \\ln T_k) \\]

The DP adds one cell at a time, storing the best partition of every prefix, so
the exact global optimum over the $2^{N}$ possible partitions is reached in
$O(N^2)$ — the property that makes the method usable at all.

Parameters
----------
* `t` :
    sorted macro times, in ticks.
* `n` :
    number of photons.
* `tick_seconds` :
    seconds per macro-time tick.
* `ncp_prior` :
    change-point prior, $-\\ln\\gamma$; larger values penalise additional
    blocks. See ncp_prior_from_p0().

Returns
-------
indices into *t* of the block boundaries, always beginning with 0 and ending
with *n*, so block `j` is the half-open range `[cp[j], cp[j+1])`. (Half-open
*here*, inside the algorithm; the burst search converts to the library-wide
inclusive convention on the way out.)
";

%feature("docstring") tttrlib::bitops::ncp_prior_from_p0 "
tttrlib::ncp_prior_from_p0
Change-point prior calibrated against a false-alarm probability.

Scargle 2013 eq. 21: $\\mathrm{ncp\\_prior} = 4 -
\\ln\\left(73.53\\,p_0\\,N^{-0.478}\\right)$, an empirical fit that makes `p0`
behave as the per-block false-positive rate.
";

%feature("docstring") tttrlib::bitops::burst_search_bayesian_blocks "
tttrlib::burst_search_bayesian_blocks
Run the two-stage Bayesian Blocks burst search on a macro-time array.

Parameters
----------
* `macro_times` :
    sorted photon macro times, in macro-time ticks.
* `macro_time_resolution` :
    seconds per macro-time tick.
* `settings` :
    see BayesianBlocksBurstSettings.
* `n_regions_force_split` :
    optional out-parameter reporting how many regions hit `max_region_photons`
    and had to be split. A nonzero value means the cost bound was binding and
    boundaries in those regions are less trustworthy — worth surfacing rather
    than swallowing.

Returns
-------
interleaved `[start0, stop0, start1, stop1, ...]` **inclusive** photon indices,
sorted by start and non-overlapping — the same layout the other
`TTTR::burst_search*` methods return.
";

%feature("docstring") tttrlib::bitops::burst_search_bocpd "
tttrlib::burst_search_bocpd
Run the BOCPD burst search on a macro-time array.

Parameters
----------
* `macro_times` :
    sorted photon macro times, in macro-time ticks.
* `routing_channels` :
    per-photon routing channel; empty pools all photons into a single rate, as
    does `per_channel` = false.
* `macro_time_resolution` :
    seconds per macro-time tick.
* `settings` :
    see BocpdBurstSettings.

Returns
-------
interleaved `[start0, stop0, ...]` **inclusive** photon indices, sorted and non-
overlapping — the layout every `TTTR::burst_search*` returns.
";

%feature("docstring") tttrlib::bitops::register_burst_search "
tttrlib::register_burst_search
Make a burst search reachable by name.

Returns
-------
false if the name is empty, the function is empty, or the name is already
registered. A duplicate is rejected rather than replaced: which of two searches
answers to one name should not depend on which translation unit initialised
first.
";

%feature("docstring") tttrlib::bitops::register_burst_search "
tttrlib::register_burst_search
Declare a burst search once: what it is, and the function that runs it.

The name-only overload above registers dispatch and nothing else, so a search
registered through it runs but is invisible to the registry — which is how the
built-ins came to be described in one file and dispatched from another, and how
two of them ended up advertising a `method` the dispatcher had never heard of.

This overload takes both. `desc.operation_type` is the dispatch name, so the two
cannot disagree; `desc.capability` is forced to `burst_search`.

Returns
-------
false if the descriptor is unusable or either registration is a duplicate.
Registration is all-or-nothing: a search that is described but not dispatchable
is exactly the failure this replaces.
";

%feature("docstring") tttrlib::bitops::find_burst_search "
tttrlib::find_burst_search
The registered search, or null. Registers the built-ins on first call, and falls
back to the plugin host — a search a plugin contributed is reachable by name
through `TTTR::burst_search` like any other, which is what the registry
requires. A plugin's search is memoised into the table on first lookup.
";

%feature("docstring") tttrlib::bitops::burst_search_dispatch_names "
tttrlib::burst_search_dispatch_names
Every registered name, in registration order.
";

%feature("docstring") tttrlib::bitops::register_builtin_burst_searches "
tttrlib::register_builtin_burst_searches
Register the searches compiled into this library. Explicit rather than a static
initialiser, which a static-archive link drops — the same lesson as
`DecayFitModelRegistration.h`. Idempotent.

Defined in `BurstSearchRegistry.cpp`, beside the descriptions, because that is
where each search now declares itself.
";

%feature("docstring") tttrlib::bitops::register_burst_operations "
tttrlib::register_burst_operations
Register the burst module's pipeline-operation registry entries
(`burst_selection`, `bva`, `kde_cde`, `burst_fusion`) -- each declared next to
the code that performs it. Idempotent.
";

%feature("docstring") tttrlib::bitops::burst_search_kalman "
tttrlib::burst_search_kalman
Run the Kalman burst search on a macro-time array.

Parameters
----------
* `macro_times` :
    sorted photon macro times, in macro-time ticks.
* `routing_channels` :
    per-photon routing channel; empty pools all photons into a single rate, as
    does `per_channel = false`.
* `macro_time_resolution` :
    seconds per macro-time tick.
* `settings` :
    see KalmanBurstSettings.

Returns
-------
interleaved `[start0, stop0, ...]` **inclusive** photon indices, sorted and non-
overlapping — the layout every `TTTR::burst_search*` returns.
";

%feature("docstring") tttrlib::bitops::burst_search_maxtree "
tttrlib::burst_search_maxtree
Run the max-tree burst search on a macro-time array.

Parameters
----------
* `macro_times` :
    sorted photon macro times, in macro-time ticks.
* `macro_time_resolution` :
    seconds per macro-time tick.
* `settings` :
    see MaxTreeBurstSettings.

Returns
-------
interleaved `[start0, stop0, start1, stop1, ...]` **inclusive** photon indices,
sorted by start and non-overlapping — the same layout the other
`TTTR::burst_search*` methods return.
";

%feature("docstring") tttrlib::bitops::build_max_tree_1d "
tttrlib::build_max_tree_1d
Build the 1D max-tree of a quantized signal (monotonic-stack sweep).

Exposed so the tree itself can be inspected or filtered by other attributes;
`burst_search_maxtree` is a particular attribute filter over this structure.

Parameters
----------
* `levels` :
    quantized signal, values >= 0.

Returns
-------
nodes in creation order; every node's `parent` has a strictly lower level.
";

%feature("docstring") tttrlib::bitops::burst_search_on_times_names "
tttrlib::burst_search_on_times_names
The searches `burst_search_on_times` knows (names of the `burst_search`
registry).
";

%feature("docstring") tttrlib::bitops::burst_search_on_times "
tttrlib::burst_search_on_times
Run a burst search on sorted macro times.

Parameters
----------
* `algorithm` :
    one of burst_search_on_times_names().
* `parameters` :
    the search's own parameters by name; omitted ones take the registry default.
    An unknown name throws std::invalid_argument.
* `macro_times` :
    sorted macro times in ticks.
* `macro_time_resolution` :
    seconds per tick.

Returns
-------
interleaved inclusive [start, stop] photon indices, as every burst search of
this library returns them.
";

%feature("docstring") tttrlib::bitops::check_burst_search_on_times "
tttrlib::check_burst_search_on_times
Throws std::invalid_argument when the search or one of its parameters is
unknown.
";

%feature("docstring") tttrlib::bitops::log_gamma_p "
tttrlib::log_gamma_p
Natural log of the regularized lower incomplete gamma $P(a, x)$.

Numerical Recipes §6.2: the ascending series converges quickly for $x < a+1$,
the Lentz continued fraction for $Q = 1 - P$ elsewhere. Both are evaluated so
that the huge prefactor $e^{-x + a\\ln x - \\ln\\Gamma(a)}$ stays in the
exponent and never materializes as a number — which is the whole point of
returning a log.

Parameters
----------
* `a` :
    shape, must be > 0.
* `x` :
    argument, must be >= 0.

Returns
-------
$\\ln P(a,x)$; $-\\infty$ when $P$ underflows to zero.
";

%feature("docstring") tttrlib::bitops::log_poisson_upper_tail "
tttrlib::log_poisson_upper_tail
$\\ln P(K \\ge k)$ for $K \\sim \\mathrm{Poisson}(\\mu)$.

Uses the exact identity $P(K \\ge k\\,|\\,\\mu) = P(k, \\mu)$, the regularized
lower incomplete gamma. No normal approximation, no factorial, and no summation
over $k$ terms — so it is equally cheap and equally exact for $k = 3$ and $k =
30000$.

Parameters
----------
* `k` :
    observed counts (>= 0).
* `mu` :
    expected counts (> 0).

Returns
-------
log of the upper-tail probability; 0 for k <= 0 (the event is certain).
";

%feature("docstring") tttrlib::bitops::log_p_to_sigma "
tttrlib::log_p_to_sigma
Convert a log p-value to an equivalent one-sided Gaussian sigma.

Solves $\\tfrac{1}{2}\\,\\mathrm{erfc}(s/\\sqrt2) = p$ for $s$. Sigma is used
purely as a familiar *unit* here — the underlying statistic is exact Poisson,
and this converts it to the scale users expect to set thresholds on.

Two regimes. Above detail::kErfcUnderflowLogP the equation is solved by Newton
iteration on $\\ln\\tfrac12\\mathrm{erfc}$, which is smooth and converges in a
handful of steps. Below it `std::erfc` has underflowed to zero, so the
asymptotic inversion of $Q(s) \\sim \\phi(s)/s$, $s^2 = 2L - \\ln(2\\pi s^2)$
with $L = -\\ln p$, is used instead. That branch is accurate to well under
$10^{-3}\\,\\sigma$ at the handoff — and the asymptotic form is also the
*starting point* for the Newton branch, so the two agree continuously across it
rather than meeting at a seam.

Negative sigma is returned for $p > 0.5$ (a deficit rather than an excess),
which is meaningful and must not be clamped away.

Parameters
----------
* `log_p` :
    natural log of the upper-tail probability.

Returns
-------
equivalent Gaussian sigma; 0 when log_p >= 0.
";

%feature("docstring") tttrlib::bitops::poisson_significance "
tttrlib::poisson_significance
Exact Poisson significance of *k* counts against *mu* expected.

The drop-in replacement for $(k-\\mu)/\\sqrt{\\mu}$. Use when the background
rate is known a priori; prefer li_ma_significance() when it was measured from
the data, which is the common case.
";

%feature("docstring") tttrlib::bitops::li_ma_significance "
tttrlib::li_ma_significance
Li & Ma (1983) equation (17) on/off significance.

The likelihood-ratio significance of *n_on* counts in the signal region against
*n_off* counts measured in a background region $1/\\alpha$ times longer. Unlike
poisson_significance() this propagates the statistical error of the *measured*
background, so it does not overstate a detection when the baseline itself is
noisy.

\\[
  S = \\sqrt{2}\\left\\{ N_\\mathrm{on}\\ln\\left[\\frac{1+\\alpha}{\\alpha}
      \\frac{N_\\mathrm{on}}{N_\\mathrm{on}+N_\\mathrm{off}}\\right]
    + N_\\mathrm{off}\\ln\\left[(1+\\alpha)
\\frac{N_\\mathrm{off}}{N_\\mathrm{on}+N_\\mathrm{off}}\\right]\\right\\}^{1/2}
\\]

Parameters
----------
* `n_on` :
    counts in the burst.
* `n_off` :
    counts in the background region.
* `alpha` :
    exposure ratio $t_\\mathrm{on}/t_\\mathrm{off}$ (> 0).

Returns
-------
significance in sigma, signed by $N_\\mathrm{on} - \\alpha
        N_\\mathrm{off}$ so a deficit comes back negative.

See also: Li, T.-P. & Ma, Y.-Q. (1983), ApJ 272, 317, eq. (17).
";

%feature("docstring") tttrlib::bitops::estimate_n_trials "
tttrlib::estimate_n_trials
Estimate the number of independent trials a search performed.

See also: TrialsModel for what each estimator assumes.
";

%feature("docstring") tttrlib::bitops::sigma_for_false_alarm_rate "
tttrlib::sigma_for_false_alarm_rate
Detection threshold in sigma for a target false-alarm rate.

Astronomy quotes *post-trials* significance: a 4-sigma excursion is unremarkable
if you looked in a million places. This converts a rate the user actually cares
about — spurious bursts per second of acquisition — into the per-candidate sigma
threshold that delivers it, by dividing the tolerated false-positive budget
across the trials performed: $p = f\\,T_\\mathrm{acq}/N_\\mathrm{trials}$.

The expected number of false bursts over the whole measurement is then
$f\\,T_\\mathrm{acq}$ regardless of how trials are counted, so the setting
transfers between a 10 s and a 1 h acquisition — which a bare sigma does not.

**Warning**: This is *approximately* calibrated. The exact trials factor for a
    scale-free, multi-level search is not analytically available; astronomy
    resolves this with background-only Monte Carlo. See estimate_n_trials() for
    the assumptions, and the background-only run in
    `examples/single_molecule/plot_burst_search_comparison.py` for the measured
    achieved rate.

Parameters
----------
* `far_per_second` :
    tolerated spurious bursts per second (> 0).
* `acquisition_seconds` :
    total measurement duration (> 0).
* `n_trials` :
    number of independent tests (>= 1).

Returns
-------
sigma threshold; 0 when the budget is so loose that any excess passes.
";

%feature("docstring") tttrlib::bitops::register_photon_mle_model "
tttrlib::register_photon_mle_model
Register the PhotonMLE decay-model adapter and its descriptor.
";

%feature("docstring") tttrlib::bitops::pair_statistics "
tttrlib::pair_statistics
Counted and expected burst pairs per lag bin.

Parameters
----------
* `burst_times` :
    sorted burst arrival times in seconds
* `edges` :
    lag-bin edges in seconds (n_bins+1)
* `edge_correction` :
    correct for finite acquisition time

Returns
-------
flat array [counts | expected], each of length n_bins
";

%feature("docstring") tttrlib::bitops::same_molecule_probability "
tttrlib::same_molecule_probability
Same-molecule probability P_same(tau) = 1 - 1/G(tau).

Parameters
----------
* `burst_times` :
    burst arrival times in seconds
* `tau_min` :
    minimum lag in seconds
* `tau_max` :
    maximum lag in seconds
* `n_bins` :
    number of log-spaced lag bins
* `edge_correction` :
    correct for finite acquisition time

Returns
-------
flat array of length 3*n_bins: [tau_centers | p_same | g]
";

%feature("docstring") tttrlib::bitops::recurrence_efficiencies "
tttrlib::recurrence_efficiencies
FRET efficiencies of bursts recurring after an initial sub-population.

Parameters
----------
* `burst_times` :
    sorted arrival times
* `efficiencies` :
    per-burst efficiency
* `e_range` :
    (min, max) efficiency window for initial population
* `dt_range` :
    (t1, t2) recurrence time window in seconds

Returns
-------
efficiencies of recurring bursts
";

%feature("docstring") tttrlib::bitops::apparent_es "
tttrlib::apparent_es
Apparent (uncorrected) proximity ratio and raw stoichiometry.

E = i_da / (i_dd + i_da) and S = (i_dd + i_da) / (i_dd + i_da + i_aa), each 0
where its denominator is exactly 0.

Parameters
----------
* `i_dd`, `i_da` :
    per-burst counts under donor excitation.
* `i_aa` :
    per-burst acceptor counts under acceptor excitation; pass an empty vector
    when there is none (then `S` is empty, `has_s` false).

Exceptions
----------
* `std::invalid_argument` :
    when the lengths differ.
";

%feature("docstring") tttrlib::bitops::corrected_es "
tttrlib::corrected_es
Fully corrected per-burst E and S (Hellenkamp 2018).

Applies the formulas in the file description. E is 0 where F_da + gamma F_dd <=
0 (an over-subtracted burst), S is 0 where its denominator is exactly 0. Without
an acceptor-excitation channel F_aa is taken as 0, so `delta` has no effect and
no S is returned.

Parameters
----------
* `i_dd`, `i_da` :
    per-burst counts under donor excitation.
* `i_aa` :
    per-burst counts under acceptor excitation, or empty.
* `factors` :
    correction factors and backgrounds (`r0` unused).

Exceptions
----------
* `std::invalid_argument` :
    when the lengths differ.
";

%feature("docstring") tttrlib::bitops::corrected_es_matrix "
tttrlib::corrected_es_matrix
Pairwise corrected efficiencies with a coupled donor budget.

For donor i and each of its requested acceptors j

    F_ij = (I_ij - Bg_ij) - alpha_ij (I_ii - Bg_ii) - delta_ij (I_jj - Bg_jj)
    E_ij = (F_ij / gamma_ij) / (F_ii + sum_k F_ik / gamma_ik)
 so a donor quenched by several acceptors yields each pairwise E exactly; a
single acceptor reduces to `corrected_es`. E is 0 where the budget is 0.

Parameters
----------
* `intensity` :
    row-major (n, n, n_bursts): I[i, j, b].
* `n` :
    number of chromophores.
* `n_bursts` :
    number of bursts (trailing axis).
* `gamma`, `alpha` :
    row-major (n, n) factor matrices.
* `delta` :
    row-major (n, n), or empty for zeros.
* `background` :
    row-major (n, n), or empty for zeros.
* `pairs` :
    flat (donor, acceptor) index pairs; empty means every i < j.

Exceptions
----------
* `std::invalid_argument` :
    on a size mismatch or an index out of range.
";

%feature("docstring") tttrlib::bitops::corrected_es_general "
tttrlib::corrected_es_general
Pairwise corrected efficiencies from the light-path crosstalk matrices, for any
number of chromophores.

`excitation[l, k]` is the rate at which laser l excites chromophore k;
`emission[k, m]` the detected brightness of chromophore k in channel m. Three
steps:

1.  un-mix: e[l, :] solves I[l, :] = e[l, :] emission for every laser and burst.
    `unmix = \"naive\"` (aliases \"pinv\", \"linear\") uses the minimum-norm
    pseudo-inverse, or the Tikhonov solution (emission emission^T + ridge I)^-1
    emission I[l, :] when ridge > 0; `\"stable\"` (aliases \"nnls\", \"nonneg\")
    solves the non-negative least squares problem per burst, with the ridge as
    an augmented system;
2.  subtract direct excitation: F[l, k] = e[l, k] - (x[l, k] / x[k, k]) e[k, k]
    (0 when x[k, k] = 0);
3.  coupled budget: E[l, k] = F[l, k] / (e[l, l] + sum_a F[l, a]), 0 where the
    budget is 0.

For two colours with emission = [[1, alpha], [0, gamma]] and excitation = [[1,
delta], [0, 1]] this equals `corrected_es`.

Parameters
----------
* `intensity` :
    row-major (n_lasers, n_detectors, n_bursts).
* `excitation` :
    row-major (n_lasers, n_chromophores).
* `emission` :
    row-major (n_chromophores, n_detectors).
* `background` :
    row-major (n_lasers, n_detectors), or empty.
* `pairs` :
    flat (laser/donor, acceptor) pairs; empty means l < k.
* `unmix` :
    \"naive\" or \"stable\" (or an alias).
* `ridge` :
    Tikhonov strength (>= 0).

Exceptions
----------
* `std::invalid_argument` :
    on a size mismatch, an index out of range or an unknown `unmix`.
";

%feature("docstring") tttrlib::bitops::global_es_correction "
tttrlib::global_es_correction
gamma and beta from the 1/S vs E line over FRET sub-populations.

After removing leakage and direct excitation from the raw counts (backgrounds
are not subtracted), F_da = i_da - alpha i_dd - delta i_aa, the population means
of E = F_da/(i_dd + F_da) and 1/, with S = (i_dd + F_da)/(i_dd + F_da + i_aa),
obey 1/S = Omega + Sigma E (Lee et al., Biophys. J. 88, 2939, 2005). The line is
fitted by least squares with each population weighted by sqrt(n); gamma = (Omega
- 1)/(Omega + Sigma - 1) (NaN when the denominator is below 1e-12 in magnitude)
and beta = Omega + Sigma - 1.

Returns
-------
{gamma, beta, Omega, Sigma}.

Exceptions
----------
* `std::invalid_argument` :
    when fewer than two distinct labels are given.
";

%feature("docstring") tttrlib::bitops::beta_from_stoichiometry "
tttrlib::beta_from_stoichiometry
beta that centres one doubly labelled population at S = target.

beta = <F_aa> / (<gamma F_dd + F_da> (1/t - 1)), t = target clipped to [1e-6, 1
- 1e-6]; NaN when either mean is not positive. The fallback when the 1/S vs E
fit has fewer than two populations; it assumes 1:1 labelling.
";

%feature("docstring") tttrlib::bitops::gamma_from_lifetime "
tttrlib::gamma_from_lifetime
";

%feature("docstring") tttrlib::bitops::lightpath_correction_factors "
tttrlib::lightpath_correction_factors
gamma, alpha and delta predicted by the light path (scalar two-colour form).

gamma = (gR c_ra qy_a)/(gG c_gd qy_d) (NaN when the denominator is at most
1e-12), alpha = (gR c_rd)/(gG c_gd) (0 likewise), delta = ex_ag/ex_ar (0 when
|ex_ar| is at most 1e-12). c_xy is the emission of dye y reaching detector x,
ex_ay the excitation of the acceptor by laser y.

Returns
-------
{gamma, alpha, delta}.
";

%feature("docstring") tttrlib::bitops::rcm_from_dye_solutions "
tttrlib::rcm_from_dye_solutions
Routing/detection-correction matrix from donor-only and acceptor-only dye-
solution measurements (a port of Fretica's FRCMCalibrationFromDyeSolutions).

From the background-corrected count rate of each channel for a donor-only and an
acceptor-only solution and their absorbance ratio A_A/A_D, solves for the matrix
that corrects measured channel rates for detection efficiencies and crosstalk.
`species[i]` is \"A\" or \"D\" per channel (equal numbers, one or two each);
with two each, `polarisation[i]` (\"P\"/\"S\") marks a polarising beam splitter,
whose anisotropies `r_donor` and `r_acceptor` enter through (3 r)/(2 + r);
otherwise a 50/50 splitter is assumed. The matrix is normalised so its first
ordered element is 1, and is the identity on unused channels.

Returns
-------
row-major (n_channels, n_channels).

Exceptions
----------
* `std::invalid_argument` :
    on a size mismatch, an unusable channel layout or a singular rate matrix.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_start "
tttrlib::auto_calibrate_start
Validate the bursts, clamp the starting factors and set up a run.

Parameters
----------
* `i_aa` :
    acceptor-excitation counts, or empty (no ALEX/PIE channel: every burst is
    then treated as doubly labelled).
* `tau_f` :
    per-burst donor lifetime (ns), or empty.

Exceptions
----------
* `std::invalid_argument` :
    when the lengths differ.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_set_dimensions "
tttrlib::auto_calibrate_set_dimensions
Attach the extra per-burst columns of the multidimensional gating.

Parameters
----------
* `columns` :
    row-major (n_bursts, names.size()); lifetimes in ns.

Exceptions
----------
* `std::invalid_argument` :
    on a size mismatch.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_set_removed_background "
tttrlib::auto_calibrate_set_removed_background
Say which background counts were taken off i_da and i_aa per burst.

Nothing is subtracted here. The counts of a burst scatter with the photons that
were detected, background included, and delta needs that
(`direct_excitation_below_stoichiometry`).

Exceptions
----------
* `std::invalid_argument` :
    on a size mismatch (empty: none removed).
";

%feature("docstring") tttrlib::bitops::auto_calibrate_iterate "
tttrlib::auto_calibrate_iterate
One self-consistency pass: correct, classify, re-estimate.

Corrects E/S with the current factors, classifies the bursts, sets alpha from
the donor-only and delta from the acceptor-only class (corrected for the class's
cut in S, which contains I_DA), gamma from the source chosen by `gamma_source`,
and beta from the 1/S vs E fit, or from S = 0.5 when there is a single FRET
population and `assume_one_to_one`.

Returns
-------
true when no factor changed by `tolerance` or more.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_cancel "
tttrlib::auto_calibrate_cancel
Record that the caller stopped the iteration after the current pass.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_finish "
tttrlib::auto_calibrate_finish
Close the run: keep the last pass's messages, take the uncertainties from the
bootstrap (for a gamma from the lifetimes, without one, the spread over the
populations), and combine gamma/alpha/delta with their light-path priors
(precision-weighted).

A factor the data did not identify takes the prior value and width. A data value
whose uncertainty was not determined cannot be weighted: it is kept, the prior
is not combined with it, and the messages say so.
";

%feature("docstring") tttrlib::bitops::auto_calibrate "
tttrlib::auto_calibrate
The whole calibration in one call (start, iterate until converged or
`n_iterations`, finish).
";

%feature("docstring") tttrlib::bitops::gaussian_mixture_nd "
tttrlib::gaussian_mixture_nd
Fit a diagonal-covariance Gaussian mixture by EM (standard updates).

Deterministic: for each dimension the rows are ordered along it and cut into k
equal groups, whose means and standard deviations start the components; each
start runs 20 iterations and the most likely one is run to convergence (per-
sample log-likelihood gain below `tolerance`), since species can differ in any
single dimension. Widths are ridged by `sigma_floor` standard deviations of each
dimension.

Parameters
----------
* `x` :
    row-major (n_rows, n_dims).

Exceptions
----------
* `std::invalid_argument` :
    when fewer usable rows than components remain.
";

%feature("docstring") tttrlib::bitops::best_gaussian_mixture_nd "
tttrlib::best_gaussian_mixture_nd
BIC over 1 .. max_components (at least 5 finite rows per component); fits with a
component weight below `min_weight` are not eligible.
";

%feature("docstring") tttrlib::bitops::classify_populations_nd "
tttrlib::classify_populations_nd
Donor-only, acceptor-only and FRET bursts from a multidimensional mixture.

`names` label the columns of `x` from the declared vocabulary: \"S\", \"E\",
\"tau_d\" (donor lifetime), \"tau_a\" (acceptor lifetime), \"r_d\", \"r_a\"
(anisotropies) or any other per-burst quantity. Each component is labelled by
its centre: with \"S\", donor-only at or above `donor_only_above`, acceptor-only
at or below `acceptor_only_below`, FRET otherwise; without \"S\", a component is
donor-only when its E centre is below 0.1 and, with \"tau_d\", its lifetime
centre is at least 90% of the longest one; there is then no acceptor-only class.
With \"S\" and \"tau_d\" a donor-only component also needs a lifetime centre of
at least 90% of the longest donor-only one (tau_D ~ tau_D(0)); a shorter one is
in no class. A burst joins its most likely component's class; the reference
classes additionally need a probability of at least `min_probability` summed
over the components of that class (purity). A FRET component closer to a larger
one than two pooled widths (sum over dimensions of delta^2/(sigma_a^2 +
sigma_b^2) below 4) is the same species and is merged into it, as is one with
fewer than `min_population` bursts (into the nearest by that distance); the kept
ones, ordered by E (the first dimension without E), are the FRET sub-
populations, and `fret_probabilities` holds each FRET burst's normalised
probability for each of them. Reference classes smaller than `min_population`
are emptied. Missing values are marginalised; a burst with no finite declared
value belongs to no class.
";

%feature("docstring") tttrlib::bitops::flag_dimension_outliers "
tttrlib::flag_dimension_outliers
Flag the bursts whose declared values are impossible or far out.

Two tests per dimension, in this order, so the second never sees what the first
removed: (1) the physical range -- \"S\"/\"E\" in [es_lo, es_hi], \"tau_d\"/
\"tau_a\" in (0, tau_max] ns, \"r_d\"/\"r_a\" in [r_lo, r_hi], every other name
finite -- with +-inf always out; (2) for every dimension except S and E, the
fence [q_lo - fence_k w, q_hi + fence_k w], w = q_hi - q_lo, of the values that
passed (1), q_lo and q_hi their `quantile` and 1 - `quantile` quantiles
(`fence_k` <= 0 disables it). Wide quantiles, not quartiles: the gating columns
are multimodal, and a quartile (Tukey) fence around a dominant FRET lifetime
cuts off the whole donor-only population; any population holding more than
`quantile` of the bursts lies inside [q_lo, q_hi]. S and E get no fence: they
are bounded. NaN is a missing value, not an outlier (a donor-only burst has no
acceptor lifetime).

Parameters
----------
* `x` :
    row-major (n_rows, names.size()).
";

%feature("docstring") tttrlib::bitops::classify_populations_hdbscan "
tttrlib::classify_populations_hdbscan
Donor-only, acceptor-only and FRET bursts by density-based clustering.

HDBSCAN (modules/math, Cluster.h) over the declared columns, each scaled by its
robust width (IQR / 1.349 of its finite values; the standard deviation, then 1,
when that is 0) after centring on its median. A missing value takes a sentinel
three widths below the column's smallest value, so \"has no
acceptor lifetime\" is a coordinate of its own rather than a hole. At most
`max_points` bursts (an even stride through the rows that have a value) are
clustered; the others join the cluster of the sampled burst with the smallest
mutual-reachability distance among their 10 nearest sampled neighbours, max(core
distance, distance), when that is within the cluster's birth distance, and are
noise otherwise.

`min_cluster_size` (0: max(10, min_cluster_fraction x clustered bursts)) and
`min_samples` (0: the minimum cluster size) are HDBSCAN's; `selection` is
\"leaf\" (every density peak: FRET species joined by bleaching or dynamics
bridges nest inside one another, and excess of mass keeps only the parent) or
\"eom\".

Clusters are then described by per-cluster diagonal Gaussians (mean and width of
the members; a missing value has the member fraction missing as its likelihood).
HDBSCAN claims the density core of a shot-noise-broadened population and leaves
its tails as noise, and population means (alpha, delta, the 1/S vs E line) need
the tails: an unclaimed burst joins its most likely cluster when it lies inside
that cluster's 99.9% ellipsoid (chi^2 over the dimensions it has), three rounds,
the widths re-estimated each time; what is left is noise. The normalised
Gaussian densities are the assignment probabilities -- HDBSCAN's membership
strength ranks a burst within its own cluster and does not sum to one across
them. From there the rules of `classify_populations_nd` label, merge and purify,
with the density label as the hard label; noise bursts belong to no class and
are marked in `noise`. Leaf selection also splits one broad population where its
top is flat (shot noise); `width_floor` (n_rows, d; NaN where unknown), the per-
burst shot-noise width of each dimension, floors the cluster widths in the same-
species test, so two clusters closer than two shot-noise widths are merged -- no
measurement resolves them. `auto_calibrate` passes sqrt(E(1-E)/N_Dex) for E and
sqrt(S(1-S)/N) for S. `epsilon` (in median core distances; 0 off) is HDBSCAN's
cluster_selection_epsilon, kept as an option: no single value suited both the
synthetic and the cal1 data. When HDBSCAN finds no cluster the Gaussian mixture
is used instead.
";

%feature("docstring") tttrlib::bitops::gaussian_mixture_1d "
tttrlib::gaussian_mixture_1d
Fit a one-dimensional Gaussian mixture by expectation-maximisation.

Deterministic. Two starts are tried and the higher final log-likelihood is kept:
quantile-spaced means (they follow the density and handle overlapping
components) and, for more than one component, range-spaced means (they reach a
sparse population that a dominant one would otherwise swallow). Every start has
equal weights and the width max(std(x) / k, sigma_floor). The width update is
additive-ridged by sigma_floor², so no component collapses onto one sample. EM
stops when the total log-likelihood gains less than `tolerance` in one
iteration.

The width update reproduces chisurf's spherical estimator exactly, including its
weighting of squared residuals by the squared responsibility; see the
corrections README.

Parameters
----------
* `x` :
    samples; non-finite values are ignored.
* `n_components` :
    number of components (at least 1).
* `n_iterations` :
    maximum EM iterations.
* `tolerance` :
    convergence threshold on the log-likelihood gain.
* `sigma_floor` :
    lower bound of the component widths.
* `init` :
    \"auto\" (both starts), \"quantile\" or \"range\".

Exceptions
----------
* `std::invalid_argument` :
    when there is no finite sample or more components than samples.
";

%feature("docstring") tttrlib::bitops::best_gaussian_mixture_1d "
tttrlib::best_gaussian_mixture_1d
Choose the component number of a 1-D mixture by BIC.

Tries 1 .. max_components components while there are at least 5 samples per
component; a fit with a component weight below `min_weight` (for more than one
component) is not eligible. The lowest BIC among the eligible fits wins; the
one-component fit is the fallback.
";

%feature("docstring") tttrlib::bitops::classify_es_populations "
tttrlib::classify_es_populations
Find donor-only, acceptor-only and FRET bursts without manual gates.

A BIC-selected mixture is fitted to the finite stoichiometries (when there are
at least 15). Components centred at or above `donor_only_above` are donor-only,
at or below `acceptor_only_below` acceptor-only, the rest FRET. The FRET class
is cut at the midpoints between the outermost FRET component and the nearest
reference component (completeness); the reference classes are further restricted
to within `reference_sigma` widths of their own component (purity, since a
doubly labelled burst in them biases alpha and delta directly; 0 disables it).
Without a FRET component, or with `method = \"threshold\"`, the fixed cuts are
used. A reference class with fewer than `min_population` bursts is emptied. With
an efficiency, FRET bursts are split by `split_fret_subpopulations`; otherwise
they share label 0.

Parameters
----------
* `stoichiometry` :
    per-burst S.
* `efficiency` :
    per-burst E, or empty.
";

%feature("docstring") tttrlib::bitops::split_fret_subpopulations "
tttrlib::split_fret_subpopulations
Split doubly labelled bursts into efficiency sub-populations.

A BIC-selected mixture over the efficiencies from -0.2 to 1.2 (values beyond are
noise over almost no signal and go to the lowest or the highest sub-population);
components holding fewer than max(min_population, ceil(min_fraction n)) bursts,
or closer than `min_separation` to the previously kept one, are merged into the
nearest kept component. Fewer than two kept components, fewer than 2
min_population bursts in that range or `max_populations < 2` give all zeros.
Non-finite bursts follow component 0.

Returns
-------
sub-population index per burst, numbered by increasing efficiency.
";

%feature("docstring") tttrlib::bitops::leakage_from_donor_only "
tttrlib::leakage_from_donor_only
Donor leakage alpha = <i_da - bg_da> / <i_dd - bg_dd> of donor-only bursts.

Returns
-------
alpha, or 0 when the mean donor signal is exactly 0.
";

%feature("docstring") tttrlib::bitops::direct_excitation_from_acceptor_only "
tttrlib::direct_excitation_from_acceptor_only
Direct excitation delta of acceptor-only bursts.

delta = <i_da - bg_da - alpha (i_dd - bg_dd)> / <i_aa - bg_aa>; the leakage term
is dropped when `i_dd` is empty or alpha is 0. For bursts known to be acceptor-
only by other means than I_DA; bursts selected by S < cut give a delta that is
too low, see `direct_excitation_below_stoichiometry`.

Returns
-------
delta, or 0 when the mean acceptor signal is exactly 0.
";

%feature("docstring") tttrlib::bitops::direct_excitation_below_stoichiometry "
tttrlib::direct_excitation_below_stoichiometry
Direct excitation delta of bursts that were selected by S < s_below.

S contains I_DA, so the cut keeps the bursts with few direct-excitation photons
and their plain ratio is too low (by 2-3 % for a cut two widths above the
acceptor-only component). Given N = I_DA + I_AA, I_DA is binomial with the mean
delta A + c, where c = alpha F_dd + bg_da and the acceptor signal A follows from
N = (1 + delta) A + c + bg_aa; S < s_below admits it up to a known count. delta
solves sum(I_DA) = sum(E[I_DA | N, S < s_below; delta]), which holds for a cut
at any place. It does not remove the effect of doubly labelled bursts below the
cut.

Parameters
----------
* `i_dd`, `i_da`, `i_aa` :
    counts of the selected bursts only.
* `alpha` :
    the leakage to subtract.
* `s_below` :
    the cut; NaN or >= 1: no correction.
* `gate` :
    the factors S was computed with when the bursts were selected (its
    backgrounds are also the ones subtracted here).
* `removed_da`, `removed_aa` :
    background counts per burst that were already taken off i_da and i_aa
    (empty: none). They scatter like photons, so delta is 1-2 % too low when
    they are not given.

Returns
-------
delta; the plain ratio when that is not positive.
";

%feature("docstring") tttrlib::bitops::species_factors "
tttrlib::species_factors
Fit shared and species-specific gamma and choose by BIC.

Parameters
----------
* `probabilities` :
    row-major (n_bursts, n_populations) assignment probabilities of each burst
    to each FRET population (rows of non-FRET bursts are all 0).
* `factors` :
    alpha, delta and backgrounds used for the signals, and the starting gamma
    and beta.
* `tau_d`, `tau_a` :
    per-burst lifetimes (ns), or empty.
* `line_tau_f`, `line_efficiency` :
    static FRET line, or empty.
* `sigma_model` :
    model-error floor added to every residual's error.
";

%feature("docstring") tttrlib::bitops::efficiency_uncertainty "
tttrlib::efficiency_uncertainty
Parameters
----------
* `e` :
    efficiencies.
* `f_dd` :
    background-corrected donor signal, same length.
* `f_aa` :
    background-corrected acceptor-excitation signal, or empty.
* `gamma` :
    the gamma E was computed with (0 is read as 1).
* `sigma_statistical` :
    statistical error per element, or empty (zero).
";

%feature("docstring") tttrlib::bitops::distance_from_efficiency "
tttrlib::distance_from_efficiency
";

%feature("docstring") tttrlib::bitops::accurate_fret "
tttrlib::accurate_fret
Apply a calibration and report E, S, distances and their errors.

Non-finite factor uncertainties count as 0. Populations are the distinct
`labels` in ascending order (all bursts one population when empty); a population
without a finite E is skipped.
";

%feature("docstring") tttrlib::bitops::auto_calibrate_bootstrap "
tttrlib::auto_calibrate_bootstrap
One bootstrap resample of the factor estimators, classes held fixed.

Resamples the donor-only, acceptor-only and FRET classes of the last split
separately (the statistically correct treatment once the split is accepted) and
re-estimates alpha, delta, beta (the 1/S vs E line) and gamma with the estimator
it was taken from (`gamma_source`), appending to the state's bootstrap samples.
`s_d`, `s_a`, `s_f` are positions within each class (0 .. class size - 1) and
make the resample reproducible from outside; an empty vector draws them with
tttrlib's counter-based generator, seeded by `options.seed`.
";

%feature("docstring") tttrlib::bitops::refine_gamma "
tttrlib::refine_gamma
Bayesian refinement of gamma from labelled FRET populations.

gamma_data from `global_es_correction`; its uncertainty `data_sigma` is given
(>= 0) or bootstrapped over all bursts (the std of the finite resampled values
when more than two; at least 1e-6), else NaN. With a prior (sigma >= 0) the
posterior is the precision-weighted mean; without a `data_sigma` there is no
weight, and the posterior is gamma_data. Everything is NaN when gamma_data is
not finite.

Parameters
----------
* `indices` :
    optional flat (n_bootstrap, n) resampling indices.

Returns
-------
{gamma_data, beta, data_sigma, gamma_prior, gamma_posterior}.
";

%feature("docstring") tttrlib::bitops::estimate_background_rate "
tttrlib::estimate_background_rate
Estimate background rate from inter-photon arrival times.

Exponential maximum likelihood on the upper tail of the sorted inter-photon
times: the largest `tail_fraction` of them are `t_thr + Exp(lambda)`, so lambda
= N / sum(t_i - t_thr) with t_thr the smallest tail value (the form FRETBursts'
`expon_fit` uses; `tail_fraction >= 1` is the untruncated whole-sample MLE). No
histogram is formed.

Parameters
----------
* `interphoton_times_ms` :
    inter-photon times in milliseconds
* `bin_size_ms` :
    unused; kept for signature stability
* `tail_fraction` :
    fraction of the sorted times to use (from the end)

Returns
-------
background rate in kHz (inter-photon times are in ms, so N / sum(t - t_thr) is
already 1/ms)
";

%feature("docstring") tttrlib::bitops::correct_three_cube "
tttrlib::correct_three_cube
Three-cube ratiometric FRET correction.

Computes corrected FRET efficiency E and corrected fluorescence Fc from donor-
excitation intensities using the standard correction factors:

Fc = I_DA - alpha * I_DD - delta * I_AA E = Fc / (Fc + gamma * I_DD)

Parameters
----------
* `i_dd` :
    donor-excitation donor detection
* `i_da` :
    donor-excitation acceptor detection (sensitized emission)
* `i_aa` :
    acceptor-excitation acceptor detection
* `gamma` :
    detection/quantum-yield ratio
* `alpha` :
    donor leakage coefficient
* `delta` :
    direct acceptor excitation coefficient
* `bg_dd`, `bg_da`, `bg_aa` :
    background counts per channel

Returns
-------
flat array [E, S, Fc] where S is stoichiometry
";

%feature("docstring") tttrlib::bitops::correct_three_cube_batch "
tttrlib::correct_three_cube_batch
Vectorized three-cube correction for multiple bursts.

Parameters
----------
* `i_dd`, `i_da`, `i_aa` :
    per-burst intensities (length n)
* `gamma`, `alpha`, `delta` :
    correction factors (scalars)
* `bg_dd`, `bg_da`, `bg_aa` :
    background (scalars)

Returns
-------
flat array [E0, S0, Fc0, E1, S1, Fc1, ...] (3*n entries)
";

%feature("docstring") tttrlib::bitops::invert_mixing_ridge "
tttrlib::invert_mixing_ridge
Matrix pseudo-inverse via normal equations (A^T A + lambda I)^-1 A^T.

For small matrices where pulling in LAPACK is not warranted. matrix is n_sources
x n_detectors (row-major), measured is n_detectors. Returns n_sources recovered
signals.
";

%feature("docstring") tttrlib::bitops::blind_irf_estimate "
tttrlib::blind_irf_estimate
Estimate IRF from fluorescence decay data via blind deconvolution.

Pipeline:

1.  Savitzky-Golay derivative to find decay start/end per channel
2.  Fit truncated exponential (shared decay rate k, per-channel A and C)
3.  Build normalized exponential kernel
4.  Richardson-Lucy deconvolution to extract the IRF

Parameters
----------
* `data` :
    flat (n_samples * n_channels) decay data, row-major
* `n_samples` :
    number of time bins
* `n_channels` :
    number of detection channels
* `dt` :
    time step between samples
* `rl_iterations` :
    RL deconvolution iterations
* `regularization` :
    median filter window size (0 or 1 to disable)
* `sg_window` :
    Savitzky-Golay window (must be odd)
* `sg_order` :
    Savitzky-Golay polynomial order

Returns
-------
flat (n_samples * n_channels) estimated IRF, row-major
";

%feature("docstring") tttrlib::bitops::register_decay_descriptors "
tttrlib::register_decay_descriptors
Register every entry the decay module contributes to the registry: the `fit`,
`fit_setup`, `objective` and `prior` categories and its `operation` entries.
Idempotent; explicit rather than a static initialiser (an archive member nothing
references is dropped by the linker, DecayFitModelRegistration.h).
";

%feature("docstring") tttrlib::bitops::decay_pattern_fit "
tttrlib::decay_pattern_fit
Fit non-negative amplitudes of N fixed patterns against `data`.

Parameters
----------
* `data` :
    measured histogram, length n_bins.
* `patterns` :
    N fixed reference patterns, each length n_bins (e.g.
    `DecayFitProblem::patterns`, or an IRF/background/donor-only set assembled
    by the caller).
* `mode` :
    which regularisation to apply -- see the file docstring.
* `reg_strength` :
    `lambda` for kTikhonov, non-negative. Ignored by kNone.
* `max_iter`, `tol` :
    iteration cap and dual-feasibility tolerance of `nnls`.

Exceptions
----------
* `std::invalid_argument` :
    when a pattern's length differs from data.size() or `reg_strength` is
    negative under kTikhonov.
";

%feature("docstring") tttrlib::bitops::register_fcs_descriptors "
tttrlib::register_fcs_descriptors
Register the fcs module's registry entries: the `burst_fcs` pipeline operation
and the built-in correlation methods (`correlation_method` category).
Idempotent; also run when the library loads.
";

%feature("docstring") tttrlib::bitops::fdc_t_imax "
tttrlib::fdc_t_imax
The reference's micro-time span, in ticks: what the log edges are built from,
and the size of the linear axis in whole bins.

`t_Imax = ceil((span + f) / f) * f`, straight from `TK_Create2DFDC_04.m`.
Exposed because a caller assembling its own axis for `fdc_scan_axis` needs the
same number the built-in log axis uses, and because a formula only present
inside a loop is one nobody can test.

Parameters
----------
* `span_ticks` :
    `t_max - t_min`.
* `lint_bin_factor` :
    the reference's `lint_BinFactor`; 1 gives `span + 1`.
";

%feature("docstring") tttrlib::bitops::fdc_log_ticks "
tttrlib::fdc_log_ticks
The logarithmic micro-time bin edges, in TCSPC ticks.

`out[0] = -1` and `out[j] = floor(t_imax^(j/(n_ticks-1)) - 1)`, saturating
rather than overflowing. The floor is the reference's convention: its edges are
real-valued and the integer tick is compared against them directly, so the
effective integer edge is the floor, not the nearest integer. Exposed so a
caller can label the axis it is given; `fdc_scan_log` builds the same edges
internally from the same inputs.

Parameters
----------
* `t_imax` :
    micro-time span in ticks (`t_max - t_min + 1`).
* `out` :
    [n_ticks], written. `n_ticks` is `logt_imax + 1`.
";

%feature("docstring") tttrlib::bitops::fdc_log_bin "
tttrlib::fdc_log_bin
The logarithmic bin a micro-time falls in, or -1 if it falls outside.

The lookup both matrices are built on, exposed because a bin-edge convention
that only exists inside a loop is a convention nobody can test.
";

%feature("docstring") tttrlib::bitops::fdc_scan_log "
tttrlib::fdc_scan_log
One log-binned 2D-FDC matrix per lag, in a single pass over the stream.

Every reference photon visits every lag window once, so the stream is traversed
once no matter how many lags are asked for -- which is the reason this is one
call and not one call per lag.

Parameters
----------
* `macro_times` :
    [n_macro], ascending. **Rejected if not sorted**: the window bounds come
    from a binary search, and on unsorted input that silently returns the wrong
    photons rather than failing.
* `micro_times` :
    [n_micro], same length as `macro_times`.
* `lags` :
    [n_lags], the lag centres `dT` in macro ticks.
* `ddT_ticks` :
    full width of the lag window; `half = ddT_ticks / 2`.
* `t_min`, `t_max` :
    micro-time window in ticks; outside is dropped.
* `logt_imax` :
    number of log bins; the internal axis has one more edge.
* `n_chunks` :
    parallel chunks. Affects speed only -- see the header.
* `out` :
    [n_lags * logt_imax * logt_imax], written (not accumulated).
* `lint_bin_factor` :
    the reference's `lint_BinFactor`. It sizes the span the log edges are built
    from (see the header); 1 leaves the axis at `span + 1`.
";

%feature("docstring") tttrlib::bitops::fdc_scan_axis "
tttrlib::fdc_scan_axis
One matrix per lag on a **caller-supplied** micro-time axis.

The general form: `fdc_scan_log` is this with the log axis filled in. The axis
is an ascending array of bin edges and the bin is `lower_bound(edges, tau) - 1`,
so anything expressible as edges works -- including the *linear* binning of the
reference implementation, which looks like integer ceiling division but is
exactly this lookup with edges `[-1, 0, f, 2f, 3f, ...]`. Checked for every `f`
and `tau` rather than assumed: `ceil(tau/f) == lower_bound([-1,0,f,2f,...], tau)
- 1`.

That is why there is no separate linear kernel. A caller that wants the linear-
binned matrix beside the log-binned one calls this twice with two axes; if the
second pass over the photons ever costs more than it is worth, the fix is a
variant taking several axes at once, not a second copy of the loop.

Parameters
----------
* `ticks` :
    [n_ticks], ascending bin edges. The matrix has `n_ticks - 1` bins per side,
    and `out` is sized accordingly.
* `t_imax` :
    exclusive upper bound on `tau = micro - t_min`, in ticks. **0 means `t_max -
    t_min + 1`**, the physical gate.

The bound is separate from `t_max` on purpose. The reference gates on its
`t_Imax` (`TK_Create2DFDC_04.m:66` tests `tauI >= t_Imax`), and that value
rounds the span *up* to whole linear bins — so the published method admits
photons **above** `t_max` whenever the span is not a whole number of bins. That
is a binning artefact, not a physical gate, and defaulting a general kernel to
it would be wrong for every caller not reproducing this paper. A caller who *is*
reproducing it passes `fdc_t_imax(t_max - t_min, factor)`; `fdc_scan_log` does
exactly that for you.

Worth knowing how invisible this is: it changes nothing unless the data reaches
past `t_max`, so a fixture of well-behaved streams, or any suite using
`lint_bin_factor = 1`, cannot see it. It was found at gate `[15, 25]` with
factor 4 (`t_imax = 16` against a span of 10): 972 pairs against 432.
";

%feature("docstring") tttrlib::bitops::fdc_scan_two_axes "
tttrlib::fdc_scan_two_axes
Two axes, one pass over the photons.

The two axes share the photon walk and the window binary search, which is the
whole reason to ask for both at once. Measured on 1M photons at comparable bin
counts (log 100, linear 101): one axis 144.8 ms, two axes as two separate calls
329.1 ms. The second pass is a real 2.27x, not noise, and it is the common case
-- a caller wanting the log matrix for a lifetime inversion usually wants the
linearly-binned decay beside it.

The saving shrinks as an axis gets finer: at 1501 linear bins the accumulator
dominates and the extra pass is a smaller share of a much larger cost. So the
win is at coarse-to-comparable binning, which is where callers live.

Two and not N: two is what the callers need, and a ragged array-of-axes
signature would cost every caller clarity to serve none of them. The internals
take a list, so a third axis is a signature away if one ever turns up.

A photon an axis cannot place is skipped for that axis only -- one coarse axis
does not veto a fine one.
";

%feature("docstring") tttrlib::bitops::fdc_log "
tttrlib::fdc_log
The single-lag matrix -- `fdc_scan_log` with one lag, spelled out.

Kept because it is what a caller exploring one lag actually wants, and because a
scan that agrees with it is a scan whose lag loop is right.

Parameters
----------
* `out` :
    [logt_imax * logt_imax], written.
";

%feature("docstring") tttrlib::bitops::pch_single_species "
tttrlib::pch_single_species
P(k) for a single molecule in a 3-D Gaussian detection volume.

Parameters
----------
* `k_max` :
    largest photon count (returns P(0..k_max))
* `brightness` :
    molecular brightness (counts/molecule/bin at peak)
* `n_grid` :
    spatial integration grid points (default 1000)
* `x_max` :
    spatial integration limit in beam-waist units (default 5.0)

Returns
-------
P(k) for k = 0..k_max
";

%feature("docstring") tttrlib::bitops::pch_open_system "
tttrlib::pch_open_system
P(k) for an open system with Poisson-distributed particle number.

Parameters
----------
* `k_max` :
    largest photon count
* `brightness` :
    molecular brightness per particle
* `avg_n` :
    mean number of particles referenced to V0 = 4 pi w0^3 (= 6.383 N_PSF; see
    the file note)
* `max_n` :
    largest particle number of the Poisson sum; negative (default): the sum over
    any number of particles, from the recursion of the compound Poisson
    distribution
";

%feature("docstring") tttrlib::bitops::pch_mixture "
tttrlib::pch_mixture
P(k) for a mixture of independent species, each an open system.

Summed over any number of particles (see pch_open_system).

Parameters
----------
* `k_max` :
    largest photon count
* `brightnesses` :
    per-species brightness values
* `avg_numbers` :
    per-species average particle numbers
";

%feature("docstring") tttrlib::bitops::fida_dvdx_gaussian "
tttrlib::fida_dvdx_gaussian
Spatial brightness profile w(x) for a 3-D Gaussian detection volume.

Returns (x, w) where w is normalized to unit integral.

Parameters
----------
* `n_bins` :
    number of brightness bins
* `x_min` :
    lower brightness cutoff

Returns
-------
flat array: first n_bins entries are x, next n_bins are w
";

%feature("docstring") tttrlib::bitops::fida_pch "
tttrlib::fida_pch
P(k) via the FIDA generating function (PGF/IFFT).

Parameters
----------
* `k_max` :
    largest photon count
* `species_flat` :
    flat array [q0, N0, q1, N1, ...]
* `n_species` :
    number of species
* `background` :
    mean background counts per bin
* `profile_flat` :
    flat brightness profile [x0..xn, w0..wn], or empty for default
* `n_profile_bins` :
    profile length (ignored if profile_flat is empty)
* `oversample` :
    FFT length factor
";

%feature("docstring") tttrlib::bitops::hmm_max_channel "
tttrlib::hmm_max_channel
Largest routing-channel id a record field of `bits` can hold.

The limit is a property of the *target container*, not of this engine, and it
differs per format:

container

bits

max id

PTU HydraHarp T2/T3

6

63

PicoHarp T3, Becker&Hickl SPC-130

4

15

SPC-600/256

3

7

Prefer `hmm_max_channel(bits)` over a literal, so the intent survives when a new
format is added: a narrower container does not error, it **truncates silently**,
which is the failure this constant exists to prevent.
";

%feature("docstring") tttrlib::bitops::digamma "
tttrlib::digamma
Digamma $\\psi(x)$ for strictly positive $x$.

Uses the standard recurrence $\\psi(x) = \\psi(x+1) - 1/x$ up to the asymptotic
region, then the Stirling-type series  $\\psi(x) \\sim \\ln x - \\frac{1}{2x} -
\\frac{1}{12x^2} + \\frac{1}{120x^4}
- \\cdots$ which is accurate to ~1e-14 once $x \\ge 6$.
";

%feature("docstring") tttrlib::bitops::dirichlet_kl "
tttrlib::dirichlet_kl
$\\mathrm{KL}(\\mathrm{Dir}(\\mathbf{a}) \\| \\mathrm{Dir}(\\mathbf{b}))$ for a
single row of length `n`.

Both `a` and `b` are concentration vectors of the same length. Used by the ELBO
computation and exposed for testing.
";

%feature("docstring") tttrlib::bitops::fit_vb "
tttrlib::fit_vb
Mean-field VB over $(\\pi, A, B)$ with Dirichlet factors.

Parameters
----------
* `hmm` :
    The fitted HMM engine (photon data already loaded).
* `init` :
    Initial model — one E-step at its plain parameters seeds the first posterior
    concentrations.
* `restraints` :
    Dirichlet prior concentrations; flat (Dir(1) everywhere) if null.
* `max_iter` :
    Maximum VB iterations.
* `tol` :
    Convergence tolerance on `elbo_normalised` between iterations.

Fixed entries are not supported: a pinned parameter is a point mass, not a
Dirichlet. Use `HMM::optimize` for constrained point estimates, or a sharp prior
if a soft version of the constraint is what is actually meant.
";

%feature("docstring") tttrlib::bitops::generator_from_rate_matrix "
tttrlib::generator_from_rate_matrix
Build the CTMC generator from a rate matrix. Column-sum-zero convention.
";

%feature("docstring") tttrlib::bitops::equilibrium_populations "
tttrlib::equilibrium_populations
Solve for equilibrium populations via augmented linear least-squares.
";

%feature("docstring") tttrlib::bitops::rate_matrix_from_rates "
tttrlib::rate_matrix_from_rates
Build a full rate matrix from a flat list of off-diagonal rates. Flat order:
source-major, skipping diagonal: [s0->s1, s0->s2, s1->s0, ...]
";

%feature("docstring") tttrlib::bitops::rates_from_rate_matrix "
tttrlib::rates_from_rate_matrix
Extract flat off-diagonal rates from a full rate matrix.
";

%feature("docstring") tttrlib::bitops::emission_from_efficiencies "
tttrlib::emission_from_efficiencies
Build a two-colour emission matrix from per-state FRET efficiencies. Returns
(n_states * 2): column 0 = donor (1-E), column 1 = acceptor (E).
";

%feature("docstring") tttrlib::bitops::gauss_hermite_grid "
tttrlib::gauss_hermite_grid
Gauss-Hermite quadrature grid for a multivariate Gaussian species.

Uses R = mu + L * z (z already carries the sqrt(2) Hermite->Gauss mapping) to
integrate a Gaussian distance distribution exactly.

Parameters
----------
* `means` :
    mean distances (K values)
* `cholesky` :
    lower-triangular Cholesky factor (K*K, row-major)
* `nodes_1d` :
    Gauss-Hermite (physicist) abscissae, length n_nodes
* `weights_1d` :
    Gauss-Hermite (physicist) weights, length n_nodes (typically from
    numpy.polynomial.hermite.hermgauss)
* `K` :
    number of dimensions (typically 3 for 3-colour)
* `truncate` :
    drop nodes with weight below this (0 to keep all)

Returns
-------
flat array: first M*K entries are the points (row-major), next M entries are the
normalized weights
";

%feature("docstring") tttrlib::bitops::transfer_matrix_3c "
tttrlib::transfer_matrix_3c
Compute the upper-triangular FRET transfer matrix from distances.

For K dyes, builds a K*K matrix where entry (i, j) is the transfer efficiency
from dye i to dye j with all competing acceptors accounted for.

Parameters
----------
* `distances` :
    flat (K*(K-1)/2) inter-dye distances in Angstroms, upper triangle in row-
    major order: [d01, d02, d12] for K=3
* `forster_radii` :
    flat (K*(K-1)/2) Forster radii matching distances
* `K` :
    number of dyes

Returns
-------
flat (K*K) transfer matrix, row-major
";

%feature("docstring") tttrlib::bitops::channel_probabilities_3c "
tttrlib::channel_probabilities_3c
Compute per-channel photon probabilities from a transfer matrix.

Parameters
----------
* `transfer` :
    flat (K*K) transfer matrix (row-major)
* `excitation` :
    flat (K) excitation probabilities per dye
* `emission` :
    flat (K*K) emission/detection matrix (dyes x channels)
* `K` :
    number of dyes
* `n_channels` :
    number of detection channels

Returns
-------
flat (n_channels) channel probabilities
";

%feature("docstring") tttrlib::bitops::channel_probabilities_batch "
tttrlib::channel_probabilities_batch
Batched forward model: transfer + channel probabilities over a grid.

Processes every distance point in a single C++ call — no per-node Python round-
trip — so it beats the vectorised-numpy alternative exactly where the per-node
work (pow, cascade, matmul) lives.

Parameters
----------
* `distance_grid` :
    flat (M * n_pairs) inter-dye distances, n_pairs = K*(K-1)/2
* `forster_radii` :
    flat (n_pairs) Forster radii
* `excitation` :
    flat (K) excitation probabilities per dye (per node repeat)
* `emission` :
    flat (K * n_channels) emission/detection matrix (dyes x channels)
* `M` :
    number of distance points
* `K` :
    number of dyes
* `n_channels` :
    number of detection channels

Returns
-------
flat (M * n_channels) per-node channel probabilities, row-major
";

%feature("docstring") tttrlib::bitops::species_forward_model "
tttrlib::species_forward_model
Full forward model: average channel probabilities over a quadrature grid.

Combines gauss_hermite_grid over a species with the batched transfer/channel
computation, weighted by the quadrature weights — the complete per-species PDA3c
forward pass in one C++ call.

Parameters
----------
* `means` :
    mean distances (K values)
* `cholesky` :
    lower-triangular Cholesky factor (K*K, row-major)
* `nodes_1d` :
    Gauss-Hermite abscissae (length n_nodes)
* `weights_1d` :
    Gauss-Hermite weights (length n_nodes)
* `forster_radii` :
    flat (n_pairs) Forster radii
* `excitation` :
    flat (K) excitation probabilities
* `emission` :
    flat (K * n_channels) emission/detection matrix
* `K` :
    number of dyes
* `n_channels` :
    number of detection channels

Returns
-------
flat (n_channels) weight-averaged channel probabilities
";

%feature("docstring") tttrlib::bitops::parallel_for "
tttrlib::parallel_for
Run `body(i)` for every `i` in `[0, n)`, in parallel.

Falls back to a plain serial loop for a single item or a single hardware thread,
so callers need no special case for small inputs.

Parameters
----------
* `n` :
    number of indices.
* `body` :
    callable invoked as `body(int)`; must be safe to call concurrently for
    distinct indices.
";

%feature("docstring") tttrlib::bitops::parallel_for_threads "
tttrlib::parallel_for_threads
Number of worker threads parallel_for() would use for *n* items.
";

%feature("docstring") tttrlib::bitops::threads_available "
tttrlib::threads_available
True if this process can start a thread. Found by starting one, once.
";

%feature("docstring") tttrlib::bitops::usable_threads "
tttrlib::usable_threads
*wanted* workers, or one (the calling thread) where no thread can be started.
";

%feature("docstring") tttrlib::bitops::ctz64 "
Index of the lowest set bit; undefined for x == 0.
";

%feature("docstring") tttrlib::bitops::tail_mask "
Mask covering the valid bits of the last word of an n_bits bitset (all-ones when
n_bits is a multiple of 64 or zero).
";

%feature("docstring") tttrlib::cli::progress_option_help "
Short option text shared by every subcommand help page.
";

%feature("docstring") tttrlib::cli::load_detector_setups "
Parse a chiSurf-compatible detector_setups.json. On failure returns false and
fills *err.
";

%feature("docstring") tttrlib::cli::resolve_setup_channels "
Resolve the routing channels a subcommand should count on. With a detector name
that detector's channels win; without one the whole setup (union of all its
detectors, sorted). Errors (missing file, setup, detector) set *err and the
result is empty.
";

%feature("docstring") tttrlib::cli::resolve_setup "
The setup a subcommand should work against, with its named detectors kept.

`resolve_setup_channels` answers \"which channels\", which is all a filter
needs; a burst table needs \"which detectors, called what\", because the column
names are the detector names. Same three flags, same selection rules — with
`--detector` the returned setup holds that one detector, without it all of them,
in file order.

Returns false and fills *err on a missing file, setup or detector.
";

%feature("docstring") tttrlib::cli::save_detector_setups "
Serialize setups back into the chiSurf detector_setups.json schema. chiSurf
state the loader ignored (LUTs, shifts, calibration) is not carried.
";

%feature("docstring") tttrlib::cli::tttr_split "
Split on a single delimiter, dropping empty fields.
";

%feature("docstring") tttrlib::cli::parse_channels "
\"0,1,2\" -> signed char vector (routing channel list).
";

%feature("docstring") tttrlib::cli::parse_channel_groups "
\"0,3:1,2\" -> groups of channel numbers. Groups by ':', channels by ','.
";

%feature("docstring") tttrlib::cli::strip_ext "
Path without its extension, parent kept (matches os.path.splitext).
";

%feature("docstring") tttrlib::cli::file_stem "
A file's stem (basename without extension), for derived file names.
";

%feature("docstring") tttrlib::cli::cmd_convert "
tttr convert INPUT OUTPUT [-c CONTAINER] [-r RECORD]
";

%feature("docstring") tttrlib::cli::cmd_correlate "
tttr correlate FILE... --ch1 CH1 [--ch2 CH2] [options]
";

%feature("docstring") tttrlib::cli::cmd_image "
tttr image export FILE [--channels GROUPS]
";

%feature("docstring") tttrlib::cli::cmd_formats "
tttr formats
";

%feature("docstring") tttrlib::cli::cmd_pto "
tttr pto ls|info|tree|tags|cat|extract FILE ...
";

%feature("docstring") tttrlib::cli::cmd_tui "
tttr tui FILE.pto
";

%feature("docstring") tttrlib::cli::cmd_sm "
tttr sm|burst FILE [--config JSON] [flags] [--output JSON]
";

%feature("docstring") tttrlib::cli::cmd_detectors "
tttr detectors FILE [--add [--name NAME]]
";

%feature("docstring") tttrlib::cli::cmd_sim "
tttr sim CONFIG.json [-o OUT.ptu]
";

%feature("docstring") tttrlib::cli::run "
First-argument subcommand dispatch. Returns the process exit code.
";

%feature("docstring") tttrlib::cpu_features::detect_features "
Ask the processor whether it has the AVX and the FMA instructions.

On a processor that is not x86 both answers are false. Environment variables are
not read here; get_avx_enabled() and get_fma_enabled() add them. In Python the
two arguments are C++ references that a Python bool cannot stand for, so the
call raises a TypeError there: use get_avx_enabled() and get_fma_enabled().

Parameters
----------
* `has_avx` :
    receives true if the processor has AVX
* `has_fma` :
    receives true if the processor has FMA
";

%feature("docstring") tttrlib::cpu_features::safe_getenv "
Read an environment variable. A helper of the functions of this file.

On Windows the value is copied into `buffer`. On other systems the buffer is not
used and the text of the system is returned.

Parameters
----------
* `env_var_name` :
    name of the environment variable
* `buffer` :
    memory for the value (used on Windows only)
* `buffer_size` :
    size of buffer (bytes)

Returns
-------
the value, or a null pointer (None in Python) when the variable is not set; on
Windows also when the value does not fit into the buffer
";

%feature("docstring") tttrlib::cpu_features::is_false_value "
Tell whether a text means \"switched off\". A helper of the functions of this
file.

Parameters
----------
* `value` :
    the text; it must not be a null pointer (None in Python)

Returns
-------
true for \"0\", \"false\", \"FALSE\", \"off\" and \"OFF\"; false for every other
text
";

%feature("docstring") tttrlib::cpu_features::is_feature_enabled_by_env "
Read an on/off switch from an environment variable. A helper of the functions of
this file.

Parameters
----------
* `env_var_name` :
    name of the environment variable
* `default_value` :
    the answer when the variable is not set

Returns
-------
default_value when the variable is not set; false when its value is \"0\",
\"false\", \"FALSE\", \"off\" or \"OFF\"; true for every other value
";

%feature("docstring") tttrlib::cpu_features::get_avx_compiled "
Whether the AVX code of the library is in this build.

True on x86 processors, unless the library was built with TTTRLIB_WITH_AVX=0. It
does not say whether the code runs on this computer: get_avx_enabled() does.

Returns
-------
true if the AVX code was compiled in
";

%feature("docstring") tttrlib::cpu_features::get_neon_compiled "
Whether the NEON code of the library is in this build.

True on 64-bit ARM processors, false on all others. get_neon_enabled() says
whether the code is used.

Returns
-------
true if the NEON code was compiled in
";

%feature("docstring") tttrlib::cpu_features::get_avx_enabled "
Whether the library uses its AVX code on this computer.

False when the AVX code is not in the build. Otherwise the processor decides,
unless the environment variable TTTRLIB_USE_AVX is set: \"0\", \"false\",
\"FALSE\", \"off\" or \"OFF\" switch AVX off, every other value switches it on,
also on a processor without AVX. The variable is read at every call.

Returns
-------
true if AVX code is used
";

%feature("docstring") tttrlib::cpu_features::get_fma_enabled "
Whether the library uses its FMA code (fused multiply-add) on this computer.

False when get_avx_enabled() is false. Otherwise the processor decides, unless
the environment variable TTTRLIB_USE_FMA is set: \"0\", \"false\", \"FALSE\",
\"off\" or \"OFF\" switch FMA off, every other value switches it on, also on a
processor without FMA.

Returns
-------
true if FMA code is used
";

%feature("docstring") tttrlib::cpu_features::get_neon_enabled "
Whether the library uses its NEON code on this computer.

False when the NEON code is not in the build (every processor that is not 64-bit
ARM). Otherwise true, unless the environment variable TTTRLIB_USE_NEON is \"0\",
\"false\", \"FALSE\", \"off\" or \"OFF\". The variable is read at every call.

Returns
-------
true if NEON code is used
";

%feature("docstring") tttrlib::cpu_features::get_openmp_enabled "
Whether the library may run loops on several threads with OpenMP.

Without the environment variable TTTRLIB_USE_OPENMP the answer is true for a
build with OpenMP and false for a build without. With the variable set, \"0\",
\"false\", \"FALSE\", \"off\" or \"OFF\" give false and every other value gives
true, also for a build without OpenMP. The variable is read at every call.

Returns
-------
true if OpenMP is switched on
";

%feature("docstring") tttrlib::cpu_features::get_openmp_num_threads "
The number of OpenMP threads that the environment variables ask for.

TTTRLIB_NUM_THREADS is read first, then OMP_NUM_THREADS; a value that is not a
whole number above 0 is skipped.

Returns
-------
the number of threads; 0 when no variable gives one (OpenMP then takes its own
default); always 1 for a build without OpenMP
";

%feature("docstring") tttrlib::cpu_features::configure_openmp "
Set the number of OpenMP threads from the environment variables and tell how
many threads are used.

If get_openmp_enabled() is true and get_openmp_num_threads() gives a number
above 0, OpenMP is told to use that many threads. Otherwise nothing is changed.

Parameters
----------
* `verbose` :
    if true, the setting is written to the log (standard error). Default: false

Returns
-------
the number of threads: the number from the environment variables, else the
largest number OpenMP would use; 1 when OpenMP is switched off or not in the
build
";

%feature("docstring") tttrlib::data::fill_histogram "
Fill a histogram from store columns.

The columns keep their own types -- a float32 column is read as float32, a
dictionary-encoded string column as its codes -- because the fill is templated
on the accessor. Nothing is converted to double first, so a ten-million-row
float32 column does not become an 80 MB temporary on the way into a plot.

A row is counted only if the store's selection allows it AND every column
involved says the value is valid. That is one rule covering both \"this burst
is not in the current selection\" and \"this quantity was not measured here\",
and it means neither can be mistaken for data that merely fell off the axis.

Parameters
----------
* `h` :
    the histogram, whose rank must equal the number of columns
* `store` :
    the table the columns come from
* `columns` :
    one column index per axis
* `weight` :
    a column to weight by, or -1
* `n_threads` :
    0 to decide, 1 to force serial, or an explicit count
";

%feature("docstring") tttrlib::data::fill_histogram_sample "
Fill a Mean or WeightedMean histogram with a SAMPLE column, binned by the
coordinate columns.

The parameter map: each bin holds the mean of `sample` over the rows that landed
in it, rather than how many landed there. Two axis columns and a lifetime column
make a lifetime image; the same call with one axis makes a profile along it.

A row is used only if the selection allows it and every column involved -- each
axis, the sample, and the weight -- says its value is valid. The sample carries
a stricter rule than the axes do: a non-finite sample is skipped even if the
column does not mark it missing, because Welford's update is recursive and a
single NaN leaves the bin NaN for every row after it. Dropping the row loses one
measurement; keeping it loses the pixel.

Parameters
----------
* `h` :
    the histogram; its storage must be Mean or WeightedMean
* `store` :
    the table the columns come from
* `columns` :
    one column index per axis
* `sample` :
    the column being averaged
* `weight` :
    a column to weight by, or -1 (WeightedMean only)
";

%feature("docstring") tttrlib::data::category_axis_for "
A category axis over a string column's dictionary.

The bridge that lets a text column be histogrammed without the strings ever
reaching the histogram: the axis bins the integer codes, and the labels come
back from the dictionary for the tick marks.
";

%feature("docstring") tttrlib::drift_estimator::detail::estimate_shift "
tttrlib::drift_estimator::estimate_shift
Estimate the translation between `ref` and `img` (both `rows x cols`, same
modality, no aliasing concerns -- both are read only).

`max_shift` bounds the search at the full resolution (larger values grow the
coarse-level search and the margin). On return `dx`, `dy` receive the
translation (see the contract above) and `score` the mean absolute difference at
that translation; `score == 0` on a flat pair means \"no information\", not
\"perfect match\". Returns nothing.

A level count of 0 picks the pyramid depth automatically: halve until the
coarsest side is under 64 px, capped so the coarse search stays inside
`max_shift`. Sub-pixel accuracy comes from a parabolic fit through the three
finest-level SAD taps around the integer optimum; it degrades to the integer
shift when the optimum sits at the search boundary.
";

%feature("docstring") tttrlib::drift_estimator::detail::halve "
2x2 mean reduction with edge replication (the pyramid step).
";

%feature("docstring") tttrlib::drift_estimator::detail::sad_at "
Mean absolute difference of `img` sampled at (r + dy, c + dx) with edge
clamping, over the central region excluding `margin` pixels.
";

%feature("docstring") tttrlib::env::compress_on_read_enabled "
Whether the environment asks to compress the macro times of a file when it is
read.

The answer comes from the environment variable TTTR_COMPRESS_ON_READ: \"0\",
\"false\", \"FALSE\", \"off\" or \"OFF\" give false; every other value, and no
variable, give true. The library reads it once, when it is loaded, as the start
value of the setting that TTTR.get_auto_compress_on_read() tells and
TTTR.set_auto_compress_on_read() changes. This function reads the variable again
at every call and does not see that setting.

Returns
-------
true if compression on reading is asked for
";

%feature("docstring") tttrlib::env::init_auto_compress_on_read "
The same answer as compress_on_read_enabled(). The library calls it once, when
it is loaded, for the start value of TTTR.get_auto_compress_on_read().

Returns
-------
true if compression on reading is asked for by the environment
";

%feature("docstring") tttrlib::fast_gaussian::detail::gaussian_blur_fast "
tttrlib::fast_gaussian::gaussian_blur_fast
Gaussian smoothing of a `rows x cols` image with an effective sigma, three box
passes, edge-replicated boundary. Cost is independent of sigma.
";

%feature("docstring") tttrlib::fast_gaussian::detail::boxes_for_gauss "
Three odd box widths whose combined variance matches `sigma` (the standard
boxes_for_gauss construction: ideal width from 12 sigma^2 / 3, rounded to the
two nearest odd values, split by the residual).
";

%feature("docstring") tttrlib::fast_gaussian::detail::box_blur "
One separable box blur pass (rows then columns), boundary replicated: out-of-
range taps sample the border pixel, so a border pixel enters with the full
weight of every clipped tap -- the same operator as clamped-index convolution,
not a renormalised short window. Running sums, O(1) per pixel, threaded over
rows / columns. Reads `src_buf`, writes `dst_buf`, borrows `scratch` as the
intermediate (two distinct buffers: a sliding sum over a row being overwritten
in place consumes its own tail as \"entering\" values -- wrong by exactly the
pixels just written).
";

%feature("docstring") tttrlib::gradients::detail::sobel_dx "
tttrlib::gradients::sobel_dx
Horizontal Sobel derivative: the [1 2 1]^T (x) [-1 0 1] kernel, output
`dst[r][c]`, signed. Edges replicate rows and clamp columns (the border
derivative is one-sided, as the reference computes it).
";

%feature("docstring") tttrlib::gradients::detail::sobel_dy "
tttrlib::gradients::sobel_dy
Vertical Sobel derivative: the [-1 0 1]^T (x) [1 2 1] kernel, signed, same edge
contract as sobel_dx.
";

%feature("docstring") tttrlib::gradients::detail::laplace8 "
tttrlib::gradients::laplace8
Laplace-8: `8*center - sum(neighbours)` over the 3x3 neighbourhood, signed,
replicated edges. The un-sharpened second derivative -- the reference's
`Laplace` kernel, not the 4-neighbour variant.
";

%feature("docstring") tttrlib::gradients::detail::rows3 "
One row of a separable-style 3-tap gather with replicated columns: rows (r-1, r,
r+1) clamped, columns (c-1, c, c+1) clamped.
";

%feature("docstring") tttrlib::hmm_rand::unit "
Uniform in [0,1) from a counter-based hash — thread-count independent.
";

%feature("docstring") tttrlib::hmm_rand::normal "
Standard normal (Box-Muller), consuming two counter positions.
";

%feature("docstring") tttrlib::hmm_rand::gamma_variate "
Gamma(shape, 1) variate, Marsaglia-Tsang.

Shapes below 1 are handled by the standard boost $G_a = G_{a+1}U^{1/a}$ rather
than by rejection from a bounding density, because the Dirichlet concentrations
that matter here — a sparsity-inducing $\\alpha/M$ — sit exactly in that range,
where naive samplers are slowest and least accurate.
";

%feature("docstring") tttrlib::hmm_rand::dirichlet "
Dirichlet draw in place: `out[i] ~ Dir(alpha)`, normalised.
";

%feature("docstring") tttrlib::hmm_rand::slice_sample "
One univariate slice-sampling update of `x0` under `log_f` on `[lo,hi]`.

Neal (2003): draw a height under the density, widen an interval around `x0`
until it brackets the slice, then sample within it, shrinking on rejection. The
returned point is always accepted — there is no acceptance ratio and no step
size whose mis-setting silently wrecks the chain.

par: Why this and not random-walk Metropolis
    Chosen on measurement, not principle. On the lifetime conditional this
    samples, benchmarked as **effective samples per log-density evaluation**
    (the fair unit, since a slice update costs several calls):

sampler

best

worst

spread

Metropolis, step 0.02–1.5

168

17

10x

slice, w 0.02–1.5

128

62

2x

A well-tuned Metropolis beats it by ~30%, and a badly-tuned one loses by 3.6x.
Inside a Gibbs sweep the conditional's scale is not known in advance, differs
per (state, stream) and drifts as the fit moves, so the *untuned* column is the
one that applies. Matching Metropolis's best would mean carrying dual-averaging
adaptation and warm-up windows per cell; this needs none, and is correct at any
`w`.

Parameters
----------
* `w` :
    Initial interval width. A scale hint only — being wrong costs evaluations,
    never correctness.
* `max_step` :
    Cap on stepping-out expansions per side.
";

%feature("docstring") tttrlib::image_ops::detail::integral_image_u16 "
tttrlib::image_ops::integral_image_u16
Summed-area table of a uint16 image: `*sum` is a new `(rows+1)*(cols+1)` uint64
buffer in the zero-padded layout.
";

%feature("docstring") tttrlib::image_ops::detail::rect_sum_u64 "
tttrlib::image_ops::rect_sum_u64
Sum over the inclusive rectangle [r0, r1] x [c0, c1] of an integral_image_u16
table.
";

%feature("docstring") tttrlib::image_ops::detail::gaussian_blur_f64 "
tttrlib::image_ops::gaussian_blur_f64
3-box fast gaussian, sigma-independent cost, replicated edges.
";

%feature("docstring") tttrlib::image_ops::detail::estimate_drift_f64 "
tttrlib::image_ops::estimate_drift_f64
Pyramid drift estimation; fills `dx`, `dy`, returns the SAD score.
";

%feature("docstring") tttrlib::image_ops::detail::sobel_dx_f64 "
tttrlib::image_ops::sobel_dx_f64
Derivatives: signed, same extents as the input.
";

%feature("docstring") tttrlib::image_ops::detail::sobel_dy_f64 "
tttrlib::image_ops::sobel_dy_f64
";

%feature("docstring") tttrlib::image_ops::detail::laplace8_f64 "
tttrlib::image_ops::laplace8_f64
";

%feature("docstring") tttrlib::image_ops::detail::warp_affine_f64 "
tttrlib::image_ops::warp_affine_f64
Affine warp through the inverse of `matrix` (2x3 row-major forward map, OpenCV
convention); `matrix` has 6 entries.
";

%feature("docstring") tttrlib::image_ops::detail::value_histogram_f64 "
tttrlib::image_ops::value_histogram_f64
Value histogram over [lo, hi]; `*hist` receives `floor(hi-lo)+1` counts
(`*n_bins` the length). `mask` may be null and must match the image.
";

%feature("docstring") tttrlib::image_ops::detail::value_histogram_u16 "
tttrlib::image_ops::value_histogram_u16
";

%feature("docstring") tttrlib::image_ops::detail::image_moments_f64 "
tttrlib::image_ops::image_moments_f64
Intensity-weighted moments; `*out` receives 6 doubles (m00, m10, m01, m11, m20,
m02). `mask` may be null and must match.
";

%feature("docstring") tttrlib::image_ops::detail::alloc "
A buffer for an ARGOUTVIEWM output. malloc, not new[]: the wrappers (numpy.i
free_cap, rarrays.i, jsarrays.i) release it with free(), and free() on a new[]
allocation is undefined behaviour.
";

%feature("docstring") tttrlib::image_stat::value_histogram "
Value histogram over [lo, hi] (inclusive): counts how many pixels fall in each
of the floor(hi - lo) + 1 bins, pixel value v landing in bin `floor(v - lo)`.
Values outside the span are skipped (a span wider than the data is cheap; pass
the image's actual dynamic range, not the type's). `mask`, when not null, is a
rows x cols uint8 image: zero pixels are skipped. Returns the bin count so a
caller can reuse a buffer.
";

%feature("docstring") tttrlib::image_stat::value_histogram "
Overload for integer pixels: counts uint16 values over a span, same mask
contract, exact integer tally.
";

%feature("docstring") tttrlib::integral_image::integral_sum "
Summed-area table of `src` (rows x cols) into `dst` ((rows+1) x (cols+1), row-
major, dst[0..cols] and the left column zero). `U` is the accumulator type;
`dst` must be sized `(rows+1)*(cols+1)` and must not alias `src`.
";

%feature("docstring") tttrlib::integral_image::integral_sum_sqsum "
Summed-area and squared-sum tables in one pass. `sum` is `(rows+1)x(cols+1)` in
`U`; `sqsum` likewise in `V` (use double for float sources so the squares do not
overflow small integer accumulators on large images).
";

%feature("docstring") tttrlib::integral_image::rect_sum "
Sum of the axis-aligned rectangle [r0, r1] x [c0, c1] (inclusive bounds) from an
integral_sum table.
";

%feature("docstring") tttrlib::io::record_stream_supported "
True if `container_type` can be streamed into as a record stream.

False for the containers that are not a record stream at all — Photon-HDF5,
Photonscore `.photons`, BrightEyes `.ttr`, FLIM LABS — and for anything with no
encoder. A caller gets a named decline rather than a file that starts and then
cannot be finished.
";

%feature("docstring") tttrlib::io::make_stream_writer "
A stream writer for `filename`, chosen by its extension, or null.

The registry counterpart of FileFormat::write_from. Null means the format cannot
be streamed into, which is a real answer rather than a gap.
";

%feature("docstring") tttrlib::io::can_stream "
True if anything can stream into this container type.

See also: make_stream_writer
";

%feature("docstring") tttrlib::io::add_tag "
Add a tag, or replace the value of one that already exists.

Parameters
----------
* `json_data` :
    the header document
* `name` :
    tag name, e.g. \"MeasDesc_GlobalResolution\"
* `value` :
    the value; the accepted types follow `type`
* `type` :
    one of the ty* constants in TTTRHeaderTypes.h
* `idx` :
    index for repeated tags, -1 for a scalar tag
";

%feature("docstring") tttrlib::io::get_tag "
The tag `name` (optionally at `idx`), or a null json if there is none.
";

%feature("docstring") tttrlib::io::find_tag "
Position of the tag in the \"tags\" array, or -1.
";

%feature("docstring") tttrlib::io::ttr_params_from_json "
Read `json` (an object) into a TtrParams.

The properties are those declared by the `BRIGHTEYES-TTR` entry of the
`file_container` registry category, which is how a caller in any language
discovers them. An empty or blank string leaves every default in place.

Exceptions
----------
* `std::invalid_argument` :
    if `json` is not an object, if a property is not one this format has, or if
    a value is of the wrong type or out of range. A misspelled parameter that
    silently did nothing would give a wrong answer that looks like a right one.
";

%feature("docstring") tttrlib::io::calibrate_ttr "
Measure `filename's` delay line, per channel.

A full pass over the file that decodes nothing: it only histograms TDC codes.
Pass the result to read_ttr, or set TtrParams::auto_calibrate_tdc to have the
reader do both.

`params` supplies `sysclk_MHz` -- what the code space integrates to -- and
`laser_MHz`, which sets the period arrival times fold into. Without the latter
they fold into one sample-clock period instead, which is correct but not what a
decay is usually plotted against.
";

%feature("docstring") tttrlib::io::scan_ttr "
Scan `filename` and report what is in it. Does not decode events.
";

%feature("docstring") tttrlib::io::read_ttr "
Decode `filename` into per-event arrays.

With no calibration -- neither `calibration`, nor TtrParams::auto_calibrate_tdc,
nor TtrParams::tdc_ps_per_code -- micro times come out as raw TDC codes and
TtrData::micro_times_calibrated is false. See Two kinds of micro time for what
changes when one is supplied.
";

%feature("docstring") tttrlib::io::write_ttr "
Encode per-event arrays as a `.ttr` stream and write it.
What survives, exactly
Macro times, to the tick, including the absolute offset. The counter in the file
is 16 bits and the reader unwraps it by counting decreases, so the writer emits
empty records -- records the hardware itself emits whenever a sample clock ticks
and nothing happens -- to carry the counter across every gap larger than one
wrap. A file that begins 2.9e9 ticks in costs about 44000 of them, which is six
words each.

Routing channels, and the number of events.
What does not
Micro times are saturated to 8 bits, because that is the width of the TDC
payload. Saturation rather than truncation, matching the other narrow
containers: a photon that arrived late reads as late, instead of aliasing back
to early.

Order within a single macro tick is normalised to photons, then pixel, line and
frame markers -- the order a record is decoded in. Events at the same tick have
no defined order in the format, so there is nothing to preserve.
What it refuses
A photon on a channel the device does not have (outside `0..n_channels-1`), or a
marker that is not the pixel, line or frame clock. There is no field for either,
and writing a file that quietly lacks them is worse than not writing one.

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be written, or if the events cannot be represented.
";

%feature("docstring") tttrlib::io::read_bh132_header "
Read the 4-byte SPC-130 header into `data`. Returns the first record's offset.
";

%feature("docstring") tttrlib::io::read_bh_spcqc_header "
Read the SPC-QC header into `data`. Returns the first record's offset.
";

%feature("docstring") tttrlib::io::read_bh_spc600_header "
Read the first frame of an SPC-600/630 FIFO file into `data`.

Becker & Hickl (`SPC_data_file_structure.h`): the software prepends one photon
frame carrying the macro time clock in 0.1 ns units and the number of routing
bits, flagged INVALID. In 256-channel (32-bit) mode it is the same word as the
SPC-130 header (bits 0-23 clock, 27-30 routing bits, 31 invalid); in
4096-channel (48-bit) mode it is 6 bytes with the clock in bytes 2-3 and the
routing bits in byte 1. Returns the first record's offset (4 or 6). Until
2026-08-17 the frame was decoded as a record and dropped as invalid, so the
macro time resolution stayed at 1.0.
";

%feature("docstring") tttrlib::io::read_bh_set_file "
Read a \".set\" sidecar into `data`.

Extracts SP_IMG_X, SP_IMG_Y and SP_PIX_CLK as ImgHdr_PixX / ImgHdr_PixY /
BH_UsePixelClock. For SPC-QC containers SP_TAC_R and SP_ADC_RE are read as well
and define the micro time resolution the 4-byte header cannot carry.
";

%feature("docstring") tttrlib::io::parse_bh_set "
See also: read_bh_set_file, for a sidecar the caller already has.

A .spc embedded in a container has no directory to look in, so whoever unpacked
it hands the bytes over instead of a path.
";

%feature("docstring") tttrlib::io::write_bh_set_file "
Write a \".set\" sidecar from the imaging tags in `data`; false if there are
none.
";

%feature("docstring") tttrlib::io::write_spc132_header "
Write an SPC-130 header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::write_spc600_header "
Write the SPC-600/630 first frame (4 bytes, or 6 in 48-bit mode) describing
`data` to `fn`.
";

%feature("docstring") tttrlib::io::write_spcqc_header "
Write an SPC-QC header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::parse_set "
Parse a \".set\" sidecar the caller already has as bytes.

Parsing stops at `BIN_PARA_BEGIN:`. Everything after it is a binary blob of
window geometry and colours, and running a line parser over binary finds
parameters that are not there.

Never throws and never fails: a file that is not a .set simply yields no
parameters.
";

%feature("docstring") tttrlib::io::read_set_file "
See also: parse_set, for a sidecar on disk. Empty if the file cannot be read.
";

%feature("docstring") tttrlib::io::read_csv "
Read `filename` into a DataStore.

Column names come from the header row when `has_header`, and are `f0`, `f1`, ...
otherwise. Types are inferred per column; a column that is not numeric or
boolean becomes a dictionary-encoded text column, which is both the compression
and what makes it histogrammable.

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be read or is not rectangular.
";

%feature("docstring") tttrlib::io::read_csv_into "
Read into an existing store.

For language bindings. Returning by value makes SWIG copy-construct the result,
and for a table that is most of the memory in the process that is a second copy
of the whole thing at the moment of peak usage -- exactly what building the
store directly was meant to avoid.
";

%feature("docstring") tttrlib::io::infer_csv_columns "
What the reader would infer, without building the store.

For a caller that wants to show the user a type per column before committing to
loading a large file.
";

%feature("docstring") tttrlib::io::read_csv_column_names "
Column names, from the header row or generated. Cheap: reads one line.
";

%feature("docstring") tttrlib::io::write_csv "
Write `store` to `filename` as CSV.

The store's own columns only: CSV is one table, and a store is a tree. Pass
`store.group(\"path\")` to write a sub-table.

Goes to a temporary beside the target and is renamed into place, so a failed
write never leaves a half file where a good one was.

Returns
-------
false if the file could not be written, if a name in CsvWriteOptions::columns is
not a column, if the columns disagree about how many rows there are, or if
CsvQuoting::Never was asked for and a value needs quoting. The reason goes to
stderr.
";

%feature("docstring") tttrlib::io::write_csv_string "
See also: write_csv, into a string rather than a file.

For a caller that is about to put the text somewhere that is not a filesystem --
a socket, a clipboard, a test. The whole table is in memory twice at the moment
it returns, which is exactly why the file path does not go through here.

Exceptions
----------
* `std::runtime_error` :
    where write_csv would return false.
";

%feature("docstring") tttrlib::io::read_cz_confocor3_header "
Read the ConfoCor3 header into `data`. Returns the offset of the first record.
";

%feature("docstring") tttrlib::io::write_cz_confocor3_header "
Write a ConfoCor3 header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::flimlabs_flavour "
What `filename's` magic says it is, without decoding it.

Recognises only the two time taggers; the four analysis formats sharing the
envelope report FLIMLABS_NOT, because a container that cannot read them should
not claim them. The record size is checked against the file length as well, so a
truncated or mislabelled file is not accepted on four bytes alone.
";

%feature("docstring") tttrlib::io::read_flimlabs "
Decode `filename` into per-event arrays, in time order.

Exceptions
----------
* `std::runtime_error` :
    if the file is not a FLIM LABS time tagger, if an `STT1` header does not
    state its laser period -- without which there is no tick to quantise to, and
    inventing one would silently rescale every time in the file -- or if the
    header declares a detector index that collides with a marker code.
";

%feature("docstring") tttrlib::io::photon_hdf5_available "
True when tttrlib was built with Photon-HDF5 support (`BUILD_PHOTON_HDF`). The
functions below all fail cleanly when it is false.
";

%feature("docstring") tttrlib::io::known_photon_hdf5_field "
Whether the specification defines `group.name`, and its description.

The description is not decoration: a Photon-HDF5 validator compares each node's
TITLE against the official text for that path, so a field written without it --
or with a paraphrase -- makes the whole file invalid. Returns nullptr for
anything not in the specification, which is the writer's signal to leave it out.
";

%feature("docstring") tttrlib::io::read_photon_hdf5_metadata "
Read every metadata group in the file.

Photon-HDF5 carries far more than `/setup` and `/identity`: `/sample`,
`/provenance`, `/photon_data/measurement_specs` and its nested
`detectors_specs`, plus root-level fields such as `description` and
`acquisition_duration`. All of it is reported -- it is precisely the part a
caller cannot reconstruct from the photons.

Photon arrays are told apart from metadata by size: a 1-D dataset longer than
1024 elements is a measurement, not a description of one.

Returns an empty list if the file has no metadata, or cannot be opened.
";

%feature("docstring") tttrlib::io::read_photon_hdf5_photons "
Read the `/photon_data` arrays.

Exceptions
----------
* `std::runtime_error` :
    if the file cannot be opened.
";

%feature("docstring") tttrlib::io::write_photon_hdf5 "
Write a Photon-HDF5 v0.5 file.

Parameters
----------
* `filename` :
    Output filename.
* `macro_times`, `routing_channels`, `micro_times`, `n_events` :
    The photon arrays.
* `setup` :
    Mandatory metadata; see PhotonHdf5Setup.

Returns
-------
false if the file could not be created, or HDF5 support is absent.
";

%feature("docstring") tttrlib::io::hdf5_table_available "
True when tttrlib was built with HDF5 support (`BUILD_PHOTON_HDF`). The
functions below all fail cleanly when it is false.
";

%feature("docstring") tttrlib::io::read_hdf5_table_into "
Read a columnar HDF5 table into `out`.

Every 1-D dataset in `group` becomes a column, keeping its stored type: float64,
float32, the signed and unsigned integers, and variable-length strings, which
become a dictionary-encoded text column.

Two conventions, both optional:

*   a `columns` attribute on the group listing the column names in order, so a
    table does not silently come back alphabetised;
*   a `<name>__mask` dataset of one byte per row, zero where the value is
    missing, which becomes the column's validity mask. A NaN in a float column
    says the same thing without it; the mask is what lets an INTEGER column have
    missing values at all.

Datasets that are not 1-D, and any whose length differs from the first column's,
are skipped rather than truncated: a ragged table is a mistake somewhere
upstream and quietly shortening it hides which.

Sub-groups become groups of the store, recursively, so a file written from a
tree comes back as that tree. Which children are descended into: the ones the
writer named in the group's `groups` attribute, always -- that is how a group
holding no columns of its own survives -- plus any other that has a table
somewhere inside it. A group with nothing table-shaped under it is skipped
rather than turned into an empty node, so a Photon-HDF5 or data-frame file read
at the root gives back the parts that are tables and ignores the rest.

Parameters
----------
* `with_groups` :
    false to read only this group's own columns, as before there was a tree to
    read.

Exceptions
----------
* `std::runtime_error` :
    if the file or group cannot be read.
";

%feature("docstring") tttrlib::io::read_hdf5_table_into "
See also: read_hdf5_table_into, reading only some columns and some rows.

Both knobs are native, not a slice of a whole read. One dataset per column is
already the layout, so a column subset is a shorter loop and the datasets not
asked for are never opened. A row range is a hyperslab, which HDF5 resolves to
the chunks it falls in -- nothing is read and discarded. hdf5_bytes_read is how
that claim is checked rather than asserted.

Parameters
----------
* `columns` :
    empty for every column. Matched per node, so a name in one group and not
    another leaves that other group with fewer columns rather than making the
    read an error.
* `first_row` :
    the first row of every table in the tree.
* `n_rows` :
    how many, or 0 for \"to the end\". Each table is clamped to its own length,
    so a group shorter than `first_row` comes back empty rather than throwing --
    the same rule the native format follows.

The store that comes back reports the window's length as its `n_rows`. It is a
window, not the file: writing it back would write the window.
";

%feature("docstring") tttrlib::io::hdf5_bytes_read "
How many bytes this reader has moved since the process started.

The counterpart of store_bytes_read, and here for the same reason: \"the
columns you did not ask for were never read\" is a claim about work not done,
and a wall clock on a warm page cache measures the cache. Take a difference
around one call and compare it to a difference around another.

Counts payload -- values, codes, masks -- and not the structure HDF5 reads to
find them.
";

%feature("docstring") tttrlib::io::read_hdf5_table "
See also: read_hdf5_table_into. Returns by value, which for a large table means
    a second copy at the peak -- prefer the in-place form from a binding.
";

%feature("docstring") tttrlib::io::read_hdf5_table_columns "
The column names, in order, without reading any data.
";

%feature("docstring") tttrlib::io::write_hdf5_table "
Write a store as a columnar HDF5 table.

Each column becomes one dataset of its own type, plus a `__mask` dataset for any
column that has one, plus the `columns` attribute recording the order. Only the
SELECTED rows are written when the store has a selection, so exporting a gated
subset needs no intermediate table.
What a write replaces
**Writing a group replaces that group and everything under it.** Writing
`/results` holding `{a, b}` over a `/results` that held `{a, b, c}` leaves `c`
gone, and takes any sub-group of `/results` with it. Merging column-wise is a
caller's decision, never the writer's: a table that silently keeps a stale
column from a previous run is worse than one that lost it, because it looks
current.

Under Hdf5WriteMode::Update every OTHER group in the file is left alone, so a
file is built one group at a time. Writing the root would replace the file's
whole content, because the root is a group like any other -- and the root is
also the default, so that is the one case where the rule destroys a file nobody
asked to destroy. `Update` therefore REFUSES a root write when the file already
holds groups, and names them; write beside them by naming a group, or say
Hdf5WriteMode::Truncate to mean \"replace the file\".

A write never half-happens: it goes to a temporary and is moved into place, so a
failure leaves what was there before readable and unchanged.

note: HDF5 does not reclaim freed space inside a file, so repeatedly replacing a
    group in a multi-group file grows it. That is inherent to the format;
    `h5repack` is the answer. (Replacing the root does not grow anything -- it
    writes a new file and renames it over the old one.)

note: HDF5 without SWMR is single-writer. Nothing here defends against a second
    process writing the same file at the same time.

Parameters
----------
* `compression` :
    0 for none, 1-9 for gzip. Chunked at 1 MB per chunk, which is what makes a
    column readable back without inflating the whole file. Defaults to none:
    level 4 costs roughly thirty times the write to save eight percent of the
    size, on files written once and read repeatedly.
* `mode` :
    Hdf5WriteMode. `Update` on a file that exists and is not HDF5 returns false
    and leaves it untouched -- ask for `Truncate` to replace a file of unknown
    provenance.
";

%feature("docstring") tttrlib::io::hdf5_table_groups "
What tables does this file hold?

Full paths, in file order, `\"/\"` for a table at the root. A group holds a
table when it has at least one 1-D dataset and every 1-D dataset in it is the
same length; sub-groups are ignored, so a root table with a `/meta` group beside
it lists as both.

Answers rather than complains: a file that is not HDF5, one written as a data
frame, or one with no table anywhere gives an empty vector and prints nothing.
Probing a foreign file is a normal thing for a caller to do.
";

%feature("docstring") tttrlib::io::hdf5_table_has "
Whether one particular group holds a table. Agrees with hdf5_table_groups for
every group, and is silent on any input.
";

%feature("docstring") tttrlib::io::hdf5_table_remove "
Drop a group and everything under it.

False when the file is not ours, the group is not there, or it could not be
removed. At the root -- which cannot be unlinked -- this removes the table the
root holds and leaves its sub-groups, each of which is its own table.

note: HDF5 does not shrink when something is deleted; the space stays in the
    file. `h5repack` reclaims it.
";

%feature("docstring") tttrlib::io::mat_data_type_size "
Bytes per element of an miTYPE, 0 for a type that is not a plain array.
";

%feature("docstring") tttrlib::io::zlib_inflate "
zlib (RFC 1950) decompression of `n_data` bytes.

Exceptions
----------
* `std::runtime_error.` :
";

%feature("docstring") tttrlib::io::zlib_deflate "
zlib (RFC 1950) compression: LZ77 over a 32 KiB window, fixed Huffman codes.
";

%feature("docstring") tttrlib::io::read_ptu_header "
Read a PTU header into `data`.

Parameters
----------
* `tttr_record_type` :
    receives the record encoding named by the header.

Returns
-------
the offset of the first record.
";

%feature("docstring") tttrlib::io::read_ht3_header "
Read an HT3 header into `data`. Returns the offset of the first record.
";

%feature("docstring") tttrlib::io::write_ptu_header "
Write a PTU header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::write_ht3_header "
Write an HT3 header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::pto_classify_path "
What a path holds: its bytes where they say, its name where they do not.

The name proposes and the bytes dispose. A file some photon format claims by
extension is offered to the sniffers, and which one it is comes back as that
format's own name -- `spc-130` rather than `spc`, which four of them claim. A
file no photon format claims is never sniffed at all: several of them recognise
a container by little more than its record size dividing evenly, and would take
a small `.png` for a photon stream.

Everything else falls back to a table of extensions, and anything that table
does not know -- including a photon file whose contents were not recognised --
is an `attachment` encoded `raw`: carried, named, and left alone.

Costs one open of the first few kilobytes, and nothing at all for a path that is
not there.
";

%feature("docstring") tttrlib::io::pto_read_events "
Read a range of events out of a photon object, into a TTTR.

Uses the object's cues to seek: the nearest cue at or before `first_event` says
where the decode starts, and the nearest one at or after the end says where it
stops. Without cues this decodes the whole payload and slices it -- correct, and
no faster than opening the whole thing, which is the right way for an advisory
index to be absent.

`spec` is a container path, optionally naming an object after a `|`:
`run.pto/m001.ptu`. `n_events` of 0 means \"to the end of the payload\".

The same range is reachable through the reader-parameter mechanism, which is
what a binding will normally use and what PtoFile registers a schema for:
`TTTR::set_container_parameters(R\"({\"first_event\": 0, \"n_events\":
100})\")`.

Returns
-------
1 on success, 0 on failure.
";

%feature("docstring") tttrlib::io::read_sm_header "
Read the SM header into `data`. Returns the offset of the first record.
";

%feature("docstring") tttrlib::io::write_sm_header "
Write an SM header describing `data` to `fn`.
";

%feature("docstring") tttrlib::io::table_format_of "
Which format a spec names, from the file rather than from its name.

Content first and the extension only as a tie-break, because an extension is a
claim and the bytes are the fact. `.dstore` and PTO have magic; HDF5 has its
signature; CSV has none and never will, so it is the one that is decided by
extension -- which is worth knowing before relying on it.

`Unknown` for a file that is none of them, including one that does not exist.
The callers below turn that into an error naming the spec; this function does
not, because a caller may be asking rather than opening.
";

%feature("docstring") tttrlib::io::table_format_name "
The reader's name for a format, for a message a human has to act on.
";

%feature("docstring") tttrlib::io::read_table_into "
Read a table, or part of one, whatever format it is in.

Parameters
----------
* `spec` :
    `path`, or `path/object` for a store inside a PTO.
* `group` :
    read this group as the root; empty for the whole file. Leading and trailing
    separators are optional, and HDF5's `/results` and the native format's
    `results` both work on either -- the one place the two formats' own listings
    disagree, normalised here so a path taken from one can be handed to the
    other.
* `columns` :
    read only these; empty for all of them. Matched per node, so a name in one
    group and not another leaves that group with fewer columns rather than
    making the read an error.
* `first_row` :
    skip this many rows of every table read.
* `n_rows` :
    how many, or 0 for all of them on. Each table is clamped to its own length,
    so a group shorter than `first_row` comes back empty.

Exceptions
----------
* `std::runtime_error` :
    if the spec names no readable table, naming the spec and what was looked
    for. It never returns an empty store to mean \"could not read\", because
    that cannot be told from an empty table.

CSV takes neither `group` nor a row range -- it is one flat table with no tree
-- and asking for either throws rather than being ignored. A knob that silently
does nothing is worse than one that is not there.
";

%feature("docstring") tttrlib::io::read_table "
See also: read_table_into. Returns by value, which for a large table means a
    second copy at the peak -- prefer the in-place form from a binding.
";

%feature("docstring") tttrlib::io::write_table "
Write a store as a table, in the format the spec names.

The format comes from the **extension** here and not from the content, since the
file need not exist yet. That is the one asymmetry with read_table and it is
inherent: there is nothing to sniff.

Parameters
----------
* `group` :
    write into this group; empty for the root.
* `replace_file` :
    true to recreate the file, so it holds only what is written now. False --
    the default -- keeps whatever else is in it and replaces the group being
    written, which is how a file is built one group at a time.
`.dstore` and CSV hold one tree and one table respectively, so a partial write
is not something they can do: writing either replaces the file, and `group` on
them throws rather than being ignored.
";

%feature("docstring") tttrlib::io::table_groups "
Every group path in the table, depth first. Empty for a spec that names no table
-- a question, unlike read_table, so it is silent on any input.
";

%feature("docstring") tttrlib::io::table_columns "
The column names of one group, in order, without reading any data.
";

%feature("docstring") tttrlib::io::table_has "
Whether the spec names a readable table, and that group in it. Silent on any
input, including files that are not tables: probing is a normal thing to do.
";

%feature("docstring") tttrlib::ndimage::shape_size "
Number of elements of an array of shape `shape`.
";

%feature("docstring") tttrlib::ndimage::extend_line "
Fill the `size_before` and `size_after` padding around a line of `line_length`
values that starts at `buffer + size_before`, the way NI_ExtendLine does for
`mode` (a single-element line in `kMirror` is treated as `kNearest`).
";

%feature("docstring") tttrlib::ndimage::map_filter_index "
Map coordinate `cc` on an axis of length `len` into `[0, len)` for an N-D
footprint filter; sets `outside` (and leaves `cc` unspecified) when the mode is
constant and `cc` falls off the array.
";

%feature("docstring") tttrlib::ndimage::correlate1d "
`scipy.ndimage.correlate1d`: `out[i] = sum_j w[j] * in[i + j - nw/2 - origin]`
along `axis`, the line extended by `mode`/`cval`.
";

%feature("docstring") tttrlib::ndimage::uniform_filter1d "
Running-sum box mean of `size` samples along `axis` (NI_UniformFilter1D).
";

%feature("docstring") tttrlib::ndimage::min_or_max_filter1d "
Sliding minimum (`minimum = true`) or maximum along `axis`, Richard Harter's
ascending-minima deque (NI_MinOrMaxFilter1D).
";

%feature("docstring") tttrlib::ndimage::gaussian_kernel1d "
The 1-D Gaussian kernel of `gaussian_filter1d` for derivative `order` and half-
width `radius`, *already reversed* for use with correlate1d (scipy reverses it
because it correlates rather than convolves).
";

%feature("docstring") tttrlib::ndimage::correlate "
`scipy.ndimage.correlate` with an N-D weights array of shape `wshape` (same rank
as `shape`) and one origin per axis.
";

%feature("docstring") tttrlib::ndimage::min_or_max_filter "
Minimum or maximum over a boolean footprint (NI_MinOrMaxFilter without the grey
`structure` offsets). `cval` must already be cast to the caller's dtype.
";

%feature("docstring") tttrlib::ndimage::rank_filter "
The `rank`-th smallest value over a boolean footprint (NI_RankFilter /
NI_Select): `rank = n/2` of the footprint's `n` true elements is the median.
";

%feature("docstring") tttrlib::ndimage::label "
`scipy.ndimage.label`: connected components of the nonzero pixels of `in`,
connected through the symmetric 3x...x3 `structure`. Labels are numbered 1..n in
the order of each component's first pixel in a C-order scan, which is the order
scipy's merge-table compaction produces. Returns n.
";

%feature("docstring") tttrlib::ndimage::find_objects "
Bounding boxes of labels 1..`max_label` (`find_objects`): `2 * ndim` entries per
label, `[start_0, stop_0, start_1, stop_1, ...]`, or all `-1` for a label that
does not occur. Labels outside 1..max_label are ignored.
";

%feature("docstring") tttrlib::ndimage::binary_erosion "
`scipy.ndimage.binary_erosion` (and, with `invert`, the erosion of the
complement that binary_dilation is built on; the caller reflects the structure
and origins first, as scipy does). Outside the array the input reads as
`border_value`. Where `mask` is given and zero the output keeps the input.
`iterations < 1` repeats until nothing changes. Returns whether the last pass
changed anything.
";

%feature("docstring") tttrlib::ndimage::euclidean_feature_transform "
Exact Euclidean feature transform (Maurer, Qi & Raghavan 2003, scipy's
NI_EuclideanFeatureTransform): for every element, the coordinates of the nearest
zero element of `in`. `features` has `ndim * size` int32 entries, component-
major (the layout of scipy's `(ndim,) + shape` index array). `sampling` (one
spacing per axis) may be null.
";

%feature("docstring") tttrlib::ndimage::spline_filter1d "
In-place B-spline prefilter of order 2..5 along `axis` (NI_SplineFilter1D).
";

%feature("docstring") tttrlib::ndimage::map_coordinates "
Sample the (prefiltered) array at `n_points` coordinates; `coordinates` is `ndim
* n_points`, axis-major (`map_coordinates`' layout).
";

%feature("docstring") tttrlib::ndimage::shift "
`scipy.ndimage.shift` on a prefiltered array: `out[i] = in(i - shift)`, output
shape = `shape` minus `2 * nprepad` per axis.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_correlate1d "
tttrlib::ndimage_ops::ndi_correlate1d
correlate1d over a flat C-order array of shape `shape` (see NdImage.h).
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_uniform_filter1d "
tttrlib::ndimage_ops::ndi_uniform_filter1d
uniform_filter1d (running box mean) along `axis`.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_min_or_max_filter1d "
tttrlib::ndimage_ops::ndi_min_or_max_filter1d
Sliding minimum (`minimum != 0`) or maximum of `size` samples along `axis`.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_correlate "
tttrlib::ndimage_ops::ndi_correlate
N-D correlate with flat `weights` of shape `wshape`.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_min_or_max_filter "
tttrlib::ndimage_ops::ndi_min_or_max_filter
Minimum (`minimum != 0`) or maximum over a flat boolean footprint.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_rank_filter "
tttrlib::ndimage_ops::ndi_rank_filter
The `rank`-th smallest value over a flat boolean footprint.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_label "
tttrlib::ndimage_ops::ndi_label
Connected-component labels (int64, 0 = background) and their count.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_find_objects "
tttrlib::ndimage_ops::ndi_find_objects
Bounding boxes of labels 1..max_label, `2 * ndim` entries each, -1 if absent.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_binary_erosion "
tttrlib::ndimage_ops::ndi_binary_erosion
Binary erosion, or with `invert` the dilation scipy builds from it. An empty
`mask` means no mask. `changed` reports the last pass.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_euclidean_feature_transform "
tttrlib::ndimage_ops::ndi_euclidean_feature_transform
Exact Euclidean feature transform; `ndim * size` int32 coordinates, component-
major. An empty `sampling` means unit spacing.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_spline_filter1d "
tttrlib::ndimage_ops::ndi_spline_filter1d
B-spline prefilter along `axis`, returned as a new array.
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_map_coordinates "
tttrlib::ndimage_ops::ndi_map_coordinates
Sample a prefiltered array at `n_points` coordinates (`ndim * n_points`, axis-
major).
";

%feature("docstring") tttrlib::ndimage_ops::detail::ndi_shift "
tttrlib::ndimage_ops::ndi_shift
`scipy.ndimage.shift` of a prefiltered (and `nprepad`-padded) array.
";

%feature("docstring") tttrlib::qreigen_detail::balance "
Balance a real matrix in-place so that adjacent row/column norms are comparable.
Stores the diagonal scaling in `scale` (Parlett & Reinsch).
";

%feature("docstring") tttrlib::qreigen_detail::hessenberg "
Reduce A to upper Hessenberg form using Householder reflections. Stores
accumulated similarity transform in Z (n*n, row-major). On return, A is upper
Hessenberg and Z contains Q such that original_A = Z * H * Z^T.
";

%feature("docstring") tttrlib::qreigen_detail::francis_qr "
Francis double-shift QR iteration on upper Hessenberg matrix H. Accumulates
Schur vectors in Z. Eigenvalues in wr (real) and wi (imag). Returns false if a
block failed to deflate within the iteration budget, in which case the
eigenvalues below that block are not computed.
";

%feature("docstring") tttrlib::qreigen_detail::compute_eigenvectors "
Eigenvectors of a real matrix by inverse iteration on `A - lambda*I`, in complex
arithmetic. On return, `evecs[i*n + j]` is component i of eigenvector j,
normalised to unit length.

Inverse iteration is what LAPACK does, and for a reason. Reading the null vector
straight off the elimination cannot work here: with lambda an eigenvalue, `A -
lambda*I` is singular only up to rounding, so the \"zero\" pivot is a rounding-
level number whose *value* is noise, and the back-substituted vector inherits
that noise in every component. One solve against a perturbed factorisation
instead amplifies the null direction by 1/eps and drowns the rest; two more
solves clean up what is left.

The pivot floor is the whole mechanism, not a guard: a pivot smaller than
eps*||A|| is replaced by that floor, which is precisely the perturbation that
turns the singular solve into a large, well-defined step along the eigenvector.

Parameters
----------
* `Hess` :
    the upper Hessenberg form, n*n row-major
* `Q` :
    the orthogonal factor with `A = Q * Hess * Q^T`

Iterating on the Hessenberg form rather than on A is what keeps this affordable.
A dense LU costs O(n^3) per eigenvalue and so O(n^4) for the basis; a Hessenberg
LU has exactly one nonzero to eliminate per column, so it costs O(n^2), and the
whole basis costs O(n^3) — the same order as the QR iteration that produced the
eigenvalues. At n = 100 that is the difference between 42 ms and under 1 ms.
";

%feature("docstring") tttrlib::rank_filters::detail::median_filter "
tttrlib::rank_filters::median_filter
Median of each pixel's window; `src` and `dst` are `rows x cols`, must not
alias. Odd windows, so the median is always an actual sample value.

Integer pixels on a square window run the sliding-histogram path (exact -- the
histogram *is* the window multiset); everything else sorts the gathered window.
";

%feature("docstring") tttrlib::rank_filters::detail::min_filter "
tttrlib::rank_filters::min_filter
Minimum of each pixel's window (morphological erosion). The 5x5 square takes the
separable two-pass path (min of row-mins, exact); the rhomb and the 3x3 square
gather.
";

%feature("docstring") tttrlib::rank_filters::detail::max_filter "
tttrlib::rank_filters::max_filter
Maximum of each pixel's window (morphological dilation). The 5x5 square takes
the separable two-pass path (max of row-maxes, exact); the rhomb and the 3x3
square gather.
";

%feature("docstring") tttrlib::rank_filters::detail::midpoint_filter "
tttrlib::rank_filters::midpoint_filter
Midpoint of each pixel's window: `(max + min) / 2`, the reference's midpoint
denoise (best on impulse pairs, worst on salt-and-pepper). Square 5x5 window
takes the separable two-pass path for both extremes at once; the rhomb and the
3x3 square gather. For integer `T` the result rounds towards zero, matching
plain `(a + b) / 2` arithmetic.
";

%feature("docstring") tttrlib::rank_filters::detail::gather "
Gather the window taps at (r, c) with replicated edges into `w`, in a fixed
order; returns the tap count.
";

%feature("docstring") tttrlib::rank_filters::detail::median_square_hist "
Sliding-histogram median (Huang) for a square window, integer pixels.

The histogram *is* the window multiset, so the median it yields is the same
value the sorted gather yields -- exactness is structural, and the brute-force
test pins it. `median` carries the current order statistic and `lt` the count of
window values below it; each slide moves one column (2R+1 cells), then at most a
few histogram bins rebalance -- amortised O(1) instead of a 25-element sort per
pixel (measured ~9x on the 5x5 512x512 bench). Clamped edges keep the multiset
identical to the gather, duplicates included.

Rows run in stripes (threaded above the stripe threshold): the scan is
sequentially dependent *along* a row, but two row stripes at least `2r+1` apart
share no window cells, so each stripe starts its own histogram from scratch and
produces identical output to the serial scan.
";

%feature("docstring") tttrlib::rank_filters::detail::extreme_rows "
One axis of a separable min or max, row-major both ways: the horizontal pass
scans each row, the vertical pass folds the 2r+1 source rows of each output row
into an accumulator row. Both are plain row-major sweeps, so no transpose
(tried, measured slower than the 9-tap gather it replaced).
";

%feature("docstring") tttrlib::rank_filters::detail::extreme_square "
Separable extreme over a square window: min and max are separable, so 2(2r+1)
comparisons replace the (2r+1)^2-tap gather. Exactness is structural (min of
mins), which the brute-force test pins.
";

%feature("docstring") tttrlib::resize_image::detail::axis_map "
tttrlib::resize_image::axis_map
";

%feature("docstring") tttrlib::resize_image::detail::resize_area "
tttrlib::resize_image::resize_area
Area (box-average) resize, `rows x cols` -> `drows x dcols`. Each output pixel
is the overlap-weighted average of the source rectangle `[dr*rows/drows,
(dr+1)*rows/drows) x [dc*cols/dcols, ...)`; the weights are separable, so the
kernel is two 1-D passes over precomputed per-axis tables (H into a double
buffer, V into `dst`). Fractional scales and upscales fall out of the same
tables. Accumulation is double.
";

%feature("docstring") tttrlib::resize_image::detail::resize_bilinear "
tttrlib::resize_image::resize_bilinear
Bilinear resize, `rows x cols` -> `drows x dcols`. The per-axis (index0, index1,
alpha) tables are built once per call; the inner loop is two lerps per output
pixel.
";

%feature("docstring") tttrlib::resize_image::detail::resize_bicubic "
tttrlib::resize_image::resize_bicubic
Bicubic resize (Keys a = -0.5): sharper upscaling than bilinear -- the
publication-figure path, not the analysis path. Per-axis 4-tap tables are built
once per call; the kernel is a 4x4 weighted sum per output pixel. Note the
weights sum to 1 only up to the kernel's own negative lobes (overshoot near
sharp edges is the point of a cubic; values may leave the input range, so
integer `T` output clamps by truncation of the cast).
";

%feature("docstring") tttrlib::resize_image::detail::bilinear_tables "
Per-output-pixel (index0, index1, alpha) pairs for bilinear: source coordinate
`s = (i + 0.5) * scale - 0.5` in pixel centres, clamped.
";

%feature("docstring") tttrlib::resize_image::detail::cubic_weights "
Cubic interpolation weights (Keys, a = -0.5 -- the OpenCV INTER_CUBIC kernel)
for a fractional distance d in [0, 1), taps ordered so that tap k weights source
index `idx - 1 + k`.
";

%feature("docstring") tttrlib::resize_image::detail::cubic_tables "
Per-axis cubic tables: for each output index, the anchor index and the four
weights of taps anchor-1 .. anchor+2, all clamped into the source.
";

%feature("docstring") tttrlib::sim_detail::qnorm "
Integral of the standard normal from x to infinity (ccmath qnorm), for
random_erfc.
";

%feature("docstring") tttrlib::sim_detail::random_erfc "
Random number with p(x) ~ erf(x/sqrt(2)); the legacy surface penetration depth.
This is the zero-drift special case of `random_entry_depth` and is kept as its
own sampler so that a no-flow run consumes exactly the random numbers it always
did.
";

%feature("docstring") tttrlib::sim_detail::std_phi "
Standard-normal PDF.
";

%feature("docstring") tttrlib::sim_detail::std_Phi "
Standard-normal CDF.
";

%feature("docstring") tttrlib::sim_detail::influx_weight "
Per-area influx weight across a surface, `E[s+]` for `s ~ N(mu, sigma^2)`.

A molecule at depth `y > 0` outside the surface enters if its inward normal
displacement `s` exceeds `y`, so the influx per unit area is `integral_0^inf P(s
> y) dy = E[s+] = mu*Phi(mu/sigma) + sigma*phi(mu/sigma)`, with `mu = -(v .
n_out)*dt` (positive on the upstream face) and `sigma = sqrt(2*D*dt)`.

At `mu = 0` this is `sigma/sqrt(2*pi)` — exactly the diffusion-only formula the
simulator used before flow existed.
";

%feature("docstring") tttrlib::sim_detail::random_entry_depth "
Sample the entry depth `h >= 0` with density proportional to `Q((h-mu)/sigma)`.

Rejection against a uniform envelope on `[0, max(mu,0) + 8*sigma]`; the
truncation error is `Q(8) ~ 6e-16`. At `mu = 0` callers use `random_erfc`
instead, so the no-flow path keeps its historical random-number stream.
";

%feature("docstring") tttrlib::simd::f_madd "
Fused multiply-add written as separate operations: correctness here does not
depend on the compiler contracting them, and letting it do so where it can is
free.
";

%feature("docstring") tttrlib::simd::backend "
Name of the backend actually compiled in (for tests and reporting).
";

%feature("docstring") tttrlib::SimKinetics::sim_occupation_fractions "
Occupation-time fractions of an n-state chain over one window.

SWIG flattens the namespace, so this carries the Sim prefix the rest of the
subsystem uses rather than claiming a bare `occupation_fractions` in tttrlib.

Draws `n_samples` independent windows. Each starts in a state drawn from `p0`
and is advanced by the standard Gillespie construction -- an exponential hold
whose rate is the state's total exit rate, then a target chosen in proportion to
that state's outgoing rates -- accumulating the time spent in each state. The
final, truncated sojourn counts: a window that never leaves its starting state
has spent all of it there, which is exactly the slow-exchange limit a two-moment
approximation cannot represent.

Parameters
----------
* `k` :
    row-major source->target rates, `n_states * n_states`; diagonal ignored.
* `n_states` :
    number of states.
* `window` :
    observation window, in the reciprocal of the rate unit.
* `n_samples` :
    independent windows to draw.
* `p0` :
    initial state distribution; empty means uniform.
* `seed` :
    RNG seed.

Returns
-------
`n_samples * n_states` fractions, row-major, each row summing to one.
";

%feature("docstring") tttrlib::SimKinetics::sim_state_at_times "
State of the chain at each of a set of observation times.

The companion to sim_occupation_fractions, for when the question is not how long
a window spent in each state but *which state it was in* at the moments
something was observed -- a photon arriving, say. The chain is walked by the
same Gillespie construction and read off at each time.

Times must be ascending and are absolute, not gaps. A photon-by-photon analysis
has them already.

Parameters
----------
* `k` :
    row-major source->target rates, `n_states * n_states`; diagonal ignored.
* `n_states` :
    number of states.
* `times` :
    ascending observation times, in the reciprocal of the rate unit.
* `p0` :
    initial state distribution; empty means uniform.
* `seed` :
    RNG seed.

Returns
-------
one state index per entry of `times`.
";

%feature("docstring") tttrlib::string_encoding::utf8_to_native "
Convert UTF-8 string to native system encoding (ISO-8859-1 on Windows/Linux)

Parameters
----------
* `utf8_str` :
    UTF-8 encoded string

Returns
-------
Native encoded string
";

%feature("docstring") tttrlib::string_encoding::native_to_utf8 "
Convert native system encoding (ISO-8859-1) to UTF-8.

Parameters
----------
* `native_str` :
    Native encoded string

Returns
-------
UTF-8 encoded string
";

%feature("docstring") tttrlib::string_encoding::iso_8859_1_to_utf8 "
Convert ISO-8859-1 string to UTF-8.

Parameters
----------
* `iso_str` :
    ISO-8859-1 encoded string

Returns
-------
UTF-8 encoded string
";

%feature("docstring") tttrlib::string_encoding::utf8_to_iso_8859_1 "
Convert UTF-8 string to ISO-8859-1.

Parameters
----------
* `utf8_str` :
    UTF-8 encoded string

Returns
-------
ISO-8859-1 encoded string
";

%feature("docstring") tttrlib::util::sha256_hex "
Lowercase hex SHA-256 of a string.
";

%feature("docstring") tttrlib::util::sha256_file_hex "
Lowercase hex SHA-256 of a file's bytes; \"\" when it cannot be read.
";

%feature("docstring") tttrlib::warp_affine::detail::warp_affine "
tttrlib::warp_affine::warp_affine
Bilinear warp of `src` (rows x cols) into `dst` (same extent) through the
inverse of `matrix` (forward map, 2x3 row-major: `[m00 m01 m02; m10 m11 m12]`).
Border replicates. Throws on a singular matrix rather than emitting a garbage
image.
";

%feature("docstring") tttrlib::warp_affine::detail::invert "
Invert a 2x3 row-major affine map; false when singular.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_root_weight "
`sqrt(w)` where `bounds` is non-zero, 1 elsewhere: what the detailed-balance
flux reads. Empty `weight` means w = 1 (the plain Smoluchowski form).

Exceptions
----------
* `std::invalid_argument` :
    if `weight` is not ng^3 long, or is not positive and finite somewhere in the
    domain -- a zero weight is a voxel the dye can never occupy, which is a
    bound, not a weight.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_sweep "
One explicit sweep of `dp/dt = div(D grad p) - k p`, writing into `nxt`.

The outer loop runs over x-slabs, so each thread writes a disjoint region and no
synchronisation is needed. The outer shell is left at zero: the 7-point stencil
cannot be evaluated there, and leaving it *alone* instead would keep two-steps-
ago state alive in a ping-pong buffer -- stale data that never decays and never
diffuses, silently added into every population sum.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_sweep_weighted "
One explicit sweep with the detailed-balance flux, writing into `nxt`.

p_c = decay_c [p_c - sum_m h_cm (r_m/r_c p_c - r_c/r_m p_m)]`, `h_cm = 0.5 (d_c
+ d_m) b_m`,`r = sqrt(w)`from lattice_root_weight(). At`p = w`every bracket is
zero, so with`decay = 1` the weight field is a fixed point of the *discrete*
step to roundoff. Same threading and shell handling as lattice_sweep().
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_adjoint_sweep "
One adjoint sweep: pbar_prev = A^T pbar, and the parameter gradients.

Written as a *gather* over every voxel m, in one pass over its six neighbours:
the contribution to $\\bar p_m$ from m itself (the diagonal of A, if m is active
-- interior and in the domain) and from each active neighbour c whose flux read
$p_m$ (the off-diagonal), plus the parameter gradients, all from the same reads.
Each output is owned by one iteration, so the loop parallelises like the forward
one, and nothing is tabulated: the sweep is memory-bound, and a table is more
memory. `cur` is the forward state the sweep was applied to ( $p_n$), `pbar` the
adjoint of its result ( $\\bar p_{n+1}$).

Smoluchowski: $p'_c = \\delta_c\\,[\\,p_c (1 - \\sum_m w_{cm}) + \\sum_m w_{cm}
p_m\\,]$ with $w_{cm} = \\tfrac12 (d_c + d_m) b_m$. Ito: $p'_c =
\\delta_c\\,[\\,p_c (1 - d_c \\sum_m b_m) + \\sum_m d_m b_m p_m\\,]$. Both for
interior c with $b_c \\ne 0$; every other row of A is zero. Templated on the
flux form so the inner loop carries no branch. A shell voxel has a zero row but,
if its bound is non-zero, was read by an active neighbour -- the Python wrapper
forbids that domain, the kernel stays exact.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_adjoint_sweep_weighted "
The adjoint of lattice_sweep_weighted(), in the same gather form.

Row c of A (c active): diagonal `delta_c (1 - sum_m h_cm s_cm)`, off-diagonal
`delta_c h_cm / s_cm`, with `s_cm = r_m / r_c`. The gradient is with respect to
`d` and `decay`, the weights held fixed.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_sweep_form "
One sweep in whichever flux form `flux_form` names; `root_w` is read only by
LATTICE_FLUX_DETAILED_BALANCE.
";

%feature("docstring") TTTRLIB_LATTICE_NAMESPACE::lattice_propagate "
Propagate `n_steps` explicit steps from `cur`, reporting the population (the
plain sum over all voxels) before every `n_out`-th step and once more at the end
-- `n_steps / n_out + 1` values in `population_out` -- and return the final
density. `weight` is the equilibrium weight field the detailed-balance form
reads (empty: w = 1); the other two forms ignore it.
";

%feature("docstring") isHDF5File "
Checks if the given file is an HDF5 file.

This function opens the specified file and performs checks to determine if it
conforms to the HDF5 file format.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an HDF5 file, false otherwise.
";

%feature("docstring") isSMFile "
Checks if the given file is an SM file.

This function opens the specified file and reads the first 64 bits to determine
if the file is an SM file, specifically checking if the value equals 2.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an SM file, false otherwise.
";

%feature("docstring") isPTUFile "
Checks if the given file is a PTU file.

This function opens the specified file and reads the first 8 bytes (Magic) to
verify if the file is a PTU file by checking if it starts with \"PQTTTR\".

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is a PTU file, false otherwise.
";

%feature("docstring") isPhotonsFile "
Checks if the given file is a Photonscore \".photons\" (D7) file.

Reads the first bytes and looks for the \"D7 Photons Data\" signature that
begins a Photonscore LINCam file.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is a Photonscore \".photons\" file, false otherwise.
";

%feature("docstring") isHT3File "
Checks if the given file is an HT3 file.

This function opens the specified file and reads the header to check if the file
format version is \"1.0\", which is required for HT3 files.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an HT3 file, false otherwise.
";

%feature("docstring") isBH132File "
Checks if the given file is a BH132 file.

This function opens the specified file and reads the header to determine if it
is a BH132 file by checking if the `macro_time_clock` is in the range (0, 10000)
and if the `invalid` flag is set to true.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is a BH132 file, false otherwise.
";

%feature("docstring") isBHSPCQCFile "
Checks if the given file is a Becker & Hickl SPC-QC file.

SPC-QC files share the `.spc` extension with the classic SPC-130/600 files and
open with a header in the same word, but put flags where the classic header
keeps reserved bits. Two of those are checked here: the raw flag, which Becker &
Hickl document as always set (\"QC .spc files are always raw\"), and a non-zero
macro time clock.

Because header flags alone are weak evidence, the start of the record stream is
checked as well: a macro time overflow record has bits 30-28 clear and every
remaining bit zero by definition. A classic SPC overflow record instead sets
MTOV (bit 30) and carries a 28 bit count, so it fails that test.

note: Call this only after isBH132File has declined the file: classic SPC files
    are recognised first, by their much smaller clock value.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an SPC-QC file, false otherwise.
";

%feature("docstring") isFlimLabsSTT1File "
Checks if the given file is a FLIM LABS spectroscopy time tagger.

FLIM LABS write five different \".bin\" formats behind one envelope, and only
the two time taggers carry photons, so the magic is the whole of the answer:
\"STT1\" here, \"ITT1\" for isFlimLabsITT1File. Four bytes are weak evidence on
an extension as generic as \".bin\", so the record area is checked to divide
evenly by the record size as well.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an STT1 file, false otherwise.
";

%feature("docstring") isFlimLabsITT1File "
Checks if the given file is a FLIM LABS intensity tracing time tagger.

See isFlimLabsSTT1File; this one matches the \"ITT1\" magic and its 9-byte
records.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
true if the file is an ITT1 file, false otherwise.
";

%feature("docstring") inferTTTRFileType "
Determines the type of the TTTR file based on its content.

This function uses various type-checking functions to infer the type of the
given TTTR file. It performs checks in a specific order to identify the file
type. Returns a container identifier corresponding to the file type.

Parameters
----------
* `fn` :
    The name of the file to check.

Returns
-------
An integer representing the type of the TTTR file, or -1 if the type cannot be
determined.
";

%feature("docstring") tttrContainerMismatch "
Why a file cannot be read as the container type that was asked for.

A record stream has no signature, so any bytes can be read as one: a PTU file
read as SPC-130 gave thousands of photons that were never measured, without an
error, and read as HT3 it took the memory of the computer. Some formats name
themselves in their first bytes (PTU, HDF5, Photonscore, FLIM LABS, PTO). Such a
file is refused as anything else, and a file without the signature is refused as
one of them. Everything else is up to the caller, as before.

Parameters
----------
* `path` :
    The path of an existing file, without a member.
* `container_type` :
    The container type that was asked for.

Returns
-------
The reason, or an empty string when nothing speaks against reading.
";

%feature("docstring") inferTTTRContainerTypeFromExtension "
Infers a TTTR container type from a filename extension only.

Unlike inferTTTRFileType, this function does not inspect the file content (magic
bytes) and therefore works for files that do not exist yet. It is intended for
the write path, where the target container is chosen from the requested output
filename. The extension is matched case-insensitively:

*   `.ptu` -> PQ_PTU_CONTAINER
*   `.ht3` -> PQ_HT3_CONTAINER
*   `.spc` -> BH_SPC130_CONTAINER (default SPC flavour)
*   `.hdf5`, `.h5` -> PHOTON_HDF_CONTAINER
*   `.raw` -> CZ_CONFOCOR3_CONTAINER
*   `.sm` -> SM_CONTAINER

Parameters
----------
* `fn` :
    The output filename to inspect.

Returns
-------
The inferred container type, or -1 if the extension is unknown.
";

%feature("docstring") tttrContainerCanonicalExtension "
Returns the canonical filename extension for a container type.

Used on the write path to decide whether a requested output extension is
consistent with an existing container type. All Becker & Hickl SPC flavours
(SPC-130, SPC-600/256, SPC-600/4096) share the extension `spc`, so this map
groups them into one family and lets a `.spc` round trip preserve the more
specific source container instead of collapsing it to SPC-130. The SPC-QC
modules also write `.spc` and belong to the same family.

Parameters
----------
* `container_type` :
    A `*_CONTAINER` container id.

Returns
-------
The canonical extension without a leading dot (e.g. \"ptu\", \"spc\"), or an
empty string if the container type is unknown.
";

%feature("docstring") isCZConfocor3File "
Determines if the given file is a Carl Zeiss Confocor3 (CZ Confocor3) raw data
file.

This function reads the header of the file and checks for specific patterns to
determine if the file is of type CZ Confocor3. It performs the necessary checks
and returns true if the file type is identified, otherwise false.

Parameters
----------
* `filename` :
    The name of the file to check.

Returns
-------
True if the file is a CZ Confocor3 file, false otherwise.
";

%feature("docstring") get_supported_filetypes "
Returns a list of supported file extensions.

This function returns a vector containing all the file extensions (file endings)
that are supported by the library.

Returns
-------
std::vector<std::string> A vector of supported file extensions.
";

%feature("docstring") histogram_should_partition "
True when private per-thread copies would exceed the scratch budget, so the
partitioned strategy should be used instead. See histogram_partitioned_fill.
";

%feature("docstring") histogram_fill_threads "
How many threads to fill with, or 1 to stay on the serial path.

Parameters
----------
* `n_requested` :
    0 to decide from the data, 1 to force serial, or an explicit count. A caller
    that already knows how much of the machine it may use -- a GUI keeping a
    core free for the interface, a fit running histograms inside an outer
    parallel loop -- knows better than a heuristic here, and nesting two thread
    pools is worse than either.
";

%feature("docstring") histogram_run_threads "
Run `body(t)` on `n_threads` threads, t in [0, n_threads), and join.
";

%feature("docstring") histogram_partitioned_fill "
Fill a LARGE histogram in parallel without replicating it.

The private-copy strategy below is the right one while the copies stay cache-
resident, and the wrong one when they do not: eight private copies of a
1024x1024 histogram are 64 MB, and obtaining, zeroing and summing them costs
more than the threading saves.

boost-histogram's answer is to not replicate at all -- batch the points, compute
their bin indices in parallel, and scatter into one shared histogram SERIALLY
(detail/fill_n.hpp, \"Parallelization options\" B). That removes the scratch but
leaves the scatter, which is the expensive half, on one thread.

The same file describes a better option C and does not implement it: partition
the indices so that each thread owns a disjoint set of bins, and then the
scatter parallelises with no synchronisation at all, because two threads can
never touch the same cell. That is what this does. Each thread's share of the
histogram is n_cells/n_threads, so for the sizes where replication fails the
scatter target is back to being cache-resident -- which is the whole reason
replication worked in the first place.

The cost is that every point is written once more and read once more, to get it
into its owner's bucket. That is streaming traffic, and it buys turning a cache-
missing scatter into a cache-hitting one.

Parameters
----------
* `cell_of` :
    maps a point index to a flat cell index, or -1 to drop it
";

%feature("docstring") histogram_parallel_fill "
Fill `hist` by running `fill_chunk(begin, end, out)` over the data in parallel,
each thread into its own private histogram, then summing.

Private buffers rather than atomics: the whole reason a fill is fast is that the
inner loop is a multiply and an add, and an atomic on every point undoes exactly
that.

Work is claimed from a shared counter rather than split into one equal chunk per
thread. Equal chunks assume equal cores, and on a machine with performance and
efficiency cores -- every recent laptop -- they are not: every thread waits for
the slowest, so the fill runs at efficiency-core speed. Measured on an 8-core
Apple part, a 512x512 fill of ten million points took 10.9 ms with eight equal
chunks and 8.3 ms with six, because two threads fewer meant two efficiency cores
fewer. Claiming chunks dynamically gets the six-thread number out of eight
threads without anybody tuning a constant, and it degrades gracefully when the
machine is busy with something else.
";

%feature("docstring") bincount1D "
Count how often each whole number occurs in an array.

For every value v of `data` with 0 <= v < n_bins the entry bins[v] is raised by
one. Other values are skipped. The counts are added to what `bins` holds: start
with zeros for a plain count. In Python the call is bincount1D(bincount_data,
bincount_out) with two int32 arrays; the second is changed in place.

Parameters
----------
* `data` :
    the values to count
* `n_data` :
    number of values; in Python taken from the array
* `bins` :
    the counts, entry v for the value v; added to, not cleared
* `n_bins` :
    number of entries of bins; in Python taken from the array
";

%feature("docstring") histogram1D "
Count values into the bins of one axis, or add a weight per value.

The counts are added to `hist`, which is not cleared first. With the axis_type
\"lin\" or \"log10\" only the first and the last entry of bin_edges are used:
the axis has n_bins bins of equal width, bin i starts at first + i * (last -
first) / (n_bins - 1), and the last bin starts at the last entry. For \"log10\"
the same holds for the logarithm of the values, and values that are not above
zero are skipped. With any other axis_type the entries are searched: they are
the edges of n_bins - 1 bins, bin i is [bin_edges[i], bin_edges[i+1]), and the
last bin includes its upper edge. Values outside the axis are skipped. In Python
the functions are histogram1D_double (float64 values and edges) and
histogram1D_int (int32 values and edges), called as histogram1D_double(data,
weights, bin_edges, hist,
axis_type, use_weights): the lengths come from the arrays. `hist` must be a
C-contiguous float64 array, it is changed in place; a list or an array of
another type is copied first and the counts are lost.

Parameters
----------
* `data` :
    the values (in the unit of the axis)
* `n_data` :
    number of values
* `weights` :
    one weight per value. Read only when use_weights is true; it must then have
    at least n_data entries
* `n_weights` :
    number of weights; not checked
* `bin_edges` :
    bin starts or bin edges in ascending order (in the unit of the values)
* `n_bins` :
    number of entries of bin_edges, at least 2
* `hist` :
    the counts or summed weights, one entry per bin; added to
* `n_hist` :
    number of entries of hist; bins beyond it are not filled
* `axis_type` :
    \"lin\", \"log10\", or any other text for edges that are searched
* `use_weights` :
    if true, weights[i] is added for value i; if false, 1 is added
* `n_threads_requested` :
    0: the function decides (more than one thread from 200000 values on); 1: one
    thread; a larger number: that many threads
";

%feature("docstring") histogram2D "
Count pairs of values into the bins of two axes, or add a weight per pair.

Each axis is binned as in histogram1D; the two axes may have different numbers
of bins and different axis types, so one can be linear and the other
logarithmic. The counts are added to `hist`, which is not cleared first: entry i
* n_bins_y + j holds x bin i and y bin j, so in Python hist.reshape(n_bins_x,
n_bins_y) gives the counts by axis. A pair is skipped when one of its two values
is outside its axis; it is not put into a bin at the border. Only as many pairs
are read as the shorter of the two data arrays has. Nothing is counted when hist
has fewer than n_bins_x * n_bins_y entries. In Python the functions are
histogram2D_double (float64 values and edges) and histogram2D_int (int32 values
and edges), called as histogram2D_double(data_x, data_y,
weights, bin_edges_x, bin_edges_y, hist, axis_type_x, axis_type_y, use_weights):
the lengths come from the arrays. `hist` must be a C-contiguous float64 array,
it is changed in place; a list or an array of another type is copied first and
the counts are lost.

templateparam
-------------
* `T` :
    type of the values and of the bin edges

Parameters
----------
* `data_x` :
    first value of each pair (in the unit of the x axis)
* `n_data_x` :
    number of x values
* `data_y` :
    second value of each pair (in the unit of the y axis)
* `n_data_y` :
    number of y values
* `weights` :
    one weight per pair; read only when use_weights is true
* `n_weights` :
    number of weights. With fewer weights than pairs, a pair without a weight
    counts as 1; when a large histogram is filled with threads, all pairs then
    count as 1
* `bin_edges_x` :
    bin starts or bin edges of the x axis in ascending order
* `n_bins_x` :
    number of entries of bin_edges_x
* `bin_edges_y` :
    bin starts or bin edges of the y axis in ascending order
* `n_bins_y` :
    number of entries of bin_edges_y
* `hist` :
    the counts or summed weights, n_bins_x * n_bins_y entries; added to
* `n_hist` :
    number of entries of hist
* `axis_type_x` :
    \"lin\", \"log10\", or any other text for edges that are searched
* `axis_type_y` :
    the same for the y axis
* `use_weights` :
    if true, weights[i] is added for pair i; if false, 1 is added
* `n_threads_requested` :
    0: the function decides (more than one thread from 200000 pairs on); 1: one
    thread; a larger number: that many threads
";

%feature("docstring") histogram1D_range "
histogram1D for bins given by a range: n_bins bins of equal width, the first
starts at lo and the last starts at hi.

No array of bin edges is needed. Bin i starts at lo + i * (hi - lo) / (n_bins -
1); with log = true the same holds for the logarithm of the values. These are
the bins histogram1D makes from the n_bins entries that make_bin_edges writes
for the same lo and hi, so the two forms can be mixed. The counts are added to
`hist`, which is not cleared first. In Python: histogram1D_range_double(data,
weights, lo, hi, n_bins, hist, log, use_weights) with float64 arrays. `hist`
must be a C-contiguous float64 array, it is changed in place; a list or an array
of another type is copied first and the counts are lost.

Parameters
----------
* `data` :
    the values
* `n_data` :
    number of values
* `weights` :
    one weight per value. Read only when use_weights is true; it must then have
    at least n_data entries
* `n_weights` :
    number of weights; not checked
* `lo` :
    start of the first bin (in the unit of the values)
* `hi` :
    start of the last bin (in the unit of the values)
* `n_bins` :
    number of bins, at least 2
* `hist` :
    the counts or summed weights, one entry per bin; added to
* `n_hist` :
    number of entries of hist; bins beyond it are not filled
* `log` :
    if true, the bins have equal width in the logarithm; lo and hi must be above
    zero
* `use_weights` :
    if true, weights[i] is added for value i; if false, 1 is added
* `n_threads_requested` :
    0: the function decides (more than one thread from 200000 values on); 1: one
    thread; a larger number: that many threads
";

%feature("docstring") histogram2D_range "
histogram2D for bins given by two ranges: on each axis bins of equal width, the
first starts at lo and the last starts at hi.

No arrays of bin edges are needed. On the x axis bin i starts at lo_x + i *
(hi_x - lo_x) / (n_bins_x - 1), with log_x = true the same holds for the
logarithm of the values; the y axis likewise. The counts are added to `hist`,
which is not cleared first: entry i * n_bins_y + j holds x bin i and y bin j. A
pair with a value outside its axis is skipped. Nothing is counted when hist has
fewer than n_bins_x * n_bins_y entries. In Python:
histogram2D_range_double(data_x, data_y, weights, lo_x, hi_x, n_bins_x, lo_y,
hi_y, n_bins_y, hist, log_x, log_y, use_weights) with float64 arrays. `hist`
must be a C-contiguous float64 array, it is changed in place; a list or an array
of another type is copied first and the counts are lost.

Parameters
----------
* `data_x` :
    first value of each pair
* `n_data_x` :
    number of x values
* `data_y` :
    second value of each pair
* `n_data_y` :
    number of y values; only as many pairs are read as the shorter array has
* `weights` :
    one weight per pair; read only when use_weights is true
* `n_weights` :
    number of weights; see histogram2D for fewer weights than pairs
* `lo_x` :
    start of the first x bin (in the unit of data_x)
* `hi_x` :
    start of the last x bin (in the unit of data_x)
* `n_bins_x` :
    number of x bins, at least 2
* `lo_y` :
    start of the first y bin (in the unit of data_y)
* `hi_y` :
    start of the last y bin (in the unit of data_y)
* `n_bins_y` :
    number of y bins, at least 2
* `hist` :
    the counts or summed weights, n_bins_x * n_bins_y entries; added to
* `n_hist` :
    number of entries of hist
* `log_x` :
    if true, the x bins have equal width in the logarithm; lo_x and hi_x must be
    above zero
* `log_y` :
    the same for the y axis
* `use_weights` :
    if true, weights[i] is added for pair i; if false, 1 is added
* `n_threads_requested` :
    0: the function decides (more than one thread from 200000 pairs on); 1: one
    thread; a larger number: that many threads
";

%feature("docstring") search_bin_idx "
Searches for the bin index of a value within a list of bin edges

If a value is inside the bounds find the bin. The search partitions the
bin_edges in upper and lower ranges and adapts the edge for the upper and lower
range depending if the target value is bigger or smaller than the bin in the
middle.

Bin i is `[bin_edges[i], bin_edges[i+1])`; the last bin is closed on the right,
as numpy.histogram's is. (Until 2026-08-17 the search rejected the last bin and
the caller rejected index 0, so the first and last bin were never filled --
found by the A/B against np.histogram.)

templateparam
-------------
* `T` :

Parameters
----------
* `value` :
* `bin_edges` :
* `n_bins` :
    number of EDGES in `bin_edges` (bins = n_bins - 1)

Returns
-------
negative value if the search value is out of the bounds. Otherwise the bin
number is returned.
";

%feature("docstring") calc_bin_idx "
Calculates for a linear axis the bin index for a particular value.

templateparam
-------------
* `T` :

Parameters
----------
* `begin` :
* `bin_width` :
* `value` :

Returns
-------
";

%feature("docstring") make_bin_edges "
Write evenly spaced bin starts from lo to hi into an array.

For an array of n entries, entry i is lo + i * (hi - lo) / (n - 1); with log =
true the entries are evenly spaced in the logarithm, from lo to hi. These are
the bin starts that histogram1D_range and histogram2D_range use for the same lo,
hi and number of bins, so the array labels their bins without a shift. An array
of one entry gets lo. In Python: make_bin_edges_double(edges_out, lo, hi, log)
fills a float64 array in place.

Parameters
----------
* `edges_out` :
    the array that is filled
* `n_edges_out` :
    number of entries; in Python taken from the array
* `lo` :
    first entry (in the unit of the values that are binned)
* `hi` :
    last entry (in the unit of the values that are binned)
* `log` :
    if true, the entries have equal ratio and not equal distance; lo and hi must
    be above zero
";

%feature("docstring") selection_by_count_rate "
A count rate (cr) filter that returns an array containing a list of indices
where the cr was smaller than a specified cr.

The filter is applied to a series of consecutive time events. The time events
are sliced into time windows tw) which have at least a duration as specified by
time_window. The tttr indices of the time windows are written to the output
parameter output. Moreover, for every tw the number of photons is determined. If
in a tw the number of photons exceeds n_ph_max and invert is false (default) the
tw is not written to output. If If in a tw the number of photons is less then
n_ph_max and invert is true the tw is not written to output.

Parameters
----------
* `output` :
    output array
* `n_output` :
    number of elements in output array
* `time` :
    array of times
* `n_time` :
    number of times
* `time_window` :
    length of the time window
* `n_ph_max` :
    maximum number of photons in a time window
* `macro_time_calibration` :
* `invert` :
    if invert is true (default false) only indices where the number
* `make_mask` :
    if true (default false) returns array filled with -1 or idx of length n_time
    of photons exceeds n_ph_max are selected
";

%feature("docstring") ranges_by_time_window "
Returns time windows (tw), i.e., the start and stop indices for a minimum tw
size and a minimum number of photons in a tw.

Parameters
----------
* `output` :
    Array containing the interleaved start and stop indices of the time windows
    in the TTTR object.
* `n_output` :
    Length of the output array.
* `input` :
    Array containing the macro times.
* `n_input` :
    Number of macro times.
* `minimum_window_length` :
    Minimum length of a time window (mandatory).
* `maximum_window_length` :
    Maximum length of a time window (optional).
* `minimum_number_of_photons_in_time_window` :
    Minimum number of photons a selected time window must contain (optional).
* `maximum_number_of_photons_in_time_window` :
    Maximum number of photons a selected time window can contain (optional).
* `macro_time_calibration` :
    Calibration factor for macro times (default is 1.0).
* `invert` :
    If set to true, the selection criteria are inverted.
";

%feature("docstring") compute_intensity_trace "
Compute an intensity trace from sorted timestamps: non-overlapping bins of
`time_window` seconds, i.e. `np.bincount(t // clocks_per_bin)` with
`clocks_per_bin = floor(time_window / macro_time_resolution)` (at least 1).

Parameters: output - pointer to the returned array of counts (allocated here)
n_output - number of bins, `t_max / clocks_per_bin + 1` input - sorted macro
times in clock ticks n_input - number of timestamps in `input[]` time_window -
bin width in seconds macro_time_resolution - seconds per clock tick

There is no sliding-window mode (an earlier version of this comment described
one that was never implemented; the A/B against np.bincount pins the plain
binned trace).
";

%feature("docstring") get_array "
Extracts a subarray of valid events from the input array.

This function takes an array of type T, representing events, and extracts a
subarray containing the first `n_valid_events` elements. The size of the output
array is updated in `n_out`. Memory is allocated for the output array, and the
caller is responsible for freeing this memory when it is no longer needed.

templateparam
-------------
* `T` :
    The data type of the array elements.

Parameters
----------
* `n_valid_events` :
    Number of valid events to extract.
* `array` :
    Pointer to the input array containing events of type T.
* `out` :
    Pointer to the output array holding the extracted subarray.
* `n_out` :
    Pointer to the variable storing the size of the output array.

The function allocates memory for the output array and copies the first
`n_valid_events` elements from the input array. The size of the output array is
updated in `n_out`. It is the responsibility of the caller to free the allocated
memory using `free(*out)` when the output array is no longer needed.
";

%feature("docstring") dispatch_process_records_batch "
Runtime-to-compile-time dispatch: decode a batch of records.

Selects the process_records_batch specialization for a record type. Public
because a caller that wants to walk a record stream without materialising it --
the PTO cue builder is the one that does -- needs the same decode TTTR uses, and
a second copy of it would be a second place for a record layout to be wrong.

Returns
-------
false if the record type is unknown.
";

%feature("docstring") record_bytes "
Bytes one record of `record_type` occupies in a stream, or 0.

Zero means the encoding has no fixed width this library can state -- SM records
interleave two different word sizes, and a Photon-HDF5 container stores decoded
arrays rather than records.
";

%feature("docstring") record_type_name "
A stable name for `record_type`, e.g. \"SPC-130\".

Used where a decode has to decline: \"SM cannot be decoded from a buffer\" is an
answer a caller can act on, and \"record type 11\" is not.
";

%feature("docstring") record_type_is_decodable "
True if a buffer of these records can be decoded on its own.

The encodings that cannot are not gaps in the dispatch table; each needs
something that is not in the record stream. A CZ ConfoCor3 record carries no
channel -- the header does. A BrightEyes word means nothing without the
instrument's sample clock. FLIM LABS records are read out of a JSON envelope
that says which of the two layouts they are. SM interleaves word widths.

note: CZ-CONFOCOR3 *is* decodable here, and its channel comes back as 0, because
    the record does not carry one. See TTTR::backfill_cz_routing_channels.
";

%feature("docstring") decodable_record_types "
Every record type record_type_is_decodable accepts, ascending.
";

%feature("docstring") tttrlib::record_bytes "
Bytes one record of `record_type` occupies in a stream, or 0.

Zero means the encoding has no fixed width this library can state -- SM records
interleave two different word sizes, and a Photon-HDF5 container stores decoded
arrays rather than records.
";

%feature("docstring") tttrlib::record_type_name "
A stable name for `record_type`, e.g. \"SPC-130\".

Used where a decode has to decline: \"SM cannot be decoded from a buffer\" is an
answer a caller can act on, and \"record type 11\" is not.
";

%feature("docstring") tttrlib::record_type_is_decodable "
True if a buffer of these records can be decoded on its own.

The encodings that cannot are not gaps in the dispatch table; each needs
something that is not in the record stream. A CZ ConfoCor3 record carries no
channel -- the header does. A BrightEyes word means nothing without the
instrument's sample clock. FLIM LABS records are read out of a JSON envelope
that says which of the two layouts they are. SM interleaves word widths.

note: CZ-CONFOCOR3 *is* decodable here, and its channel comes back as 0, because
    the record does not carry one. See TTTR::backfill_cz_routing_channels.
";

%feature("docstring") tttrlib::decodable_record_types "
Every record type record_type_is_decodable accepts, ascending.
";

%feature("docstring") utf8_to_native "
Converts a UTF-8 encoded string to the system's native encoding for file
operations.

This utility function converts a string from UTF-8 encoding to the system's
native encoding to ensure proper handling of non-ASCII characters in filenames.

Parameters
----------
* `utf8_str` :
    The UTF-8 encoded string to convert.

Returns
-------
The string converted to the system's native encoding.
";

%feature("docstring") replace_file "
Move `from` onto `to`, replacing `to` if it is already there.

POSIX rename() replaces the destination atomically. Windows' rename() does not:
it fails outright when the target exists, so every writer that composes a
temporary beside its target and renames it into place -- csv, the hdf5 table,
the store -- could only ever create a file there, never replace one.

Returns
-------
true if the file now lives at `to`.
";

%feature("docstring") native_to_utf8 "
Converts a string from the system's native encoding to UTF-8.

This utility function converts a string from the system's native encoding to
UTF-8 encoding to ensure proper handling of non-ASCII characters in filenames.

Parameters
----------
* `native_str` :
    The native encoded string to convert.

Returns
-------
The string converted to UTF-8 encoding.
";

%feature("docstring") open_file "
Opens a file with support for non-ASCII filenames.

This function handles filename encoding conversions needed for proper handling
of non-ASCII characters across different platforms.

Parameters
----------
* `filename` :
    The name of the file to open (UTF-8 encoded).
* `mode` :
    The file opening mode (e.g., \"rb\", \"w\", etc.).

Returns
-------
A FILE pointer to the opened file, or nullptr if the file could not be opened.

fopen for UTF-8 paths, Unicode-safe on Windows.

Parameters
----------
* `report` :
    print a line to stderr when the open fails. True is right for a caller that
    was told to open this file; a probe that ASKS whether a path is one of its
    own passes false, because \"no\" is an answer rather than an error and
    printing it makes a silent check chatty.
";

%feature("docstring") close_written "
fclose for a file that was written; throws if anything is missing in it.

stdio keeps the failure of any earlier fwrite in the error flag of the stream,
and the last buffer is only written by fclose. A caller that looks at neither
calls a file complete that a full disk has cut off.

Exceptions
----------
* `std::runtime_error` :
    naming `filename`, after closing it.
";

%feature("docstring") signal_lfilter "
Filter one line with the rational transfer function b(z)/a(z).

Direct form II transposed, initial rest: scipy.signal.lfilter(b, a, x) for 1-D
float64 input. b and a are zero-filled to max(len(a), len(b)) and divided by
a[0] once, as scipy does.

Exceptions
----------
* `std::invalid_argument` :
    if b or a is empty or a[0] == 0.
";

%feature("docstring") signal_curfit_fixed "
FITPACK curfit with fixed interior knots (scipy's splrep(t=...)).

Least-squares spline of degree k through (x, y) with weights w on [xb, xe],
interior knots `interior` (strictly inside, increasing). Writes the full knot
vector (k+1 copies of xb, the interior knots, k+1 copies of xe) to `out_t` and
the coefficients, length len(out_t) as scipy returns them (trailing k+1 zero),
to `out_c`.

Returns
-------
FITPACK's ier: 0 is success; 10 a bad argument (fpchec's Schoenberg-Whitney
conditions included).
";

%feature("docstring") signal_splev "
FITPACK splev: evaluate a spline (t, c, k) at x.

Parameters
----------
* `ext` :
    0 extrapolate, 1 return 0, 2 raise (returns ier 1), 3 clamp to the boundary
    value -- scipy's `ext`.

Returns
-------
FITPACK's ier.
";

%feature("docstring") rescale "
Scale model function to the data (old version)

This function rescales the model function (fit) to the data by the number of
photons between a start and a stop micro time counting channel. The number of
photons between start and stop are counted and the model function is scaled to
match the data by area.

This rescaling function does not consider the noise in the data when rescaling
the model.

Parameters
----------
* `fit` :
    model function that is scaled (modified in-place)
* `decay` :
    the experimental data to which the model function is scaled
* `scale` :
    the scaling parameter (the factor) by which the model function is
    multiplied.
* `start` :
    The start micro time channel
* `stop` :
    The stop micro time channel
";

%feature("docstring") rescale_w "
Scale model function to the data (with weights)

This function rescales the model function (fit) to the data by the number of
photons between a start and a stop micro time counting channel. The number of
photons between start and stop are counted and the model function is scaled to
match the data by area considering the noise of the data.

The scaling factor is computed by:

scale = sum(fit*decay/w^2)/sum(fit^2/w^2)

Parameters
----------
* `fit` :
    model function that is scaled (modified in-place)
* `decay` :
    the experimental data to which the model function is scaled
* `w_sq` :
    squared weights of the data.
* `scale` :
    the scaling parameter (the factor) by which the model function is
    multiplied.
* `start` :
    The start micro time channel
* `stop` :
    The stop micro time channel
";

%feature("docstring") rescale_w_bg "
Scale the model function to the data considering weights and background.

This function scales the model function (fit) to the data by counting the number
of photons between a start and a stop micro time counting channel. The number of
photons between start and stop is counted, and the model function is scaled to
match the data by area, considering the noise of the data and a constant offset
of the data.

The scaling parameter (scale) is calculated using the formula: $ \\text{scale} =
\\frac{\\sum \\text{fit} \\cdot (\\text{decay} - \\text{bg}) \\cdot (e^2 +
10^{-12})}{\\sum \\text{fit}^2 \\cdot (e^2 + 10^{-12})} $

where `e` is the third argument: the *inverse* error of each channel (so `e^2`
is the weight `1/sigma^2`, and the `1e-12` floor keeps a zero-error channel from
vanishing). Callers that hold errors pass `1/sigma`, not `sigma^2` -- the A/B
against the closed formula pins this reading.

Parameters
----------
* `fit` :
    Model function that is scaled (modified in-place).
* `decay` :
    Experimental data to which the model function is scaled.
* `w_sq` :
    Inverse errors `e = 1/sigma` of the data (weight = e^2 + 1e-12).
* `bg` :
    Constant background of the data.
* `scale` :
    The scaling parameter (the factor) by which the model function is
    multiplied.
* `start` :
    The start micro time channel.
* `stop` :
    The stop micro time channel.
";

%feature("docstring") fconv "
Convolve lifetime spectrum with instrument response (fast convolution, low
repetition rate)

This function computes the convolution of a lifetime spectrum (a set of
lifetimes with corresponding amplitudes) with a instrument response function
(irf). This function does not consider periodic excitation and is suited for
experiments at low repetition rate.

Parameters
----------
* `fit` :
    model function. The convoluted decay is written to this array
* `x` :
    lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
* `lamp` :
    instrument response function
* `numexp` :
    number of fluorescence lifetimes
* `start` :
    start micro time index for convolution (not used)
* `stop` :
    stop micro time index for convolution.
* `dt` :
    time difference between two micro time channels
";

%feature("docstring") fconv_simd "
Convolve lifetime spectrum with instrument response (fast convolution, SIMD
optimized for large lifetime spectra)

This function is a modification of fconv for large lifetime spectra. The
lifetime spectrum is processed with SIMD intrinsics, several lifetimes at once;
spectra whose lifetime count is not a multiple of the register width are zero
padded.

Deprecated
Alias of fconv(). The scalar/SIMD choice is made at runtime inside fconv()
itself (AVX+FMA on x86_64, NEON on AArch64, scalar elsewhere), so this name
promises a decision the caller does not have. Call fconv(); this shim goes away
after one release.

The parameters are those of fconv().
";

%feature("docstring") fconv_per "
Convolve lifetime spectrum with instrument response (fast convolution, high
repetition rate)

This function computes the convolution of a lifetime spectrum (a set of
lifetimes with corresponding amplitudes) with a instrument response function
(irf). This function does consider periodic excitation and is suited for
experiments at high repetition rate.

`fit` is **overwritten**, not accumulated into: the caller need not clear it.
That was not always true of every kernel -- the scalar one accumulated while
both SIMD ones cleared, so the contract depended on `numexp` (one lifetime is
below the SIMD threshold and so always scalar) and on the host CPU. Fixed
2026-09-09. Every convolution in this header overwrites; none accumulates.

An axis longer than the period: see fconv_per_cs().

Parameters
----------
* `fit` :
    model function. The convoluted decay is written to this array
* `x` :
    lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
* `lamp` :
    instrument response function
* `numexp` :
    number of fluorescence lifetimes
* `start` :
    start micro time index for convolution (not used)
* `stop` :
    stop micro time index for convolution.
* `n_points` :
    number of points in the model function.
* `period` :
    excitation period in units of the fluorescence lifetimes (typically
    nanoseconds)
* `dt` :
    time difference between two micro time channels
";

%feature("docstring") fconv_per_simd "
Convolve lifetime spectrum with instrument response (fast convolution, high
repetition rate), SIMD optimized version.

Deprecated
Alias of fconv_per(), which already selects the best kernel at runtime; see
fconv_simd(). Call fconv_per(); this shim goes away after one release.

Parameters
----------
* `fit` :
    model function. The convoluted decay is written to this array
* `x` :
    lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
* `lamp` :
    instrument response function
* `numexp` :
    number of fluorescence lifetimes
* `start` :
    start micro time index for convolution (not used)
* `stop` :
    stop micro time index for convolution.
* `n_points` :
    number of points in the model function.
* `period` :
    excitation period in units of the fluorescence lifetimes (typically
    nanoseconds)
* `dt` :
    time difference between two micro time channels
";

%feature("docstring") fconv_per_cs "
Convolve lifetime spectrum - fast convolution, high repetition rate, with
convolution stop.

fast convolution, high repetition rate, with convolution stop for Paris

`fit` is **overwritten** over `[0, stop]`, as in `fconv()` and `fconv_per()`.

**An axis longer than the period.** The light of the earlier pulses is that of
the first period of `lamp`. The channels after the period go on with what `lamp`
holds there: a second pulse recorded with the response is in the model, without
one the decay continues. A counter that times from pulse to pulse leaves these
channels empty; they are then to be left out of a comparison with data (the fits
of this library do that when no photon was counted after the period).

**Known limit: light in channel 0 of the response** counts fully in channel 0 of
the decay and half in the channels after it. An impulse in channel 0 does
therefore not give the decay without a response: the first channel is twice too
high. A response that is dark in channel 0 is not affected. The lifetime fits of
this library take an impulse in channel 0 as \"no response\" and use the decay
itself (FitConvolution.h).

Parameters
----------
* `fit` :
    model function. The convoluted decay is written to this array
* `x` :
    lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
* `lamp` :
    instrument response function
* `numexp` :
    number of fluorescence lifetimes
* `stop` :
    stop micro time index for convolution.
* `n_points` :
    number of points in the model function.
* `period` :
    excitation period in units of the fluorescence lifetimes (typically
    nanoseconds)
* `conv_stop` :
    last channel of `lamp` that is read; it counts as dark after it
* `dt` :
    time difference between two micro time channels
";

%feature("docstring") fconv_per_cs_2ch "
Two-channel periodic convolution (as fconv_per_cs) for a pair of detection
channels that share the same set of lifetimes (e.g. the parallel and
perpendicular channels of a polarisation-resolved decay).

Equivalent to calling fconv_per_cs twice, but on AArch64 the two channels are
evaluated together in NEON float64x2 lanes. The per-channel recurrence is
latency-bound, so packing the two channels into one register advances both per
FMA-latency and roughly doubles convolution throughput. `x0[2k+1]` must equal
`x1[2k+1]` for every lifetime k (only the amplitudes and IRF differ).
";

%feature("docstring") fconv_per_cs_ad_serial "
The plain recursion, one species at a time. Reproduces fconv_per_cs's own scalar
fallback op-for-op, and is what fconv_per_cs_ad falls back to for a spectrum too
small to interleave.

`L` is the response function's sample type and defaults to `double`, which is
what it is for every caller that fits a spectrum against a measured IRF. It
becomes a dual number when the *timeshift* is a fit parameter: the shifted
response then carries d/d(shift) into the convolution, which is how
`fconv_per_cs_jacobian` gets that column. Defaulted, so no existing call site
changes and the `double` instantiation is the same code it was.
";

%feature("docstring") fconv_ref "
Convolve lifetime spectrum - fast convolution with reference compound decay.

This function convolves a set of fluorescence lifetimes and with associated
amplitudes with an instrument response function. The provided amplitudes are
scaled prior to the convolution by area using a reference fluorescence lifetime.
The amplitudes are computed by

amplitude_corrected = a * ( 1 /tauref - 1 / tau)

where a and tau are provided amplitudes.

Parameters
----------
* `fit` :
    model function. The convoluted decay is written to this array
* `x` :
    lifetime spectrum (amplitude1, lifetime1, amplitude2, lifetime2, ...)
* `lamp` :
    instrument response function
* `numexp` :
    number of fluorescence lifetimes
* `start` :
    start micro time index for convolution (not used)
* `stop` :
    stop micro time index for convolution.
* `tauref` :
    a reference lifetime used to rescale the amplitudes of the fluorescence
    lifetime spectrum
* `dt` :
    time difference between two micro time channels
";

%feature("docstring") sconv "
Convolve fluorescence decay curve with irf.

This function computes a convolved model function for a fluorescence decay
curve.

Parameters
----------
* `fit` :
    convolved model function
* `p` :
    model function before convolution - fluorescence decay curve
* `lamp` :
    instrument response function
* `start` :
    start index of the convolution
* `stop` :
    stop index of the convolution
";

%feature("docstring") shift_lamp "
shift instrumnet response function

Parameters
----------
* `lampsh` :
* `lamp` :
* `ts` :
* `n_points` :
* `out_value` :
    the value of the shifted response function outside of the valid indices
";

%feature("docstring") fconv_per_cs_jacobian "
Periodic decay and its exact derivatives with respect to every parameter, in one
pass: the model curve and its Jacobian.

The same model as `fconv_per_cs()` with the response shifted by `time_shift`
first, evaluated under forward-mode dual numbers
(`tttrlib::Dual<tttrlib::GradVec<N>>`) so the derivatives come out of the same
recursion that produces the curve. They are exact to round-off -- not a finite
difference -- and cost a small multiple of one model evaluation rather than the
`2 * n_parameters` evaluations a central-difference gradient needs.

**Parameters, and their order.** The Jacobian has one column per parameter:
columns `0 .. n_x - 1` are the entries of the lifetime spectrum in `x`'s own
interleaved order (`a0, tau0, a1, tau1, ...`), and the **last** column is `d fit
/ d time_shift`. Every entry of `x` gets a column, amplitudes and lifetimes
alike; a caller fitting only some of them takes the columns it wants. That is
deliberate -- a subset would be policy, and the caller knows its own parameter
set.

**Blocked, so the parameter count is not a compile-time bound.** `GradVec<N>` is
sized at compile time, but the number of parameters here is `2*numexp + 1` and a
fit may have any number of lifetimes. So one instantiation is used and the
columns are filled `FCONV_JAC_BLOCK` at a time: `ceil(n_params / B)` passes,
each carrying B directions through the recursion beside the value. For 33
lifetimes that is 9 passes against the 134 evaluations a central difference
would need.

Parameters
----------
* `fit` :
    the model curve, `n_fit` points. Overwritten.
* `jacobian` :
    `n_jac1 x n_jac2` row-major, `n_jac1 == n_fit` and `n_jac2 == n_x + 1`.
    Overwritten.
* `x` :
    lifetime spectrum, `(amplitude, lifetime)` pairs.
* `lamp` :
    instrument response function, `n_lamp == n_fit` samples.
* `period` :
    excitation period, same units as the lifetimes.
* `time_shift` :
    shift applied to `lamp` before the convolution, in samples, with
    `shift_lamp`'s sign convention (positive moves the response to earlier
    indices).
* `conv_stop` :
    convolution stop micro channel number.
* `stop` :
    stop micro time index; negative means `n_fit - 1`.
* `dt` :
    time between micro time channels.
";

%feature("docstring") fconv_ad "
Non-periodic reconvolution of a lifetime spectrum, header-only.

The scalar body of `fconv`: each species' exponential convolved with the
response by the recursive trapezoid rule, *added* to `fit` over `[start, stop)`
(the caller zeroes it). `fit[0]` takes the first half-step. Model type templated
like `fconv_per_cs_ad`, so a consumer holding only the header -- imp.bff's TCSPC
decay node -- runs this implementation rather than a copy; `fconv`'s scalar path
calls it too.

Parameters
----------
* `fit` :
    model, accumulated into
* `x` :
    interleaved amplitudes and lifetimes
* `lamp` :
    the response, at least `stop` long
* `numexp` :
    number of species
* `start` :
    first channel convolved (at least 1)
* `stop` :
    one past the last channel convolved
* `dt` :
    channel width
";

%feature("docstring") shift_lamp_ad "
Header-only core of shift_lamp(), so a consumer that only has this header can
shift a response function.

Same body as shift_lamp() -- which now calls it -- rather than a second one:
`imp.bff` vendors this header byte for byte and evaluates a TCSPC decay as a
node in its model graph, and the timeshift is a *fit parameter* there, so the
shift has to be reachable without linking the library. The alternative was a
third implementation of a ten-line interpolation, which is how two sides of a
boundary end up disagreeing about what a shift is. `fconv_per_cs_ad` above is
the same arrangement for the same reason.

Templated on the sample type for the same reason `fconv_per_cs_ad` is: the
response is measured data, but the *shift* may carry a derivative under
`tttrlib::Dual`, and then the interpolated output does too -- so the output
array is `T*`, not `double*`. It was `double*` until 2026-09-09, which meant
this template had never been instantiated with anything but `double`: a `Dual`
shift did not compile (there is no `floor(Dual)`, and the interpolated `Dual`
could not be stored). The claim above was aspirational; it is now true, and
`fconv_per_cs_jacobian` is the caller that makes it so.

The integer part of the shift is taken from the shift's *value*
(`tttrlib::ad_value`): it is piecewise constant, so its derivative is zero away
from the steps, and the fractional part carries the whole derivative.

Parameters
----------
* `lampsh` :
    the shifted response function
* `lamp` :
    the response function
* `ts` :
    shift in samples; positive moves the response to *earlier* indices
    (`lampsh[j] = lamp[j + ts]`). Note the sign: chisurf's `shift_array(v, s)`
    is this function called with `-s`.
* `n_points` :
    number of samples
* `out_value` :
    what to write where the shift has no source sample
";

%feature("docstring") convolve_causal_ad "
Causal convolution of a sampled curve with a response, header-only.

`fit[i] = sum_{j=0..i} curve[j] * lamp[i - j]`: the curve's response as seen
from its start, truncated to the curve's length -- numpy's `np.convolve(curve,
lamp, \"full\")[:n_points]`. This is the convolution of a model that is
*already* a decay (an equation of time) rather than a lifetime spectrum, which
the `fconv*` family reconvolves analytically. `sconv` above is a different
quadrature (trapezoid end weights, `fit[0]` zeroed) and is kept for its callers.

Model type templated like `fconv_per_cs_ad`, so a `tttrlib::Dual` curve carries
its derivatives through; the response is data.

Parameters
----------
* `fit` :
    convolved curve, `n_points` long
* `curve` :
    the curve to convolve, `n_points` long
* `lamp` :
    the response, `n_points` long
* `n_points` :
    number of samples
";

%feature("docstring") convolve_full_ad "
Full convolution of a sampled curve with a response, header-only.

`full[i] = sum_j curve[j] * lamp[i - j]` for every `i` the two overlap at:
`n_curve + n_lamp - 1` values, numpy's `np.convolve(curve, lamp, \"full\")`. The
shapes the modes below are cut from.

Parameters
----------
* `full` :
    `n_curve + n_lamp - 1` values
* `curve` :
    the curve, `n_curve` long
* `n_curve` :
    its length
* `lamp` :
    the response, `n_lamp` long
* `n_lamp` :
    its length
";

%feature("docstring") fold_periodic_ad "
Fold a response-broadened curve into a repetitive excitation.

Under excitation repeated every `period` samples, what reaches sample `i` is the
broadened response of the current pulse plus what spilled past the end of every
earlier one: `fit[i] = sum_{k>=0} full(i + k * period)`, read by linear
interpolation where `i + k * period` falls between samples (a repetition period
is rarely a whole number of channels). The curve's own periodicity -- a decay
that has not died away by the next pulse -- is the curve's to carry; this folds
the convolution's spill, which a convolution truncated to the window drops.

Parameters
----------
* `fit` :
    `n_points` values
* `n_points` :
    samples written
* `full` :
    the full convolution, `n_full` long
* `n_full` :
    its length
* `period` :
    the repetition period in samples, positive
";

%feature("docstring") add_pile_up_to_model_ad "
Coates pile-up scaling factors, header-only, model type templated.

The body of add_pile_up_to_model, kept in the header (like `shift_lamp_ad` above
it) so a consumer holding only the header -- imp.bff's TCSPC decay node --
applies pile-up with this implementation rather than a second one of its own.
The scaling factors depend only on the *data* (plain doubles); the model may be
an autodiff type, which is why only the final multiply touches `T`.

Three edge cases carry chisurf's semantics (they were fixed there first,
2026-09-02, and the two implementations must not disagree):

*   a measurement time that accounts for fewer excitation pulses than there are
    detected photons makes Coates' eq. 4 diverge; the model is left *unscaled*
    rather than turned into NaN;
*   the detection probability is capped strictly below one so eq. 4 stays finite
    for a barely long enough measurement;
*   a channel without a detected photon makes eq. 4 a 0/0 expression; its
    analytic p->0 limit is the number of excitation pulses remaining, so the
    scaling stays smooth instead of zeroing the model in every empty channel.

Parameters
----------
* `model` :
    the model function, scaled in place over [start, stop)
* `n_model` :
    number of elements in the model array
* `data` :
    the experimental decay (counts per channel)
* `n_data` :
    number of elements in the experimental decay
* `repetition_rate` :
    the repetition (excitation) rate in MHz
* `instrument_dead_time` :
    the detection dead-time in nanoseconds
* `measurement_time` :
    the measurement time in seconds
* `start` :
    first channel of the window
* `stop` :
    one past the last channel (negative: to the end)
";

%feature("docstring") add_pile_up_to_model "
Add a pile-up distortion to the model function.

This function adds a pile up distortion to a model fluorescence decay. The model
used to compute the pile-up distortion follows the description of Coates (1968,
eq. 2 and eq. 4). The body is add_pile_up_to_model_ad, with chisurf's edge-case
semantics (no NaN on a too-short measurement time, a capped detection
probability, the analytic limit in empty channels).

Reference: Coates, P.: The correction for photonpile-up in the measurement of
radiative lifetimes. J. Phys. E: Sci. Instrum. 1(8), 878–879 (1968)

Parameters
----------
* `model` :
    The array containing the model function
* `n_model` :
    Number of elements in the model array
* `data` :
    The array containing the experimental decay
* `n_data` :
    number of elements in experimental decay
* `repetition_rate` :
    The repetition-rate (excitation rate) in MHz
* `instrument_dead_time` :
    The overall dead-time of the detection system in nanoseconds
* `measurement_time` :
    The measurement time in seconds
* `pile_up_model` :
    The model used to compute the pile up distortion.
* `start` :
    Start index for pile up
* `stop` :
    Stop index for pile up (default \"coates\")
";

%feature("docstring") discriminate_small_amplitudes "
Threshold the amplitudes in the interleaved lifetime spectrum.

Amplitudes with absolute values smaller than the specified threshold are set to
zero.

Parameters
----------
* `lifetime_spectrum` :
    Interleaved lifetime spectrum (amplitude, lifetime).
* `n_lifetime_spectrum` :
    Number of elements in the lifetime spectrum.
* `amplitude_threshold` :
    Threshold value for amplitude discrimination.
";

%feature("docstring") fconv_per_cs_time_axis "
Compute the fluorescence decay for a lifetime spectrum and an instrument
response function considering periodic excitation.

Fills the pre-allocated output array `model` with a fluorescence intensity decay
defined by a set of fluorescence lifetimes specified in the `lifetime_spectrum`
parameter. The fluorescence decay is convolved (non-periodically) with an
instrumental response function defined by `irf`.

This function calculates a fluorescence intensity model that is convolved with
an instrument response function (IRF). The fluorescence intensity model is
specified by its fluorescence lifetime spectrum, represented by an interleaved
array containing fluorescence lifetimes with corresponding amplitudes.

This convolution only works with evenly linear spaced time axes.

Parameters
----------
* `model` :
    In-place output array that is filled with the values of the computed
    fluorescence intensity decay model.
* `n_model` :
    Number of elements in the output array.
* `time_axis` :
    Time-axis of the model.
* `n_time_axis` :
    Length of the time axis.
* `irf` :
    Instrument response function array.
* `n_irf` :
    Length of the instrument response function array.
* `lifetime_spectrum` :
    Interleaved array of amplitudes and fluorescence lifetimes in the form
    (amplitude, lifetime, amplitude, lifetime, ...).
* `n_lifetime_spectrum` :
    Number of elements in the lifetime spectrum.
* `convolution_start` :
    Start channel of convolution (position in array of IRF).
* `convolution_stop` :
    Convolution stop channel (the index on the time-axis).
* `period` :
    Period of repetition in units of the lifetime (usually, nano-seconds).
    Default value is 100.0.
";

%feature("docstring") fconv_cs_time_axis "
Compute the fluorescence decay for a lifetime spectrum and an instrument
response function.

Fills the pre-allocated output array `inplace_output` with a fluorescence
intensity decay defined by a set of fluorescence lifetimes specified in the
`lifetime_spectrum` parameter. The fluorescence decay is convolved (non-
periodically) with an instrumental response function defined by
`instrument_response_function`.

This function calculates a fluorescence intensity decay model that is convolved
with an instrument response function (IRF). The fluorescence intensity decay
model is specified by its fluorescence lifetime spectrum, represented by an
interleaved array containing fluorescence lifetimes with corresponding
amplitudes.

The convolution supports unevenly spaced time axes.

Parameters
----------
* `inplace_output` :
    In-place output array that is filled with the values of the computed
    fluorescence intensity decay model.
* `n_output` :
    Number of elements in the output array.
* `time_axis` :
    Time-axis of the fluorescence intensity decay model.
* `n_time_axis` :
    Length of the time axis.
* `instrument_response_function` :
    Instrument response function array.
* `n_instrument_response_function` :
    Length of the instrument response function array.
* `lifetime_spectrum` :
    Interleaved array of amplitudes and fluorescence lifetimes in the form
    (amplitude, lifetime, amplitude, lifetime, ...).
* `n_lifetime_spectrum` :
    Number of elements in the lifetime spectrum.
* `convolution_start` :
    Start channel of convolution (position in array of IRF).
* `convolution_stop` :
    Convolution stop channel (the index on the time-axis).
";

%feature("docstring") soft_floor "
A strictly positive lower floor that is smooth instead of a corner.

The decay models need `tau > 0` for a reason that is arithmetic rather than
physical: `exp(-dt/tau)` overflows once `tau` is a small negative number --
measured, at `tau = -1e-6` and `dt = 0.032` every model bin comes back `inf` and
the objective is `NaN`. A hard clamp, `tau = max(tau, m0)`, fixes that and
introduces a different problem: the model becomes *identical* for every value
below the floor, so the objective is flat there, its gradient is exactly zero,
and nothing points back into the valid region. That flatness is what a bound has
to supply a gradient for, and what makes an analytic (AD) gradient read zero
where a finite difference would at least read noise.

This is the same guard without the corner:

\\[ \\mathrm{soft\\_floor}(v) = \\begin{cases}
      v & v \\ge m_0 \\\\
      m_0 \\, e^{(v - m_0)/m_0} & v < m_0
    \\end{cases} \\]

Three properties, and all three are load-bearing:

*   **Exactly the identity at and above the floor.** Not \"approximately\", not
    \"to within an ulp\" -- the same `double` that went in comes out, so every
    fit that stays in the valid region is bit-for-bit what it was. A softplus or
    a logistic would be smooth everywhere and would perturb every ordinary
    evaluation, which is not a trade worth making in code pinned by cross-
    language reference tests.
*   **C1 at the join.** Value and slope both match at `m_0` (the exponential's
    derivative there is `1`), so there is no kink for a line search to trip on.
*   **Non-negative for every finite input, and safe where it reaches zero.** The
    result decays toward `0+` as `v -> -inf` and, below roughly `v = -709 m_0`,
    underflows to *exactly* zero -- so \"strictly positive\" is not a property
    to rely on. It does not need to be: the failure direction has flipped. A
    zero `tau` makes `exp(-dt/tau)` underflow to zero instead of a negative
    `tau` making it overflow to infinity, and a zero contribution is something
    the likelihood's own floor continuation absorbs (`log_m_ext`). Verified on
    the real model down to `tau = rho = -1e300`: every bin finite, objective
    finite.

The derivative below the floor is `e^{(v-m_0)/m_0}`, which is small but never
zero, so the *transform* no longer contributes a structural zero.

**What this does not do, measured.** It does not restore a usable gradient to
`DecayFit23` below `kMinTau`, and the reason is worth knowing before someone
tries to tune the floor to fix it. The objective there is flat because the data
cannot resolve those lifetimes, not because of the clamp: at `dt = 0.032` the
decay factor `exp(-dt/tau)` is already `1.3e-14` at `tau = 1e-3` and underflows
below it, so the model is saturated. The numerical derivative is already exactly
zero at `tau = 1.1e-3` -- *above* the floor -- which is the proof that the clamp
was never the cause. `tau_eff` does keep moving under this transform; the model
simply stops caring.

So the restoring force in that region comes from the optimiser's soft bound, not
from here. This function's job is narrower: keep the model evaluable, and do it
without a corner in the parameter map.

Parameters
----------
* `v` :
    the raw parameter
* `floor` :
    the positive floor; must be > 0
";

%feature("docstring") soft_floor_ad "
Same shape as soft_floor(), templated so it also runs under a forward-mode
derivative carrier (`tttrlib::Dual<G>`, Dual.h) for an exact gradient instead of
a central difference. Comparison on a `Dual` looks at the value only, so `T =
double` takes the same branches as soft_floor() itself -- the two are kept as
separate functions rather than one converted in place so soft_floor() stays
exactly what it was pinned as.

`exp` is called unqualified so ADL finds `tttrlib::exp` for `T = Dual<G>`; the
local `using std::exp` supplies the `T = double` overload, since a built-in type
contributes nothing to ADL.
";

%feature("docstring") clamp_value_ad "
Hard clamp, templated for the same reason as soft_floor_ad(). Below or above the
bound this returns a genuine constant (`T(lower)`/`T(upper)`), so its derivative
there is exactly zero -- a limitation inherited from whatever clamp this
replaces, not introduced by templating it.
";

%feature("docstring") apply_context_bounds "
Apply a context's prior-derived bounds to an optimiser.

Templated on the optimiser so this header does not have to pull in the
optimiser's own. A side that is infinite is left unbounded; a context with no
bounds at all is a no-op, so every kernel can call this unconditionally.
";

%feature("docstring") register_decay_fit "
Make `name` constructible through `make_decay_fit`.

Called from a static initialiser in each model's translation unit, so adding a
model is a self-contained change: no central list to edit, and nothing else has
to know the model exists.
";

%feature("docstring") make_decay_fit "
Build the model registered under `name`.

The one way a fit is constructed. `setup` and `irf` are what the model
precomputes from, and are fixed for its lifetime.

Exceptions
----------
* `std::invalid_argument` :
    when `name` is not a registered fit.
";

%feature("docstring") decay_fit_names "
Names of every registered fit model.
";

%feature("docstring") decay_fit_is_registered "
Whether `name` is already a registered fit, without registering the built-ins
first.

The distinction matters in exactly one place. A plugin's models are registered
from inside the same one-time initialisation that registers the built-ins, so
anything they call must not re-enter it -- `decay_fit_names()` would, and a
recursive `call_once` on one thread deadlocks rather than recursing. By then the
built-ins are in the table, which is why they are registered before the plugins
and not after.
";

%feature("docstring") install_plugin_decay_fits "
Accept decay fit models from plugins.

Teaches the plugin host how to turn a plugin's C table into a `DecayFitModel` --
which it cannot do itself, because it sits below this layer so that a plugin can
add a *file format* without the format table depending on the fitting stack.
Called once, from `make_decay_fit`'s built-in registration, so a plugin model is
constructible by the time anything could ask for one.
";

%feature("docstring") decay_fit_setup_vector "
Build `name's` flat setup vector from named values.

Every slot takes its documented default unless `values_json` overrides it, so a
caller supplies only what it cares about and cannot get the *order* wrong. This
lives in C++ rather than in one binding's helper module because a caller
assembling the vector by hand — which R and Java would otherwise have to do — is
exactly the positional hazard the registry exists to remove.

Parameters
----------
* `name` :
    Registry key of the fit, e.g. `\"fit23\"`.
* `values_json` :
    JSON object of setup values by name, e.g. `{\"dt\": 0.032, \"period\": 13.5,
    \"objective\": \"p2s_mle\"}`. A string is accepted for an enumerated
    property and converted to its index.

Exceptions
----------
* `std::invalid_argument` :
    for an unknown fit, an unknown setup name, or an enum value that is not one
    of the declared choices.
";

%feature("docstring") decay_fit_setup_names "
Setup-slot names of `name`, in flattened order.
";

%feature("docstring") decay_fit_parameter_names "
Parameter-slot names of `name`, in flattened order.

Parameters
----------
* `n` :
    entry count for variable-length blocks (see `count_from`).
";

%feature("docstring") decay_fit_result_names "
Result-column names of `name`, in flattened order.
";

%feature("docstring") decay_fit_default_links "
Link vector holding every parameter the registry marks `fixed_default`.

Those defaults exist because some parameters are not identifiable from a short
decay, so freeing them by default produces confident nonsense.
";

%feature("docstring") fit_batch "
Fit many measurements with one model.

Replaces the per-model `fit_matrix` / `fit_many` / `fit_map` copies with a
single implementation: rows are partitioned across workers, each holding a
private copy of `prototype` so their working state cannot collide, while the
model itself is shared because it is immutable.

Parameters
----------
* `model` :
    The (shared, immutable) model.
* `prototype` :
    Problem describing the shape of every row; its `data` is replaced per row.
* `data_matrix` :
    `n_rows * n_cols` row-major measurements.
* `x0` :
    Starting parameters, either one vector reused for every row or `n_rows`
    vectors laid out row-major.
* `constraints` :
    Applied to every row.
* `x_out` :
    `n_rows * n_parameters` fitted parameters, row-major.
* `results_out` :
    `n_rows * n_results` output, row-major.

Returns
-------
objective per row.
";

%feature("docstring") fit_linked "
Fit many measurements **together**, with parameters shared between them.

`fit_batch` fits each row on its own, so a link group spanning rows does nothing
there — the rows never meet. This is the other thing: one parameter vector of
`n_rows * n_parameters` slots, link groups resolved across the whole of it, and
a single objective (the sum over rows) minimised jointly.

That is what makes fitting several measurements together worth the cost. Some
parameters are properties of the *instrument* and must be common to every
measurement — a g-factor, a fundamental anisotropy, a timeshift — while others
are properties of each *sample* and must not be. Tie the first kind with a link
group and every row informs it; leave the second kind free per row.

Parameters
----------
* `model` :
    The (shared, immutable) model.
* `prototype` :
    Problem describing the shape of every row.
* `data_matrix` :
    `n_rows * n_cols` row-major measurements.
* `x0` :
    Starting parameters: one vector of `n_parameters` reused for every row, or
    `n_rows * n_parameters` laid out row-major.
* `constraints` :
    Defined over the **concatenated** vector: slot `row * n_parameters + i`.
    Group ids are global, so a group naturally spans rows.
* `max_iterations` :
    Cap on joint objective evaluations (0 = the default).

note: Every entry is the same model. Mixed models in one linked fit are rejected
    rather than silently mishandled; the parameter layout is already general
    enough to lift that later.
";

%feature("docstring") statistics::log_m_ext "
`log(m)`, continued below kModelFloor rather than left undefined.

The Poisson log-likelihood is undefined at `m <= 0`, and the likelihood
functions here used to handle that by **skipping the bin** -- contributing zero.
That is not a safe guard, it is a reward: the term a near-zero bin contributes
to the minimised objective is `-C*log(m)`, which is large and *positive* (at `C
= 30` and `m = 1e-12`, about +829). Dropping it hands the optimiser a free
discontinuous decrease of the same size for pushing the bin the last step below
the floor, and below it the objective is perfectly flat, so nothing pulls the
bin back. Measured, not inferred: the objective falls 828.9 across the threshold
and is identical for every negative model value.

Today that corner is unreachable because the callers clamp their parameters
before building the model. It becomes reachable the moment a clamp is replaced
by a soft bound or a prior -- which is the point of doing this first,
separately, and on its own.

The continuation is the first-order Taylor expansion of `log` at the floor:

\\[ \\log m \\;\\to\\; \\log m_0 + \\frac{m - m_0}{m_0}, \\qquad m \\le m_0 \\]

which agrees with `log m` in value *and* slope at `m_0`, so the objective is C1
across the floor; is finite for every finite `m`, including negative ones; and
diverges to `+inf` in the objective as `m -> -inf`, with a real restoring
gradient the whole way. A line search that steps a bin negative now gets a
number it can compare and a direction home, instead of a cliff.

Note the slope at the floor is `1/m_0 = 1e12`. That is not a tuning choice -- it
is what `log` actually does there -- but it does mean a probe either side of the
floor shows a gap proportional to the probe step. Continuity is tested by
checking the gap *halves when the step halves*, which is what separates a steep
C1 join from the 828.9 cliff it replaced.

Parameters
----------
* `m` :
    model value in a single bin

Returns
-------
`log(m)` above the floor, its tangent continuation at or below it
";

%feature("docstring") statistics::log_m_ext_ad "
Same shape as log_m_ext(), templated so it also runs under a forward-mode
derivative carrier (`tttrlib::Dual<G>`, Dual.h). Comparison on a `Dual` looks at
the value only, so `T = double` takes the same branch as log_m_ext() itself.
";

%feature("docstring") statistics::Wcm_ad "
Same shape as Wcm(), templated for an exact gradient. Does **not** cover
Wcm_p2s()/wcm_p2s() -- that series expansion with its chi2 fallback and overflow
retry is not templated (see PRD-010's \"Still open\"), so a caller wiring an
analytic gradient must only do so when `fit_settings.p2s_twoIstar` is off.
";

%feature("docstring") statistics::init_fact "
Initialize an array containing pre-computed logratithms
";

%feature("docstring") statistics::loggammaf "
Approximation of log(gamma function). See wikipedia

https://en.wikipedia.org/wiki/Gamma_function#The_log-gamma_function

Parameters
----------
* `t` :
    input of the gamma function

Returns
-------
approximation of the logarithm of the gamma function
";

%feature("docstring") statistics::wcm "
log-likelihood w(C|m) for Cp + 2Cs

Parameters
----------
* `C` :
    number of counts in channel
* `m` :
    model function

Returns
-------
log-likelihood w(C|m) for Cp + 2Cs
";

%feature("docstring") statistics::wcm_p2s "
Compute the -log-likelihood for Cp + 2Cs of a single micro time channel.

Compute score of model counts in a parallel and perpendicular detection channel
and the experimental counts for a micro time channel.

This function computes a score for the experimental counts (C) in a channel
where the experimental counts were computed by the sum of the counts in the
parallel (P) and the perpendicular (S) channel by the equation C = P + 2 S.

This function considers that the number of counts C = P + 2S is not Poissonian.
The score relates to a maximum likelihood function.

Parameters
----------
* `C` :
    number of experimental counts (P + 2 S) in a micro time channel
* `mp` :
    number of counts of the model in parallel detection channel
* `ms` :
    number of counts of the model in the perpendicular detection channel

Returns
-------
";

%feature("docstring") statistics::Wcm_p2s "
Compute the overall -log-likelihood for Cp + 2Cs for all micro time channels

Parameters
----------
* `C` :
    array of experimental counts in Jordi format
* `M` :
    array model function in Jordi format
* `Nchannels` :
    number of micro time channels in parallel and perpendicular (half the number
    of elements in C and M).

Returns
-------
-log-likelihood for Cp + 2Cs for all micro time channels
";

%feature("docstring") statistics::twoIstar_p2s "
Compute overall 2I* for Cp + 2Cs

This function computes the overall 2I* for the model function Cp + 2Cs that is
computed by parallel signal (Cp) and the perpendicular signal (Cs). For the
definition of function 2I* see \"An Experimental Comparison of the
Maximum Likelihood Estimation and Nonlinear Least-Squares Fluorescence Lifetime
Analysis of Single Molecules, Michael Maus, Mircea Cotlet, Johan Hofkens,
Thomas Gensch, Frans C. De Schryver, J. Schaffer, and C. A. M. Seidel, Anal.
Chem. 2001, 73, 9, 2078–2086\".

Parameters
----------
* `C` :
    array of experimental counts in Jordi format
* `M` :
    array model function in Jordi format
* `Nchannels` :
    number of micro time channels in parallel and perpendicular (half the number
    of elements in C and M).

Returns
-------
2I* for Cp + 2Cs
";

%feature("docstring") statistics::twoIstar "
Compute overall 2I* for Cp & Cs

This function computes 2I* for Cp and Cs. Cp and Cs are the model signals in the
parallel and perpendicular channel. Contrary to twoIstar_p2s the overall 2I* is
the sum of 2I* for Cp and Cs.

Parameters
----------
* `C` :
    array of experimental counts in Jordi format
* `M` :
    array model function in Jordi format
* `Nchannels` :
    number of micro time channels in parallel and perpendicular (half the number
    of elements in C and M).

Returns
-------
2I* for Cp & Cs
";

%feature("docstring") statistics::Wcm "
Compute overall -log-likelihood for Cp & Cs

Parameters
----------
* `C` :
    array of experimental counts in Jordi format
* `M` :
    array model function in Jordi format
* `Nchannels` :
    number of micro time channels in parallel and perpendicular (half the number
    of elements in C and M).

Returns
-------
-log-likelihood for Cp & Cs
";

%feature("docstring") statistics::chi2_neyman "
Neyman chi-square over the two channels: sum (M - C)^2 / max(1, C), 2 *
Nchannels bins like Wcm.
";

%feature("docstring") statistics::chi2_gehrels "
Gehrels-weighted chi-square: variance (1 + sqrt(C + 0.75))^2 (Gehrels 1986,
upper 1-sigma limit), 2 * Nchannels bins like Wcm.
";

%feature("docstring") statistics::decay_objective_score "
The statistic an MLE decay-model kernel minimises for `objective`, and the one
it reports (`report = true`: 2I* for the likelihoods, the reduced chi-square
chi2 / (2 Nchannels) for least squares). The kernels' own target value is the
unreported form divided by Nchannels, as for Wcm.
";

%feature("docstring") is_no_response "
True when channel 0 is the only channel of `irf` with light: no response.
";

%feature("docstring") add_geometric "
Adds `first`, `first` * `q`, `first` * `q^2`, ... to the `n` channels of `fit`.

templateparam
-------------
* `T` :
    `double`, or a dual number that carries derivatives.
";

%feature("docstring") decay_without_response "
The decay after a periodic pulse of area `light` in channel 0; overwrites `fit`.
";

%feature("docstring") fit_fconv_per_cs "
`fconv_per_cs` over all `n` channels, and the decay itself without a response.
";

%feature("docstring") fit_fconv_per_cs_ad "
`fconv_per_cs_ad` over all `n` channels, and the decay itself without a
response.
";

%feature("docstring") fit_fconv_per_cs_2ch "
`fconv_per_cs_2ch` over all `n` channels, and the decay itself in a channel
without a response.
";

%feature("docstring") mle_setup::setup_at "
Slot `slot` of `setup`, or `fallback` when the vector is short or holds no
number there.
";

%feature("docstring") mle_setup::fit_range "
The range of `p`, narrowed by the `start` and `stop` of a model's setup.

A negative stop is the end of the axis.

Exceptions
----------
* `std::invalid_argument` :
    when no channel is left.
";

%feature("docstring") mle_setup::poisson_log_likelihood "
ln of the Poisson probability of the counts in `range`, given `problem.model`.

Returns
-------
minus infinity when a channel with photons has no model.
";

%feature("docstring") mle_setup::clear_outside "
Sets both halves (VV, VH) of `curve` to zero outside `range`.
";

%feature("docstring") mle_setup::pattern_in_range "
Keeps the range of a pattern of whole detection channels and scales it to its
old sum.

Returns
-------
the share of the pattern that lies in the range (1 for an empty pattern).
";

%feature("docstring") periodic_decay_kernel "
Fill `out[0 .. n_period-1]` with the bin-integrated periodic kernel.

Parameters
----------
* `out` :
    `n_period` values, summing to one
* `n_period` :
    channels per excitation period, >= 1
* `dt` :
    channel width (same unit as `tau`)
* `tau` :
    lifetime, > 0
* `order` :
    0 for exp(-t/tau), 1 for t exp(-t/tau)
";

%feature("docstring") SwapEndian "
Swaps the endianness of a given value.

This function takes a reference to a value of any type `T` and swaps its byte
order between little-endian and big-endian formats. It uses a union to access
the raw bytes of the value and reverses the byte order using
`std::reverse_copy`.

templateparam
-------------
* `T` :
    The type of the value whose endianness is to be swapped. Must be trivially
    copyable and have a defined byte size.

Parameters
----------
* `val` :
    A reference to the value whose endianness is to be swapped. The value is
    modified in-place.

Example:

int32_t original = 0x12345678; SwapEndian(original); // original now contains
0x78563412
";

