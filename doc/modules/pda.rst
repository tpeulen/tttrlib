Photon distribution analysis
============================

Basics
------
An analysis of photon count histograms can be used to determine FRET
efficiencies, rate-constants and population fractions quantitatively.
:cite:`gopich2003single,gopich2005theory,zhang2005photon,gopich2007single,sisamakis2010accurate`
FRET histograms can be computed for multiple data sources (eg, TIRF-camera traces
or data collected using a confocal setup). Intensity based observables are computed
for binned data measured by two or more detection channels (eg, a “green”
(G) and “red” (R) detection channel in a FRET experiment).

The simplest way of analyzing these histograms is by fitting a sum of normal
distributions to recover the means of the underlying populations :cite:`brunger2011three,mccann2010optimizing`.
However, this simple approach is not exact, as the Poissonian statistics of
the photon distribution and broadening caused by shot-noise are not taken
explicitly into account. Hence, the fitted width has no physical meaning and
overlapping cannot be resolved accurately and minor states may be overlooked.
Furthermore, without proper weighting of the residuals the fit quality cannot
be judged. These complications were overcome by Photon Distribution Analysis :term:`PDA`
and related methods :cite:`gopich2005photon,nir2006shot,antonik2006separating,kalinin2007probability,kalinin2008characterizing,tomov2012disentangling`


In :term:`PDA` the Poisson noise of the data is explicitly accounted for by
computing the probability :math:`P(S_G,S_R)` to observe a certain combination
of photons collected in the "green", G, and "red", R, detection channel for a
defined time-window:


.. math::

   P(S_G,S_R)=\sum_{\substack{F_G + B_G = S_G \\ F_R + B_R = S_R}} P(F)\,P(F_G,F_R|F)\,P(B_G)\,P(B_R),
   \qquad F = F_G + F_R


The sum runs over all ways to split the signal of each channel into fluorescence and
background. Here the fluorescence intensity distribution, :math:`P(F)`, is obtained from the
total signal intensity distribution :math:`P(S)` assuming that the background signals
:math:`B_G` and :math:`B_R` follow a Poisson distribution :math:`P(B_G)` and
:math:`P(B_R)`, with known mean intensities, :math:`\langle B_G \rangle`
and :math:`\langle B_R \rangle`. The conditional probability :math:`P(F_G,F_R|F)` is the
the probability of observing a particular combination of green and red fluorescence photons,
:math:`F_G` and :math:`F_R`, provided that the total number of registered fluorescence
photons is :math:`F`, and can be expressed as a binomial distribution :cite:`antonik2006separating`.


.. math::

   p(F_G,F_R|F) = \frac{F!}{F_G! (F-F_G)!} p_{G}^{F_G} (1-p_G)^{F-F_G}



Here, :math:`p_G` is the probability that a detected photon is registered by the "Green"
detection channel. The value of :math:`p_G` is unambiguously related to the FRET efficiency
:math:`E` according to:


.. math::

   p_G = (1 + \alpha + \gamma \cdot \frac{E}{1-E})^{-1}


where :math:`\gamma=\Phi_{F,A}^{(A,0)} g_R / (\Phi_{F,D}^{(D,0)} g_G)` and :math:`\alpha` is
the crosstalk from :math:`G` to :math:`R` channel.

Knowledge of :math:`P(S_G, S_R)` is sufficient to generate theoretical 1D histograms of any
FRET-related parameter, which can be expresses as a function of :math:`S_G` and :math:`S_R`
(e.g., signal ratio :math:`S_G/S_R` or FRET efficiency :math:`E`) :cite:`kalinin2007probability`. Fitting
such histograms obtained for a single species requires only one floating parameter, :math:`p_G`.

.. _pda_what_is_computed:

What tttrlib computes
---------------------

This section gives the formulas of the code. Channel 1 is the "green" and channel 2 the
"red" channel of the text above, and :math:`p_1 = p_G`. The two channels can be any two
groups of detectors, for example VV and VH for a histogram of the anisotropy
:cite:`kalinin2007probability`.

The method is from Antonik et al. :cite:`antonik2006separating`
(`doi:10.1021/jp057257+ <https://doi.org/10.1021/jp057257+>`__) and Kalinin et al.
:cite:`kalinin2007probability`
(`doi:10.1021/jp072293p <https://doi.org/10.1021/jp072293p>`__).
`Differences from the publications`_ lists what the library does in another way and what
it leaves out.

Model matrix
~~~~~~~~~~~~

``Pda`` takes these values:

.. list-table::
   :header-rows: 1
   :widths: 24 30 46

   * - Symbol
     - Argument
     - Meaning
   * - :math:`N_{max}` (photons)
     - ``hist2d_nmax``
     - Largest number of photons in a time window
   * - :math:`P(F)`
     - ``pF``
     - Distribution of the number of fluorescence photons :math:`F` (photons) in a time
       window: the values for :math:`F = 0, 1, \dots, N_{max}`
   * - :math:`a_j`
     - ``amplitude``
     - Weight of species :math:`j`
   * - :math:`p_j`
     - ``probability_ch1``
     - Probability that a fluorescence photon of species :math:`j` is registered in
       channel 1
   * - :math:`\langle B_1 \rangle`, :math:`\langle B_2 \rangle` (photons)
     - ``background_ch1``, ``background_ch2``
     - Mean number of background photons in a time window, in channel 1 and 2

The fluorescence photons of a time window are divided between the two channels by a
binomial distribution. All species have the same :math:`P(F)`:

.. math::

   P_F(F_1, F_2) = P(F_1 + F_2) \sum_j a_j \binom{F_1 + F_2}{F_1}\, p_j^{F_1} (1 - p_j)^{F_2}

:math:`F_1` and :math:`F_2` (photons) are the numbers of fluorescence photons in channel
1 and 2. The background of each channel is Poisson distributed and does not depend on
the fluorescence. :math:`S_1 = F_1 + B_1` and :math:`S_2 = F_2 + B_2` (photons) are the
numbers of all photons in the two channels:

.. math::

   P(S_1, S_2) = \sum_{F_1 = 0}^{S_1} \sum_{F_2 = 0}^{S_2} P_F(F_1, F_2)\,
       \mathrm{Pois}(S_1 - F_1; \langle B_1 \rangle)\,
       \mathrm{Pois}(S_2 - F_2; \langle B_2 \rangle),
   \qquad
   \mathrm{Pois}(k; \lambda) = \frac{\lambda^k e^{-\lambda}}{k!}

``Pda.s1s2`` is this matrix. It has :math:`N_{max} + 1` rows and columns. The row is
:math:`S_1`, the column is :math:`S_2`.

* Elements with :math:`S_1 + S_2 > N_{max}` are 0.
* Nothing is normalised. :math:`P(F)` and the amplitudes are used as they are given. With
  :math:`\sum_j a_j = 1` and :math:`\sum_F P(F) = 1` the matrix sums to
  :math:`\sum_F P(F) \Pr(B \le N_{max} - F)`. :math:`B` (photons) is the background of
  both channels together, Poisson distributed with the mean
  :math:`\langle B_1 \rangle + \langle B_2 \rangle`. What is missing to 1 is the
  probability of a time window with more than :math:`N_{max}` photons.
* If ``pF`` holds numbers of time windows instead of probabilities, the matrix holds
  expected numbers of time windows.
* The elements with :math:`S_1 + S_2 = S` sum to
  :math:`P(S) = \sum_F P(F)\, \mathrm{Pois}(S - F; \langle B_1 \rangle + \langle B_2 \rangle)`.
  The distribution of all photons of the model is :math:`P(F)`, moved to higher numbers
  by the background. The library does not calculate :math:`P(F)` from a measured
  :math:`P(S)`.
* Poisson terms of the background below :math:`10^{-15}` at high photon numbers are
  left out.

Histogram
~~~~~~~~~

``get_1dhistogram`` turns the matrix into a histogram of a quantity :math:`f(S_1, S_2)`.
:math:`f` is the function assigned to ``histogram_function``. Without one it is the
signal ratio :math:`S_1 / S_2`.

The histogram has ``n_bins`` bins. Their centres are returned as ``x``:

.. math::

   x_k = x_{min} + k\,w, \qquad w = \frac{x_{max} - x_{min}}{n_{bins} - 1},
   \qquad k = 0, \dots, n_{bins} - 1

With ``log_x=True`` the same holds for :math:`\ln x` in place of :math:`x`. Bin :math:`k`
takes the values :math:`x_k - w/2 \le f < x_k + w/2`. Its height is the sum of the matrix
elements that fall into it:

.. math::

   y_k = \sum_{(S_1, S_2)\, \in\, \mathrm{bin}\ k} P(S_1, S_2),
   \qquad N_{min} \le S_1 + S_2 \le N_{max}

:math:`N_{min}` (photons) is ``hist2d_nmin``, or ``n_min`` of the call. With
``skip_zero_photon=True`` (the default) only elements with :math:`S_1 \ge 1` and
:math:`S_2 \ge 1` are counted. Values of :math:`f` outside the axis are left out. The
histogram is not normalised: its sum is the probability of a time window that passes
these conditions.

A ratio of two small numbers often lies exactly on the edge between two bins. Rounding
then decides which of the two bins it goes to. A model and a measured matrix that are
projected with the same call are treated alike.

``get_1dhistogram_per_species`` returns :math:`y_k^{(j)}`, the histogram of each species
alone with the amplitude 1. The model is linear in the amplitudes, so the histogram of
the mixture is :math:`y_k = \sum_j a_j\, y_k^{(j)}`.

Measured matrix
~~~~~~~~~~~~~~~

``Pda.compute_experimental_histograms`` cuts the stream of events into time windows and
counts the photons of each window.

* A window starts at an event. It ends before the first event that is at least
  ``minimum_time_window_length`` (seconds) later. That event starts the next window.
  The windows are not on a fixed time grid, and a time without events belongs to no
  window.
* :math:`n_1` and :math:`n_2` (photons) are the numbers of events of a window with a
  routing channel in ``channels_1`` and ``channels_2``. A window is used if
  :math:`n_1 + n_2` is at least ``minimum_number_of_photons`` and at most
  ``maximum_number_of_photons``.
* ``s1s2[n1, n2]`` is the number of used windows with :math:`n_1` and :math:`n_2`
  photons. ``p_s[n]`` is the number of used windows with :math:`n = n_1 + n_2` photons.
  Both are numbers of windows, not probabilities.

Burst likelihood
~~~~~~~~~~~~~~~~

``PdaBurstLikelihood`` builds no matrix. It calculates the likelihood of every burst (or
time window) from its photon numbers :math:`S_c` (photons) in :math:`K` channels, with
:math:`N = \sum_c S_c`:

.. math::

   L = \sum_{b_1 = 0}^{S_1} \cdots \sum_{b_K = 0}^{S_K}
       \left[ \prod_{c=1}^{K} \mathrm{Pois}(b_c; \langle B_c \rangle) \right]
       P(n)\; n! \prod_{c=1}^{K} \frac{p_c^{S_c - b_c}}{(S_c - b_c)!},
   \qquad n = N - \sum_{c=1}^{K} b_c

.. list-table::
   :widths: 24 76

   * - :math:`b_c` (photons)
     - Number of background photons in channel :math:`c`
   * - :math:`\langle B_c \rangle` (photons)
     - Mean number of background photons in channel :math:`c` per burst (``background``).
       It is the same for all bursts.
   * - :math:`n` (photons)
     - Number of fluorescence photons of the burst
   * - :math:`p_c`
     - Probability that a fluorescence photon is registered in channel :math:`c`
   * - :math:`P(n)`
     - Distribution of the number of fluorescence photons (``photon_number_pmf``)

The factors after :math:`P(n)` are the multinomial distribution of the fluorescence
photons. For two channels, one species and ``photon_number_pmf`` equal to ``pF``, this is
:math:`P(S_1, S_2)` of the model matrix, without the limit :math:`N_{max}`.

* Without ``photon_number_pmf``, :math:`P(n) = 1` for every :math:`n`.
* Without background and without ``photon_number_pmf``, :math:`L` is the multinomial
  probability of the photon numbers.
* ``log_likelihood`` returns :math:`\ln L` of every burst. ``total_log_likelihood``
  returns the sum over the bursts, for each row of probabilities.
* The sums over :math:`b_c` end where the remaining terms are negligible
  (``tolerance``, :math:`10^{-12}`).
* :math:`\langle B_c \rangle` does not depend on the length of the burst. Use time
  windows of one length, or bursts of similar length.

Three dyes
~~~~~~~~~~

The probabilities :math:`p_c` come from your model. For a chain of :math:`K` dyes, numbered
from the bluest (0) to the reddest (:math:`K - 1`), two functions calculate them from
distances.

``tttrlib.transfer_matrix_3c(distances, forster_radii, K)`` takes the distances
:math:`R_{ij}` (Å) and the Förster radii :math:`R_{0,ij}` (Å) of all pairs :math:`i < j`,
in the order 01, 02, 12 for three dyes. The efficiency of the transfer from dye :math:`i`
to the redder dye :math:`j` is, with all redder dyes as competing acceptors,

.. math::

   E_{ij} = \frac{(R_{0,ij} / R_{ij})^6}{1 + \sum_{k > i} (R_{0,ik} / R_{ik})^6}

The function returns the matrix :math:`T` with :math:`K` rows and columns, row after row.
:math:`T_{ij}` is the probability that an excitation of dye :math:`i` ends on dye
:math:`j`, directly or by way of the dyes between them:

.. math::

   T_{ii} = 1 - \sum_{j > i} E_{ij}, \qquad
   T_{ij} = \sum_{k = i + 1}^{j} E_{ik}\, T_{kj} \quad (j > i), \qquad
   T_{ij} = 0 \quad (j < i)

``tttrlib.channel_probabilities_3c(transfer, excitation, emission, K, n_channels)``
returns the probabilities of the channels:

.. math::

   p_c = \frac{u_c}{\sum_{c'} u_{c'}}, \qquad u_c = \sum_{d} M_{dc} \sum_{i} x_i\, T_{id}

:math:`x_i` (``excitation``) is the probability that the laser excites dye :math:`i`.
:math:`M_{dc}` (``emission``, row after row) is the probability that an excitation that
ends on dye :math:`d` is registered in channel :math:`c`: the fluorescence quantum yield
of the dye times the detection efficiency of the channel for its light. A factor common
to all elements of :math:`x` or :math:`M` has no effect.

Differences from the publications
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* :math:`P(F)` is an input. The library does not obtain it from the measured
  distribution of all photons.
* All species have the same :math:`P(F)`. The brightness of a species
  (`Species mixtures`_, :cite:`kalinin2008characterizing`) is not a parameter of
  ``Pda``. A species that is less bright than the others gets too many photons in the
  model.
* :math:`p_j` is an input. The library does not calculate it from a FRET efficiency, a
  distance, the crosstalk or the detection efficiencies. A distribution of distances is
  a list of species: one :math:`p_j` for each distance, with the probability of the
  distance as amplitude.
* There is no function for dynamic PDA and none for the histograms of Gopich and Szabo.
  `Dynamic PDA`_ shows how to calculate dynamic PDA with a list of species.
* Time windows start at an event (`Measured matrix`_). A trace that is cut into time
  bins of equal length on a fixed grid gives other windows.
* ``implementation=tttrlib.PDA_OPTIMIZED`` gives the same matrix as the default, with one
  exception. For :math:`0 < P(0) < 10^{-15}` it replaces :math:`P_F` by
  :math:`P_F^{(n)}`, the convolution of :math:`n` copies of :math:`P_F` in both photon
  numbers, with :math:`n = \lceil \ln P(0) / \ln 10^{-15} \rceil`. Then it sets the
  element :math:`(0, 0)` to :math:`P(0)` and multiplies all other elements by
  :math:`(1 - P(0)) / (1 - P_F^{(n)}(0, 0))`. :math:`P_F^{(n)}` is the distribution of
  the photons of :math:`n` molecules that are in the focus at the same time, each with
  the distribution :math:`P(F)`. The number of fluorescence photons of the model then
  follows the convolution of :math:`n` copies of :math:`P(F)`, not :math:`P(F)`: for
  :math:`n = 2` the model has twice the mean number of photons. A Poisson distribution
  with a mean above 34.5 photons has :math:`P(0) < 10^{-15}`.
  ``get_1dhistogram_per_species`` always calculates as the default does.

Species mixtures
----------------
The library uses one :math:`P(F)` for all species (`Differences from the publications`_).
This section describes the model of Kalinin et al. :cite:`kalinin2008characterizing`
(`doi:10.1021/jp711942q <https://doi.org/10.1021/jp711942q>`__), in which species differ
in brightness.

In a mixture of fluorescence species the intensity distribution :math:`P(F)` is given by the sum
of the individual species distributions :math:`P^{(j)}(F)` weighted by :math:`x_j`, the species fraction:


.. math::

   p(F) = \sum_{j} x^{(j)}P^{(j)}(F) = \sum_{i} P(q^{(i)}) \sum_{j}x^{(j)} \frac{(q^{(i)}Q^{(j)})^F \exp{(-q^{(i)}Q^{(j)})}}{F!}


with :math:`\sum_j x^{(j)} = 1` is the species fraction of the jth species, :math:`P(q^{(i)})` is the brightness
distribution (determined by the confocal volume), and :math:`Q^{(j)}` is the molecular brightness of the jth state.

To describe the brightness distribution, we use a predefined set of brightness values, :math:`{q^{(i)}}`, consisting of
100-200 elements. All brightness variations due to FRET can be described in terms of the specified FRET efficiencies
:math:`E^{(j)}` as


.. math::

   Q^{(j)} = \frac{(1-E^{(j)}) \Phi_{F,D}^{(D,0)} g_G (1+\alpha) + E^{(j)} \Phi_{F,A}^{(A,0)} g_R}{\Phi_{F,D}^{(D,0)} g_G (1+\alpha)}


To convert the signal intensity ratio :math:`S_G/S_R` (or fluorescence ratio :math:`F_D/F_A`) into a distance, the
inter-dye distance, :math:`R_{DA}^{(j)}`, is computed by


.. math::

   R_{DA}^{(j)} = R_{0r} \left[ \Phi_{F,A}^{(A,0)} \cdot \frac{F_D^{(j)}}{ F_A^{(j) }} \right]^{1/6}
                = R_{0r} \left[ \Phi_{F,D}^{(D,0)} \left( \frac{1 - E^{(j)}}{E^{(j)}} \right) \right]^{1/6}


where :math:`\Phi_{F,A}^{(A,0)}` and :math:`\Phi_{F,D}^{(D,0)}` are the fluorescence quantum yields of acceptor and donor and :math:`R_{0r}` is the reduced
Förster radius (:math:`9780[J(\lambda) \kappa^2 n^{-4}]^{1/6}`, in Å), :math:`J(\lambda)` (M\ :sup:`-1` cm\ :sup:`3`) is the D and A spectral
overlap integral, :math:`\kappa^2` is the dipolar orientation factor and :math:`n` is the refractive index.

For a single FRET species :math:`j` with a normal distributed inter-dye distance
:math:`p(R_{DA}^{(j)}, \bar{R}_{DA}, \sigma_{DA})`, the fluorescence distribution :math:`P^{(j)}(F)` is


.. math::

   P^{(j)}(F) = \sum_i P(q^{(i)}) \int p(R_{DA}^{(j)}) \frac{1}{F!} \left( q^{(i)} Q(R_{DA}^{(j)}) \right)^F \exp(-q^{(i)} Q(R_{DA}^{(j)})) dR_{DA}^{(j)}


where, :math:`Q(R_{DA}^{(j)})` is the molecular brightness as a function of the distance obtained by combining the
equations above.

Fluorescence intensities are averaged over the integration time (typically milliseconds). Thus, a distance derived from
a FRET efficiency, :math:`E`, here addressed by :math:`R_E`, is for dynamic systems an average distance, that contains
information on dynamics :cite:`gopich2003single`.

Acceptor induced broadening
---------------------------
In addition to conformational dynamics, variations of the fluorescence quantum yield :math:`\Phi_{F,A}^{(A0)(j)}` result
in a broadening of FRET efficiency distributions. For a single distance, :math:`R_{DA}^{(j)}`, the broadening caused by
a variation of the acceptor fluorescence quantum yield can be approximated by a normal distance distribution with a mean
distance :math:`\tilde{R}^{(j)}` and apparent width, :math:`\sigma_{app}` :cite:`kalinin2010origin`
(`doi:10.1021/jp100025v <https://doi.org/10.1021/jp100025v>`__).


.. math::

   \tilde{R}^{(j)}=R_{DA}^{(j)} \left ( \frac{\langle \Phi_{F,A}^{(A,0)} \rangle}{\Phi_{F,A}^{(A,0)(j)}} \right )^{1/6}

   \sigma_{app}=\sqrt{\text{var}(\tilde{R})} \approx R_{DA}^{(j)}\, \frac{1}{6}\,
   \frac{\sqrt{\text{var}(\Phi_{F,A}^{(A,0)})}}{\langle \Phi_{F,A}^{(A,0)} \rangle}=R_{DA}^{(j)}\theta_{A}


The apparent width :math:`\sigma_{app}` caused by variations of the acceptor quantum yield must not be confused with
the physical width of the distribution of distances. :math:`\sigma_{app}` is linearly proportional to
:math:`\langle \tilde{R} \rangle` with a single fixed proportionality factor :math:`\theta_A` given as a constant percentage
of the mean distance.  The dyes Cy5 and Alexa647, commonly used as acceptor, are known to show this phenomenon. The
expected broadening factor :math:`\theta_{A}` can conveniently be estimated by :term:`TCSPC <Time correlated single photon counting (TCSPC)>` experiments assuming
:math:`\Phi_{F,A}^{(A,0)}` is proportional to the fluorescence lifetime. For example, if coupled Alexa 647 has two
fluorescence lifetimes of 1.17 ns and 1.76 ns with corresponding amplitudes of 0.62 and 0.38, the proportionality factor
is :math:`\theta_A \approx 0.03` (mean 1.39 ns, standard deviation 0.29 ns).

Dynamic PDA
-----------
In dynamic systems, the shape of the measured FRET-histograms depends on the length of the binning time (time window).
This is exploited to characterize dynamic processes between multiple states :cite:`palo2006calculation,gopich2003single,gopich2007single`.
To analyze dynamic processes quantitatively Kalinin et al. :cite:`kalinin2010detection`
(`doi:10.1021/jp102156t <https://doi.org/10.1021/jp102156t>`__) developed a toolkit, referred
to as dynamic PDA, that combines the mathematical formalism of Palo et al. :cite:`palo2006calculation` and Gopich
et al. :cite:`gopich2007single` with all essential steps towards the complete description of experimental data
(including brightness variations, shortening of the observation time due to diffusion and contribution of
multimolecular events). Aforementioned authors laid the groundwork for dynamic PDA. It was applied to characterize
exchange between two or more FRET states using global analysis of multiple time windows. Finally, the Kapanidis group
combined dynamic PDA :cite:`santoso2010characterizing` with burst variance analysis (BVA) :cite:`torella2011identifying`
to detect dynamics by comparing the standard deviation of FRET from individual molecules over time to that expected
from theory.


Consider a molecule with two interconverting states :math:`S_1` and :math:`S_2` (:math:`S_1 \to_{k_{12}}  S_2` and
:math:`S_2 \to_{k_{21}}  S_1`) being observed for time :math:`\Delta t`. During the observation time the molecule spends
a time :math:`t_1` in state :math:`S_1` and :math:`t_2=\Delta t - t_1` in state :math:`S_2`. The probability of being a
time :math:`t_1` in the state :math:`S_1` is given by:


.. math::

   p(t_1) =
       \delta(t_1) \frac{k_{12}}{k_{12} + k_{21}} \exp{(-k_{21} \Delta t)} +
       \delta(\Delta t - t_1) \frac{k_{21}}{k_{12} + k_{21}} \exp{(-k_{12} \Delta t)} +
       \left[
           2\frac{k_{12} k_{21}}{k_{12} + k_{21}} I_0(2\sqrt{k_{12} k_{21} t_1 t_2}) +
           \frac{k_{21}t_1+k_{12}t_2}{k_{12} + k_{21}} \cdot \sqrt{\frac{k_{12}k_{21}}{t_1 t_2}} I_1(2\sqrt{k_{12} k_{21} t_1 t_2})
       \right]
       \exp{(-k_{12} t_1 - k_{21} t_2)}


where :math:`\delta` is the Dirac :math:`\delta`-function, :math:`I_0` and :math:`I_1` are the modified Bessel functions
of the first kind of the order 0 and 1, :math:`k_{12}` and :math:`k_{21}` (1/s) are rate constants, and :math:`\Delta t`,
:math:`t_1` and :math:`t_2` (s) are times. The probability :math:`p(t_1)` consists of three
terms. The first two terms give the probability that a molecule spends the entire time :math:`\Delta t` in
:math:`S_2` (:math:`t_1 = 0`) and in :math:`S_1` (:math:`t_1 = \Delta t`), respectively. The third term describes the probability of the molecule for spending a
time :math:`t_1` in the state :math:`S_1`, where :math:`0 < t_1 < \Delta t`. The probability :math:`P(S_G,S_R)` to
observe a certain combination of photons is calculated the same way as described previously.

The library has no function for :math:`p(t_1)`. To calculate dynamic PDA with ``Pda``, divide the range
:math:`0 < t_1 < \Delta t` into steps and add one species for each step. A molecule that spends the fraction
:math:`x = t_1 / \Delta t` of the time window in :math:`S_1` emits the fraction
:math:`x Q^{(1)} / (x Q^{(1)} + (1 - x) Q^{(2)})` of its photons in :math:`S_1`. Its probability for channel 1 is


.. math::

   p_G(x) = \frac{x\, Q^{(1)} p_G^{(1)} + (1 - x)\, Q^{(2)} p_G^{(2)}}{x\, Q^{(1)} + (1 - x)\, Q^{(2)}}


and its amplitude is :math:`p(t_1)` times the width of the step (s). :math:`Q^{(1)}` and :math:`Q^{(2)}` are the
brightnesses of the two states (`Species mixtures`_), :math:`p_G^{(1)}` and :math:`p_G^{(2)}` their probabilities for
channel 1. The two terms with the :math:`\delta`-function are two more species: :math:`p_G^{(2)}` and
:math:`p_G^{(1)}`, with the factors before the :math:`\delta`-functions as amplitudes. ``Pda`` uses one :math:`P(F)` for
all species. This is exact only for :math:`Q^{(1)} = Q^{(2)}`.

Gopich and Szabo derived an analytical alternative to dynamic PDA :cite:`gopich2010fret`
(`doi:10.1021/jp105359z <https://doi.org/10.1021/jp105359z>`__). The library has no function for it. Here, FRET efficiency histograms
(FEH) are approximated by a sum of normal distributions. Hence, experimental data can be conveniently fitted using any
spreadsheet application without any programming. The parameters of the normal distributions are explicitly determined
by the FRET efficiencies of the states and their exchange rate constants. This approach has been validated by
simulations of systems with two, three and four conformational states and accurately describes how maxima in the
histograms collapse as the binning time or the transition rate constants increases (for details see original publication
:cite:`gopich2010fret`). In a two state system (as described above for PDA) the experimental FEH is given by:


.. math::

   FEH(E) =
       c_1 \frac{1}{\sqrt{2\pi \sigma_1^2}} \exp{\left(-\frac{(E-E_1)^2}{2\sigma_1^2}\right)} +
       c_2 \frac{1}{\sqrt{2\pi \sigma_2^2}} \exp{\left(-\frac{(E-E_2)^2}{2\sigma_2^2}\right)} +
       c_{12} \frac{1}{\sqrt{2\pi \sigma_{12}^2}} \exp{\left(-\frac{(E-E_{12})^2}{2\sigma_{12}^2}\right)}


here, :math:`E_1` and :math:`E_2` corresond to the FRET efficiencies of the states :math:`S_1` and :math:`S_2`,
respectively. The pre-factors are given by:


.. math::

   c_{1} = p_{1} e^{-k_{12} \Delta t}

   c_{2} = p_{2} e^{-k_{21} \Delta t}

   c_{12} = 1 - c_1 - c_2


Note, here, the definition of the rate constants are the inverse of the constants in the original publication
:cite:`gopich2010fret`. The normalization factors :math:`p_i` are the equilibrium fractions determined by the rate
constants:


.. math::

   p_1 = \frac{k_{21}}{k_{12} + k_{21}}

   p_2 = \frac{k_{12}}{k_{12} + k_{21}}


The width :math:`\sigma_i` of the distributions, describing molecules static within the time :math:`\Delta t`, is
governed only by shot noise:


.. math::

   \sigma_i^2 = E_i (1-E_i) \langle n^{-1} \rangle


Here, :math:`\langle n^{-1} \rangle` is the average of the inverse number of photons in a time bin, calculated from
the experimental numbers of photons per bin. The mean of the third normal distribution :math:`E_{12}` representing the
mixed state is given by:


.. math::

   E_{12} = E_1 f_{12} + E_2 f_{21}


with :math:`f_{12} = (p_1-c_1)/c_{12}` and :math:`f_{21} = 1 - f_{12}`. The width of the dynamic mixing peak is
determined by the shot noise, the FRET efficiencies of the individual states, and the rate constants:


.. math::

   \sigma_{12}^2 =
     E_{12} (1 - E_{12}) \langle n^{-1} \rangle +
     \sigma^2_{c_{12}}(1-\langle n^{-1} \rangle)


where


.. math::

   \sigma^2_{c_{12}}=(E_1-E_2)^2
   \left(
     f_{12} f_{21} - \frac{p_1 p_2}{c_{12}}
     \left[
       1 - 2 \frac{(k_{12} + k_{21}) \Delta t + e^{-(k_{12}+k_{21}) \Delta t} - 1}{((k_{12} + k_{21})\Delta t)^2}
     \right]
   \right)


In the Gopich Szabo theory corrected experimental data should be analyzed.

In experiments on freely diffusing molecules the shape of experimental FEHs is influenced by the binning time
:math:`\Delta t` and the actual time spend by the molecules within the observation volume. Neither dynamic PDA nor
the analytical approach by Gopich et al. :cite:`gopich2010fret` take diffusion effects explicitly, causing incomplete
averaging or variations of the count rate, into account. Resulting systematic deviation can be decreased either by
(i) a preselection of single-molecule bursts for analysis or (ii) an application of an empirical approach suggested by
Kalinin et al. (Eq. 11 in :cite:`kalinin2010detection`). The second approach uses the FCS diffusion time :math:`t_{diff}`
to correct for incomplete averaging given the short diffusion time. Note that these procedures still produce systematic
errors. Gopich et al. introduced an approach termed "recoloring method" in time bins that bypasses the diffusion
problems at the cost of lack of an analytical solution :cite:`gopich2009decoding,chung2011extracting`. Although the
analytical approach without applied corrections produces systematic deviations, it is a reliable quantitative method
available to all researchers using smFRET.

In conclusion, complementary to the 2D histograms and the FRET lines, quantitative analysis of FRET histograms can be
used to identify limiting states and corresponding exchange rate constants. Dynamic PDA can quantify the processes
with relaxation times of 0.1-10 fold of the selected time window, ranging from 0.1 ms (limited by photon statistics)
up to 10 ms (limited by diffusion time) :cite:`kalinin2010detection`. In order to complement PDA and its variations FCS
and lifetime filtered FCS is an additional powerful tool that extends the possible range of kinetics studies by six
decades in time.
