.. _clsm_flim_guide:

Images: intensity, lifetime and phasor
======================================

A confocal microscope records one long photon stream and puts markers into it when a
frame or a line begins and ends. ``CLSMImage`` uses these markers to sort the photons
into frames, lines and pixels. Every pixel still knows its photons, so you can compute
intensities, lifetimes, phasors and decays from the same image.

.. snippet-setup

   example_data("imaging/zeiss/eGFP_bad_background/eGFP_bad_background.ptu", "image.ptu")
   example_data("imaging/zeiss/eGFP_bad_background/IRF.ptu", "irf.ptu")
   example_data("imaging/pq/ht3/pq_ht3_clsm.ht3", "image.ht3")

Make an image
-------------

.. code-block:: python

   import numpy as np
   import tttrlib

   data = tttrlib.TTTR("image.ptu")
   image = tttrlib.CLSMImage(data, channels=[0, 2])
   image.intensity.shape                       # (frames, lines, pixels)
   overview = image.intensity.sum(axis=0)

``channels`` are the detectors that fill the image. PTU files describe their scan in
the header, so there is nothing else to say.

Files without scan information
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Then you name the markers. Find them in the documentation of the microscope, or look
which channels occur as events that are not photons
(:doc:`auto_examples/flim/plot_marker`).

.. code-block:: python

   ht3 = tttrlib.TTTR("image.ht3")
   ht3_image = tttrlib.CLSMImage(
       ht3,
       marker_frame_start=[4],                 # channels of the markers
       marker_line_start=1,
       marker_line_stop=2,
       marker_event_type=1,                    # markers are not photons (0)
       n_pixel_per_line=256,
       channels=[0, 1],
   )

``reading_routine`` handles microscopes that encode markers in their own way:
``CLSM_SP5`` and ``CLSM_SP8`` for Leica, ``CLSM_BH_SPC130`` for Becker & Hickl.

Mean arrival time and mean lifetime
-----------------------------------

.. code-block:: python

   # mean micro time in seconds; -1 where a pixel has too few photons
   arrival = image.get_mean_micro_time(data, minimum_number_of_photons=10, stack_frames=True)

   # lifetime in nanoseconds from the first moments; 0 where a pixel has too few photons
   irf = tttrlib.TTTR("irf.ptu")
   irf = irf[irf.get_selection_by_channel([0, 2])]          # the same detectors
   lifetime = image.get_mean_lifetime(
       data, minimum_number_of_photons=10, tttr_irf=irf, stack_frames=True)

The arrival time contains the position of the laser pulse; it is good for contrast, not
as a lifetime. The mean lifetime subtracts the response function:
:math:`\tau = M_1(\mathrm{decay}) / M_0(\mathrm{decay}) - M_1(\mathrm{IRF}) / M_0(\mathrm{IRF})`,
where :math:`M_0` is the number of photons and :math:`M_1` the sum of their micro times
:cite:`isenberg_studies_1973`. ``background_fraction`` with ``background`` subtracts a
background pattern first.

.. note::

   ``stack_frames=True`` uses the photons of all frames of a pixel together. That is not
   the average of the frame-wise images: a frame with two photons would count as much as
   a frame with two hundred.

Phasor
------

A phasor puts every pixel at a point :math:`(g, s)`. Single-exponential decays lie on
the half circle, mixtures inside it.

.. code-block:: python

   phasor = image.get_phasor(
       tttr_data=data, tttr_irf=irf, minimum_number_of_photons=30, stack_frames=True)
   g, s = phasor[..., 0], phasor[..., 1]       # -1 where a pixel has too few photons

``frequency=-1`` (the default) takes the repetition rate of the laser from the header.
:doc:`auto_examples/flim/plot_phasor` shows the plot.

What is computed
~~~~~~~~~~~~~~~~

A pixel has :math:`N` photons with the micro-time channels :math:`c_k`, whole numbers
from 0. Its phasor is

.. math::

   g_\mathrm{exp} = \frac{1}{N} \sum_{k=1}^{N} \cos(2\pi f c_k), \qquad
   s_\mathrm{exp} = \frac{1}{N} \sum_{k=1}^{N} \sin(2\pi f c_k) .

This is the first Fourier component of the decay of the pixel: the phasor of Digman et
al. :cite:`DIGMAN2008L14` and the polar plot of Redford and Clegg
:cite:`redford2005polar`, as a sum over the photons instead of an integral over the
decay.

``frequency`` is :math:`f` in cycles per micro-time channel, not in Hz. The default is
the micro-time resolution divided by the macro-time resolution. In a file whose macro
time counts laser pulses this is one cycle per laser period. In the example
:math:`f = 2.0 \cdot 10^{-4}`: one period of 50 ns has 5000 channels of 10 ps. There is
no argument for the harmonic; pass ``frequency=2 * f`` for the second harmonic.

A decay :math:`e^{-t/\tau}` with the lifetime :math:`\tau` (s), recorded over a whole
period, lies on the half circle :math:`(g - \tfrac{1}{2})^2 + s^2 = \tfrac{1}{4}`:

.. math::

   g = \frac{1}{1 + \omega^2 \tau^2}, \qquad
   s = \frac{\omega \tau}{1 + \omega^2 \tau^2}, \qquad
   \omega = \frac{2\pi f}{\text{micro-time resolution}} .

The response function turns and shortens all phasors by the same complex factor,
because the phasor of a convolution is the product of the phasors. With ``tttr_irf``
the phasor :math:`(g_\mathrm{irf}, s_\mathrm{irf})` of all photons of that measurement is
computed with the same sums and divided out:

.. math::

   g + i s = \frac{g_\mathrm{exp} + i s_\mathrm{exp}}{g_\mathrm{irf} + i s_\mathrm{irf}} ,
   \qquad
   g = \frac{g_\mathrm{exp}\, g_\mathrm{irf} + s_\mathrm{exp}\, s_\mathrm{irf}}
            {g_\mathrm{irf}^2 + s_\mathrm{irf}^2}, \quad
   s = \frac{s_\mathrm{exp}\, g_\mathrm{irf} - g_\mathrm{exp}\, s_\mathrm{irf}}
            {g_\mathrm{irf}^2 + s_\mathrm{irf}^2} .

An IRF measurement with fewer than two photons raises ``ValueError``. Without
``tttr_irf`` the result is :math:`(g_\mathrm{exp}, s_\mathrm{exp})`. With
``correct_irf_offset=True`` and no ``tttr_irf`` only the position of the pulse is
divided out: :math:`g_\mathrm{irf} + i s_\mathrm{irf} = e^{2\pi i f c_r}`, where
:math:`c_r` is the first channel in which the decay of all photons reaches half of its
maximum.

.. code-block:: python

   f = data.header.micro_time_resolution / data.header.macro_time_resolution
   line, pixel = np.argwhere(image.intensity.sum(axis=0) > 30)[0]
   photons = []                                # of this pixel in all frames
   for frame in range(image.n_frames):
       photons.extend(image[frame][int(line)][int(pixel)].get_tttr_indices())
   c = data.micro_times[photons].astype(float)
   z = np.exp(2j * np.pi * f * c).mean() / np.exp(2j * np.pi * f * irf.micro_times).mean()
   bool(np.allclose([z.real, z.imag], phasor[0, line, pixel], atol=1e-6))      # True

A pixel gets a phasor when it has more than ``minimum_number_of_photons`` photons: with
30, it needs 31. Every other pixel is :math:`(-1, -1)`, a point that no decay has. The
array is ``float32`` with the shape (frames, lines, pixels, 2). ``stack_frames=True``
gives one frame from the photons of all frames.

``tttrlib.DecayPhasor.compute_phasor(micro_times, frequency=f)`` computes the same
sums for any array of micro times and returns :math:`(g, s)`.

Decays
------

The decay of every pixel, or of a region:

.. code-block:: python

   # (frames, lines, pixels, time channels); large, so coarsen and stack
   decays = image.get_fluorescence_decay(
       tttr_data=data, micro_time_coarsening=16, stack_frames=True)

   # one decay of all pixels in a mask
   mask = np.zeros(image.shape, dtype=np.uint8)
   mask[:, 100:200, 100:200] = 1
   region = image.get_decay_of_pixels(
       tttr_data=data, mask=mask, tac_coarsening=16, stack_frames=True)

Fit the decay of a region with :doc:`fit-guide`. For pixel-wise fits use ``FitNExp.fit_map``
or ``tttrlib.fit_image``, which run over all pixels in C++
(:doc:`auto_examples/flim/plot_mle_lifetime`).

.. warning::

   ``get_fluorescence_decay`` counts in 8 bit. More than 255 photons in one channel of
   one pixel overflow. Use ``get_decay_of_pixels`` for bright pixels and regions.

Image correlation
-----------------

``CLSMImage.compute_ics`` correlates images in space (ICS, RICS); see
:doc:`auto_examples/image_correlation/index`.

Before you trust an image
-------------------------

* The shape is what the microscope was set to. Wrong markers give wrong shapes.
* Edges are straight. A saw-tooth means bidirectional scanning: set
  ``bidirectional_scan`` in ``CLSMSettings``.
* Pixels with few photons are masked, not plotted.
* The mean lifetime of the whole image agrees with the fit of its total decay.

If the image is empty, check ``channels`` first: ``data.get_used_routing_channels()``.

Examples
--------

* :doc:`auto_examples/flim/index`
* :doc:`auto_examples/image_correlation/index`

Functions: :ref:`api_reference_imaging`.
