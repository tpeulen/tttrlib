.. _faq:

Frequently asked questions
==========================

What does the name mean?
------------------------

**T**\ ime-**t**\ agged **t**\ ime-**r**\ esolved **lib**\ rary. Such an instrument
stores the arrival time of every photon, relative to the start of the measurement and
relative to the laser pulse.

What do I need?
---------------

Python and NumPy. See :doc:`install` for the supported systems. tttrlib also has
packages for R, JavaScript and ImageJ/Fiji (:doc:`languages`).

Which files can it read?
------------------------

PicoQuant, Becker & Hickl, Zeiss, Photon-HDF5 and several others; :doc:`file-formats`
has the list.

Is there test data?
-------------------

Yes, at https://www.peulen.xyz/downloads/tttr-data/. :doc:`getting-started` downloads one
file and works with it. The examples look for the data in the folder that the environment
variable ``TTTRLIB_DATA`` names.

Do I need to program?
---------------------

tttrlib is a library, so yes. `ChiSurf <https://github.com/Fluorescence-Tools/chisurf>`__
is a program with windows and menus that uses it.

My script worked with version 0.26. What changed?
-------------------------------------------------

Names were removed without a transition. :doc:`whats_new/v0.27.0` has a table with the
old and the new ones.

How do I cite it?
-----------------

See :ref:`citing-tttrlib`.

Which license does it have?
---------------------------

The MIT license. You may use tttrlib in commercial programs. See :doc:`license`.
