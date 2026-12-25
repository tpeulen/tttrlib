Correlators
===========

The analysis of signals by correlation functions is a common approach to study fluctuations signal time evolutions. 
Fluorescence correlation spectroscopy (FCS), a relatively old technique, originally introduced by Elson, Magde, and 
Webb in the early seventies, correlation functions are computed for fluorescence signals and the obtained 
correlation functions are analyzed to recover kinetic information, e.g. on molecular kinetics or diffusion 
:cite:`elson201340,Elson1974,magde1972`. 

The normalized cross-correlation function of the signal :math:`S_A` and the signal :math:`S_B` that were registered by 
channel :math:`A` and :math:`B`, respectively, is:


.. math::

   G_{AB} (t_{c}) = \frac{\langle S_A(t) S_B (t+t_c) \rangle}{\langle S_A(t) \rangle \langle S_B(t) \rangle}.


Here, :math:`t` is the time and :math:`t_c` is the correlation time (lag time). If :math:`A=B` then :math:`G_{AB}(t_c)` is an autocorrelation
function. If :math:`A \neq B` then :math:`G_{AB}(t_c)` is a cross-correlation function.

Computed auto (FCS) and cross-correlation functions (FCCS) can be analyzed to derive rate 
constants of interest. FCS and FCCS can provide a dynamic pattern or “fingerprint” of a probed specimen. 
FCS can be combined with FRET :cite:`slaughter2004single,torres2007measuring` to cover 
structural fluctuations over a time range of nanoseconds to seconds and study 
conformational dynamics of biomolecules, complex formation, folding and catalysis :cite:`johnson2006calmodulin,price2011fret,price2010detecting,slaughter2004single,slaughter2005single,slaughter2005conformational,gurunathan2010fret,levitus2010relaxation,al2005fluorescence,torres2007measuring`. Practical aspects of FRET-FCS were reviewed in detail in :cite:`felekyan2013analyzing`.

``tttrlib`` implements fast and accurate algorithms for cross-correlation over 
arbitrary time lags for photon timestamps registered in an asynchronous 
photon counting mode. The cross-correlation algorithms are commonly used in physics or 
biophysics for techniques such as fluorescence correlation spectroscopy (FCS) but can be 
used for other analysis.

The algorithms compute cross-correlations over logarithmically spaced lag times that cover
several orders of magnitude for `full correlations <https://aip.scitation.org/doi/10.1063/1.1946088>`__
from picoseconds to seconds. The algorithms are implemented in C++ and are outlined in 
more detail in:

* `Wahl et al., Opt.Express <https://opg.optica.org/oe/fulltext.cfm?uri=oe-11-26-3583&id=78223>`__
* `Felekyan et al., Rev.Sci.Inst.(2005) <https://aip.scitation.org/doi/10.1063/1.1946088>`__
* `Laurence et al., Opt.Lett (2006) <https://opg.optica.org/ol/abstract.cfm?uri=ol-31-6-829>`__


The described algorithms were modified to account for arbitrary (non-integer) weights for 
facilitating the implementation of `lifetime <https://aip.scitation.org/doi/10.1063/1.1863399>`__ or
`filtered correlations <https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cphc.201100897>`__.

Correlation functions can be analyzed by dedicated open tools 
such as `ChiSurf <https://github.com/fluorescence-tools/chisurf/>`__, 
`PyCorrFit <https://github.com/FCS-analysis/PyCorrFit>`__, `PAM <https://github.com/fluorescence-tools/pam>`__,
or generic curve analysis software.
