// SPDX-License-Identifier: MIT
%{
#include "BurstML.h"
%}

%include "BurstML.h"

#ifdef SWIGPYTHON
%extend tttrlib::BurstML {
    %pythoncode %{
    @property
    def num_bursts(self):
        return self.n_bursts()
    %}
}
#endif
