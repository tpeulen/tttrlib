// SPDX-License-Identifier: BSD-3-Clause
/*!
 * \file DecayFitInRange.h
 * \brief The model curves of fit23 and fit24 with the signal normalised over a fit range.
 *
 * Internal: the public `modelf` of both classes takes the whole axis. The background is
 * added as it is given, so the caller has to hand over that of the range
 * (`pattern_in_range`).
 */
#ifndef TTTRLIB_DECAYFITINRANGE_H
#define TTTRLIB_DECAYFITINRANGE_H

#include "FitRange.h"

/*! \brief `DecayFit23::modelf` over \p range; zero outside. */
int modelf23_in_range(double *param, double *irf, double *bg, int Nchannels, double dt,
                      double *corrections, double *mfunction, const FitRange &range);

/*! \brief `DecayFit24::modelf` over \p range; zero outside. */
int modelf24_in_range(double *param, double *irf, double *bg, int Nchannels, double dt,
                      double *corrections, double *mfunction, const FitRange &range);

#endif  // TTTRLIB_DECAYFITINRANGE_H
