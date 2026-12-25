#ifndef ASTERX_HOFV_OPTIONS_HXX
#define ASTERX_HOFV_OPTIONS_HXX

// The fourth-order resistive scheme (use_ho_fv = yes with use_resistive = yes) always takes
//   - point values of face B and one-sided conversions in the physical outer ghosts,
//   - the pointwise source density with its cell average,
//   - the fourth-order metric interpolation to cells, faces and edges.
// Every other run, the ideal fourth-order one included, keeps the second-order forms.

#include <cctk.h>
#include <cctk_Parameters.h>

namespace AsterX {

inline bool resistive_ho() {
  DECLARE_CCTK_PARAMETERS;
  return use_ho_fv && use_resistive;
}

// Order of the metric interpolation from vertices. The Lorenz-gauge metric (CalcFstag) and
// AsterX_CheckPrims stay at second order.
inline int metric_order() { return resistive_ho() ? 4 : 2; }

} // namespace AsterX

#endif // ASTERX_HOFV_OPTIONS_HXX
