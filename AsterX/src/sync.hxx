#ifndef ASTERX_SYNC_HXX
#define ASTERX_SYNC_HXX

#include <cctk.h>

#include <vector>

// Thin wrappers around the CarpetX driver's level window and its
// restriction / prolongation entry points. They are defined in sync.cxx, the
// one AsterX file that includes CarpetX internals, so other files (in
// particular gauge_register.cxx) can express "every time-aligned level pair"
// without reaching into the driver themselves.
//
// Under subcycling CarpetX calls global functions with active_levels set to
// the window [min_level, max_level) of levels that are at the current time.
// Without subcycling every level is in the window.

namespace AsterX {

// The active window reaches level 0: every level is at the same time.
bool full_cascade();

// Restrict `groups` fine-to-coarse onto every level that has an aligned
// child (a child in the active window), finest pair first, without poisoning
// the restricted region. The driver's restrict tag does not apply: a
// restrict="no" group (IGr) is restricted too.
void RestrictFromAlignedChildren(const cGH *cctkGH,
                                 const std::vector<int> &groups);

// Same-level ghost exchange (plus outer boundary conditions) of `groups` on
// every active level. No prolongation.
void SyncGhostsOnly(const cGH *cctkGH, const std::vector<int> &groups);

// Same-level ghost exchange and outer boundary conditions of `groups`; the validity marks stay.
void ApplyOuterBC(CCTK_ARGUMENTS, const std::vector<int> &groups);

// True if any of `groups` has an outer face with neither a symmetry nor a boundary condition.
bool has_open_faces(const std::vector<int> &groups);

// Same-level ghost exchange and outer boundary conditions of cell-centred groups, all groups of a
// level in one message. With keep_local_edge_E(), also give each ghost beyond the edge of a refined
// level, where several boxes hold it, the value of a box in which it is not in the outermost layer.
// The recovery computes these ghosts in every box, and in the outermost layer its metric is of
// second order, so without this the result depends on the box layout.
void SyncAllGhosts(const std::vector<int> &groups);

// True if AsterX_RestrictFluxes leaves face averages in flux_* and Eflux_*, so that
// the right-hand side takes plain differences.
bool fluxes_are_face_averages();

// True if the edge electric field that AsterX computes in coarse-fine ghosts is
// kept (hofv_refinement() with more than one level), instead of being filled by
// the driver.
bool keep_local_edge_E();

} // namespace AsterX

#endif // #ifndef ASTERX_SYNC_HXX
