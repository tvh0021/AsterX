#ifndef ASTERX_HOFV_GHOST_SYNC_HXX
#define ASTERX_HOFV_GHOST_SYNC_HXX

// gpu4 S-ghost: one owner per physical outer ghost point for the S1/S2 solves.
//
// S1 (hofv_ghost_faceB_pv) and S2 (hofv_ghost_conversion = "onesided") compute
// the physical outer ghosts locally, choosing each stencil from the bounds of
// the local array. Where a box seam meets a physical boundary, a physical ghost
// point lies in the valid tangential range of one box and in the outermost
// tangential ghost layer of its neighbour. The two boxes then use different
// stencils, and an ordinary ghost exchange, which sources only valid points,
// never reconciles them. The result depends on the box layout (G4-S-ghost,
// DESIGN 5.1).
//
// exchange_boundary_strip gives each such point one owner: the box whose valid
// region, extended into the physical ghosts on its domain faces, contains the
// point. It copies the owner's value to every other copy, including copies
// across periodic faces. The valid region is not changed.

#include <vector>

namespace AsterX {
namespace HofvGhost {

// True on a single-patch, single-level grid with at least one non-periodic
// direction. Fully periodic grids have no physical outer ghosts.
bool has_boundary_strip();

// Overwrite the physical outer ghosts of the listed grid function groups with
// the owner's values (see above). Requires has_boundary_strip(). Call from a
// global-mode scheduled function.
void exchange_boundary_strip(const std::vector<int> &groups);

} // namespace HofvGhost
} // namespace AsterX

#endif // #ifndef ASTERX_HOFV_GHOST_SYNC_HXX
