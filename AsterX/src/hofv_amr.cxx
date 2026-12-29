// Fourth order across refinement boundaries (resistive_ho()): how CarpetX
// fills and restricts the cell-centred groups. All other runs keep the tags of
// interface.ccl. The tags take precedence over CarpetX::prolongation_type and
// CarpetX::prolongation_order.
//
// The tags are set at CCTK_STARTUP, before CarpetX creates its first level or
// recovers one; CarpetX reads them for every level it creates.

#include <cctk.h>
#include <cctk_Parameters.h>
#include <util_Table.h>

#include "hofv_options.hxx"

namespace {
void set_tags(const char *const group, const char *const tags) {
  if (Util_TableSetFromString(CCTK_GroupTagsTable(group), tags) < 0)
    CCTK_VERROR("Cannot set the tags %s of %s", tags, group);
}
} // namespace

extern "C" int AsterX_SetHOFVProlongation() {
  if (!AsterX::resistive_ho())
    return 0;

  // Cell averages: conservative interpolation of degree 4 (ghost error h^5),
  // without a limiter. Precedent: the unlimited conservative fill of
  // McCorquodale & Colella 2011, sec. 3 (degree 3 there).
  for (const char *const group : {"AsterX::cons_vector", "AsterX::dEvec"})
    set_tags(group, "prolongation_type='ddf' prolongation_order=5");

  // Point values: Lagrange interpolation of order 5, since a conservative
  // operator would read them as averages. Precedent for a high-order fill that
  // is not conservative: the finite-difference AMR code GRChombo interpolates
  // at fourth order from the coarser level (Radia et al. 2022,
  // arXiv:2112.10567, sec. 2.2.2). None found for a finite-volume scheme.
  //
  // They are not restricted: a point value on a coarse cell is not the mean of
  // the finer point values (the mean is a cell average, an h^2 error). The
  // coarse level converts its own restricted averages. Same separation of
  // averages and point values as McCorquodale & Colella 2011.
  // Evec is synced only at the start, where AsterX_Prim2Con_Initial makes the
  // point values of momentum and tau from it.
  for (const char *const group :
       {"AsterX::cons_vector_pv", "AsterX::dEvec_pv", "AsterX::dEvec_imp_tmp",
        "AsterX::dB", "AsterX::Evec"})
    set_tags(group, "prolongation_type='interpolate' prolongation_order=5 restrict='no'");

  return 0;
}
