// Fourth order across refinement boundaries (hofv_refinement()): how CarpetX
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
void set_fill(const char *const group, const char *const type) {
  const int tags = CCTK_GroupTagsTable(group);
  if (tags < 0 || Util_TableSetString(tags, type, "prolongation_type") < 0 ||
      Util_TableSetInt(tags, 5, "prolongation_order") < 0)
    CCTK_VERROR("Cannot set the prolongation tags of %s", group);
}
} // namespace

extern "C" int AsterX_SetHOFVProlongation() {
  if (!AsterX::hofv_refinement())
    return 0;

  // Cell averages: conservative interpolation of degree 4 (ghost error h^5),
  // without a limiter. Precedent: the unlimited conservative fill of
  // McCorquodale & Colella 2011, sec. 3 (degree 3 there). Qcons, psi_E, the
  // stage-0 stiff RHS of E and the stage current are used in the
  // evolved-charge mode only.
  for (const char *const group :
       {"AsterX::cons_vector", "AsterX::dEvec", "AsterX::Qcons",
        "AsterX::psi_E", "AsterX::dEvec_rhs", "AsterX::Jvec_cc"})
    set_fill(group, "ddf");

  // Point values: Lagrange interpolation of order 5, since a conservative
  // operator would read them as averages. Precedent for a high-order fill that
  // is not conservative: the finite-difference AMR code GRChombo interpolates
  // at fourth order from the coarser level (Radia et al. 2022,
  // arXiv:2112.10567, sec. 2.2.2). None found for a finite-volume scheme.
  for (const char *const group :
       {"AsterX::cons_vector_pv", "AsterX::dEvec_pv", "AsterX::Qcons_pv",
        "AsterX::psi_E_pv", "AsterX::dEvec_imp_tmp", "AsterX::dB",
        "AsterX::Evec"})
    set_fill(group, "interpolate");

  // A point value on a coarse cell is not the mean of the finer point values
  // (the mean is a cell average, an h^2 error). These groups are not
  // restricted: the coarse level converts its own restricted averages. Same
  // separation of averages and point values as McCorquodale & Colella 2011.
  // CarpetX must honour restrict="no" during a sync.
  // Evec is synced only at the start, where AsterX_Prim2Con_Initial makes the
  // point values of momentum and tau from it.
  for (const char *const group :
       {"AsterX::cons_vector_pv", "AsterX::dEvec_pv", "AsterX::Qcons_pv",
        "AsterX::psi_E_pv", "AsterX::dEvec_imp_tmp", "AsterX::dB",
        "AsterX::Evec"}) {
    const int tags = CCTK_GroupTagsTable(group);
    if (tags < 0 || Util_TableSetString(tags, "no", "restrict") < 0)
      CCTK_VERROR("Cannot set the restrict tag of %s", group);
  }

  return 0;
}
