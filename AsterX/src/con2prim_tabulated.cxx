// With CUDA: the tabulated instance of con2prim
#include <AMReX_Config.H>
#ifdef AMREX_USE_CUDA // not __CUDACC__: g++ -M has to see it too
#define CON2PRIM_INSTANCE
#include <con2prim.cxx> // not the copy that Cactus makes in the build folder
template void AsterX::AsterX_Con2Prim_typeEoS<
    EOSX::eos_1p_polytropic, EOSX::eos_3p_tabulated3d>(
    CCTK_ARGUMENTS, EOSX::eos_1p_polytropic *,
    EOSX::eos_3p_tabulated3d *);
#endif
