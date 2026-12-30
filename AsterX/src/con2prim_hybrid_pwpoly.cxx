// The piecewise polytropic hybrid instance of con2prim
#include "con2prim.hxx"

ASTERX_CON2PRIM(eos_1p_piecewise_polytropic,
                eos_3p_hybrid<EOSX::eos_1p_piecewise_polytropic>);
