// Several ngspice headers re-include config.h without a guard. Keep the
// per-model OpenMP staging buffers disabled on every inclusion.
#include_next "ngspice/config.h"
#undef USE_OMP
