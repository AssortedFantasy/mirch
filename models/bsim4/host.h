// Included before each external device translation unit. One device per
// call, with Mirch owning task parallelism and the results channel.
#include "ngspice/ngspice.h"
#define printf(...) fprintf(stderr, __VA_ARGS__)
// The parameter checker falls back to stderr when bsim4.out is unavailable.
#undef fopen
#define fopen(name, mode) ((FILE *)0)
#undef stdout
#define stdout stderr
