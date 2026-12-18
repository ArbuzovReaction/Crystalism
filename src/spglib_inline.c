// spglib 2.6.0 declares this C11 inline function in a header. Supply the
// external definition required by GCC/Clang when a call is not inlined.
#include "debug.h"
extern void warning_memory(char const *what);
