// Tells R which C++ functions R code in this package may call.
#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern "C" {
SEXP whole_sums_at_ranks(SEXP ranks, SEXP scores);
SEXP whole_count_at_least(SEXP sorted, SEXP observed);

static const R_CallMethodDef call_methods[] = {
    {"whole_sums_at_ranks", reinterpret_cast<DL_FUNC>(&whole_sums_at_ranks), 2},
    {"whole_count_at_least", reinterpret_cast<DL_FUNC>(&whole_count_at_least), 2},
    {NULL, NULL, 0}
};

void R_init_CMRSS(DllInfo* dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
}
