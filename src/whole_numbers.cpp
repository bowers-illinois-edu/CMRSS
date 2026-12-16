// Two operations on RIQITE's whole numbers, for the confidence limits in
// completely randomized experiments. CMRSS repeats both at every value of c
// that it tests, which is why they are in C++.
//
// RIQITE stores a set of whole numbers as a matrix of class "whole" with one
// number in each row. Column j holds the digits that multiply (2^32)^(j - 1),
// so the lowest digit comes first. Every digit is below 2^32, and a double
// holds it without rounding. If RIQITE changes this form, this file must
// change too. The R functions that call this file are in R/whole_sums.R.
#define R_NO_REMAP
#include <Rinternals.h>
#include <algorithm>
#include <climits>
#include <cstdint>

static bool is_whole(SEXP x) {
    return TYPEOF(x) == REALSXP && Rf_isMatrix(x) && Rf_inherits(x, "whole") &&
           Rf_nrows(x) >= 1 && Rf_ncols(x) >= 1 && Rf_ncols(x) < INT_MAX;
}

// The sum of the scores in the given rows, as one whole number. A column has
// fewer than 2^31 digits below 2^32, so its total fits in 64 bits with the
// carry from the column before it.
static SEXP sum_rows(SEXP score, const int* rows, int m, SEXP cls) {
    const int n = Rf_nrows(score);
    const int width = Rf_ncols(score);
    const double* digits = REAL(score);
    double* sum = reinterpret_cast<double*>(R_alloc(R_xlen_t(width) + 1, sizeof(double)));
    std::uint64_t carry = 0;
    for (int j = 0; j < width; ++j) {
        const double* column = digits + R_xlen_t(j) * n;
        std::uint64_t total = carry;
        for (int i = 0; i < m; ++i) {
            const double digit = column[rows[i]];
            // Stop if RIQITE's form has changed, because the sum would be wrong.
            if (!(digit >= 0 && digit < 4294967296.0) ||
                digit != static_cast<double>(static_cast<std::uint32_t>(digit))) {
                Rf_error("The scores are not in the form in which RIQITE stores whole numbers.");
            }
            total += static_cast<std::uint32_t>(digit);
        }
        sum[j] = static_cast<double>(static_cast<std::uint32_t>(total));
        carry = total >> 32;
    }
    // The sum can need one more digit than any score has.
    sum[width] = static_cast<double>(carry);
    const int size = width + (carry != 0 ? 1 : 0);
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, 1, size));
    std::copy(sum, sum + size, REAL(result));
    Rf_setAttrib(result, R_ClassSymbol, cls);
    UNPROTECT(1);
    return result;
}

extern "C" SEXP whole_sums_at_ranks(SEXP ranks, SEXP scores) {
    if (TYPEOF(scores) != VECSXP || XLENGTH(scores) < 1) {
        Rf_error("The scores must be a list with at least one set of whole numbers.");
    }
    if (TYPEOF(ranks) != INTSXP && TYPEOF(ranks) != REALSXP) {
        Rf_error("The treated ranks must be numbers.");
    }
    const R_xlen_t count = XLENGTH(scores);
    int n = 0;
    for (R_xlen_t h = 0; h < count; ++h) {
        SEXP score = VECTOR_ELT(scores, h);
        if (!is_whole(score) || (h > 0 && Rf_nrows(score) != n)) {
            Rf_error("All scores must be whole numbers from RIQITE, one for each unit.");
        }
        n = Rf_nrows(score);
    }
    if (XLENGTH(ranks) > n) {
        Rf_error("There are more treated ranks than units.");
    }
    // Check the ranks once, before they are used to read every set of scores.
    const int m = static_cast<int>(XLENGTH(ranks));
    int* rows = reinterpret_cast<int*>(R_alloc(m, sizeof(int)));
    char* seen = R_alloc(n, sizeof(char));
    std::fill(seen, seen + n, 0);
    for (int i = 0; i < m; ++i) {
        // NA_INTEGER is negative, and a comparison with NA_REAL is false.
        const double r = TYPEOF(ranks) == INTSXP ? INTEGER(ranks)[i] : REAL(ranks)[i];
        if (!(r >= 1 && r <= n) || r != static_cast<int>(r)) {
            Rf_error("The treated ranks must be whole numbers from 1 to the number of units.");
        }
        rows[i] = static_cast<int>(r) - 1;
        if (seen[rows[i]]) {
            Rf_error("Two treated units have the same rank.");
        }
        seen[rows[i]] = 1;
    }
    SEXP result = PROTECT(Rf_allocVector(VECSXP, count));
    SEXP cls = PROTECT(Rf_mkString("whole"));
    for (R_xlen_t h = 0; h < count; ++h) {
        SET_VECTOR_ELT(result, h, sum_rows(VECTOR_ELT(scores, h), rows, m, cls));
    }
    UNPROTECT(2);
    return result;
}

// TRUE when the number in one row of sums is smaller than the cutoff. The
// highest digit in which they differ decides. RIQITE can leave out leading
// zeros, so a missing digit is 0.
static bool is_below(const double* sums, int n, int width, int row,
                     const double* cutoff, int cutoff_width) {
    for (int j = std::max(width, cutoff_width) - 1; j >= 0; --j) {
        const double a = j < width ? sums[row + R_xlen_t(j) * n] : 0;
        const double b = j < cutoff_width ? cutoff[j] : 0;
        if (a != b) {
            return a < b;
        }
    }
    return false;
}

// How many of the sorted numbers are at least as large as the observed one.
// Equal numbers count, as the p-value requires.
extern "C" SEXP whole_count_at_least(SEXP sorted, SEXP observed) {
    if (!is_whole(sorted) || !is_whole(observed) || Rf_nrows(observed) != 1) {
        Rf_error("The statistics must be whole numbers from RIQITE, with one observed statistic.");
    }
    const int n = Rf_nrows(sorted);
    const int width = Rf_ncols(sorted);
    const int cutoff_width = Rf_ncols(observed);
    int low = 0;
    int high = n;
    // The first `low` numbers are below the observed one, and the numbers
    // from position `high` on are not.
    while (low < high) {
        const int middle = low + (high - low) / 2;
        if (is_below(REAL(sorted), n, width, middle, REAL(observed), cutoff_width)) {
            low = middle + 1;
        } else {
            high = middle;
        }
    }
    return Rf_ScalarInteger(n - low);
}
