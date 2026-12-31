/* Compile as C. This consumer deliberately knows nothing about C++ vectors
 * or Python's ownership and validation rules. */
#include "mirch.h"
#include <assert.h>
#include <math.h>
#include <string.h>

int main(void) {
    assert(mirch_abi_version() == MIRCH_ABI_VERSION);
    const char *names[] = {"dut.c", "dut.r"};
    const char *probes[] = {"high", "charge_in"};
    mirch_session *s = mirch_open("examples/filter.mi", "charge",
                                  2, names, 2, probes, 0, NULL);
    assert(s);
    double x[] = {1e-9, 1e3}, y[] = {11, 12}, jac[] = {21, 22, 23, 24};

    assert(mirch_eval(s, 2, x, 2, y, 3, jac));
    assert(strcmp(mirch_error_code(), "E_ARGUMENT") == 0);
    x[1] = 1e5; /* The requested event never happens. */
    assert(mirch_eval(s, 2, x, 2, y, 4, jac));
    assert(strcmp(mirch_error_code(), "E_MEASURE") == 0);
    assert(y[0] == 11 && y[1] == 12 && jac[0] == 21 && jac[3] == 24);

    mirch_wave *wave = mirch_trace(s, 2, x, 2, probes, NULL, 10000);
    assert(wave && mirch_wave_rows(wave) > 1);
    assert(!mirch_trace_grid(s, 2, x, 2, probes, NULL, 1));
    mirch_wave *grid = mirch_trace_grid(s, 2, x, 2, probes, NULL, 11);
    assert(grid && mirch_wave_rows(grid) == 11);
    assert(strcmp(mirch_wave_status(grid, 1), "no_crossing_in_window") == 0);
    const double *mid = mirch_wave_data(grid) + 3*5;
    assert(mid[0] == 2.5e-6 && fabs(mid[1] + exp(-.025) - 1) < 1e-13);
    assert(fabs(mid[2] + exp(-.025)*1e-5) < 1e-17);
    mirch_wave_free(grid);
    x[1] = 1e3;
    assert(!mirch_eval(s, 2, x, 2, y, 4, jac));
    assert(strcmp(mirch_output_unit(s, 0), "s") == 0);
    assert(strcmp(mirch_parameter_unit(s, 0), "F") == 0);
    assert(fabs(y[0]/1e-6 - log(10.0)) < 1e-4);
    assert(fabs(jac[0]/1e3 - log(10.0)) < .01);
    assert(fabs(jac[1]/1e-9 - log(10.0)) < .01);
    assert(mirch_eval(s, 1, x, 2, y, 4, jac));
    mirch_close(s);
    assert(strcmp(mirch_error_code(), "E_ARGUMENT") == 0);

    assert(strcmp(mirch_wave_unit(wave, 1), "V") == 0);
    assert(strcmp(mirch_wave_status(wave, 1), "no_crossing_in_window") == 0);
    const double *last = mirch_wave_data(wave) + 3*(mirch_wave_rows(wave)-1);
    assert(last[0] == 5e-6 && fabs(last[1] + exp(-.05) - 1) < 1e-6);
    mirch_wave_free(wave);
}
