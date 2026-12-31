/*
 * Standalone unit test suite for niimath's minccalc-style expression engine
 * (src/calc_expr.h / src/calc_expr.c).
 *
 * SPDX-License-Identifier: BSD-2-Clause
 *
 * Build & run (from src/):
 *   cc -std=c99 -O2 -fno-fast-math -ffp-contract=off -I. -Wall -Wextra \
 *      -o calc_selftest ../test/calc_selftest.c calc_expr.o -lm && ./calc_selftest
 *
 * Zero NIfTI or zlib dependencies. Tests exact minccalc grammar/precedence,
 * all unary/3-arg/contextual built-ins, vectors/ranges/comprehensions,
 * control flow, strict IEEE-754 NaN & illegal-op rules, all upstream minccalc
 * bug regressions, multi-output bindings, expfile preprocessing, error paths,
 * and eval_width invariance.
 */

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "calc_expr.h"

static const double TEST_PI = 3.14159265358979323846;

static int g_checks = 0;
static int g_fails = 0;

static double make_inf(double sign) {
	volatile double z = 0.0;
	return sign / z;
}

static int same_double_bits(double a, double b) {
	if (calc_expr_isnan(a) && calc_expr_isnan(b))
		return 1;
	if (calc_expr_isnan(a) || calc_expr_isnan(b))
		return 0;
	return memcmp(&a, &b, sizeof(double)) == 0;
}

static void check_cond(int cond, const char *label, const char *detail) {
	g_checks++;
	if (!cond) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: %s\n", label, detail ? detail : "");
	}
}

static void check_near(double got, double want, double tol, const char *label) {
	g_checks++;
	if (calc_expr_isnan(want)) {
		if (!calc_expr_isnan(got)) {
			g_fails++;
			fprintf(stderr, "FAIL [%s]: expected NaN, got %.17g\n", label, got);
		}
		return;
	}
	if (calc_expr_isnan(got)) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: expected %.17g, got NaN\n", label, want);
		return;
	}
	if (!calc_expr_isfinite(want)) {
		if (got != want) {
			g_fails++;
			fprintf(stderr, "FAIL [%s]: expected %.17g, got %.17g\n", label, want, got);
		}
		return;
	}
	double diff = fabs(got - want);
	double scale = fabs(want) > 1.0 ? fabs(want) : 1.0;
	if (diff > tol * scale) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: expected %.17g, got %.17g (diff %.3e, tol %.3e)\n",
		        label, want, got, diff, tol * scale);
	}
}

static int eval_scalar_1(const char *expr, const double *in_vals, int n_inputs,
                         const calc_eval_opts_t *opts_in, double *out_val, const char *label) {
	char err[CALC_ERR_BUF_SIZE];
	err[0] = '\0';
	calc_eval_opts_t opts;
	if (opts_in) {
		opts = *opts_in;
	} else {
		calc_eval_opts_init(&opts);
	}
	calc_program_t *prog = calc_compile(expr, n_inputs, 1, err, sizeof(err));
	if (!prog) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: compile failed for \"%s\": %s\n", label, expr, err);
		return 0;
	}
	calc_ctx_t *ctx = calc_ctx_create(prog, 1, &opts);
	if (!ctx) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: calc_ctx_create failed\n", label);
		calc_program_free(prog);
		return 0;
	}
	const double *ptrs[16];
	double dummy = 0.0;
	for (int i = 0; i < n_inputs; i++) {
		ptrs[i] = in_vals ? &in_vals[i] : &dummy;
	}
	double res = -123456.789;
	calc_status_t st = calc_eval_chunk(ctx, 1, ptrs, &res, NULL, 0, err, sizeof(err));
	calc_ctx_free(ctx);
	calc_program_free(prog);
	if (st != CALC_OK) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: eval failed (status=%d) for \"%s\": %s\n",
		        label, (int)st, expr, err);
		return 0;
	}
	*out_val = res;
	return 1;
}

static void expect_expr_val(const char *expr, const double *in_vals, int n_inputs,
                            const calc_eval_opts_t *opts, double want, double tol,
                            const char *label) {
	double got = 0.0;
	if (eval_scalar_1(expr, in_vals, n_inputs, opts, &got, label)) {
		check_near(got, want, tol, label);
	}
}

static void expect_chunk(const char *expr, const double *const *inputs, int n_inputs,
                         size_t width, const calc_eval_opts_t *opts_in,
                         const double *want, double tol, const char *label) {
	char err[CALC_ERR_BUF_SIZE];
	err[0] = '\0';
	calc_eval_opts_t opts;
	if (opts_in) {
		opts = *opts_in;
	} else {
		calc_eval_opts_init(&opts);
	}
	calc_program_t *prog = calc_compile(expr, n_inputs, 1, err, sizeof(err));
	if (!prog) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: compile failed: %s\n", label, err);
		return;
	}
	calc_ctx_t *ctx = calc_ctx_create(prog, width, &opts);
	if (!ctx) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: calc_ctx_create failed\n", label);
		calc_program_free(prog);
		return;
	}
	double *out = (double *)malloc(width * sizeof(double));
	if (!out) {
		g_checks++;
		g_fails++;
		calc_ctx_free(ctx);
		calc_program_free(prog);
		return;
	}
	calc_status_t st = calc_eval_chunk(ctx, width, inputs, out, NULL, 0, err, sizeof(err));
	if (st != CALC_OK) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: eval failed (status=%d): %s\n", label, (int)st, err);
	} else {
		for (size_t i = 0; i < width; i++) {
			char sub[192];
			snprintf(sub, sizeof(sub), "%s[lane %zu]", label, i);
			check_near(out[i], want[i], tol, sub);
		}
	}
	free(out);
	calc_ctx_free(ctx);
	calc_program_free(prog);
}

static void expect_compile_fail(const char *expr, int n_inputs, int require_scalar,
                                const char *label) {
	char err[CALC_ERR_BUF_SIZE];
	err[0] = '\0';
	calc_program_t *prog = calc_compile(expr, n_inputs, require_scalar, err, sizeof(err));
	g_checks++;
	if (prog != NULL) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: expected compile error for \"%s\", but succeeded\n",
		        label, expr ? expr : "(NULL)");
		calc_program_free(prog);
		return;
	}
	if (err[0] == '\0') {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: compile failed as expected but errbuf is empty\n", label);
	}
}

static void expect_runtime_fail(const char *expr, const double *const *inputs, int n_inputs,
                                size_t width, const calc_eval_opts_t *opts_in,
                                calc_status_t want_status, const char *label) {
	char err[CALC_ERR_BUF_SIZE];
	err[0] = '\0';
	calc_eval_opts_t opts;
	if (opts_in) {
		opts = *opts_in;
	} else {
		calc_eval_opts_init(&opts);
	}
	calc_program_t *prog = calc_compile(expr, n_inputs, 1, err, sizeof(err));
	if (!prog) {
		g_checks++;
		g_fails++;
		fprintf(stderr, "FAIL [%s]: unexpected compile error: %s\n", label, err);
		return;
	}
	calc_ctx_t *ctx = calc_ctx_create(prog, width, &opts);
	double *out = (double *)malloc(width * sizeof(double));
	if (!ctx || !out) {
		g_checks++;
		g_fails++;
		free(out);
		if (ctx) calc_ctx_free(ctx);
		calc_program_free(prog);
		return;
	}
	calc_status_t st = calc_eval_chunk(ctx, width, inputs, out, NULL, 0, err, sizeof(err));
	g_checks++;
	if (st == CALC_OK) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: expected runtime error for \"%s\", got CALC_OK\n",
		        label, expr);
	} else if (want_status != CALC_OK && st != want_status) {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: expected status %d, got %d (%s)\n",
		        label, (int)want_status, (int)st, err);
	} else if (err[0] == '\0') {
		g_fails++;
		fprintf(stderr, "FAIL [%s]: runtime error left errbuf empty\n", label);
	}
	free(out);
	calc_ctx_free(ctx);
	calc_program_free(prog);
}

/* ------------------------------------------------------------------------- */
/* 1. Helper primitives & default options                                    */
/* ------------------------------------------------------------------------- */
static void test_primitives(void) {
	calc_eval_opts_t opts;
	opts.propagate_nan = 0;
	opts.illegal_value = 99.0;
	opts.debug = 1;
	calc_eval_opts_init(&opts);
	check_cond(opts.propagate_nan == 1, "opts_init propagate_nan", "expected 1");
	check_cond(calc_expr_isnan(opts.illegal_value), "opts_init illegal_value", "expected NaN");
	check_cond(opts.debug == 0, "opts_init debug", "expected 0");

	double nanv = calc_expr_nan();
	double pinf = make_inf(1.0);
	double ninf = make_inf(-1.0);
	check_cond(calc_expr_isnan(nanv), "calc_expr_isnan(nan)", "expected 1");
	check_cond(!calc_expr_isnan(0.0), "calc_expr_isnan(0)", "expected 0");
	check_cond(!calc_expr_isnan(pinf), "calc_expr_isnan(+inf)", "expected 0");
	check_cond(!calc_expr_isnan(ninf), "calc_expr_isnan(-inf)", "expected 0");
	check_cond(calc_expr_isfinite(0.0), "calc_expr_isfinite(0)", "expected 1");
	check_cond(calc_expr_isfinite(-42.5), "calc_expr_isfinite(-42.5)", "expected 1");
	check_cond(!calc_expr_isfinite(nanv), "calc_expr_isfinite(nan)", "expected 0");
	check_cond(!calc_expr_isfinite(pinf), "calc_expr_isfinite(+inf)", "expected 0");
	check_cond(!calc_expr_isfinite(ninf), "calc_expr_isfinite(-inf)", "expected 0");
}

/* ------------------------------------------------------------------------- */
/* 2. Operators & exact 13-level precedence / associativity                  */
/* ------------------------------------------------------------------------- */
static void test_precedence_and_ops(void) {
	double a[3] = {1.2, 3.0, -4.0};

	/* Numeric literals including leading-dot extension and scientific notation */
	expect_expr_val(".5", a, 1, NULL, 0.5, 0.0, "lit .5");
	expect_expr_val("-.5", a, 1, NULL, -0.5, 0.0, "lit -.5");
	expect_expr_val(".25e2", a, 1, NULL, 25.0, 0.0, "lit .25e2");
	expect_expr_val("3.", a, 1, NULL, 3.0, 0.0, "lit 3.");
	expect_expr_val("2.5E-2", a, 1, NULL, 0.025, 1e-15, "lit 2.5E-2");
	expect_expr_val("1.25e+3", a, 1, NULL, 1250.0, 0.0, "lit 1.25e+3");

	/* Unary + extension */
	expect_expr_val("+5", a, 1, NULL, 5.0, 0.0, "unary +5");
	expect_expr_val("+A[0]", a, 1, NULL, 1.2, 1e-15, "unary +A[0]");
	expect_expr_val("1 + +2", a, 1, NULL, 3.0, 0.0, "1 + +2");
	expect_expr_val("2 ^ +3", a, 1, NULL, 8.0, 0.0, "2 ^ +3");

	/* Exact power / unary / prefix function precedence */
	expect_expr_val("2^3^2", a, 1, NULL, 512.0, 0.0, "2^3^2 right-assoc");
	expect_expr_val("-2^2", a, 1, NULL, -4.0, 0.0, "-2^2 == -(2^2)");
	expect_expr_val("(-2)^2", a, 1, NULL, 4.0, 0.0, "(-2)^2 == 4");
	expect_expr_val("2^-3", a, 1, NULL, 0.125, 1e-15, "2^-3 == 0.125");
	expect_expr_val("2^-3^2", a, 1, NULL, pow(2.0, -9.0), 1e-15, "2^-3^2 == 2^(-9)");
	expect_expr_val("x = 1.2; sin x^2", a, 1, NULL, pow(sin(1.2), 2.0), 1e-14, "sin x^2 == (sin x)^2");
	expect_expr_val("x = 1.2; sin(x^2)", a, 1, NULL, sin(1.44), 1e-14, "sin(x^2)");
	expect_expr_val("sin A[0]", a, 1, NULL, sin(1.2), 1e-14, "sin A[0] == sin(A[0])");
	expect_expr_val("sin cos 0", a, 1, NULL, sin(cos(0.0)), 1e-14, "sin cos 0");
	expect_expr_val("-sin 0.5", a, 1, NULL, -sin(0.5), 1e-14, "-sin 0.5");

	/* Arithmetic, comparisons, logical precedence */
	expect_expr_val("1 + 2 * 3", a, 1, NULL, 7.0, 0.0, "1 + 2 * 3");
	expect_expr_val("(1 + 2) * 3", a, 1, NULL, 9.0, 0.0, "(1 + 2) * 3");
	expect_expr_val("10 - 3 - 2", a, 1, NULL, 5.0, 0.0, "left-assoc -");
	expect_expr_val("24 / 6 / 2", a, 1, NULL, 2.0, 0.0, "left-assoc /");
	expect_expr_val("!0", a, 1, NULL, 1.0, 0.0, "!0");
	expect_expr_val("!5", a, 1, NULL, 0.0, 0.0, "!5");
	expect_expr_val("!!3", a, 1, NULL, 1.0, 0.0, "!!3");
	expect_expr_val("1 + 2 == 3", a, 1, NULL, 1.0, 0.0, "+ tighter than ==");
	expect_expr_val("1 + 2 != 4", a, 1, NULL, 1.0, 0.0, "+ tighter than !=");
	expect_expr_val("2 < 3 == 1", a, 1, NULL, 1.0, 0.0, "< tighter than ==");
	expect_expr_val("2 <= 2 && 3 >= 3 && 4 > 3 && 2 < 3", a, 1, NULL, 1.0, 0.0, "rel ops");
	expect_expr_val("0 && 0 || 1", a, 1, NULL, 1.0, 0.0, "&& tighter than ||");
	expect_expr_val("1 || 0 && 0", a, 1, NULL, 1.0, 0.0, "1 || (0 && 0)");
	expect_expr_val("!0 && 1", a, 1, NULL, 1.0, 0.0, "! tighter than &&");

	/* Right-associative ternary ?: and assignment = */
	expect_expr_val("0 ? 1 : 0 ? 2 : 3", a, 1, NULL, 3.0, 0.0, "?: right-assoc 1");
	expect_expr_val("0 ? 1 : 1 ? 2 : 3", a, 1, NULL, 2.0, 0.0, "?: right-assoc 2");
	expect_expr_val("1 ? 10 : 0 ? 20 : 30", a, 1, NULL, 10.0, 0.0, "?: right-assoc 3");
	expect_expr_val("0 || 1 ? 10 : 20", a, 1, NULL, 10.0, 0.0, "|| tighter than ?:");
	expect_expr_val("s0 = s1 = s2 = 0; s0 + s1 + s2", a, 1, NULL, 0.0, 0.0, "s0 = s1 = s2 = 0");
	expect_expr_val("s0 = s1 = s2 = 7; s0 * 100 + s1 * 10 + s2", a, 1, NULL, 777.0, 0.0, "chained =");
	expect_expr_val("x = (y = 3) + 4; x * 10 + y", a, 1, NULL, 73.0, 0.0, "nested =");
	expect_expr_val("x = 0 ? 10 : 20; x", a, 1, NULL, 20.0, 0.0, "?: tighter than =");

	/* ; sequencing, trailing ;, and { exprlist } blocks */
	expect_expr_val("a = 2; b = 3; a + b;", a, 1, NULL, 5.0, 0.0, "trailing semicolon");
	expect_expr_val("x = { a = 4; b = 5; a * b; }; x", a, 1, NULL, 20.0, 0.0, "block expr");
	expect_expr_val("{ a = 1; b = 2 } + { c = 3; c * 10 }", a, 1, NULL, 32.0, 0.0, "sum of blocks");
	expect_expr_val("a = 1; V = { b = 2; [a, b, a + b]; }; sum V", a, 1, NULL, 6.0, 0.0, "vector block");
}

/* ------------------------------------------------------------------------- */
/* 3. All 19 unary prefix functions + clamp + segment                        */
/* ------------------------------------------------------------------------- */
static void test_minccalc_builtins(void) {
	double a[4] = {-3.5, 0.5, 2.0, 9.0};

	/* 11 unary scalar math / NaN functions: WITH and WITHOUT parentheses */
	expect_expr_val("abs(A[0])", a, 4, NULL, 3.5, 1e-14, "abs(x)");
	expect_expr_val("x = A[0]; abs x", a, 4, NULL, 3.5, 1e-14, "abs x");
	expect_expr_val("sqrt(A[3])", a, 4, NULL, 3.0, 1e-14, "sqrt(x)");
	expect_expr_val("sqrt A[3]", a, 4, NULL, 3.0, 1e-14, "sqrt x");
	expect_expr_val("exp(A[2])", a, 4, NULL, exp(2.0), 1e-14, "exp(x)");
	expect_expr_val("exp A[2]", a, 4, NULL, exp(2.0), 1e-14, "exp x");
	expect_expr_val("log(A[2])", a, 4, NULL, log(2.0), 1e-14, "log(x)");
	expect_expr_val("log A[2]", a, 4, NULL, log(2.0), 1e-14, "log x");
	expect_expr_val("sin(A[1])", a, 4, NULL, sin(0.5), 1e-14, "sin(x)");
	expect_expr_val("sin A[1]", a, 4, NULL, sin(0.5), 1e-14, "sin x");
	expect_expr_val("cos(A[1])", a, 4, NULL, cos(0.5), 1e-14, "cos(x)");
	expect_expr_val("cos A[1]", a, 4, NULL, cos(0.5), 1e-14, "cos x");
	expect_expr_val("tan(A[1])", a, 4, NULL, tan(0.5), 1e-14, "tan(x)");
	expect_expr_val("tan A[1]", a, 4, NULL, tan(0.5), 1e-14, "tan x");
	expect_expr_val("asin(A[1])", a, 4, NULL, asin(0.5), 1e-14, "asin(x)");
	expect_expr_val("asin A[1]", a, 4, NULL, asin(0.5), 1e-14, "asin x");
	expect_expr_val("acos(A[1])", a, 4, NULL, acos(0.5), 1e-14, "acos(x)");
	expect_expr_val("acos A[1]", a, 4, NULL, acos(0.5), 1e-14, "acos x");
	expect_expr_val("atan(A[1])", a, 4, NULL, atan(0.5), 1e-14, "atan(x)");
	expect_expr_val("atan A[1]", a, 4, NULL, atan(0.5), 1e-14, "atan x");
	expect_expr_val("isnan(NaN)", a, 4, NULL, 1.0, 0.0, "isnan(NaN)");
	expect_expr_val("isnan NaN", a, 4, NULL, 1.0, 0.0, "isnan NaN");
	expect_expr_val("isnan(A[1])", a, 4, NULL, 0.0, 0.0, "isnan(0.5)");
	expect_expr_val("isnan A[1]", a, 4, NULL, 0.0, 0.0, "isnan 0.5");

	/* 8 unary vector reductions: WITH and WITHOUT parentheses */
	expect_expr_val("len(A)", a, 4, NULL, 4.0, 0.0, "len(A)");
	expect_expr_val("len A", a, 4, NULL, 4.0, 0.0, "len A");
	expect_expr_val("sum(A)", a, 4, NULL, 8.0, 1e-14, "sum(A)");
	expect_expr_val("sum A", a, 4, NULL, 8.0, 1e-14, "sum A");
	expect_expr_val("prod(A)", a, 4, NULL, -31.5, 1e-14, "prod(A)");
	expect_expr_val("prod A", a, 4, NULL, -31.5, 1e-14, "prod A");
	expect_expr_val("avg(A)", a, 4, NULL, 2.0, 1e-14, "avg(A)");
	expect_expr_val("avg A", a, 4, NULL, 2.0, 1e-14, "avg A");
	expect_expr_val("max(A)", a, 4, NULL, 9.0, 0.0, "max(A)");
	expect_expr_val("max A", a, 4, NULL, 9.0, 0.0, "max A");
	expect_expr_val("min(A)", a, 4, NULL, -3.5, 0.0, "min(A)");
	expect_expr_val("min A", a, 4, NULL, -3.5, 0.0, "min A");
	expect_expr_val("imax(A)", a, 4, NULL, 3.0, 0.0, "imax(A)");
	expect_expr_val("imax A", a, 4, NULL, 3.0, 0.0, "imax A");
	expect_expr_val("imin(A)", a, 4, NULL, 0.0, 0.0, "imin(A)");
	expect_expr_val("imin A", a, 4, NULL, 0.0, 0.0, "imin A");

	/* clamp(v, lo, hi) & segment(v, lo, hi) */
	expect_expr_val("clamp(-5, 0, 10)", a, 1, NULL, 0.0, 0.0, "clamp below");
	expect_expr_val("clamp(0, 0, 10)", a, 1, NULL, 0.0, 0.0, "clamp lo");
	expect_expr_val("clamp(4.5, 0, 10)", a, 1, NULL, 4.5, 0.0, "clamp mid");
	expect_expr_val("clamp(10, 0, 10)", a, 1, NULL, 10.0, 0.0, "clamp hi");
	expect_expr_val("clamp(25, 0, 10)", a, 1, NULL, 10.0, 0.0, "clamp above");
	expect_expr_val("clamp(NaN, 0, 10)", a, 1, NULL, calc_expr_nan(), 0.0, "clamp NaN v");
	expect_expr_val("clamp(5, NaN, 10)", a, 1, NULL, calc_expr_nan(), 0.0, "clamp NaN lo");
	expect_expr_val("clamp(5, 0, NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "clamp NaN hi");

	expect_expr_val("segment(-0.1, 0, 10)", a, 1, NULL, 0.0, 0.0, "segment below");
	expect_expr_val("segment(0, 0, 10)", a, 1, NULL, 1.0, 0.0, "segment lo");
	expect_expr_val("segment(5, 0, 10)", a, 1, NULL, 1.0, 0.0, "segment mid");
	expect_expr_val("segment(10, 0, 10)", a, 1, NULL, 1.0, 0.0, "segment hi");
	expect_expr_val("segment(10.1, 0, 10)", a, 1, NULL, 0.0, 0.0, "segment above");
	expect_expr_val("segment(NaN, 0, 10)", a, 1, NULL, calc_expr_nan(), 0.0, "segment NaN v");
	expect_expr_val("segment(5, NaN, 10)", a, 1, NULL, calc_expr_nan(), 0.0, "segment NaN lo");
	expect_expr_val("segment(5, 0, NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "segment NaN hi");
}

/* ------------------------------------------------------------------------- */
/* 4. Contextual paren-only extensions & variable-name preservation          */
/* ------------------------------------------------------------------------- */
static void test_contextual_extensions(void) {
	double a[4] = {2.7, -2.3, make_inf(1.0), make_inf(-1.0)};

	expect_expr_val("floor(2.9)", a, 4, NULL, 2.0, 0.0, "floor(2.9)");
	expect_expr_val("floor(-2.1)", a, 4, NULL, -3.0, 0.0, "floor(-2.1)");
	expect_expr_val("ceil(2.1)", a, 4, NULL, 3.0, 0.0, "ceil(2.1)");
	expect_expr_val("ceil(-2.9)", a, 4, NULL, -2.0, 0.0, "ceil(-2.9)");
	expect_expr_val("round(2.4)", a, 4, NULL, 2.0, 0.0, "round(2.4)");
	expect_expr_val("round(2.6)", a, 4, NULL, 3.0, 0.0, "round(2.6)");
	expect_expr_val("round(-2.6)", a, 4, NULL, -3.0, 0.0, "round(-2.6)");
	expect_expr_val("log10(1000)", a, 4, NULL, 3.0, 1e-14, "log10(1000)");
	expect_expr_val("log10(1)", a, 4, NULL, 0.0, 1e-14, "log10(1)");
	expect_expr_val("atan2(1, 1)", a, 4, NULL, TEST_PI / 4.0, 1e-14, "atan2(1,1)");
	expect_expr_val("atan2(0, -1)", a, 4, NULL, TEST_PI, 1e-14, "atan2(0,-1)");
	expect_expr_val("pow(2, 10)", a, 4, NULL, 1024.0, 0.0, "pow(2,10)");
	expect_expr_val("mod(7.5, 2)", a, 4, NULL, 1.5, 1e-14, "mod(7.5,2)");
	expect_expr_val("mod(-7.5, 2)", a, 4, NULL, -1.5, 1e-14, "mod(-7.5,2)");
	expect_expr_val("isinf(A[2])", a, 4, NULL, 1.0, 0.0, "isinf(+inf)");
	expect_expr_val("isinf(A[3])", a, 4, NULL, 1.0, 0.0, "isinf(-inf)");
	expect_expr_val("isinf(A[0])", a, 4, NULL, 0.0, 0.0, "isinf(finite)");
	expect_expr_val("isinf(NaN)", a, 4, NULL, 0.0, 0.0, "isinf(NaN)");
	expect_expr_val("isfinite(A[0])", a, 4, NULL, 1.0, 0.0, "isfinite(finite)");
	expect_expr_val("isfinite(A[2])", a, 4, NULL, 0.0, 0.0, "isfinite(+inf)");
	expect_expr_val("isfinite(A[3])", a, 4, NULL, 0.0, 0.0, "isfinite(-inf)");
	expect_expr_val("isfinite(NaN)", a, 4, NULL, 0.0, 0.0, "isfinite(NaN)");
	expect_expr_val("sinh(1.0)", a, 4, NULL, sinh(1.0), 1e-14, "sinh(1)");
	expect_expr_val("cosh(1.0)", a, 4, NULL, cosh(1.0), 1e-14, "cosh(1)");
	expect_expr_val("tanh(1.0)", a, 4, NULL, tanh(1.0), 1e-14, "tanh(1)");

	/* Multi-arg min/max alongside single-arg vector min/max */
	expect_expr_val("min(3, 1, 2)", a, 4, NULL, 1.0, 0.0, "min(3,1,2)");
	expect_expr_val("min(10, -4)", a, 4, NULL, -4.0, 0.0, "min(10,-4)");
	expect_expr_val("max(3, 5, 2, 9)", a, 4, NULL, 9.0, 0.0, "max(3,5,2,9)");
	expect_expr_val("max(-5, -1)", a, 4, NULL, -1.0, 0.0, "max(-5,-1)");
	expect_expr_val("min(A[0], A[1]) + max(A[0], A[1])", a, 4, NULL, 0.4, 1e-14, "multi-arg min+max");

	/* NaN propagation in contextual scalar functions */
	expect_expr_val("floor(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "floor(NaN)");
	expect_expr_val("ceil(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "ceil(NaN)");
	expect_expr_val("round(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "round(NaN)");
	expect_expr_val("log10(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "log10(NaN)");
	expect_expr_val("atan2(NaN, 1)", a, 1, NULL, calc_expr_nan(), 0.0, "atan2(NaN,1)");
	expect_expr_val("atan2(1, NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "atan2(1,NaN)");
	expect_expr_val("pow(NaN, 2)", a, 1, NULL, calc_expr_nan(), 0.0, "pow(NaN,2)");
	expect_expr_val("mod(NaN, 2)", a, 1, NULL, calc_expr_nan(), 0.0, "mod(NaN,2)");
	expect_expr_val("sinh(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "sinh(NaN)");
	expect_expr_val("cosh(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "cosh(NaN)");
	expect_expr_val("tanh(NaN)", a, 1, NULL, calc_expr_nan(), 0.0, "tanh(NaN)");

	/* CRITICAL: all 12 contextual names MUST remain valid scalar variable names */
	expect_expr_val("floor = 3; round = 2; floor + round", a, 1, NULL, 5.0, 0.0,
	                "floor/round as vars");
	expect_expr_val("ceil = 1; log10 = 2; atan2 = 3; pow = 4; mod = 5; "
	                "isinf = 6; isfinite = 7; sinh = 8; cosh = 9; tanh = 10; "
	                "ceil + log10 + atan2 + pow + mod + isinf + isfinite + sinh + cosh + tanh",
	                a, 1, NULL, 55.0, 0.0, "all contextual names as vars");
	expect_expr_val("floor = 2.7; floor(floor)", a, 1, NULL, 2.0, 0.0,
	                "floor as both func and var");
}

/* ------------------------------------------------------------------------- */
/* 5. Vectors, ranges, comprehensions, reductions, indexing                  */
/* ------------------------------------------------------------------------- */
static void test_vectors_and_ranges(void) {
	double a[4] = {10.0, 20.0, 30.0, 40.0};

	/* Extensional vector literal */
	expect_expr_val("V = [5, 9, 9, 2]; imax(V) * 10 + imin(V)", a, 1, NULL, 13.0, 0.0,
	                "imax/imin ties keep lowest index");
	expect_expr_val("V = [5, 2, 2, 9]; imin(V) * 10 + imax(V)", a, 1, NULL, 13.0, 0.0,
	                "imin tie keeps lowest index");

	/* All 4 range forms + rounding + negative + empty */
	expect_expr_val("len([0:3]) * 100 + sum([0:3])", a, 1, NULL, 406.0, 0.0, "[0:3]");
	expect_expr_val("len([0:3)) * 100 + sum([0:3))", a, 1, NULL, 303.0, 0.0, "[0:3)");
	expect_expr_val("len((0:3]) * 100 + sum((0:3])", a, 1, NULL, 306.0, 0.0, "(0:3]");
	expect_expr_val("len((0:3)) * 100 + sum((0:3))", a, 1, NULL, 203.0, 0.0, "(0:3)");
	expect_expr_val("len([-2:1]) * 100 + sum([-2:1])", a, 1, NULL, 398.0, 0.0, "[-2:1]");
	expect_expr_val("len([0.4:2.6]) * 100 + sum([0.4:2.6])", a, 1, NULL, 406.0, 0.0,
	                "range rounding [0.4:2.6]");
	expect_expr_val("len([0.6:2.4]) * 100 + sum([0.6:2.4])", a, 1, NULL, 203.0, 0.0,
	                "range rounding [0.6:2.4]");
	expect_expr_val("len([0:0))", a, 1, NULL, 0.0, 0.0, "empty [0:0)");
	expect_expr_val("len((0:1))", a, 1, NULL, 0.0, 0.0, "empty (0:1)");
	expect_expr_val("len([5:2])", a, 1, NULL, 0.0, 0.0, "empty [5:2]");

	/* Upstream issue #18 regression: range bounds must not mutate symbol values */
	expect_expr_val("m = 0; n = len(A); for { i in (m:n) } { 1; }; m * 100 + n",
	                a, 4, NULL, 4.0, 0.0, "range bounds do not mutate m/n");

	/* Comprehensions */
	expect_expr_val("V = { i in [1:3] | 4 - i }; V[0] * 100 + V[1] * 10 + V[2]",
	                a, 1, NULL, 321.0, 0.0, "comprehension {i in [1:3] | 4 - i}");
	expect_expr_val("W = [0.1, 0.2, 0.3, 0.4]; sum { i in [0:len(A)) | W[i] * A[i] }",
	                a, 4, NULL, 30.0, 1e-13, "weighted sum comprehension");
	expect_expr_val("sum { i in [0:len(A)) | A[i] > 15 }", a, 4, NULL, 3.0, 0.0,
	                "count matches comprehension");
	expect_expr_val("len { i in [0:0) | i * 2 }", a, 1, NULL, 0.0, 0.0, "empty comprehension");
	expect_expr_val("sum { i in { j in [1:3] | j * 2 } | i + 1 }", a, 1, NULL, 15.0, 0.0,
	                "nested comprehension");

	/* Indexing & floor(s + 0.5) rounding */
	expect_expr_val("[10, 20, 30][0.49]", a, 1, NULL, 10.0, 0.0, "index round 0.49 -> 0");
	expect_expr_val("[10, 20, 30][0.5]", a, 1, NULL, 20.0, 0.0, "index round 0.5 -> 1");
	expect_expr_val("[10, 20, 30][1.6]", a, 1, NULL, 30.0, 0.0, "index round 1.6 -> 2");

	/* Voxel-varying index across chunk */
	double c0[4] = {100.0, 101.0, 102.0, 103.0};
	double c1[4] = {200.0, 201.0, 202.0, 203.0};
	double c2[4] = {300.0, 301.0, 302.0, 303.0};
	double idx[4] = {0.0, 2.0, 1.0, 2.0};
	const double *in4[4] = {c0, c1, c2, idx};
	double want_idx[4] = {100.0, 301.0, 202.0, 303.0};
	expect_chunk("A[A[3]]", in4, 4, 4, NULL, want_idx, 0.0, "voxel-varying index");

	/* Out-of-bounds & NaN index runtime errors */
	const double *one[1] = {c0};
	expect_runtime_fail("A[-1]", one, 1, 1, NULL, CALC_ERR_BOUNDS, "index -1 OOB");
	expect_runtime_fail("A[1]", one, 1, 1, NULL, CALC_ERR_BOUNDS, "index == len OOB");
	expect_runtime_fail("[1, 2][-0.6]", one, 1, 1, NULL, CALC_ERR_BOUNDS, "index -0.6 OOB");
	expect_runtime_fail("[1, 2][NaN]", one, 1, 1, NULL, CALC_OK, "index NaN error");
	expect_runtime_fail("[0:0)[0]", one, 1, 1, NULL, CALC_ERR_BOUNDS, "empty range index OOB");
}

/* ------------------------------------------------------------------------- */
/* 6. Control flow & upstream bug #1 and #4 regressions                      */
/* ------------------------------------------------------------------------- */
static void test_control_flow(void) {
	/* if without else, if-else, dangling else */
	double f0[4] = {0.0, 0.0, 1.0, 1.0};
	double f1[4] = {0.0, 1.0, 0.0, 1.0};
	const double *in2[2] = {f0, f1};

	double w_noelse[4] = {0.0, 0.0, 5.0, 5.0};
	expect_chunk("if (A[0]) 5", in2, 2, 4, NULL, w_noelse, 0.0, "if without else");

	double w_dangling[4] = {0.0, 0.0, 2.0, 1.0};
	expect_chunk("if (A[0]) if (A[1]) 1 else 2", in2, 2, 4, NULL, w_dangling, 0.0, "dangling else");

	/* Vector if-else and vector if without else */
	double w_vec_if[4] = {30.0, 30.0, 3.0, 3.0};
	expect_chunk("V = if (A[0] > 0) [1, 2] else [10, 20]; V[0] + V[1]",
	             in2, 2, 4, NULL, w_vec_if, 0.0, "vector if-else");
	double w_vec_noelse[4] = {0.0, 0.0, 11.0, 11.0};
	expect_chunk("V = if (A[0] > 0) [5, 6]; V[0] + V[1]",
	             in2, 2, 4, NULL, w_vec_noelse, 0.0, "vector if without else");

	/* UPSTREAM BUG #1 REGRESSION: nested if-else mask must intersect outer mask */
	double w_bug1[4] = {99.0, 99.0, 2.0, 1.0};
	expect_chunk("x = 99; if (A[0] > 0) { if (A[1] > 0) { x = 1; } else { x = 2; }; }; x",
	             in2, 2, 4, NULL, w_bug1, 0.0, "nested if-else mask regression");

	/* 3-level nested if-else with outer else */
	double c0[8] = {0, 0, 0, 0, 1, 1, 1, 1};
	double c1[8] = {0, 0, 1, 1, 0, 0, 1, 1};
	double c2[8] = {0, 1, 0, 1, 0, 1, 0, 1};
	const double *in3[3] = {c0, c1, c2};
	double w_nest3[8] = {-1, -1, -2, -2, 10, 11, 20, 21};
	expect_chunk("r = 0; "
	             "if (A[0]) { "
	             "  if (A[1]) { if (A[2]) r = 21 else r = 20 } "
	             "  else { if (A[2]) r = 11 else r = 10 } "
	             "} else { "
	             "  if (A[1]) r = -2 else r = -1 "
	             "}; r",
	             in3, 3, 8, NULL, w_nest3, 0.0, "3-level nested if-else");

	/* Vector assignment inside nested if-else (must not corrupt outer-inactive lanes) */
	double w_vec_bug1[4] = {100.0, 100.0, 20.0, 10.0};
	expect_chunk("V = [50, 50]; if (A[0] > 0) { if (A[1] > 0) V = [5, 5] else V = [10, 10] }; V[0] + V[1]",
	             in2, 2, 4, NULL, w_vec_bug1, 0.0, "nested vector if-else mask");

	/* UPSTREAM BUG #4 REGRESSION: gen_range when lane 0 is inactive inside if */
	double g0[4] = {0.0, 1.0, 1.0, 0.0};
	double g1[4] = {calc_expr_nan(), 2.0, 5.0, 999.0};
	const double *ing[2] = {g0, g1};
	double w_bug4a[4] = {0.0, 10.0, 10.0, 0.0};
	expect_chunk("r = 0; if (A[0] > 0) { r = sum([1:4]); }; r",
	             ing, 2, 4, NULL, w_bug4a, 0.0, "gen_range lane 0 inactive const");
	double w_bug4b[4] = {0.0, 9.0, 18.0, 0.0};
	expect_chunk("r = 0; if (A[0] > 0) { r = sum([A[1]:A[1] + 2]); }; r",
	             ing, 2, 4, NULL, w_bug4b, 0.0, "gen_range lane 0 inactive dynamic");

	/* for loops returning len(V), both brace and non-brace bodies */
	double a[1] = {0.0};
	expect_expr_val("s = 0; n = for { i in [1:4] } s = s + i; n * 100 + s",
	                a, 1, NULL, 410.0, 0.0, "for loop return len(V)");
	expect_expr_val("s = 0; s2 = 0; n = for { i in [1:4] } { s = s + i; s2 = s2 + i * i; }; "
	                "n * 1000 + s * 100 + s2",
	                a, 1, NULL, 5030.0, 0.0, "for loop block body");
	expect_expr_val("s = 7; n = for { i in [0:0) } { s = 99; }; n * 100 + s",
	                a, 1, NULL, 7.0, 0.0, "for loop empty range");

	/* let (sequential let*, scalar & vector bindings) */
	expect_expr_val("let a = 5 in a * 3", a, 1, NULL, 15.0, 0.0, "let single");
	expect_expr_val("let a = 2, b = a + 3, c = a * b in c", a, 1, NULL, 10.0, 0.0, "let sequential");
	expect_expr_val("let V = [2, 4, 6], m = avg(V) in sum { i in [0:len(V)) | (V[i] - m)^2 }",
	                a, 1, NULL, 8.0, 1e-13, "let vector + scalar");
	expect_expr_val("sum(let x = 3 in [x, x * 2, x * 3])", a, 1, NULL, 18.0, 0.0,
	                "let returning vector");
}

/* ------------------------------------------------------------------------- */
/* 7. Strict IEEE-754 NaN & illegal-operation semantics                      */
/* ------------------------------------------------------------------------- */
static void test_nan_and_illegal_ops(void) {
	double a[2] = {0.0, 0.0};
	double nanv = calc_expr_nan();

	/* Test NaN propagation even when illegal_value is non-NaN (-42.5):
	 * NaN operand propagation MUST still yield NaN, not illegal_value! */
	calc_eval_opts_t opts_custom;
	calc_eval_opts_init(&opts_custom);
	opts_custom.illegal_value = -42.5;

	expect_expr_val("NaN + 1", a, 1, &opts_custom, nanv, 0.0, "NaN + 1");
	expect_expr_val("1 - NaN", a, 1, &opts_custom, nanv, 0.0, "1 - NaN");
	expect_expr_val("NaN * 0", a, 1, &opts_custom, nanv, 0.0, "NaN * 0 (strict-FP)");
	expect_expr_val("0 / NaN", a, 1, &opts_custom, nanv, 0.0, "0 / NaN");
	expect_expr_val("NaN ^ 0", a, 1, &opts_custom, nanv, 0.0, "NaN ^ 0");
	expect_expr_val("-NaN", a, 1, &opts_custom, nanv, 0.0, "-NaN");
	expect_expr_val("+NaN", a, 1, &opts_custom, nanv, 0.0, "+NaN");
	expect_expr_val("NaN != NaN", a, 1, &opts_custom, nanv, 0.0, "NaN != NaN is NaN");
	expect_expr_val("NaN == NaN", a, 1, &opts_custom, nanv, 0.0, "NaN == NaN is NaN");
	expect_expr_val("NaN < 1", a, 1, &opts_custom, nanv, 0.0, "NaN < 1 is NaN");
	expect_expr_val("NaN <= 1", a, 1, &opts_custom, nanv, 0.0, "NaN <= 1 is NaN");
	expect_expr_val("NaN > 1", a, 1, &opts_custom, nanv, 0.0, "NaN > 1 is NaN");
	expect_expr_val("NaN >= 1", a, 1, &opts_custom, nanv, 0.0, "NaN >= 1 is NaN");
	expect_expr_val("0 && NaN", a, 1, &opts_custom, nanv, 0.0, "0 && NaN is NaN");
	expect_expr_val("NaN && 0", a, 1, &opts_custom, nanv, 0.0, "NaN && 0 is NaN");
	expect_expr_val("1 || NaN", a, 1, &opts_custom, nanv, 0.0, "1 || NaN is NaN");
	expect_expr_val("NaN || 1", a, 1, &opts_custom, nanv, 0.0, "NaN || 1 is NaN");
	expect_expr_val("!NaN", a, 1, &opts_custom, nanv, 0.0, "!NaN is NaN");
	expect_expr_val("isnan(NaN)", a, 1, &opts_custom, 1.0, 0.0, "isnan(NaN) == 1");
	expect_expr_val("isnan(0)", a, 1, &opts_custom, 0.0, 0.0, "isnan(0) == 0");

	/* Eager && and || evaluation: RHS 1/0 produces NaN under -nan so entire op yields NaN */
	expect_expr_val("A[1] != 0 && A[0] / A[1] > 1", a, 2, NULL, nanv, 0.0, "eager && eval");
	expect_expr_val("A[1] == 0 || A[0] / A[1] > 1", a, 2, NULL, nanv, 0.0, "eager || eval");

	/* if / ?: with NaN condition: runs neither branch, yields opts.illegal_value */
	double cond_vals[3] = {nanv, 1.0, 0.0};
	const double *in_cond[1] = {cond_vals};
	calc_eval_opts_t modes[3];
	calc_eval_opts_init(&modes[0]);
	calc_eval_opts_init(&modes[1]);
	modes[1].illegal_value = 0.0;
	calc_eval_opts_init(&modes[2]);
	modes[2].illegal_value = -42.5;
	const char *mode_names[3] = {"-nan", "-zero", "-illegal_value"};

	for (int m = 0; m < 3; m++) {
		double want_if[3] = {modes[m].illegal_value, 10.0, 20.0};
		char lbl[128];
		snprintf(lbl, sizeof(lbl), "if NaN cond (%s)", mode_names[m]);
		expect_chunk("if (A[0]) 10 else 20", in_cond, 1, 3, &modes[m], want_if, 0.0, lbl);
		snprintf(lbl, sizeof(lbl), "?: NaN cond (%s)", mode_names[m]);
		expect_chunk("A[0] ? 10 : 20", in_cond, 1, 3, &modes[m], want_if, 0.0, lbl);

		/* Verify side-effects inside neither branch execute on NaN cond lane */
		double want_side[3] = {7.0, 1.0, 2.0};
		snprintf(lbl, sizeof(lbl), "if NaN cond no side-effect (%s)", mode_names[m]);
		expect_chunk("x = 7; if (A[0]) { x = 1; } else { x = 2; }; x",
		             in_cond, 1, 3, &modes[m], want_side, 0.0, lbl);
	}

	/* All illegal operations under -nan, -zero, and -illegal_value -42.5 */
	static const char *const illegal_exprs[] = {
		"1 / 0",
		"0 / 0",
		"sqrt(-1)",
		"log(0)",
		"log(-2)",
		"log10(0)",
		"log10(-3)",
		"asin(2)",
		"acos(-2)",
		"(-1)^0.5",
		"0^-1",
		"pow(-1, 0.5)",
		"pow(0, -1)",
		"mod(1, 0)"
	};
	for (int m = 0; m < 3; m++) {
		for (size_t e = 0; e < sizeof(illegal_exprs) / sizeof(illegal_exprs[0]); e++) {
			char lbl[128];
			snprintf(lbl, sizeof(lbl), "%s (%s)", illegal_exprs[e], mode_names[m]);
			expect_expr_val(illegal_exprs[e], a, 1, &modes[m],
			                modes[m].illegal_value, 0.0, lbl);
		}
	}

	/* Boundary legal values that must NOT be misclassified as illegal */
	expect_expr_val("sqrt(0)", a, 1, &opts_custom, 0.0, 0.0, "sqrt(0) legal");
	expect_expr_val("log(1)", a, 1, &opts_custom, 0.0, 0.0, "log(1) legal");
	expect_expr_val("asin(1)", a, 1, &opts_custom, TEST_PI / 2.0, 1e-14, "asin(1) legal");
	expect_expr_val("asin(-1)", a, 1, &opts_custom, -TEST_PI / 2.0, 1e-14, "asin(-1) legal");
	expect_expr_val("acos(1)", a, 1, &opts_custom, 0.0, 1e-14, "acos(1) legal");
	expect_expr_val("acos(-1)", a, 1, &opts_custom, TEST_PI, 1e-14, "acos(-1) legal");
	expect_expr_val("(-2)^3", a, 1, &opts_custom, -8.0, 0.0, "(-2)^3 legal");
	expect_expr_val("0^0", a, 1, &opts_custom, 1.0, 0.0, "0^0 legal");
}

/* ------------------------------------------------------------------------- */
/* 8. -propagate_nan vs -ignore_nan & upstream bug #2 / #3 regressions       */
/* ------------------------------------------------------------------------- */
static void test_reductions_and_nan_modes(void) {
	double a[1] = {0.0};
	double nanv = calc_expr_nan();

	calc_eval_opts_t prop_nan, prop_custom, ign_nan, ign_zero, ign_custom;
	calc_eval_opts_init(&prop_nan);
	calc_eval_opts_init(&prop_custom);
	prop_custom.illegal_value = -99.0;
	calc_eval_opts_init(&ign_nan);
	ign_nan.propagate_nan = 0;
	calc_eval_opts_init(&ign_zero);
	ign_zero.propagate_nan = 0;
	ign_zero.illegal_value = 0.0;
	calc_eval_opts_init(&ign_custom);
	ign_custom.propagate_nan = 0;
	ign_custom.illegal_value = -42.5;

	/* -propagate_nan (default) */
	expect_expr_val("sum([1, NaN, 3])", a, 1, &prop_nan, nanv, 0.0, "prop sum NaN");
	expect_expr_val("prod([2, NaN, 5])", a, 1, &prop_nan, nanv, 0.0, "prop prod NaN");
	expect_expr_val("avg([1, NaN, 3])", a, 1, &prop_nan, nanv, 0.0, "prop avg NaN");
	expect_expr_val("sum([1, NaN, 3])", a, 1, &prop_custom, -99.0, 0.0, "prop sum custom");
	expect_expr_val("prod([2, NaN, 5])", a, 1, &prop_custom, -99.0, 0.0, "prop prod custom");
	expect_expr_val("avg([1, NaN, 3])", a, 1, &prop_custom, -99.0, 0.0, "prop avg custom no div");

	/* UPSTREAM BUG #2 REGRESSION: -ignore_nan divides avg by VALID count (2.0, NOT 4/3!) */
	expect_expr_val("sum([1, NaN, 3])", a, 1, &ign_nan, 4.0, 0.0, "ign sum");
	expect_expr_val("prod([2, NaN, 5])", a, 1, &ign_nan, 10.0, 0.0, "ign prod");
	expect_expr_val("avg([1, NaN, 3])", a, 1, &ign_nan, 2.0, 1e-14, "ign avg == 2.0 (bug #2)");

	/* All-NaN and empty vector reductions under -nan, -zero, -illegal_value */
	expect_expr_val("sum([NaN, NaN])", a, 1, &ign_nan, nanv, 0.0, "all-NaN sum -nan");
	expect_expr_val("prod([NaN, NaN])", a, 1, &ign_nan, nanv, 0.0, "all-NaN prod -nan");
	expect_expr_val("avg([NaN, NaN])", a, 1, &ign_nan, nanv, 0.0, "all-NaN avg -nan");
	expect_expr_val("sum([NaN, NaN])", a, 1, &ign_zero, 0.0, 0.0, "all-NaN sum -zero");
	expect_expr_val("prod([NaN, NaN])", a, 1, &ign_zero, 0.0, 0.0, "all-NaN prod -zero");
	expect_expr_val("avg([NaN, NaN])", a, 1, &ign_zero, 0.0, 0.0, "all-NaN avg -zero (bug #2)");
	expect_expr_val("avg([NaN, NaN])", a, 1, &ign_custom, -42.5, 0.0, "all-NaN avg custom (bug #2)");
	expect_expr_val("sum([0:0))", a, 1, &ign_zero, 0.0, 0.0, "empty sum -zero");
	expect_expr_val("prod([0:0))", a, 1, &ign_zero, 0.0, 0.0, "empty prod -zero");
	expect_expr_val("avg([0:0))", a, 1, &ign_zero, 0.0, 0.0, "empty avg -zero (bug #2)");
	expect_expr_val("avg([0:0))", a, 1, &ign_custom, -42.5, 0.0, "empty avg custom (bug #2)");
	expect_expr_val("avg([0:0))", a, 1, &prop_nan, nanv, 0.0, "empty avg -nan");

	/* max/min/imax/imin skip NaN regardless of propagate_nan */
	expect_expr_val("max([1, NaN, 5, NaN, 2])", a, 1, &prop_nan, 5.0, 0.0, "max skips NaN");
	expect_expr_val("min([1, NaN, 5, NaN, 2])", a, 1, &prop_nan, 1.0, 0.0, "min skips NaN");
	expect_expr_val("imax([1, NaN, 5, NaN, 2])", a, 1, &prop_nan, 2.0, 0.0, "imax skips NaN");
	expect_expr_val("imin([1, NaN, 5, NaN, 2])", a, 1, &prop_nan, 0.0, 0.0, "imin skips NaN");

	/* UPSTREAM BUG #3 REGRESSION: empty/all-NaN max/min/imax/imin return deterministic NaN */
	expect_expr_val("max([NaN, NaN])", a, 1, &prop_nan, nanv, 0.0, "all-NaN max");
	expect_expr_val("min([NaN, NaN])", a, 1, &prop_nan, nanv, 0.0, "all-NaN min");
	expect_expr_val("imax([NaN, NaN])", a, 1, &prop_nan, nanv, 0.0, "all-NaN imax (bug #3)");
	expect_expr_val("imin([NaN, NaN])", a, 1, &prop_nan, nanv, 0.0, "all-NaN imin (bug #3)");
	expect_expr_val("max([0:0))", a, 1, &prop_nan, nanv, 0.0, "empty max");
	expect_expr_val("min([0:0))", a, 1, &prop_nan, nanv, 0.0, "empty min");
	expect_expr_val("imax([0:0))", a, 1, &prop_nan, nanv, 0.0, "empty imax (bug #3)");
	expect_expr_val("imin([0:0))", a, 1, &prop_nan, nanv, 0.0, "empty imin (bug #3)");
}

/* ------------------------------------------------------------------------- */
/* 9. Multi-output (-outfile), symbol lookup, dump, and real-world SD script */
/* ------------------------------------------------------------------------- */
static void test_multi_output_and_symbols(void) {
	static const char *sd_script =
		"W = [1, 1, 1, 1];\n"
		"s0 = s1 = s2 = 0;\n"
		"for { i in [0:len(A)) } {\n"
		"   v = A[i] * W[i];\n"
		"   if (!isnan(v)) {\n"
		"      s0 = s0 + 1;\n"
		"      s1 = s1 + v;\n"
		"      s2 = s2 + v * v;\n"
		"   };\n"
		"};\n"
		"stdev = (s0 > 1) ? sqrt((s2 - s1 * s1 / s0) / (s0 - 1)) : (s0 > 0) ? 0 : NaN;\n"
		"mean  = (s0 > 0) ? s1 / s0 : NaN;\n";

	char err[CALC_ERR_BUF_SIZE];
	err[0] = '\0';
	calc_program_t *prog = calc_compile(sd_script, 4, 1, err, sizeof(err));
	check_cond(prog != NULL, "sd_script compile", err);
	if (!prog) return;

	check_cond(calc_program_is_scalar(prog) == 1, "sd_script is_scalar", "expected 1");

	/* AST dump sanity check */
	char *dump = calc_program_dump(prog);
	check_cond(dump != NULL && dump[0] != '\0', "calc_program_dump", "expected non-empty dump");
	free(dump);

	/* Symbol lookup return codes: >=0 assigned scalar, -1 missing, -2 vector */
	int slot_mean = calc_program_find_output_symbol(prog, "mean");
	int slot_sd = calc_program_find_output_symbol(prog, "stdev");
	int slot_miss = calc_program_find_output_symbol(prog, "nonexistent");
	int slot_vec_a = calc_program_find_output_symbol(prog, "A");
	int slot_vec_w = calc_program_find_output_symbol(prog, "W");
	check_cond(slot_mean >= 0, "find_output_symbol(mean)", "expected >= 0");
	check_cond(slot_sd >= 0 && slot_sd != slot_mean, "find_output_symbol(stdev)", "expected >= 0 distinct");
	check_cond(slot_miss == -1, "find_output_symbol(nonexistent)", "expected -1");
	check_cond(slot_vec_a == -2, "find_output_symbol(A)", "expected -2");
	check_cond(slot_vec_w == -2, "find_output_symbol(W)", "expected -2");

	/* Evaluate 5 voxels with varied NaN counts */
	double nanv = calc_expr_nan();
	double in0[5] = {1.0, 2.0, nanv, nanv, 10.0};
	double in1[5] = {1.0, nanv, 5.0, nanv, 10.0};
	double in2[5] = {2.0, 4.0, nanv, nanv, 10.0};
	double in3[5] = {4.0, nanv, nanv, nanv, 10.0};
	const double *in_ptrs[4] = {in0, in1, in2, in3};

	double out_mean[5], out_sd[5], out_primary[5];
	calc_out_binding_t bindings[2];
	bindings[0].sym_slot = slot_mean;
	bindings[0].dst = out_mean;
	bindings[1].sym_slot = slot_sd;
	bindings[1].dst = out_sd;

	calc_eval_opts_t opts;
	calc_eval_opts_init(&opts);
	calc_ctx_t *ctx = calc_ctx_create(prog, 5, &opts);
	check_cond(ctx != NULL, "sd_script ctx", "create failed");
	if (ctx) {
		/* First with primary_out == NULL */
		calc_status_t st = calc_eval_chunk(ctx, 5, in_ptrs, NULL, bindings, 2, err, sizeof(err));
		check_cond(st == CALC_OK, "sd_script eval (primary_out=NULL)", err);
		double want_mean[5] = {2.0, 3.0, 5.0, nanv, 10.0};
		double want_sd[5] = {sqrt(2.0), sqrt(2.0), 0.0, nanv, 0.0};
		for (int i = 0; i < 5; i++) {
			char l1[64], l2[64];
			snprintf(l1, sizeof(l1), "sd_script mean[%d]", i);
			snprintf(l2, sizeof(l2), "sd_script stdev[%d]", i);
			check_near(out_mean[i], want_mean[i], 1e-13, l1);
			check_near(out_sd[i], want_sd[i], 1e-13, l2);
		}
		/* Again with primary_out != NULL (primary equals last expr = mean) */
		st = calc_eval_chunk(ctx, 5, in_ptrs, out_primary, bindings, 2, err, sizeof(err));
		check_cond(st == CALC_OK, "sd_script eval (primary_out!=NULL)", err);
		for (int i = 0; i < 5; i++) {
			char l[64];
			snprintf(l, sizeof(l), "sd_script primary[%d]", i);
			check_near(out_primary[i], want_mean[i], 1e-13, l);
		}
		calc_ctx_free(ctx);
	}
	calc_program_free(prog);

	/* Conditionally-assigned -outfile symbol resets to NaN on inactive lanes across chunks */
	calc_program_t *cprog = calc_compile("if (A[0] > 0) { hit = A[0] * 10; }; 0", 1, 1, err, sizeof(err));
	check_cond(cprog != NULL, "cond_out compile", err);
	if (cprog) {
		int slot_hit = calc_program_find_output_symbol(cprog, "hit");
		check_cond(slot_hit >= 0, "cond_out slot", "expected >= 0");
		calc_ctx_t *cctx = calc_ctx_create(cprog, 2, &opts);
		if (cctx && slot_hit >= 0) {
			double ch1[2] = {3.0, 4.0};
			double ch2[2] = {-1.0, 5.0};
			const double *p1[1] = {ch1};
			const double *p2[1] = {ch2};
			double hit_out[2];
			calc_out_binding_t b = {slot_hit, hit_out};
			check_cond(calc_eval_chunk(cctx, 2, p1, NULL, &b, 1, err, sizeof(err)) == CALC_OK,
			           "cond_out chunk 1", err);
			check_near(hit_out[0], 30.0, 0.0, "cond_out c1[0]");
			check_near(hit_out[1], 40.0, 0.0, "cond_out c1[1]");
			check_cond(calc_eval_chunk(cctx, 2, p2, NULL, &b, 1, err, sizeof(err)) == CALC_OK,
			           "cond_out chunk 2", err);
			/* Lane 0 was inactive in chunk 2; MUST be NaN, NOT stale 30.0 from chunk 1! */
			check_near(hit_out[0], nanv, 0.0, "cond_out c2[0] reset to NaN");
			check_near(hit_out[1], 50.0, 0.0, "cond_out c2[1]");
		}
		if (cctx) calc_ctx_free(cctx);
		calc_program_free(cprog);
	}
}

/* ------------------------------------------------------------------------- */
/* 10. calc_preprocess_expfile                                               */
/* ------------------------------------------------------------------------- */
static void test_preprocess_expfile(void) {
	double a[2] = {6.0, 2.0};

	const char *script1 =
		"#!/usr/bin/env niimath --calc -expfile\n"
		"# full-line comment\n"
		"   \t# indented comment\n"
		"r = A[0] / A[1];\n"
		"# another comment\n"
		"r + 10;\n";
	char *clean1 = calc_preprocess_expfile(script1);
	check_cond(clean1 != NULL, "preprocess script1 non-NULL", "OOM");
	if (clean1) {
		expect_expr_val(clean1, a, 2, NULL, 13.0, 1e-14, "preprocess script1 eval");
		free(clean1);
	}

	/* CRLF line endings */
	const char *script_crlf =
		"# crlf comment\r\n"
		"  # indented crlf\r\n"
		"A[0] * A[1] + 1\r\n";
	char *clean_crlf = calc_preprocess_expfile(script_crlf);
	check_cond(clean_crlf != NULL, "preprocess crlf non-NULL", "OOM");
	if (clean_crlf) {
		expect_expr_val(clean_crlf, a, 2, NULL, 13.0, 1e-14, "preprocess crlf eval");
		free(clean_crlf);
	}

	/* Inline '#' MUST be preserved (not stripped) */
	const char *script_inline = "A[0] + 1 # inline hash\n";
	char *clean_inline = calc_preprocess_expfile(script_inline);
	check_cond(clean_inline != NULL, "preprocess inline non-NULL", "OOM");
	if (clean_inline) {
		check_cond(strstr(clean_inline, "# inline hash") != NULL,
		           "preprocess preserves inline #", clean_inline);
		expect_compile_fail(clean_inline, 2, 1, "inline # fails compile");
		free(clean_inline);
	}

	/* Empty string */
	char *clean_empty = calc_preprocess_expfile("");
	check_cond(clean_empty != NULL && clean_empty[0] == '\0', "preprocess empty", "expected empty");
	free(clean_empty);
}

/* ------------------------------------------------------------------------- */
/* 11. Error paths, type checking, depth limit & runtime argument checks     */
/* ------------------------------------------------------------------------- */
static void test_error_paths(void) {
	/* Syntax errors */
	expect_compile_fail("", 1, 1, "empty expr");
	expect_compile_fail("   \t\n ", 1, 1, "whitespace expr");
	expect_compile_fail("A[0] +", 1, 1, "trailing +");
	expect_compile_fail("(A[0] + 1", 1, 1, "unclosed (");
	expect_compile_fail("A[0] + 1)", 1, 1, "extra )");
	expect_compile_fail("[]", 1, 0, "empty vector literal []");
	expect_compile_fail("if (1)", 1, 1, "incomplete if");
	expect_compile_fail("for { i in A }", 1, 1, "incomplete for");
	expect_compile_fail("let a = 1", 1, 1, "incomplete let");
	expect_compile_fail("1 ? 2", 1, 1, "incomplete ternary");
	expect_compile_fail("clamp(1, 2)", 1, 1, "clamp 2 args");
	expect_compile_fail("clamp(1, 2, 3, 4)", 1, 1, "clamp 4 args");
	expect_compile_fail("segment(1, 2)", 1, 1, "segment 2 args");
	expect_compile_fail("atan2(1)", 1, 1, "atan2 1 arg");
	expect_compile_fail("pow(2)", 1, 1, "pow 1 arg");
	expect_compile_fail("mod(5)", 1, 1, "mod 1 arg");
	expect_compile_fail("floor(1, 2)", 1, 1, "floor 2 args");
	expect_compile_fail("A[0] = 1", 1, 1, "assign to indexed expr");
	expect_compile_fail("1..2", 1, 1, "malformed number 1..2");
	expect_compile_fail("0x10", 1, 1, "hex literal rejected");
	expect_compile_fail("_x = 1; _x", 1, 1, "leading underscore ident");
	expect_compile_fail("sum = 1; sum", 1, 1, "reserved keyword sum as var");
	expect_compile_fail("to = 1; to", 1, 1, "reserved keyword to as var");
	expect_compile_fail("NaN = 1; NaN", 1, 1, "reserved NaN as var");
	expect_compile_fail(NULL, 1, 1, "NULL expr");
	expect_compile_fail("A[0]", 0, 1, "n_inputs == 0");

	/* Type mismatches */
	expect_compile_fail("[1, 2, 3]", 1, 1, "vector top-level with require_scalar=1");
	expect_compile_fail("A", 1, 1, "A top-level with require_scalar=1");
	expect_compile_fail("[0:3]", 1, 1, "range top-level with require_scalar=1");
	expect_compile_fail("min(A[0])", 1, 1, "min(scalar) type error");
	expect_compile_fail("sum(5)", 1, 1, "sum(scalar) type error");
	expect_compile_fail("len(1)", 1, 1, "len(scalar) type error");
	expect_compile_fail("A + 1", 1, 1, "vector + scalar type error");
	expect_compile_fail("sin(A)", 1, 1, "sin(vector) type error");
	expect_compile_fail("x = [1, 2]; 0", 1, 1, "lowercase assigned vector");
	expect_compile_fail("V = 5; 0", 1, 1, "uppercase assigned scalar");
	expect_compile_fail("for { I in [0:2] } 1", 1, 1, "uppercase for loop var");
	expect_compile_fail("len { I in [0:2] | 1 }", 1, 1, "uppercase comprehension var");
	expect_compile_fail("for { i in 5 } 1", 1, 1, "scalar iterable in for");
	expect_compile_fail("A[0][0]", 1, 1, "indexing scalar");

	/* Vector top-level allowed when require_scalar_result == 0 */
	{
		char err[CALC_ERR_BUF_SIZE];
		calc_program_t *vp = calc_compile("[1, 2, 3]", 1, 0, err, sizeof(err));
		check_cond(vp != NULL, "vector top-level require_scalar=0", err);
		if (vp) {
			check_cond(calc_program_is_scalar(vp) == 0, "vector program is_scalar==0", "expected 0");
			calc_program_free(vp);
		}
	}

	/* Undefined / unassigned variables rejected at compile time */
	expect_compile_fail("undef_var + 1", 1, 1, "undefined scalar var");
	expect_compile_fail("U[0]", 1, 1, "undefined vector var");
	expect_compile_fail("a = b + 1; a", 1, 1, "unassigned RHS var");

	/* Deep recursion (> CALC_MAX_PARSE_DEPTH) must fail cleanly without stack overflow */
	{
		const int depth = CALC_MAX_PARSE_DEPTH + 40;
		char *deep = (char *)malloc((size_t)(2 * depth + 4));
		if (deep) {
			for (int i = 0; i < depth; i++) deep[i] = '(';
			deep[depth] = '1';
			for (int i = 0; i < depth; i++) deep[depth + 1 + i] = ')';
			deep[2 * depth + 1] = '\0';
			expect_compile_fail(deep, 1, 1, "deep nested parens > 128");
			free(deep);
		}
		char *deep_neg = (char *)malloc((size_t)(depth + 4));
		if (deep_neg) {
			for (int i = 0; i < depth; i++) deep_neg[i] = '-';
			deep_neg[depth] = '1';
			deep_neg[depth + 1] = '\0';
			expect_compile_fail(deep_neg, 1, 1, "deep nested unary - > 128");
			free(deep_neg);
		}
	}

	/* Runtime errors: mismatched vector lengths in if-else, range, and partial vector assign */
	double m0[2] = {0.0, 1.0};
	double m1[2] = {1.0, 3.0};
	const double *mp[2] = {m0, m1};
	expect_runtime_fail("V = if (A[0] > 0) [1, 2] else [1, 2, 3]; len(V)",
	                    mp, 2, 2, NULL, CALC_OK, "mismatched vector if-else len");
	expect_runtime_fail("sum([0:A[1]])", mp, 2, 2, NULL, CALC_OK, "mismatched range len");
	expect_runtime_fail("V = [1, 2]; if (A[0] > 0) { V = [1, 2, 3]; }; len(V)",
	                    mp, 2, 2, NULL, CALC_OK, "vector resize inside partial if");

	/* Invalid chunk width arguments */
	{
		char err[CALC_ERR_BUF_SIZE];
		calc_program_t *p = calc_compile("A[0] + 1", 1, 1, err, sizeof(err));
		calc_eval_opts_t opts;
		calc_eval_opts_init(&opts);
		calc_ctx_t *ctx = calc_ctx_create(p, 4, &opts);
		double x[4] = {1, 2, 3, 4}, y[4];
		const double *xp[1] = {x};
		check_cond(calc_eval_chunk(ctx, 0, xp, y, NULL, 0, err, sizeof(err)) == CALC_ERR_ARG,
		           "eval_chunk width==0 -> CALC_ERR_ARG", err);
		check_cond(calc_eval_chunk(ctx, 5, xp, y, NULL, 0, err, sizeof(err)) == CALC_ERR_ARG,
		           "eval_chunk width>max_width -> CALC_ERR_ARG", err);
		calc_ctx_free(ctx);
		calc_program_free(p);
	}
}

/* ------------------------------------------------------------------------- */
/* 12. eval_width invariance (bit-identical across width = 1, 3, 7, 64, 256) */
/* ------------------------------------------------------------------------- */
static void test_eval_width_invariance(void) {
	enum { NVOX = 300 };
	double in0[NVOX], in1[NVOX], in2[NVOX];
	double nanv = calc_expr_nan();
	for (int i = 0; i < NVOX; i++) {
		in0[i] = (i % 13 == 0) ? nanv : ((double)((i * 17) % 41) - 20.0) * 0.25;
		in1[i] = (i % 11 == 0) ? nanv : ((double)((i * 23) % 37) - 10.0) * 0.5;
		in2[i] = (i % 19 == 0) ? nanv : ((double)((i * 7) % 29) - 14.0) * 0.3;
	}

	static const char *expr =
		"s0 = s1 = s2 = 0;\n"
		"for { i in [0:len(A)) } {\n"
		"   v = A[i];\n"
		"   if (!isnan(v)) {\n"
		"      s0 = s0 + 1;\n"
		"      s1 = s1 + v;\n"
		"      s2 = s2 + v * v;\n"
		"   };\n"
		"};\n"
		"if (A[0] > 0) {\n"
		"   if (A[1] > 0) { tag = A[0] + A[1]; } else { tag = A[0] - 1; };\n"
		"};\n"
		"stdev = (s0 > 1) ? sqrt((s2 - s1 * s1 / s0) / (s0 - 1)) : (s0 > 0) ? 0 : NaN;\n"
		"mean  = (s0 > 0) ? s1 / s0 : NaN;\n"
		"(s0 > 0) ? (mean + stdev) : NaN;\n";

	char err[CALC_ERR_BUF_SIZE];
	calc_program_t *prog = calc_compile(expr, 3, 1, err, sizeof(err));
	check_cond(prog != NULL, "invariance compile", err);
	if (!prog) return;

	int slot_tag = calc_program_find_output_symbol(prog, "tag");
	int slot_sd = calc_program_find_output_symbol(prog, "stdev");
	check_cond(slot_tag >= 0 && slot_sd >= 0, "invariance output slots", "expected >= 0");

	static const size_t widths[] = {1, 3, 7, 64, 256};
	double ref_pri[NVOX], ref_tag[NVOX], ref_sd[NVOX];
	double cur_pri[NVOX], cur_tag[NVOX], cur_sd[NVOX];

	calc_eval_opts_t opts;
	calc_eval_opts_init(&opts);

	for (size_t wi = 0; wi < sizeof(widths) / sizeof(widths[0]); wi++) {
		size_t w = widths[wi];
		calc_ctx_t *ctx = calc_ctx_create(prog, w, &opts);
		check_cond(ctx != NULL, "invariance ctx create", "OOM");
		if (!ctx) break;
		double *dst_pri = (wi == 0) ? ref_pri : cur_pri;
		double *dst_tag = (wi == 0) ? ref_tag : cur_tag;
		double *dst_sd = (wi == 0) ? ref_sd : cur_sd;
		for (size_t off = 0; off < NVOX; off += w) {
			size_t n = (off + w <= NVOX) ? w : (NVOX - off);
			const double *ptrs[3] = {in0 + off, in1 + off, in2 + off};
			calc_out_binding_t outs[2];
			outs[0].sym_slot = slot_tag;
			outs[0].dst = dst_tag + off;
			outs[1].sym_slot = slot_sd;
			outs[1].dst = dst_sd + off;
			calc_status_t st = calc_eval_chunk(ctx, n, ptrs, dst_pri + off,
			                                   outs, 2, err, sizeof(err));
			check_cond(st == CALC_OK, "invariance eval_chunk", err);
		}
		calc_ctx_free(ctx);

		if (wi > 0) {
			int diffs = 0;
			for (int i = 0; i < NVOX; i++) {
				if (!same_double_bits(ref_pri[i], cur_pri[i]) ||
				    !same_double_bits(ref_tag[i], cur_tag[i]) ||
				    !same_double_bits(ref_sd[i], cur_sd[i])) {
					diffs++;
				}
			}
			char lbl[64];
			snprintf(lbl, sizeof(lbl), "eval_width=%zu bit-identical to width=1", w);
			check_cond(diffs == 0, lbl, "differed from width=1");
		}
	}
	calc_program_free(prog);
}

/* ------------------------------------------------------------------------- */
/* 13. Vector if / ?: eval_width invariance when a chunk runs neither branch */
/* ------------------------------------------------------------------------- */
static void check_chunked_widths(const char *expr, const double *const *inputs,
                                 int n_inputs, size_t nvox,
                                 const calc_eval_opts_t *opts_in,
                                 const double *want, const char *label) {
	static const size_t widths[] = {1, 2, 4};
	char err[CALC_ERR_BUF_SIZE];
	calc_eval_opts_t opts;
	if (opts_in) {
		opts = *opts_in;
	} else {
		calc_eval_opts_init(&opts);
	}
	calc_program_t *prog = calc_compile(expr, n_inputs, 1, err, sizeof(err));
	check_cond(prog != NULL, label, err);
	if (!prog) return;

	double *got = (double *)malloc(nvox * sizeof(double));
	if (!got) {
		check_cond(0, label, "OOM");
		calc_program_free(prog);
		return;
	}

	for (size_t wi = 0; wi < sizeof(widths) / sizeof(widths[0]); wi++) {
		size_t w = widths[wi];
		calc_ctx_t *ctx = calc_ctx_create(prog, w, &opts);
		check_cond(ctx != NULL, label, "ctx create failed");
		if (!ctx) continue;
		int ok = 1;
		for (size_t off = 0; off < nvox; off += w) {
			size_t n = (off + w <= nvox) ? w : (nvox - off);
			const double *ptrs[4];
			for (int k = 0; k < n_inputs; k++) ptrs[k] = inputs[k] + off;
			calc_status_t st = calc_eval_chunk(ctx, n, ptrs, got + off,
			                                   NULL, 0, err, sizeof(err));
			if (st != CALC_OK) {
				char sub[192];
				snprintf(sub, sizeof(sub), "%s (width=%zu, off=%zu)", label, w, off);
				check_cond(0, sub, err);
				ok = 0;
				break;
			}
		}
		if (ok) {
			for (size_t i = 0; i < nvox; i++) {
				char sub[192];
				snprintf(sub, sizeof(sub), "%s (width=%zu)[%zu]", label, w, i);
				check_near(got[i], want[i], 0.0, sub);
			}
		}
		calc_ctx_free(ctx);
	}
	free(got);
	calc_program_free(prog);
}

static void test_vector_ifelse_width_invariance(void) {
	double nanv = calc_expr_nan();
	calc_eval_opts_t opts_ill;
	calc_eval_opts_init(&opts_ill);
	opts_ill.illegal_value = -5.0;

	/* Case A: omitted-else vector `if` where leading chunk(s) are all-false */
	double f0[4] = {0.0, 0.0, 1.0, 1.0};
	double f1[4] = {3.0, 4.0, 5.0, 6.0};
	const double *in_f[2] = {f0, f1};
	double w_noelse[4] = {0.0, 0.0, 11.0, 11.0};
	check_chunked_widths("V = if (A[0] > 0) [5, 6]; V[0] + V[1]",
	                     in_f, 2, 4, NULL, w_noelse, "vec if no-else literal");

	double w_range[4] = {20.0, 20.0, 21.0, 21.0};
	check_chunked_widths("V = if (A[0] > 0) [0:len(A)); len(V) * 10 + V[0] + V[1]",
	                     in_f, 2, 4, NULL, w_range, "vec if no-else range");

	double w_noside[4] = {700.0, 700.0, 9911.0, 9911.0};
	check_chunked_widths("c = 7; V = if (A[0] > 0) { c = 99; [5, 6]; }; c * 100 + V[0] + V[1]",
	                     in_f, 2, 4, NULL, w_noside, "vec if no-else no side-effect");

	/* Case B: vector `?:` / `if-else` where leading chunk(s) have all-NaN condition */
	double n0[4] = {nanv, nanv, 2.0, -3.0};
	double n1[4] = {10.0, 20.0, 30.0, 40.0};
	const double *in_n[2] = {n0, n1};

	double w_tern_nan[4] = {nanv, nanv, 32.0, 0.0};
	check_chunked_widths("V = (A[0] > 0) ? [A[0], A[1]] : [0, 0]; V[0] + V[1]",
	                     in_n, 2, 4, NULL, w_tern_nan, "vec ?: all-NaN cond (-nan)");

	double w_if_nan[4] = {nanv, nanv, 32.0, 3.0};
	check_chunked_widths("V = if (A[0] > 0) [A[0], A[1]] else [1, 2]; V[0] + V[1]",
	                     in_n, 2, 4, NULL, w_if_nan, "vec if-else all-NaN cond (-nan)");

	double w_len[4] = {2.0, 2.0, 2.0, 2.0};
	check_chunked_widths("V = (A[0] > 0) ? [A[0], A[1]] : [0, 0]; len(V)",
	                     in_n, 2, 4, NULL, w_len, "vec ?: all-NaN cond len(V)");

	double w_tern_ill[4] = {-10.0, -10.0, 32.0, 0.0};
	check_chunked_widths("V = (A[0] > 0) ? [A[0], A[1]] : [0, 0]; V[0] + V[1]",
	                     in_n, 2, 4, &opts_ill, w_tern_ill, "vec ?: all-NaN cond (-illegal_value)");
	check_chunked_widths("V = (A[0] > 0) ? [A[0], A[1]] : [0, 0]; sum(V)",
	                     in_n, 2, 4, &opts_ill, w_tern_ill, "vec ?: all-NaN cond sum (-illegal_value)");

	double w_if_noside[4] = {690.0, 690.0, 132.0, 200.0};
	check_chunked_widths("c = 7; V = if (A[0] > 0) { c = 1; [A[0], A[1]]; } "
	                     "else { c = 2; [0, 0]; }; c * 100 + V[0] + V[1]",
	                     in_n, 2, 4, &opts_ill, w_if_noside, "vec if-else all-NaN no side-effect");
}

int main(void) {
	test_primitives();
	test_precedence_and_ops();
	test_minccalc_builtins();
	test_contextual_extensions();
	test_vectors_and_ranges();
	test_control_flow();
	test_nan_and_illegal_ops();
	test_reductions_and_nan_modes();
	test_multi_output_and_symbols();
	test_preprocess_expfile();
	test_error_paths();
	test_eval_width_invariance();
	test_vector_ifelse_width_invariance();

	printf("calc_selftest: %d checks, %d failures\n", g_checks, g_fails);
	return g_fails ? 1 : 0;
}
