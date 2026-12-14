/* Copyright (C) 2026 Eric Brown */
/*
 * aim_dftbplus_bridge.c — Optional direct libaim 0.0.1 ISO C17 bridge for DFTB+
 *
 * Activated only when AIM_DIRECT=ON (DFTBPLUS_AIM_DIRECT). Provides:
 *   - Analytical Mulliken-weighted Gaussian superposition aim_density_source
 *     evaluation (value, gradient, Hessian) for in-process critical-point
 *     search and Biegler-Koenig natural-flow basin integration,
 *   - Direct aim_select_kgrid_auto and aim_h5_run_project wrappers.
 *
 * Pure ISO C17 (zero VLAs).
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */

#include <stdint.h>

#ifdef DFTBPLUS_AIM_DIRECT

#include "aim.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct aim_dftbp_density_ctx {
    int32_t n_atoms;
    const double *center_xyz; /* [3 * n_atoms] in bohr */
    const double *q_atom;     /* [n_atoms] valence populations */
    double *alpha;            /* [n_atoms] Gaussian exponent (bohr^-2) */
    double *prefactor;        /* [n_atoms] normalized prefactor q_a * (alpha/pi)^(3/2) */
} aim_dftbp_density_ctx;

static int32_t aim_dftbp_density_cb(
    void *user,
    const double xyz[3],
    int32_t deriv_order,
    double *scratch,
    double *rho_out,
    double grad_out[3],
    double hess_out[9])
{
    (void)scratch;
    const aim_dftbp_density_ctx *c = (const aim_dftbp_density_ctx *)user;
    if (!c || !xyz || !rho_out || c->n_atoms < 1) {
        return AIM_ERR_ARG;
    }
    if (!isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2])) {
        return AIM_ERR_RANGE;
    }

    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    for (int32_t a = 0; a < c->n_atoms; ++a) {
        double dx = xyz[0] - c->center_xyz[3 * a + 0];
        double dy = xyz[1] - c->center_xyz[3 * a + 1];
        double dz = xyz[2] - c->center_xyz[3 * a + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        double al = c->alpha[a];
        double arg = -al * r2;
        if (arg < -700.0) continue;
        double g = c->prefactor[a] * exp(arg);
        rho += g;
        if (deriv_order >= 1) {
            double f1 = -2.0 * al * g;
            grad[0] += f1 * dx;
            grad[1] += f1 * dy;
            grad[2] += f1 * dz;
        }
        if (deriv_order >= 2) {
            double f2 = 4.0 * al * al * g;
            double f1 = -2.0 * al * g;
            hess[0] += f2 * dx * dx + f1;
            hess[1] += f2 * dx * dy;
            hess[2] += f2 * dx * dz;
            hess[3] += f2 * dy * dx;
            hess[4] += f2 * dy * dy + f1;
            hess[5] += f2 * dy * dz;
            hess[6] += f2 * dz * dx;
            hess[7] += f2 * dz * dy;
            hess[8] += f2 * dz * dz + f1;
        }
    }

    *rho_out = (rho > 1e-300) ? rho : 1e-300;
    if (deriv_order >= 1 && grad_out) {
        grad_out[0] = grad[0];
        grad_out[1] = grad[1];
        grad_out[2] = grad[2];
    }
    if (deriv_order >= 2 && hess_out) {
        memcpy(hess_out, hess, sizeof(hess));
    }
    return AIM_OK;
}

void aim_dftbplus_direct_version_c(int32_t *maj, int32_t *min, int32_t *pat)
{
    if (maj) *maj = aim_version_major();
    if (min) *min = aim_version_minor();
    if (pat) *pat = aim_version_patch();
}

int32_t aim_dftbplus_direct_select_kgrid_c(
    int32_t n_atoms, const double *atom_xyz, const double *cell_col,
    int32_t is_metallic, int32_t *dim_periodic_out, int32_t *nk_out3)
{
    return aim_select_kgrid_auto(n_atoms, atom_xyz, cell_col, is_metallic,
                                 dim_periodic_out, nk_out3);
}

int32_t aim_dftbplus_direct_analyze_c(
    const char *h5_path_opt,
    int32_t n_atoms,
    const double *center_xyz,
    const double *atomic_numbers,
    const double *nuclear_charges,
    const double *atom_qout,
    int32_t n_threads,
    int32_t *n_cps_out,
    int32_t *n_basins_out)
{
    if (n_cps_out) *n_cps_out = 0;
    if (n_basins_out) *n_basins_out = 0;
    if (n_atoms < 1 || !center_xyz || !atomic_numbers || !nuclear_charges || !atom_qout) {
        return AIM_ERR_ARG;
    }

    aim_dftbp_density_ctx dctx;
    dctx.n_atoms = n_atoms;
    dctx.center_xyz = center_xyz;
    dctx.q_atom = atom_qout;
    dctx.alpha = (double *)malloc((size_t)n_atoms * sizeof(double));
    dctx.prefactor = (double *)malloc((size_t)n_atoms * sizeof(double));
    if (!dctx.alpha || !dctx.prefactor) {
        free(dctx.alpha);
        free(dctx.prefactor);
        return AIM_ERR_NOMEM;
    }

    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atomic_numbers[a] > 0.5 ? atomic_numbers[a] : 1.0;
        double q = atom_qout[a] > 0.0 ? atom_qout[a] : 0.0;
        double al = 0.65 + 0.12 * cbrt(z);
        dctx.alpha[a] = al;
        dctx.prefactor[a] = q * pow(al / M_PI, 1.5);
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads);
    if (!ctx) {
        free(dctx.alpha);
        free(dctx.prefactor);
        return AIM_ERR_NOMEM;
    }

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_dftbp_density_cb;
    src.user = &dctx;
    src.n_scratch = 0;
    src.n_centers = n_atoms;
    src.center_xyz = center_xyz;

    int32_t max_cps = 64 * n_atoms + 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_basin_flow_result *flow = (aim_basin_flow_result *)calloc((size_t)n_atoms, sizeof(aim_basin_flow_result));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_atoms, sizeof(aim_atom_result));
    if (!cps || !flow || !atoms) {
        free(cps); free(flow); free(atoms);
        free(dctx.alpha); free(dctx.prefactor);
        aim_ctx_destroy(ctx);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    int32_t rc_cp = aim_search_critical_points_source(ctx, &src, NULL, max_cps, cps, &cp_rep);

    aim_density_basins_report bas_rep;
    memset(&bas_rep, 0, sizeof(bas_rep));
    int32_t rc_bas = aim_integrate_density_basins_flow_source(
        ctx, &src, NULL, NULL, n_atoms, flow, &bas_rep);

    if (n_cps_out) *n_cps_out = cp_rep.n_written;
    if (n_basins_out) *n_basins_out = bas_rep.n_basins;

    if (h5_path_opt && *h5_path_opt && aim_has_hdf5() && aim_is_h5_file(h5_path_opt)) {
        if (cp_rep.n_written > 0) {
            (void)aim_h5_write_topology(h5_path_opt, cp_rep.n_written, cps, &cp_rep);
        }
        if (bas_rep.n_basins > 0) {
            int32_t nb = bas_rep.n_basins < n_atoms ? bas_rep.n_basins : n_atoms;
            for (int32_t i = 0; i < nb; ++i) {
                int32_t aidx = flow[i].atom_index >= 0 ? flow[i].atom_index : i;
                atoms[i].atom_index = aidx;
                atoms[i].nuclear_charge = (aidx >= 0 && aidx < n_atoms) ? nuclear_charges[aidx] : flow[i].nuclear_charge;
                atoms[i].center[0] = flow[i].attractor_xyz[0];
                atoms[i].center[1] = flow[i].attractor_xyz[1];
                atoms[i].center[2] = flow[i].attractor_xyz[2];
                atoms[i].N = flow[i].N;
                atoms[i].q = atoms[i].nuclear_charge - flow[i].N;
                atoms[i].dipole[0] = flow[i].dipole[0];
                atoms[i].dipole[1] = flow[i].dipole[1];
                atoms[i].dipole[2] = flow[i].dipole[2];
                atoms[i].volume = NAN;
                atoms[i].G = flow[i].G;
                atoms[i].K = flow[i].K;
                atoms[i].L = flow[i].L;
                atoms[i].E_virial = NAN;
                atoms[i].V_IQA = NAN;
                atoms[i].E_IQA = NAN;
                atoms[i].dV_surf = NAN;
                atoms[i].lambda_loc = NAN;
            }
            (void)aim_h5_write_basins(h5_path_opt, nb, atoms, NULL, 0);
        }
    }

    free(cps); free(flow); free(atoms);
    free(dctx.alpha); free(dctx.prefactor);
    aim_ctx_destroy(ctx);
    return (rc_cp == AIM_OK || rc_cp == AIM_ERR_CONVERGE) ? rc_bas : rc_cp;
}

int32_t aim_dftbplus_direct_run_h5_c(
    const char *h5_path, int32_t n_threads, int32_t *n_cps_out, int32_t *n_atoms_out)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads);
    if (!ctx) return AIM_ERR_NOMEM;
    int32_t rc = aim_h5_run_project(ctx, h5_path, AIM_H5_IQA_AUTO, 1, n_cps_out, n_atoms_out);
    aim_ctx_destroy(ctx);
    return rc;
}

#else /* !DFTBPLUS_AIM_DIRECT */

void aim_dftbplus_direct_version_c(int32_t *maj, int32_t *min, int32_t *pat)
{
    if (maj) *maj = 0;
    if (min) *min = 0;
    if (pat) *pat = 0;
}

int32_t aim_dftbplus_direct_select_kgrid_c(
    int32_t n_atoms, const double *atom_xyz, const double *cell_col,
    int32_t is_metallic, int32_t *dim_periodic_out, int32_t *nk_out3)
{
    (void)n_atoms; (void)atom_xyz; (void)cell_col; (void)is_metallic;
    if (dim_periodic_out) *dim_periodic_out = 3;
    if (nk_out3) { nk_out3[0] = 0; nk_out3[1] = 0; nk_out3[2] = 0; }
    return -8;
}

int32_t aim_dftbplus_direct_analyze_c(
    const char *h5_path_opt,
    int32_t n_atoms,
    const double *center_xyz,
    const double *atomic_numbers,
    const double *nuclear_charges,
    const double *atom_qout,
    int32_t n_threads,
    int32_t *n_cps_out,
    int32_t *n_basins_out)
{
    (void)h5_path_opt; (void)n_atoms; (void)center_xyz; (void)atomic_numbers;
    (void)nuclear_charges; (void)atom_qout; (void)n_threads;
    if (n_cps_out) *n_cps_out = 0;
    if (n_basins_out) *n_basins_out = 0;
    return -8;
}

int32_t aim_dftbplus_direct_run_h5_c(
    const char *h5_path, int32_t n_threads, int32_t *n_cps_out, int32_t *n_atoms_out)
{
    (void)h5_path; (void)n_threads;
    if (n_cps_out) *n_cps_out = 0;
    if (n_atoms_out) *n_atoms_out = 0;
    return -8;
}

#endif /* DFTBPLUS_AIM_DIRECT */
