/*
 * aim_dftbplus_h5.c — Canonical 14-Group AIM HDF5 (.aim.h5 / .aimh5, libver V110)
 *                     Tight-Binding / xTB / TD-DFTB Exporter for DFTB+
 *
 * Pure ISO C17 (zero VLAs) + POSIX recursive pthread_mutex_t.
 * SPDX-License-Identifier: LGPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef DFTBPLUS_WITH_AIM_H5
#include <hdf5.h>
#include <pthread.h>

/* -------------------------------------------------------------------------
 * Process-Wide Recursive Mutex
 * ------------------------------------------------------------------------- */
static pthread_once_t g_aim_dftbp_h5_once = PTHREAD_ONCE_INIT;
static pthread_mutex_t g_aim_dftbp_h5_mu;
static int g_aim_dftbp_h5_mu_ready = 0;

static void aim_dftbp_h5_init_mu(void)
{
    pthread_mutexattr_t attr;
    if (pthread_mutexattr_init(&attr) == 0) {
        if (pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE) == 0 &&
            pthread_mutex_init(&g_aim_dftbp_h5_mu, &attr) == 0) {
            g_aim_dftbp_h5_mu_ready = 1;
        }
        (void)pthread_mutexattr_destroy(&attr);
    }
}

static void aim_dftbp_h5_lock(void)
{
    (void)pthread_once(&g_aim_dftbp_h5_once, aim_dftbp_h5_init_mu);
    if (g_aim_dftbp_h5_mu_ready) {
        (void)pthread_mutex_lock(&g_aim_dftbp_h5_mu);
    }
}

static void aim_dftbp_h5_unlock(void)
{
    if (g_aim_dftbp_h5_mu_ready) {
        (void)pthread_mutex_unlock(&g_aim_dftbp_h5_mu);
    }
}

/* -------------------------------------------------------------------------
 * HDF5 Helper Primitives (libver V110 + creation-order tracking)
 * ------------------------------------------------------------------------- */
static hid_t make_fapl(void)
{
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    if (fapl < 0) return -1;
    (void)H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
#ifdef H5F_LIBVER_V110
    if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) {
        H5Pclose(fapl);
        return -1;
    }
#else
    if (H5Pset_libver_bounds(fapl, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST) < 0) {
        H5Pclose(fapl);
        return -1;
    }
#endif
    return fapl;
}

static hid_t make_fcpl(void)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    if (fcpl < 0) return -1;
    (void)H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return fcpl;
}

static hid_t make_gcpl(void)
{
    hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
    if (gcpl < 0) return -1;
    (void)H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return gcpl;
}

static hid_t ensure_group(hid_t loc, const char *name)
{
    htri_t ex = H5Lexists(loc, name, H5P_DEFAULT);
    if (ex > 0) return H5Gopen2(loc, name, H5P_DEFAULT);
    hid_t gcpl = make_gcpl();
    hid_t g = (gcpl >= 0) ? H5Gcreate2(loc, name, H5P_DEFAULT, gcpl, H5P_DEFAULT)
                          : H5Gcreate2(loc, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (gcpl >= 0) H5Pclose(gcpl);
    return g;
}

static int put_i32_attr(hid_t obj, const char *name, int32_t v)
{
    if (H5Aexists(obj, name) > 0) (void)H5Adelete(obj, name);
    hid_t sp = H5Screate(H5S_SCALAR);
    if (sp < 0) return 0;
    hid_t at = H5Acreate2(obj, name, H5T_NATIVE_INT32, sp, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (at >= 0) && (H5Awrite(at, H5T_NATIVE_INT32, &v) >= 0);
    if (at >= 0) H5Aclose(at);
    H5Sclose(sp);
    return ok;
}

static int put_str_attr(hid_t obj, const char *name, const char *val)
{
    const char *s = val ? val : "";
    if (H5Aexists(obj, name) > 0) (void)H5Adelete(obj, name);
    hid_t sp = H5Screate(H5S_SCALAR);
    hid_t ft = H5Tcopy(H5T_C_S1);
    if (sp < 0 || ft < 0) {
        if (sp >= 0) H5Sclose(sp);
        if (ft >= 0) H5Tclose(ft);
        return 0;
    }
    size_t len = strlen(s);
    (void)H5Tset_size(ft, len > 0u ? len : 1u);
    (void)H5Tset_strpad(ft, H5T_STR_NULLTERM);
    (void)H5Tset_cset(ft, H5T_CSET_UTF8);
    hid_t at = H5Acreate2(obj, name, ft, sp, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (at >= 0) && (H5Awrite(at, ft, len > 0u ? s : "") >= 0);
    if (at >= 0) H5Aclose(at);
    H5Tclose(ft);
    H5Sclose(sp);
    return ok;
}

static void delete_link_if_exists(hid_t loc, const char *name)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) {
        (void)H5Ldelete(loc, name, H5P_DEFAULT);
    }
}

static int put_i32_scalar(hid_t loc, const char *name, int32_t v)
{
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate(H5S_SCALAR);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, H5T_NATIVE_INT32, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Sclose(sp);
    return ok;
}

static int put_f64_scalar(hid_t loc, const char *name, double v)
{
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate(H5S_SCALAR);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Sclose(sp);
    return ok;
}

static int put_str_scalar(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate(H5S_SCALAR);
    hid_t ft = H5Tcopy(H5T_C_S1);
    if (sp < 0 || ft < 0) {
        if (sp >= 0) H5Sclose(sp);
        if (ft >= 0) H5Tclose(ft);
        return 0;
    }
    size_t len = strlen(s);
    (void)H5Tset_size(ft, len > 0u ? len : 1u);
    (void)H5Tset_strpad(ft, H5T_STR_NULLTERM);
    (void)H5Tset_cset(ft, H5T_CSET_UTF8);
    hid_t ds = H5Dcreate2(loc, name, ft, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, ft, H5S_ALL, H5S_ALL, H5P_DEFAULT, len > 0u ? s : "") >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Tclose(ft);
    H5Sclose(sp);
    return ok;
}

static int put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *data)
{
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate_simple(rank, dims, NULL);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, H5T_NATIVE_INT32, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Sclose(sp);
    return ok;
}

static int put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *data)
{
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate_simple(rank, dims, NULL);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, H5T_NATIVE_DOUBLE, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Sclose(sp);
    return ok;
}

static int put_u8_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const uint8_t *data)
{
    delete_link_if_exists(loc, name);
    hid_t sp = H5Screate_simple(rank, dims, NULL);
    if (sp < 0) return 0;
    hid_t ds = H5Dcreate2(loc, name, H5T_NATIVE_UINT8, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Sclose(sp);
    return ok;
}

static int put_str_arr(hid_t loc, const char *name, size_t n, size_t stride, const char *buf)
{
    delete_link_if_exists(loc, name);
    hsize_t dims[1] = {(hsize_t)n};
    hid_t sp = H5Screate_simple(1, dims, NULL);
    hid_t ft = H5Tcopy(H5T_C_S1);
    if (sp < 0 || ft < 0) {
        if (sp >= 0) H5Sclose(sp);
        if (ft >= 0) H5Tclose(ft);
        return 0;
    }
    (void)H5Tset_size(ft, stride);
    (void)H5Tset_strpad(ft, H5T_STR_NULLTERM);
    (void)H5Tset_cset(ft, H5T_CSET_UTF8);
    hid_t ds = H5Dcreate2(loc, name, ft, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (ds >= 0) && (H5Dwrite(ds, ft, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
    if (ds >= 0) H5Dclose(ds);
    H5Tclose(ft);
    H5Sclose(sp);
    return ok;
}

static void trim_copy(const char *src, size_t max_len, char *dst, size_t dst_cap)
{
    if (!dst || dst_cap == 0u) return;
    if (!src) { dst[0] = '\0'; return; }
    size_t n = max_len;
    while (n > 0u && (src[n - 1u] == ' ' || src[n - 1u] == '\0')) --n;
    size_t s = 0u;
    while (s < n && src[s] == ' ') ++s;
    size_t len = (n > s) ? (n - s) : 0u;
    if (len >= dst_cap) len = dst_cap - 1u;
    if (len > 0u) memcpy(dst, src + s, len);
    dst[len] = '\0';
}

int32_t aim_dftbplus_h5_export_c(
    const char *h5_path,
    const char *wfx_path_opt,
    const char *title,
    const char *keywords,
    const char *model,
    const char *hamiltonian_kind,
    const char *dftbp_version,
    const char *system_shape,
    int32_t n_atoms,
    const double *atomic_numbers,
    const double *nuclear_charges,
    const double *coordinates_bohr,
    const int32_t *atom_species_1based,
    const double *lattice_bohr,
    const double *reciprocal_inv_bohr,
    double cell_volume_bohr3,
    int32_t is_periodic,
    int32_t is_helical,
    double net_charge,
    double n_electrons,
    double n_alpha,
    double n_beta,
    int32_t multiplicity,
    double energy_hartree,
    double mermin_energy_hartree,
    double electronic_energy_hartree,
    double repulsive_energy_hartree,
    double scc_energy_hartree,
    double fermi_energy_hartree,
    int32_t is_scc,
    int32_t is_xtb,
    int32_t is_spinor,
    int32_t is_linresp,
    int32_t is_reks,
    int32_t is_md,
    int32_t n_spin,
    int32_t n_spin_hams,
    int32_t n_kpoints,
    int32_t n_states,
    const double *kpoints_inv_bohr,
    const double *kpoint_weights,
    const double *occupations,
    const double *energies_hartree,
    int32_t n_species,
    const char *species_symbols_flat,
    int32_t species_sym_stride,
    const int32_t *species_z,
    const double *species_zval,
    const int32_t *species_nshell,
    const int32_t *species_norb,
    int32_t m_shell,
    const int32_t *shell_ang_moms,
    int32_t n_orb,
    int32_t n_full,
    const int32_t *orb_atom_1based,
    const int32_t *orb_species_1based,
    const int32_t *orb_shell_1based,
    const int32_t *orb_l,
    const int32_t *orb_m,
    const double *orb_q0,
    const double *orb_qout,
    const double *atom_qout,
    const double *atom_qnet,
    const double *atom_qspin,
    int32_t has_real_eig,
    const double *eigvecs_re,
    int32_t has_cplx_eig,
    const double *eigvecs_im,
    int32_t n_excitations,
    const double *casida_energies_hartree,
    int32_t n_nat_occ,
    const double *nat_occ)
{
    if (!h5_path || !*h5_path || n_atoms < 1 || !atomic_numbers || !nuclear_charges ||
        !coordinates_bohr || !lattice_bohr || !reciprocal_inv_bohr || n_orb < 1) {
        return -1;
    }

    aim_dftbp_h5_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    H5Eget_auto2(H5E_DEFAULT, &old_func, &old_client);
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    hid_t fcpl = make_fcpl();
    hid_t fapl = make_fapl();
    hid_t fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fcpl >= 0) H5Pclose(fcpl);
    if (fapl >= 0) H5Pclose(fapl);

    if (fid < 0) {
        H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
        aim_dftbp_h5_unlock();
        return -4;
    }

    int ok = put_i32_attr(fid, "index_base", 0) &&
             put_str_attr(fid, "format", "aimh5") &&
             put_str_attr(fid, "format_name", "AIM HDF5") &&
             put_str_attr(fid, "format_version", "1.0.0") &&
             put_str_attr(fid, "units", "hartree_atomic_units") &&
             put_str_attr(fid, "source_format", "DFTB+-TB") &&
             put_str_attr(fid, "producer", "dftbplus") &&
             put_str_attr(fid, "hdf5_libver", "v110") &&
             put_str_attr(fid, "title", title ? title : "");

    /* Canonical 14-group aimh5 1.0.0 hierarchy */
    hid_t g_geom   = ok ? ensure_group(fid, "geometry") : -1;
    hid_t g_sys    = ok ? ensure_group(fid, "system") : -1;
    hid_t g_bas    = ok ? ensure_group(fid, "basis") : -1;
    hid_t g_orb    = ok ? ensure_group(fid, "orbitals") : -1;
    hid_t g_rdm    = ok ? ensure_group(fid, "rdm") : -1;
    hid_t g_fld    = ok ? ensure_group(fid, "fields") : -1;
    hid_t g_mc     = ok ? ensure_group(fid, "multicomponent") : -1;
    hid_t g_int    = ok ? ensure_group(fid, "integrals") : -1;
    hid_t g_approx = ok ? ensure_group(fid, "approx_density") : -1;
    hid_t g_aim    = ok ? ensure_group(fid, "aim") : -1;
    hid_t g_meta   = ok ? ensure_group(fid, "metadata") : -1;
    hid_t g_traj   = ok ? ensure_group(fid, "trajectory") : -1;
    hid_t g_resp   = ok ? ensure_group(fid, "response") : -1;
    hid_t g_pass   = ok ? ensure_group(fid, "wfx_passthrough") : -1;
    if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
        g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
        g_traj < 0 || g_resp < 0 || g_pass < 0) {
        ok = 0;
    }

    if (ok) {
        hsize_t da[1] = {(hsize_t)n_atoms};
        hsize_t dc[2] = {(hsize_t)n_atoms, 3u};
        hsize_t d33[2] = {3u, 3u};
        ok = put_i32_scalar(g_geom, "n_atoms", n_atoms) &&
             put_f64_arr(g_geom, "atomic_numbers", 1, da, atomic_numbers) &&
             put_f64_arr(g_geom, "nuclear_charges", 1, da, nuclear_charges) &&
             put_f64_arr(g_geom, "coordinates_bohr", 2, dc, coordinates_bohr) &&
             put_f64_arr(g_geom, "lattice_vectors_bohr", 2, d33, lattice_bohr) &&
             put_f64_arr(g_geom, "reciprocal_vectors_inv_bohr", 2, d33, reciprocal_inv_bohr) &&
             put_f64_scalar(g_geom, "cell_volume_bohr3", cell_volume_bohr3) &&
             put_i32_scalar(g_geom, "is_periodic", is_periodic ? 1 : 0) &&
             put_i32_scalar(g_geom, "is_helical", is_helical ? 1 : 0) &&
             put_str_scalar(g_geom, "system_shape", system_shape ? system_shape : "molecule");
        if (ok && atom_species_1based) {
            int32_t *sp0 = (int32_t *)malloc((size_t)n_atoms * sizeof(int32_t));
            if (!sp0) {
                ok = 0;
            } else {
                for (int32_t i = 0; i < n_atoms; ++i) sp0[i] = atom_species_1based[i] - 1;
                ok = put_i32_arr(g_geom, "atom_species_index", 1, da, sp0);
                free(sp0);
            }
        }
        if (ok && atom_qnet) {
            ok = put_f64_arr(g_geom, "mulliken_net_charges", 1, da, atom_qnet);
        }
    }

    if (ok) {
        ok = put_str_scalar(g_sys, "title", title ? title : "") &&
             put_str_scalar(g_sys, "keywords", keywords ? keywords : "TB DFTB") &&
             put_str_scalar(g_sys, "model", model ? model : "SCC-DFTB") &&
             put_str_scalar(g_sys, "hamiltonian_kind", hamiltonian_kind ? hamiltonian_kind : "dftb") &&
             put_f64_scalar(g_sys, "net_charge", net_charge) &&
             put_f64_scalar(g_sys, "n_electrons", n_electrons) &&
             put_f64_scalar(g_sys, "n_alpha_electrons", n_alpha) &&
             put_f64_scalar(g_sys, "n_beta_electrons", n_beta) &&
             put_i32_scalar(g_sys, "multiplicity", multiplicity) &&
             put_f64_scalar(g_sys, "energy_hartree", energy_hartree) &&
             put_f64_scalar(g_sys, "mermin_energy_hartree", mermin_energy_hartree) &&
             put_f64_scalar(g_sys, "electronic_energy_hartree", electronic_energy_hartree) &&
             put_f64_scalar(g_sys, "repulsive_energy_hartree", repulsive_energy_hartree) &&
             put_f64_scalar(g_sys, "scc_energy_hartree", scc_energy_hartree) &&
             put_f64_scalar(g_sys, "fermi_energy_hartree", fermi_energy_hartree) &&
             put_i32_scalar(g_sys, "n_kpoints", n_kpoints) &&
             put_i32_scalar(g_sys, "n_states", n_states) &&
             put_i32_scalar(g_sys, "n_spin", n_spin) &&
             put_i32_scalar(g_sys, "n_spin_hams", n_spin_hams) &&
             put_i32_scalar(g_sys, "is_four_component", 0) &&
             put_i32_scalar(g_sys, "is_spinor", is_spinor ? 1 : 0) &&
             put_i32_scalar(g_sys, "is_spin_free", is_spinor ? 0 : 1) &&
             put_i32_scalar(g_sys, "pair_density_unavailable", 1) &&
             put_i32_scalar(g_sys, "no_exchange", 0) &&
             put_i32_scalar(g_sys, "xc_tier", 3);
    }

    if (ok) {
        ok = put_str_scalar(g_bas, "basis_kind", "slater_tight_binding") &&
             put_i32_scalar(g_bas, "n_species", n_species) &&
             put_i32_scalar(g_bas, "n_orb", n_orb) &&
             put_i32_scalar(g_bas, "n_full", n_full) &&
             put_i32_scalar(g_bas, "max_shells", m_shell);
        if (ok && n_species > 0) {
            size_t ns = (size_t)n_species;
            char *syms = (char *)calloc(ns * 16u, 1u);
            if (!syms) {
                ok = 0;
            } else {
                for (int32_t s = 0; s < n_species; ++s) {
                    if (species_symbols_flat && species_sym_stride > 0) {
                        trim_copy(species_symbols_flat + (size_t)s * (size_t)species_sym_stride,
                                  (size_t)species_sym_stride, syms + (size_t)s * 16u, 16u);
                    }
                }
                hid_t g_sp = ensure_group(g_bas, "tb_species");
                if (g_sp < 0) {
                    ok = 0;
                } else {
                    hsize_t ds1[1] = {(hsize_t)ns};
                    ok = put_i32_scalar(g_sp, "n_species", n_species) &&
                         put_str_arr(g_sp, "species_symbols", ns, 16u, syms);
                    if (ok && species_z) ok = put_i32_arr(g_sp, "atomic_numbers", 1, ds1, species_z);
                    if (ok && species_zval) ok = put_f64_arr(g_sp, "valence_charges", 1, ds1, species_zval);
                    if (ok && species_nshell) ok = put_i32_arr(g_sp, "n_shells", 1, ds1, species_nshell);
                    if (ok && species_norb) ok = put_i32_arr(g_sp, "n_orb_species", 1, ds1, species_norb);
                    if (ok && m_shell > 0 && shell_ang_moms) {
                        hsize_t dsh[2] = {(hsize_t)ns, (hsize_t)m_shell};
                        ok = put_i32_arr(g_sp, "shell_ang_moms", 2, dsh, shell_ang_moms);
                    }
                    H5Gclose(g_sp);
                }
            }
            free(syms);
        }
        if (ok && n_orb > 0 && orb_atom_1based && orb_species_1based && orb_shell_1based &&
            orb_l && orb_m) {
            hid_t g_om = ensure_group(g_bas, "tb_orbital_map");
            if (g_om < 0) {
                ok = 0;
            } else {
                int32_t *atom0 = (int32_t *)malloc((size_t)n_orb * sizeof(int32_t));
                int32_t *spec0 = (int32_t *)malloc((size_t)n_orb * sizeof(int32_t));
                int32_t *shell0 = (int32_t *)malloc((size_t)n_orb * sizeof(int32_t));
                if (!atom0 || !spec0 || !shell0) {
                    ok = 0;
                } else {
                    for (int32_t i = 0; i < n_orb; ++i) {
                        atom0[i] = orb_atom_1based[i] - 1;
                        spec0[i] = orb_species_1based[i] - 1;
                        shell0[i] = orb_shell_1based[i] - 1;
                    }
                    hsize_t do1[1] = {(hsize_t)n_orb};
                    ok = put_i32_arr(g_om, "atom_index", 1, do1, atom0) &&
                         put_i32_arr(g_om, "species_index", 1, do1, spec0) &&
                         put_i32_arr(g_om, "shell_index", 1, do1, shell0) &&
                         put_i32_arr(g_om, "l", 1, do1, orb_l) &&
                         put_i32_arr(g_om, "m", 1, do1, orb_m);
                    if (ok && orb_q0) ok = put_f64_arr(g_om, "mulliken_ref_q0", 1, do1, orb_q0);
                    if (ok && orb_qout) ok = put_f64_arr(g_om, "mulliken_q_out", 1, do1, orb_qout);
                }
                free(atom0);
                free(spec0);
                free(shell0);
                H5Gclose(g_om);
            }
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_orb, "n_kpoints", n_kpoints) &&
             put_i32_scalar(g_orb, "n_states", n_states) &&
             put_i32_scalar(g_orb, "n_spin_hams", n_spin_hams) &&
             put_i32_scalar(g_orb, "n_orb", n_orb) &&
             put_i32_scalar(g_orb, "n_full", n_full);
        if (ok && n_kpoints > 0 && kpoints_inv_bohr && kpoint_weights) {
            hsize_t dk3[2] = {(hsize_t)n_kpoints, 3u};
            hsize_t dk1[1] = {(hsize_t)n_kpoints};
            ok = put_f64_arr(g_orb, "kpoints_inv_bohr", 2, dk3, kpoints_inv_bohr) &&
                 put_f64_arr(g_orb, "kpoint_weights", 1, dk1, kpoint_weights);
        }
        if (ok && n_kpoints > 0 && n_spin_hams > 0 && n_states > 0 &&
            occupations && energies_hartree) {
            hsize_t dkb[3] = {(hsize_t)n_spin_hams, (hsize_t)n_kpoints, (hsize_t)n_states};
            ok = put_f64_arr(g_orb, "occupations", 3, dkb, occupations) &&
                 put_f64_arr(g_orb, "energies_hartree", 3, dkb, energies_hartree);
        }
        if (ok && has_real_eig && eigvecs_re && n_full > 0 && n_kpoints > 0 && n_spin_hams > 0) {
            hsize_t de[4] = {(hsize_t)n_spin_hams, (hsize_t)n_kpoints, (hsize_t)n_full, (hsize_t)n_full};
            ok = put_f64_arr(g_orb, "mo_coeffs_re", 4, de, eigvecs_re);
        } else if (ok && has_cplx_eig && eigvecs_re && eigvecs_im &&
                   n_full > 0 && n_kpoints > 0 && n_spin_hams > 0) {
            hsize_t de[4] = {(hsize_t)n_spin_hams, (hsize_t)n_kpoints, (hsize_t)n_full, (hsize_t)n_full};
            ok = put_f64_arr(g_orb, "mo_coeffs_re", 4, de, eigvecs_re) &&
                 put_f64_arr(g_orb, "mo_coeffs_im", 4, de, eigvecs_im);
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_rdm, "rdm_available", 0);
        if (ok && n_nat_occ > 0 && nat_occ) {
            hsize_t dno[1] = {(hsize_t)n_nat_occ};
            ok = put_i32_scalar(g_rdm, "has_excited_natural_occ", 1) &&
                 put_f64_arr(g_rdm, "excited_natural_occupations", 1, dno, nat_occ);
        }
    }

    if (ok) {
        hsize_t da[1] = {(hsize_t)n_atoms};
        hsize_t do1[1] = {(hsize_t)n_orb};
        ok = put_str_scalar(g_fld, "field_kind", "dftb_mulliken_and_orbital_density") &&
             put_i32_scalar(g_fld, "has_grid", 0);
        if (ok && orb_qout) ok = put_f64_arr(g_fld, "mulliken_orbital_populations", 1, do1, orb_qout);
        if (ok && atom_qout) ok = put_f64_arr(g_fld, "mulliken_atomic_populations", 1, da, atom_qout);
        if (ok && atom_qnet) ok = put_f64_arr(g_fld, "mulliken_atomic_charges", 1, da, atom_qnet);
        if (ok && n_spin >= 2 && atom_qspin) {
            ok = put_f64_arr(g_fld, "mulliken_atomic_spin_charges", 1, da, atom_qspin);
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_mc, "is_multicomponent", 0) &&
             put_i32_scalar(g_mc, "n_species", 0) &&
             put_i32_scalar(g_int, "has_integrals", 0) &&
             put_i32_attr(g_approx, "present", 0) &&
             put_str_scalar(g_aim, "status", "pending") &&
             put_i32_scalar(g_aim, "has_topology", 0) &&
             put_i32_scalar(g_aim, "has_basins", 0) &&
             put_i32_scalar(g_aim, "has_iqa", 0) &&
             put_str_scalar(g_meta, "producer", "dftbplus") &&
             put_str_scalar(g_meta, "dftbplus_version", dftbp_version ? dftbp_version : "unknown") &&
             put_str_scalar(g_meta, "format_version", "1.0.0") &&
             put_str_scalar(g_meta, "molecule_title", title ? title : "") &&
             put_i32_scalar(g_meta, "is_scc", is_scc ? 1 : 0) &&
             put_i32_scalar(g_meta, "is_xtb", is_xtb ? 1 : 0) &&
             put_i32_scalar(g_meta, "is_linresp", is_linresp ? 1 : 0) &&
             put_i32_scalar(g_meta, "is_reks", is_reks ? 1 : 0) &&
             put_i32_scalar(g_traj, "n_frames", 0) &&
             put_i32_scalar(g_traj, "is_md", is_md ? 1 : 0) &&
             put_i32_scalar(g_resp, "has_linresp", is_linresp ? 1 : 0) &&
             put_i32_scalar(g_resp, "n_excitations", n_excitations);
        if (ok && n_excitations > 0 && casida_energies_hartree) {
            hsize_t dexc[1] = {(hsize_t)n_excitations};
            ok = put_f64_arr(g_resp, "excitation_energies_hartree", 1, dexc, casida_energies_hartree);
        }
    }

    if (ok && wfx_path_opt && *wfx_path_opt) {
        FILE *wf = fopen(wfx_path_opt, "rb");
        if (wf) {
            if (fseek(wf, 0, SEEK_END) == 0) {
                long sz = ftell(wf);
                if (sz > 0 && fseek(wf, 0, SEEK_SET) == 0) {
                    uint8_t *wbuf = (uint8_t *)malloc((size_t)sz);
                    if (wbuf && fread(wbuf, 1u, (size_t)sz, wf) == (size_t)sz) {
                        hsize_t dw[1] = {(hsize_t)sz};
                        ok = put_u8_arr(g_pass, "raw_wfx_text", 1, dw, wbuf);
                    }
                    free(wbuf);
                }
            }
            fclose(wf);
        }
    }

    if (g_pass   >= 0) H5Gclose(g_pass);
    if (g_resp   >= 0) H5Gclose(g_resp);
    if (g_traj   >= 0) H5Gclose(g_traj);
    if (g_meta   >= 0) H5Gclose(g_meta);
    if (g_aim    >= 0) H5Gclose(g_aim);
    if (g_approx >= 0) H5Gclose(g_approx);
    if (g_int    >= 0) H5Gclose(g_int);
    if (g_mc     >= 0) H5Gclose(g_mc);
    if (g_fld    >= 0) H5Gclose(g_fld);
    if (g_rdm    >= 0) H5Gclose(g_rdm);
    if (g_orb    >= 0) H5Gclose(g_orb);
    if (g_bas    >= 0) H5Gclose(g_bas);
    if (g_sys    >= 0) H5Gclose(g_sys);
    if (g_geom   >= 0) H5Gclose(g_geom);
    H5Fclose(fid);

    H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
    aim_dftbp_h5_unlock();
    return ok ? 0 : -4;
}

#else /* !DFTBPLUS_WITH_AIM_H5 */

int32_t aim_dftbplus_h5_export_c(
    const char *h5_path,
    const char *wfx_path_opt,
    const char *title,
    const char *keywords,
    const char *model,
    const char *hamiltonian_kind,
    const char *dftbp_version,
    const char *system_shape,
    int32_t n_atoms,
    const double *atomic_numbers,
    const double *nuclear_charges,
    const double *coordinates_bohr,
    const int32_t *atom_species_1based,
    const double *lattice_bohr,
    const double *reciprocal_inv_bohr,
    double cell_volume_bohr3,
    int32_t is_periodic,
    int32_t is_helical,
    double net_charge,
    double n_electrons,
    double n_alpha,
    double n_beta,
    int32_t multiplicity,
    double energy_hartree,
    double mermin_energy_hartree,
    double electronic_energy_hartree,
    double repulsive_energy_hartree,
    double scc_energy_hartree,
    double fermi_energy_hartree,
    int32_t is_scc,
    int32_t is_xtb,
    int32_t is_spinor,
    int32_t is_linresp,
    int32_t is_reks,
    int32_t is_md,
    int32_t n_spin,
    int32_t n_spin_hams,
    int32_t n_kpoints,
    int32_t n_states,
    const double *kpoints_inv_bohr,
    const double *kpoint_weights,
    const double *occupations,
    const double *energies_hartree,
    int32_t n_species,
    const char *species_symbols_flat,
    int32_t species_sym_stride,
    const int32_t *species_z,
    const double *species_zval,
    const int32_t *species_nshell,
    const int32_t *species_norb,
    int32_t m_shell,
    const int32_t *shell_ang_moms,
    int32_t n_orb,
    int32_t n_full,
    const int32_t *orb_atom_1based,
    const int32_t *orb_species_1based,
    const int32_t *orb_shell_1based,
    const int32_t *orb_l,
    const int32_t *orb_m,
    const double *orb_q0,
    const double *orb_qout,
    const double *atom_qout,
    const double *atom_qnet,
    const double *atom_qspin,
    int32_t has_real_eig,
    const double *eigvecs_re,
    int32_t has_cplx_eig,
    const double *eigvecs_im,
    int32_t n_excitations,
    const double *casida_energies_hartree,
    int32_t n_nat_occ,
    const double *nat_occ)
{
    (void)h5_path; (void)wfx_path_opt; (void)title; (void)keywords; (void)model;
    (void)hamiltonian_kind; (void)dftbp_version; (void)system_shape; (void)n_atoms;
    (void)atomic_numbers; (void)nuclear_charges; (void)coordinates_bohr;
    (void)atom_species_1based; (void)lattice_bohr; (void)reciprocal_inv_bohr;
    (void)cell_volume_bohr3; (void)is_periodic; (void)is_helical; (void)net_charge;
    (void)n_electrons; (void)n_alpha; (void)n_beta; (void)multiplicity;
    (void)energy_hartree; (void)mermin_energy_hartree; (void)electronic_energy_hartree;
    (void)repulsive_energy_hartree; (void)scc_energy_hartree; (void)fermi_energy_hartree;
    (void)is_scc; (void)is_xtb; (void)is_spinor; (void)is_linresp; (void)is_reks;
    (void)is_md; (void)n_spin; (void)n_spin_hams; (void)n_kpoints; (void)n_states;
    (void)kpoints_inv_bohr; (void)kpoint_weights; (void)occupations; (void)energies_hartree;
    (void)n_species; (void)species_symbols_flat; (void)species_sym_stride;
    (void)species_z; (void)species_zval; (void)species_nshell; (void)species_norb;
    (void)m_shell; (void)shell_ang_moms; (void)n_orb; (void)n_full;
    (void)orb_atom_1based; (void)orb_species_1based; (void)orb_shell_1based;
    (void)orb_l; (void)orb_m; (void)orb_q0; (void)orb_qout; (void)atom_qout;
    (void)atom_qnet; (void)atom_qspin; (void)has_real_eig; (void)eigvecs_re;
    (void)has_cplx_eig; (void)eigvecs_im; (void)n_excitations;
    (void)casida_energies_hartree; (void)n_nat_occ; (void)nat_occ;
    return -8;
}

#endif /* DFTBPLUS_WITH_AIM_H5 */
