/* C interface of the RADMC-3D engine, called from src/bridge. */
#ifndef RADMC_ENGINE_H
#define RADMC_ENGINE_H

#ifdef __cplusplus
extern "C" {
#endif

/* Version of this interface. Callers pass the one they were built with,
   so that a mismatch fails cleanly instead of crashing. */
#define RADMC_ENGINE_ABI 1

enum { RADMC_BACKEND_CPU = 1, RADMC_BACKEND_CUDA = 2 };

/* Starts MPI if radmc3d was built with it (RADMC_MPI) and gives this
   process's rank and the number of ranks; otherwise 0 and 1. Call it first,
   before anything is printed or written. */
void radmc_engine_mpi_start(int *rank, int *size);

/* Ends MPI, if it was started. */
void radmc_engine_mpi_stop(void);

/* Forgets the model (grid, fields, tables): before a farm's next model. */
void radmc_engine_reset(void);

/* Sends the process's standard output (Fortran's and the engine's) to the
   file path, or with "" back to where it went at the first call. */
int  radmc_engine_stdout(const char *path);

/* Starts the engine with the given backend, for the rest of the process.
   Writes a one-line description of the backend, or the error, to msg (at
   most len bytes, null-terminated). Returns 0 on success. */
int  radmc_engine_init(int abi, int backend, char *msg, int len);

/* The Monte Carlo runs print " Photon nr" at each countwrite-th photon
   launched (0: never). */
void radmc_engine_set_countwrite(long long countwrite);

/* Copies a regular grid (amr_style = 0) into the engine: coordinate system
   (igrid_coord), cells per dimension, which dimensions are cyclic (0/1) and
   the n[d] + 1 cell interfaces of each dimension. Returns 0 on success. */
int  radmc_engine_set_regular_grid(int coord,
    const int                         n[3],
    const int                         cyclic[3],
    const double                     *xi0,
    const double                     *xi1,
    const double                     *xi2);

/* Copies the oct-tree (amr_style = 1) on the grid of the last
   radmc_engine_set_regular_grid, as flattened by src/bridge: nnodes nodes,
   base cell i is node i; active (0/1) per dimension; per node: first child
   (-1: leaf), cell id (-1: no leaf), level, ixyzf[3] and the neighbour node
   at the lower and upper face of each dimension, nbr[6] (-1: none).
   Returns 0 on success. */
int  radmc_engine_set_octree(int nnodes,
    const int                   active[3],
    const int                  *child0,
    const int                  *cell,
    const int                  *level,
    const int                  *ixyzf,
    const int                  *nbr);

/* Cell fields, Fortran arrays a(ncomp, ncells) */
enum {
    RADMC_FIELD_RHO_DUST       = 0, /* dustdens(ispec, icell) */
    RADMC_FIELD_T_DUST         = 1, /* dusttemp(ispec, icell) */
    RADMC_FIELD_VOLUME         = 2, /* cellvolume(icell) */
    RADMC_FIELD_GRAINALIGN_DIR = 3, /* grainalign_dir(3, icell) */
    RADMC_FIELD_GRAINALIGN_EFF = 4, /* grainalign_eff(icell) */
    RADMC_FIELD_T_GAS          = 5, /* gastemp(icell) */
    RADMC_FIELD_N_ELECTRON     = 6, /* electron_numdens(icell) */
    RADMC_FIELD_N_ION          = 7, /* ion_numdens(icell) */
    /* sources_get_src_alp's src(inu, 1) and alp(inu), per cell, for some
       frequencies (stellar sources, userdef_srcalp) */
    RADMC_FIELD_CELL_SRC       = 8,
    RADMC_FIELD_CELL_ALP       = 9,
    /* lines */
    RADMC_FIELD_N_MOLEC        = 10, /* gas_chemspec_numberdens(ispec, icell) */
    RADMC_FIELD_GAS_VELOCITY   = 11, /* gasvelocity(3, icell) */
    RADMC_FIELD_MICROTURB      = 12, /* lines_microturb(icell) */
    RADMC_FIELD_LEVELPOP       = 13, /* lines_levelpop(ilevsub, ispec, icell):
                                        ncomp = nrlevels_subset_max * nspec */
    /* non-LTE populations */
    RADMC_FIELD_COLLPARTNER    = 14, /* collpartner_numberdens(ipartner,
                                        icell): by partner name */
    RADMC_FIELD_ESCPROB_LENGTH = 15, /* lines_escprob_lengthscale(icell) */
    RADMC_FIELD_NLTE_MASER     = 16, /* 1 in cells with masers (lines_mode
                                        -3, -4), else 0 */
    RADMC_FIELD_LORENTZ_DELTA  = 17, /* the Lorentz width of each cell
                                        (userdef_compute_lorentz_delta) */
    RADMC_NFIELDS
};

/* Lets the engine read the cell field a in place, without a copy. Call it
   again whenever a changes or is reallocated: the engine then refreshes
   its device copy, and only then. Returns 0 on success. */
int radmc_engine_set_field(int field,
    const double              *a,
    long long                  ncells,
    int                        ncomp);

/* Copies the dust opacities: the global frequency grid freq[nfreq] and
   kabs, ksca, g as Fortran arrays (nfreq, nspec); and, for species s
   whose opacity file has its own grid, its nown[s] points (0: none), all
   species concatenated in ofreq, okabs, oksca, og. Returns 0 on success. */
int radmc_engine_set_dust_opacity(int nspec,
    int                               nfreq,
    const double                     *freq,
    const double                     *kabs,
    const double                     *ksca,
    const double                     *g,
    const int                        *nown,
    const double                     *ofreq,
    const double                     *okabs,
    const double                     *oksca,
    const double                     *og);

/* Tables, Fortran arrays a(n0, n1) with any further dimensions folded into
   n1. Sources, as montecarlo_compute_total_luminosities leaves them: */
enum {
    RADMC_TABLE_SOURCE_TOTALS = 0,  /* starlumtot, extlumtot, heatsourcelumtot,
                                       stellarsrclumtot, mc_bc_lumall */
    RADMC_TABLE_CONTSPH,            /* grid_contsph_x, _y, _z, _r */
    RADMC_TABLE_STAR_POS,           /* star_pos(3, nstars) */
    RADMC_TABLE_STAR_R,             /* star_r(nstars) */
    RADMC_TABLE_STAR_LUM,           /* star_lum(nstars) */
    RADMC_TABLE_STAR_FRACLUM,       /* star_fraclum(nstars) */
    RADMC_TABLE_STAR_LUMCUM,        /* star_lumcum(nstars + 1) */
    RADMC_TABLE_STAR_SPEC_CUM,      /* star_spec_cum(nfreq + 1, nstars) */
    RADMC_TABLE_ILLUM_COSTHETA,     /* illum_costheta(nillum) */
    RADMC_TABLE_ILLUM_PHI,          /* illum_phi(nillum) */
    RADMC_TABLE_ILLUM_FLUXTOT,      /* illum_fluxtot(nillum) */
    RADMC_TABLE_ILLUM_FLUXTOT_CUM,  /* illum_fluxtot_cum(nillum + 1) */
    RADMC_TABLE_ILLUM_SPEC_CUM,     /* illum_flux_unprojected_cum(nfreq + 1,
                                       nillum) */
    RADMC_TABLE_EXTLUM_CUM,         /* extlum_intens_cum(nfreq + 1) */
    RADMC_TABLE_HEATSOURCE_CUM,     /* heatsource_cum(ncells + 1) */
    RADMC_TABLE_STELLARSRC_LUMCUM,  /* stellarsrc_lumcum(ncells + 1) */
    RADMC_TABLE_STELLARSRC_DENS,    /* stellarsrc_dens(ntempl, ncells) */
    RADMC_TABLE_STELLARSRC_TEMPLUM, /* stellarsrc_templateslum(ntempl) */
    RADMC_TABLE_STELLARSRC_SPECCUM, /* stellarsrc_speccum(nfreq + 1, ntempl) */
    RADMC_TABLE_BC_LUMCUM,          /* mc_bc_lumcum(7) */
    RADMC_TABLE_BC_CUMSPEC,         /* mc_bc_cumspec(nfreq + 1, 2, 3) */
    /* Emission, as make_emiss_dbase and mrw_make_planckopac_dbase leave it */
    RADMC_TABLE_DB_TEMP,          /* db_temp(ntemp) */
    RADMC_TABLE_DB_ENERTEMP,      /* db_enertemp(ntemp, nspec) */
    RADMC_TABLE_DB_LOGENERTEMP,   /* db_logenertemp(ntemp, nspec) */
    RADMC_TABLE_DB_CUMULNORM,     /* db_cumulnorm(nfreq + 1, ntemp, nspec) */
    RADMC_TABLE_MRW_TEMP,         /* mrw_db_temp(ntemp) */
    RADMC_TABLE_MRW_KAPPA_PLANCK, /* mrw_db_kappa_abs_planck(ntemp, nspec) */
    /* Aligned grains, as montecarlo_init leaves them (alignment_mode > 0) */
    RADMC_TABLE_ALIGN_MU,      /* mc_align_mu(munr) */
    RADMC_TABLE_ALIGN_ORTH,    /* mc_align_orth(munr, mc_nrfreq, nspec) */
    RADMC_TABLE_ALIGN_PARA,    /* mc_align_para(munr, mc_nrfreq, nspec) */
    RADMC_TABLE_ALIGN_OPCUMUL, /* mc_align_opcumul(munr, mc_nrfreq, nspec) */
    /* Spherical ray stepping, as amrray_initialize leaves them */
    RADMC_TABLE_RAY_SINTSQ1, /* amrray_finegrid_sintsq1(nxyzfmax, 0:levelmax) */
    RADMC_TABLE_RAY_SINTSQ2, /* amrray_finegrid_sintsq2, same */
    RADMC_TABLE_RAY_COSTSQ1, /* amrray_finegrid_costsq1, same */
    RADMC_TABLE_RAY_COSTSQ2, /* amrray_finegrid_costsq2, same */
    RADMC_TABLE_RAY_SINP1,   /* amrray_finegrid_sinp1, same */
    RADMC_TABLE_RAY_SINP2,   /* amrray_finegrid_sinp2, same */
    RADMC_TABLE_RAY_COSP1,   /* amrray_finegrid_cosp1, same */
    RADMC_TABLE_RAY_COSP2,   /* amrray_finegrid_cosp2, same */
    RADMC_TABLE_RAY_EDGES,   /* amrray_sint1, _sint2, _cost1, _cost2, _sinp1,
                                _sinp2, _cosp1, _cosp2, theta1_sgn,
                                theta2_sgn, thetagrid_cross_equator (0/1),
                                amrray_mirror_equator (0/1), amr_ydim,
                                amr_zdim */
    RADMC_TABLE_RAY_SPHERES, /* stars as spheres (5, amrray_spheres_nr):
                                radius, x, y, z, outside the grid (0/1) */
    /* Tabulated scattering, as montecarlo_init leaves it (scattering_mode
       >= 3), on the Monte Carlo frequencies */
    RADMC_TABLE_SCAT_MUI,     /* scat_mui_grid(munr) */
    RADMC_TABLE_SCAT_ZMATRIX, /* zmatrix(munr, nfreq, 6, nspec) */
    RADMC_TABLE_SCAT_ZCUMUL,  /* zcumul(munr, nfreq, 2, nspec) */
    RADMC_TABLE_SCAT_KAPPA_S, /* kappa_s(nfreq, nspec) (montecarlo_module) */
    /* The Monte Carlo's own */
    RADMC_TABLE_MC_KAPPA_A, /* kappa_a(nfreq, nspec) (montecarlo_module) */
    RADMC_TABLE_MC_THERMEMIS_CUM, /* mc_cumulthermemis(ncells + 1), at the
                                     frequency of the run */
    RADMC_TABLE_MC_KAPPA_G,  /* kappa_g(nfreq, nspec) (montecarlo_module) */
    RADMC_TABLE_SCAT_THETAI, /* scat_thetai_grid(munr) */
    RADMC_TABLE_POL_PHI,     /* pol_lin, pol_intcos2phi, pol_intsin2phi
                                (pol_nphi + 1, 3) (polarization_module) */
    RADMC_TABLE_MRW_FREQ,    /* freq_nu, freq_dnu (nfreq, 2) */
    RADMC_TABLE_BC_EPS,      /* epsdist of the thermal boundaries (2, 3), as
                                walk_full_path_* compute it */
    /* Aligned grains at the camera's frequencies, as sources_init leaves
       them */
    RADMC_TABLE_CAM_ALIGN_MU,   /* sources_align_mu(munr) */
    RADMC_TABLE_CAM_ALIGN_ORTH, /* sources_align_orth(munr, nfreq, nspec) */
    RADMC_TABLE_CAM_ALIGN_PARA, /* sources_align_para(munr, nfreq, nspec) */
    /* Second order, as sources_compute_snualphanu_at_vertices leaves them
       (one frequency) */
    RADMC_TABLE_VERTEX_SNU, /* sources_vertex_snu(nvertices_max, ns) */
    RADMC_TABLE_VERTEX_ANU, /* sources_vertex_anu(nvertices_max) */
    /* find_starlight_interpol at the camera's frequencies (stars as
       spheres) */
    RADMC_TABLE_CAM_STARLIGHT, /* (camera_nrfreq, nstars) */
    /* line data (lines_module), per species ispec */
    RADMC_TABLE_LINE_UMASS,     /* lines_umass(nspec) */
    RADMC_TABLE_LINE_NU0,       /* lines_nu0(maxnrlines, nspec) */
    RADMC_TABLE_LINE_AUD,       /* lines_aud(maxnrlines, nspec) */
    RADMC_TABLE_LINE_ENERGY,    /* lines_level_energy_cminv(maxnrlevels,
                                   nspec) */
    RADMC_TABLE_LINE_GDEG,      /* lines_level_gdeg(maxnrlevels, nspec) */
    RADMC_TABLE_LINE_LL_EUP,    /* lines_linelist_eup(maxnrlines, nspec) */
    RADMC_TABLE_LINE_LL_EDOWN,  /* lines_linelist_edown, same */
    RADMC_TABLE_LINE_LL_GUP,    /* lines_linelist_gup, same */
    RADMC_TABLE_LINE_LL_GDOWN,  /* lines_linelist_gdown, same */
    RADMC_TABLE_LINE_PART_TEMP, /* lines_partition_temperature(ntempmax,
                                   nspec) */
    RADMC_TABLE_LINE_PART_FUNC, /* lines_partition_function, same */
    RADMC_TABLE_LINE_COLL_TEMP, /* lines_collisions_temperatures(ntempmax,
                                   npartmax, nspec) */
    RADMC_TABLE_LINE_COLL_RATE, /* lines_collisions_rates(ntempmax,
                                   ntransmax, npartmax, nspec) */
    /* Doppler catching (second order): sources_vertex_doppler, _turb,
       _temp, then the active lines' sources_vertex_line_nup and _ndown */
    RADMC_TABLE_VERTEX_LINE, /* (nvertices_max, 3 + 2 nactive) */
    RADMC_NTABLES
};
enum {
    RADMC_ITABLE_CELLINDEX = 0,  /* cellindex(ncells): icell -> cell index */
    RADMC_ITABLE_STAR_CELL,      /* star_cellindex(nstars) */
    RADMC_ITABLE_STAR_SPHERE,    /* star_sphere (0/1) */
    RADMC_ITABLE_RAY_SPHIDX,     /* amrray_spheres_sphidx(nrleafs): spheres
                                    in the cell, 0 none, isph one, -1 more */
    RADMC_ITABLE_CELL_CORNERS,   /* amr_cell_corners(2, 2, 2, ncells) */
    RADMC_ITABLE_LINE_SPECIES,   /* (6, nspec): fullmolec (0/1), nrlevels,
                                    nrlines, nrlevels_subset, nrlines_subset,
                                    partition_ntemp */
    RADMC_ITABLE_LINE_LEVELUP,   /* lines_levelup(maxnrlines, nspec) */
    RADMC_ITABLE_LINE_LEVELDOWN, /* lines_leveldown, same */
    RADMC_ITABLE_LINE_LEVSUB,    /* lines_levels_subset(maxnrlevels, nspec) */
    RADMC_ITABLE_LINE_ACTIVE,    /* the image's active lines (4, nact):
                                    ispec, iline (0-based), the populations
                                    of the upper and lower level (Formal) */
    RADMC_ITABLE_LINE_COLL,      /* (4, npartmax * nspec): ntemp, ntrans of
                                    each partner; npartners_used (first
                                    partner of each species); its partner
                                    name (lines_collisions_partners: the
                                    COLLPARTNER component, 1-based) */
    RADMC_ITABLE_LINE_COLL_UP,   /* lines_collisions_levelup(ntransmax,
                                    npartmax, nspec) */
    RADMC_ITABLE_LINE_COLL_DOWN, /* lines_collisions_leveldown, same */
    RADMC_NITABLES
};

/* Copies table id; n0 = n1 = 0 removes it. Returns 0 on success. */
int radmc_engine_set_table(int id, const double *a, long long n0, long long n1);
int radmc_engine_set_itable(int id, const int *a, long long n0, long long n1);

/* The thermal Monte Carlo (Bjorkman & Wood): nphot photons from the stars
   (luminosities lum(nstars), total starlum) and the other sources (the
   RADMC_TABLE_SOURCE_TOTALS), iranfreqmode = interpolate,
   coupled: itempdecoup = 0, scatmode: scattering_mode (1-5); mrw: NULL,
   or the modified random walk's mrw_count_trigger, _enthres, _tauthres,
   _gamma, _taustepback, _tempthres (needs the MRW tables); adds the
   absorbed energies to cumulener[spec + nspec * cell] and the
   escaped photons to integerspec(nfreq); if photcount is not NULL
   (debug_write_stats), the photons through each cell to photcount[cell]
   (mc_iphotcount). Needs the grid, the fields
   RHO_DUST and VOLUME, the sources, the spheres, the Monte Carlo
   opacities and the emission tables. Returns 0 on success; nstop gets the
   photons not launched (where Fortran stops). */
int radmc_engine_run_thermal(long long nphot,
    const double                      *lum,
    double                             starlum,
    int                                weighted,
    int                                mirror,
    int                                interpolate,
    int                                coupled,
    int                                scatmode,
    const double                      *mrw,
    int                                seed,
    double                            *cumulener,
    double                            *integerspec,
    double                            *photcount,
    long long                         *nstop,
    char                              *msg,
    int                                len);

/* The monochromatic Monte Carlo at Monte Carlo frequency inu (0-based):
   nphot photons, from the stars (luminosities lum(nstars), total starlum),
   the dust's thermal emission (therm, cumulative
   RADMC_TABLE_MC_THERMEMIS_CUM) and the other sources at inu (the
   RADMC_TABLE_SOURCE_TOTALS); adds the mean intensity to
   meanint[inu + ld * cell]. maxscat: mc_max_nr_scat_events (< 0: no
   limit); tallied only from scattering selfirst to sellast
   (selectscat_iscat_first, _last; 1 = before the first), scatmode:
   scattering_mode (1-5). fixed: fixed-point tallies (tally_mode = fixed), the
   same for any number of threads. aligned: alignment_mode > 0 (needs the ALIGN
   tables and GRAINALIGN fields). obs: if not null, adds instead the scattering
   source towards the direction obs[0..2] (mcscat_dirs(:, 1)) to meanint, as
   mcscat_scatsrc_iquv(inu, cell, 1, 1); with scatmode 4, 5 also its Q (about
   obs[3..5], mcscat_svec(:, 1)), U and V at meanint[... + ldq * k]; nphi > 0
   (dust_2daniso_nphi, scatmode 5): for nphi + 1 azimuths d, at k + 4 * d.
   nevents gets the scattering events (ieventcounttot). Needs the grid, the
   fields RHO_DUST and VOLUME, the sources, the spheres and the Monte Carlo
   opacities. Returns 0 on success; nstop gets the photons not launched (where
   Fortran stops). */
int radmc_engine_run_mono(int inu,
    long long                 nphot,
    const double             *lum,
    double                    starlum,
    double                    therm,
    double                    maxtauabs,
    int                       maxscat,
    int                       selfirst,
    int                       sellast,
    int                       scatmode,
    int                       nphi,
    int                       weighted,
    int                       mirror,
    int                       seed,
    int                       fixed,
    int                       aligned,
    const double             *obs,
    long long                *nevents,
    double                   *meanint,
    long long                 ld,
    long long                 ldq,
    long long                *nstop,
    char                     *msg,
    int                       len);

/* A rectangular image (camera_make_rect_image
   with camera_compute_one_pixel's sub-pixeling, dust only; Cartesian and
   spherical grids). cam: camera_pointing_position (3), cos and sin of
   posang, theta and phi, star_maxexterndist, then a local observer: 1 if
   camera_localobserver, camera_observer_position (3),
   camera_localobs_projection, cos and sin of camera_localobs_zenith; pix: nx,
   ny, camera_nrrefine; zoom: camera_zoomcenter_x, _y, pdx, pdy,
   camera_refine_criterion, camera_min_drr, _max_dangle, _min_dangle,
   _spher_cavity_relres, camera_tracemode (1, -1 tracecolumn, -2 tracetau),
   camera_tausurface (tausurf only), 1 with dust (rt_incl_dust; 0: no
   kappa_a, kappa_s, scat), 1 with free-free (rt_incl_gascont and
   _freefree), 1 to take src and alp from the fields CELL_SRC and CELL_ALP
   instead, the frequency (0-based) of their first component, the Stokes
   components ns (1; 4: camera_stokesvector), nrcellsmax, 1 with aligned
   grains (alignment_mode; then the CAM_ALIGN tables and the GRAINALIGN
   fields), camera_dir (3), camera_svec (3), 1 for second order (camera_
   secondorder, inu0 == inu1; then the VERTEX tables, and for an oct-tree
   CELL_CORNERS), sources_interpol_jnu (0/1), amr_xdim, _ydim, _zdim,
   camera_maxdphi (spherical second order; 0: none), stars as spheres (0/1;
   then RAY_SPHERES, CAM_STARLIGHT), camera_incl_stars,
   camera_starsphere_nrpix, 1 with lines (rt_incl_lines; then the LINE
   tables and fields, T_GAS, GAS_VELOCITY), 1 for lines_mode -1 (LTE on the
   fly), 1 with MICROTURB, the subset size of LEVELPOP (0: none), 1 with
   N_MOLEC, 1 with NLTE_MASER (lines_mode -3, -4: lines_maser_warning where
   a ray crosses a cell with masers), 1 for the Voigt profile (then
   LORENTZ_DELTA), 1 for populations from the device hook
   radmc_userdef_levelpop (lines_mode -2; see
   radmc_engine_has_userdef_levelpop), then for Doppler catching 1 (then
   VERTEX_LINE), camera_catch_doppler_resolution, lines_widthmargin and
   lines_ray_lorentz_delta(1). freq;
   i0 (nfreq, ns) the initial
   intensity; kappa_a, kappa_s (nfreq, nspec) as
   sources_dustkappa_a, _s; scat (nsrc, nrcellsmax, ns): the scattering
   source, nsrc 1 (monochromatic) or nfreq; nsrc 0: none. Frequencies
   inu0..inu1 (0-based). image (nx, ny, nfreq, ns) as
   camera_rect_image_iquv; stats: (sub)pixels traced
   (camera_subpixeling_npixtot), used
   (_npixfine), rays where Fortran would loop forever, 1 if a pixel needed
   more refinement than allowed (camera_warn_resolution), 1 if the optical
   depth exceeded 1e14 camera_tausurface (tausurf), rays where Fortran
   stops finding the tau surface (STOP 9223), 1 where Fortran sets
   lines_maser_warning, 1 if a temperature is below a partition table
   (lines_pfunc_outofrange) plus 2 if one is beyond it (Fortran stops).
   Needs the grid,
   the fields RHO_DUST and T_DUST (with dust), T_GAS, N_ELECTRON and N_ION
   (with free-free), and for spherical grids the
   RADMC_TABLE_RAY_* tables. Returns 0 on success. */
int radmc_engine_render_rect(const double *cam,
    const int                             *pix,
    const double                          *zoom,
    int                                    nfreq,
    int                                    inu0,
    int                                    inu1,
    const double                          *freq,
    const double                          *i0,
    const double                          *kappa_a,
    const double                          *kappa_s,
    const double                          *scat,
    int                                    nsrc,
    double                                *image,
    long long                             *stats,
    char                                  *msg,
    int                                    len);

/* The tau surface (camera_make_rect_image with tausurf): pixel centres only
   (pix[2] unused), traced twice; zoom[9] -3, zoom[10] camera_tausurface.
   image (nx, ny, nfreq) as camera_rect_image_iquv(:, :, :, 1) (only), the depth
   of the surface (camera_dstop), xyz (nx, ny, nfreq, 3) as
   camera_tausurface_x, _y, _z; -1e91 where a ray has none. Otherwise as
   radmc_engine_render_rect. */
int radmc_engine_render_tausurf(const double *cam,
    const int                                *pix,
    const double                             *zoom,
    int                                       nfreq,
    int                                       inu0,
    int                                       inu1,
    const double                             *freq,
    const double                             *i0,
    const double                             *kappa_a,
    const double                             *kappa_s,
    const double                             *scat,
    int                                       nsrc,
    double                                   *image,
    double                                   *xyz,
    long long                                *stats,
    char                                     *msg,
    int                                       len);

/* Rays from image points pxy (n pairs px, py), as
   camera_make_circ_image_sub traces them: no sub-pixeling; otherwise as
   radmc_engine_render_rect (zoom[0..4] unused). image (n, nfreq, ns). */
int radmc_engine_render_points(const double *cam,
    int                                      n,
    const double                            *pxy,
    const double                            *zoom,
    int                                      nfreq,
    int                                      inu0,
    int                                      inu1,
    const double                            *freq,
    const double                            *i0,
    const double                            *kappa_a,
    const double                            *kappa_s,
    const double                            *scat,
    int                                      nsrc,
    double                                  *image,
    long long                               *stats,
    char                                    *msg,
    int                                      len);

/* LTE level populations (lines_mode 1) of every cell, into the Fortran
   array pop = lines_levelpop(nsubmax, nspec, ncells), from the line tables
   and the fields T_GAS and N_MOLEC: the stored levels of the species with
   level data, the rest of pop as it was. *below: some temperature is at
   or below a partition table (lines_pfunc_outofrange); *above: beyond one
   (Fortran stops; pop is then incomplete). Returns 0, or 1 with msg. */
int radmc_engine_lte_levelpop(double *pop,
    int                               nsubmax,
    int                              *below,
    int                              *above,
    char                             *msg,
    int                               len);

/* 1 if the engine was built with a device hook radmc_userdef_levelpop
   (CMake RADMC_USERDEF_DEVICE: a header defining
   RADMC_HD double radmc_userdef_levelpop(int ispec, int ilevel, int index,
   double x, double y, double z, double numberdens), the population of
   level ilevel of species ispec in cell index (all 1-based, as
   userdef_compute_levelpop's) at the point x, y, z), else 0 */
int radmc_engine_has_userdef_levelpop(void);

/* lines_mode 3 (LVG) or 4 (optically thin) populations of every cell, as
   lines_compute_and_store_local_populations computes them, into pop
   (lines_levelpop(nsubmax, nspec, ncells)). ip: lines_mode, maxiter,
   amr_xdim, _ydim, _zdim, maxnrlevels, maxnrlines, npartmax, ntransmax,
   nsubmax, 1 for all levels (pop (nsubmax = maxnrlevels, nspec, ncells),
   for lines_mode -3, -4) or 0 for the stored subset; dp: convcrit,
   solving_speed, tbg. Needs the LINE and COLL tables, T_GAS, N_MOLEC,
   COLLPARTNER, GAS_VELOCITY (mode 3), MICROTURB and ESCPROB_LENGTH (if
   present), the grid. flags (per cell, out): 1 = Fortran must recompute it (it
   would print), 2 = masers, 4 = beyond a collision table (Fortran stops). stats
   (out): LVG iterations and solves of the cells not flagged 1 or 4; ilevmax
   (nspec, in/out): the highest level populated above 1e-15, maximized over
   those cells. */
int radmc_engine_nlte_levelpop(const int *ip,
    const double                         *dp,
    double                               *pop,
    int                                  *flags,
    double                               *stats,
    int                                  *ilevmax,
    char                                 *msg,
    int                                   len);

#ifdef __cplusplus
}
#endif

#endif
