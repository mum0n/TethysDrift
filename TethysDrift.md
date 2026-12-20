---
title: "Biophysical Drivers of Snow Crab (*Chionoecetes opilio*) Larval Dispersal and Demographic Connectivity Across the Scotian Shelf"
subtitle: "A coupled TethysFlow--TethysDrift Lagrangian modelling framework"
author:
  - name: Jae S. Choi
    affiliation: Fisheries and Oceans Canada, Bedford Institute of Oceanography, Dartmouth, Nova Scotia, Canada
    orcid: 0000-0003-3632-5723
date: "2026"
bibliography: references.bib
citeproc: true
documentclass: article
papersize: letterpaper
fontsize: 11pt
geometry: margin=2.5cm
colorlinks: true
linkcolor: NavyBlue
urlcolor: RoyalBlue
keywords:
  - Chionoecetes opilio
  - Lagrangian particle tracking
  - Oceananigans.jl
  - Diel Vertical Migration
  - Degree-day phenology
  - Scotian Shelf
  - Population connectivity
---

**Target journal**: *Canadian Journal of Fisheries and Aquatic Sciences* / *Progress in Oceanography*

---

# Abstract

Snow crab (*Chionoecetes opilio*) is a stenothermal, subarctic decapod crustacean whose southern commercial range limit in the Northwest Atlantic lies on the Scotian Shelf. Spatial recruitment and population persistence across Fisheries and Oceans Canada Crab Fishing Areas (CFAs 20--22, 23--24, and 4X) depend on the coupling between shelf-scale circulation, maternal hatching phenology, vertical larval behavior, temperature-regulated development, and the availability of cold benthic nursery habitat at settlement.

This study documents and applies a coupled biophysical modeling framework separating 3D hydrostatic free-surface ocean hydrodynamics (`TethysFlow`, built on `Oceananigans.jl`) from offline individual-based Lagrangian larval tracking (`TethysDrift`), with physiological parameterizations harmonized to a sibling benthic population model (`TethysBio`). The ocean half integrates a $2.0\text{ km}$ shelf-aligned Lambert Conformal Conic grid (23 stretched vertical levels to $400\text{ m}$) forced by ETOPO/NWA bathymetry, ERA5 hourly atmospheric fluxes, TPXO9 boundary tides ($M_2, S_2, N_2$), and GLORYS12V1 lateral boundary relaxation across a $50\text{ km}$ sponge zone. The Lagrangian half steps individual larvae at $\Delta t = 300\text{ s}$ through the realized 4D flow fields using an Euler--Maruyama stochastic differential equation incorporating logarithmic bottom boundary layer shear, passive gravitational sinking, Visser diffusive pseudo-drift, post-hatch active ascent, stage-dependent Diel Vertical Migration (DVM), Arrhenius-weighted January--April hatching, per-stage degree-day molting ($270\,^\circ\text{C}\cdot\text{d}$ above $T_0 = -1.5\,^\circ\text{C}$ with a Poisson-CDF ecdysis hazard and calendar floor), and $M_2$-filtered benthic settlement criteria.

Under the verified baseline climatology run ($n = 1200$ benthic shelf releases, `2020-01-01` start, zero land crossings across all 70 closed Natural Earth 10m shoreline polygons, zero clamped velocity steps, and background pelagic predation disabled as `larval_baseline_hazards = [0, 0, 0]` to isolate transport, competence, and nursery-habitat filtering), larvae hatch between days $0.8$ and $116.2$ (median day $47.2$, 17 February) and settle successfully at a zero-pelagic-mortality rate of $41.9\%$ ($503/1200$) across the full domain, rising to $56.4\%$ ($392/695$) when filtered to releases originating in viable benthic snow crab habitat ($\text{HSI} > 0$, depth $10\text{--}500\text{ m}$, bottom $T \le 7.0\,^\circ\text{C}$). Among viable-habitat recruits, realized Pelagic Larval Duration (PLD) is $177.5 \pm 32.9\text{ d}$ (median settlement 22 August; mean pelagic temperature $3.07 \pm 1.83\,^\circ\text{C}$) with a net settled displacement of $202.4 \pm 125.9\text{ km}$. Filtering to viable-habitat releases reveals that $100\%$ of CFA North shelf releases ($39/39$) and $62.9\%$ of CFA South releases ($276/439$) lie in viable habitat, whereas only $8.1\%$ of CFA 4X shelf releases ($20/247$) do; within viable habitat, CFA South retains $0.559$ (95\% CI $[0.462, 0.652]$) of its surviving recruits, CFA North exports $0.474$ ($[0.266, 0.688]$) to CFA South and retains $0.211$ ($[0.076, 0.426]$), and CFA 4X exhibits $35.0\%$ survival ($7/20$) with a local-retention point estimate of $1.000$ ($[0.708, 1.000]$). These baseline transition matrices and the accompanying climate-perturbation experimental design establish a mechanistic basis for spatial stock assessment, harvest control rules, and marine protected area evaluation on the Scotian Shelf.

---

# 1. Introduction

There are two complementary ways to represent recruitment connectivity in marine metapopulations: a macroscopic, empirical description of stock-level abundance and spatial correlation, and a microscopic, mechanistic description of individual larval trajectories advected through a time-varying three-dimensional ocean. In fisheries management, harvest boundaries are typically drawn at macroscopic administrative scales, whereas the physical and physiological processes that determine whether a hatched larva recruits to a natal bank or is exported downstream operate at fine spatial ($1\text{--}10\text{ km}$) and temporal (minutes to days) scales. Linking these two scales requires an explicit, auditable biophysical representation in which physical forcing, biological rate laws, and spatial boundaries are stated without hidden defaults.

The snow crab (*Chionoecetes opilio*, Brachyura: Oregoniidae) is a cold-water stenothermal decapod distributed across the North Pacific, Bering Sea, and Northwest Atlantic, where it functions as a keystone benthic predator and supports high-value commercial fisheries [@lovrich1995; @saintemarie1996; @saintemarie1999]. In the Northwest Atlantic, the Scotian Shelf and eastern Gulf of Maine constitute the southern limit of commercial viability [@tremblay1997; @boudreau2011; @choi2012]. Because juvenile and adult snow crab are physiologically constrained to cold benthic waters (generally $< 3\text{--}4\,^\circ\text{C}$, with early benthic tolerance extending to $\sim 6\text{--}7\,^\circ\text{C}$), spatial recruitment across the shelf is governed by three coupled stages:

- maternal brooding and spring egg hatching phenology (January--April on the Scotian Shelf, peaking near March);
- planktonic advective--diffusive transport during three pelagic larval stages (Zoea I, Zoea II, and Megalopa), modulated by stage-specific vertical swimming and temperature-dependent development;
- benthic habitat suitability (depth and tidally filtered seabed temperature) at the time megalopae reach metamorphic competence and descend to settle as Instar I juveniles.

![Annual biological and management seasonal cycles of Scotian Shelf snow crab.](media/snowcrab_seasonal_cycles.png)

## 1.1 Physical Oceanographic Setting of the Scotian Shelf

The Scotian Shelf is a topographically irregular continental shelf bounded by the Laurentian Channel to the northeast, the Northeast Channel and Gulf of Maine to the southwest, and the continental slope to the southeast [@loder1997; @hannah2001]. Its bathymetry alternates between deep inner and central basins (Emerald, LaHave, and Sambro Basins, $> 250\text{ m}$), shallow outer offshore banks (Western, Sable Island, Middle, Banquereau, and Browns Banks, $30\text{--}80\text{ m}$), and cross-shelf saddles and canyons (Scotian Gulf, The Gully). Shelf circulation is structured by four interacting dynamical regimes:

- the southwestward **Nova Scotia Current (NSC)** along the inner shelf, driven by low-salinity buoyancy outflow exiting the Gulf of St. Lawrence through Cabot Strait;
- the **Labrador Current** shelf-break jet along the outer slope, interacting with offshore **Gulf Stream warm-core rings** (anticyclonic eddies in the Slope Sea) that drive episodic intrusions of warm, saline slope water through Northeast Channel, Scotian Gulf, The Gully, and Laurentian Channel;
- energetic barotropic **$M_2$ and $S_2$ tidal currents** over shallow offshore banks and the Bay of Fundy approaches, generating non-linear tidal rectification, anticyclonic bank gyres, and localized tidal mixing fronts [@simpson1974; @garrett1978; @loder1986; @egbert2002];
- seasonal three-layer vertical stratification featuring a warm summer surface mixed layer, a persistent sub-surface **Cold Intermediate Layer (CIL)** ($50\text{--}150\text{ m}$), and deeper warm slope water in the shelf basins.

![Northwest Atlantic and Maritimes regional circulation, bathymetry, and warm-core ring pathways.](media/nw_atlantic_maritimes_circulation.png)

![Scotian Shelf circulation, bathymetric landmarks, and administrative Crab Fishing Area (CFA) boundaries.](media/maritimes_consolidated_circulation_areas.png)

## 1.2 Rapid Warming in the Northwest Atlantic

Continental shelf waters of the Northwest Atlantic are warming substantially faster than the global ocean mean [@saba2016; @loder2015; @brickman2018]. Downscaled CMIP6 projections for the Scotian Shelf indicate progressive upper-ocean warming ($\Delta\text{SST} \approx +1.1\text{ to }+3.5\,^\circ\text{C}$ by mid-century), sub-surface CIL warming and volume contraction, surface freshening ($\Delta S \approx -0.25\text{ to }-0.85\text{ PSU}$) that strengthens vertical density stratification, and an increasing frequency of transient marine heatwaves [@oneill2016; @hobday2016]. Because snow crab embryonic incubation, pelagic larval duration (PLD), pelagic survival, and benthic nursery suitability are all sensitive functions of temperature [@kuhn2011; @ouellet2018], warming alters both the duration of pelagic transport and the spatial footprint of viable settlement habitat.

## 1.3 Study Objectives and Mechanistic Hypotheses

This work consolidates the mathematical formulation, software architecture, parameter audit, and baseline climatology results of the coupled `TethysFlow`--`TethysDrift` biophysical modeling system. The investigation addresses three mechanistic questions:

- **Physical--behavioral coupling**: How do post-hatch ascent, stage-dependent Diel Vertical Migration (DVM), bottom boundary layer shear, and sub-grid vertical mixing interact with realistic 3D shelf circulation and tidal rectification to govern net dispersal distance, shelf retention, and lateral domain export?
- **Inter-CFA demographic connectivity**: Under contemporary climatological forcing on the Scotian Shelf, what are the realized source--sink transition probabilities ($P_{ij}$), self-retention rates ($S_i$), and export fractions ($E_i$) across Fisheries and Oceans Canada Crab Fishing Areas (CFA North 20--22, CFA South 23--24, CFA 4X, and offshore waters)?
- **Sensitivity to ocean warming**: Under downscaled CMIP6 warming regimes and marine heatwaves, how does temperature-driven shortening of PLD interact with upper-ocean thermal stress and benthic nursery warming to shift recruitment connectivity and southern range margins?

---

# 2. Materials and Methods

## 2.1 Model Structure in Plain Terms

At its core, the modeling system asks a simple question: *if a snow crab egg hatches at a given point on the Scotian Shelf seabed in late winter or spring, where do ocean currents carry the larva, how fast does water temperature drive it through its pelagic stages, and does it reach a cold benthic nursery before leaving the shelf or dying?*

To answer that question without entangling ocean physics, larval biology, and stock-level population dynamics in a single monolithic code base, the system is organized into four loosely coupled layers:

- **`Tethys` (shared data registry)**: Stores all physical inputs once per machine (bathymetry, Natural Earth 10m coastlines, ERA5 winds and heat fluxes, TPXO9 tidal harmonics, GLORYS12V1 ocean boundaries) with recorded provenance hashes.
- **`TethysFlow` (3D ocean circulation model)**: Integrates the hydrostatic ocean equations (`Oceananigans.jl`) on a $2.0\text{ km}$ shelf-aligned grid with 23 depth layers and archives 3-hourly snapshots of 3D currents $(u, v, w)$, temperature $T$, and salinity $S$ into a single Zarr store (`hydrodynamics.zarr`).
- **`TethysDrift` (offline individual-based larval tracker)**: Reads the archived `hydrodynamics.zarr` store, seeds individual eggs on the shelf seabed, and steps each larva forward every $5\text{ min}$ ($\Delta t = 300\text{ s}$) through four sequential life-history phases until it settles on the seabed, dies in unsuitable habitat, or exits the model domain.
- **`TethysBio` (sibling benthic population model)**: Shares identical physiological rate constants and stage definitions with `TethysDrift` so that larval connectivity matrices ($P_{ij}$) can feed directly into stock-level recruitment without unit or parameter translation.

```text
[1. Tethys Data Registry]      Bathymetry, coastline, ERA5 atmosphere, TPXO9 tides, GLORYS12V1 boundaries
            |
            v
[2. TethysFlow: 3D Ocean]      2.0 km shelf grid, 23 z-levels, 31-day spin-up -> 517 d of 3-h (u, v, w, T, S)
            |  coupled solely by Zarr store path (`hydrodynamics.zarr`)
            v
[3. TethysDrift: Larval IBM]   Each individual larva p = 1..N follows 5 sequential states:
                                 (a) Egg on seabed (50-300 m) -> hatches Jan-Apr (warmer bottom = earlier hatch)
                                 (b) Post-hatch ascent (10 mm/s) -> swims up to -10 m surface mixed layer
                                 (c) Pelagic drift (Zoea I -> Zoea II -> Megalopa):
                                       horizontal: ocean current (with BBL shear) + turbulent diffusion
                                       vertical:   ocean w + stage DVM + passive sinking + Visser drift
                                       clock:      Arrhenius degree-days (270 DD/stage) + calendar floor
                                 (d) Settlement test (competent megalopa):
                                       suitable (-500 to -10 m, M2-filtered T_bed <= 7.0 C) -> Instar I recruit
                                       unsuitable -> settlement mortality
                                 (e) Boundary guard at every step:
                                       Natural Earth 10m coastline -> blocked (0% land occupancy)
                                       50 km lateral boundary sponge -> stopped and marked `:off_domain`
            |
            v
[4. Connectivity & Outputs]    CFA polygon classification (cfa*.dat) -> P_ij, self-retention, export,
                               Zarr/NetCDF archives, 21 diagnostic PNGs, interactive Leaflet HTML dashboard
```

| Model Component | State Variables | Driving Inputs | Dominant Scale | Output / Handoff |
| :--- | :--- | :--- | :--- | :--- |
| **Ocean (`TethysFlow`)** | $u, v, w, T, S, \eta$ | ETOPO/NWA bathy, ERA5, TPXO9, GLORYS12V1 | $2.0\text{ km}$, $30\text{--}360\text{ s}$ step, $3\text{ h}$ save | Read-only 4D `hydrodynamics.zarr` |
| **Larval Motion (`TethysDrift`)** | $\lambda_p, \phi_p, z_p$ | Trilinear-interpolated $(u, v, w)$, $\kappa_h, \kappa_v$, DVM | $300\text{ s}$ step, $6\text{ h}$ save | Strictly marine 4D particle tracks |
| **Larval Physiology (`TethysDrift`)** | Stage, $DD_{\text{stage}}$, age, $S_p$, $\bar{T}_{\text{bed}}$ | In-situ $T(\boldsymbol{x}_p, t)$, bottom $z_{\text{bed}}$ and $T_{\text{bed}}$ | Daily hazard evaluated per step | Hatch date, stage transitions, fate |
| **Connectivity Analysis** | Source/destination CFA strata | `data/cfa*.dat` polygons, terminal recruit states | Management zone ($100\text{--}400\text{ km}$) | $P_{ij}$, $S_i$, $E_i$, Taylor dispersion fields |

Decoupling the ocean and larval models by realized store path (`[storage] ocean_model`) enforces two practical invariants:

- the ocean domain, bathymetric relief, vertical levels, and calendar clock belong solely to `hydrodynamics.zarr`, preventing silent grid or time-origin drift between the physical and biological halves;
- many larval cohorts, behavioral ablations, or biological parameterizations can be tested against the same realized 4D ocean without re-running the GPU hydrodynamic integration.

To keep memory bounded on the reprojected $719 \times 640 \times 23$ geographic grid, `TethysDrift` streams `hydrodynamics.zarr` through a two-snapshot sliding window (`_FlowWindowInterpolator`) holding only the two `Float32` 3D slices bracketing the current simulation time ($\sim 340\text{ MB}$ in memory), using wet-corner-renormalized trilinear interpolation in space and linear interpolation in time.

## 2.2 Regional 3D Hydrodynamic Model (`TethysFlow`)

Hydrodynamic circulation is simulated with `Oceananigans.jl` [@ramadhan2020; @marshall1997; @vallis2017], integrating the 3D hydrostatic Boussinesq primitive equations:

$$\frac{\partial \boldsymbol{u}_h}{\partial t} + (\boldsymbol{u} \cdot \nabla)\boldsymbol{u}_h + f\hat{\boldsymbol{k}} \times \boldsymbol{u}_h = -\frac{1}{\rho_0}\nabla_h p + \nabla_h \cdot (\nu_h \nabla_h \boldsymbol{u}_h) + \frac{\partial}{\partial z}\!\left(\nu_v \frac{\partial \boldsymbol{u}_h}{\partial z}\right),$$

$$\frac{\partial p}{\partial z} = -\rho g = b \rho_0, \qquad \nabla \cdot \boldsymbol{u} = 0,$$

$$\frac{\partial T}{\partial t} + \boldsymbol{u} \cdot \nabla T = \nabla \cdot (\boldsymbol{\kappa}_T \nabla T), \qquad \frac{\partial S}{\partial t} + \boldsymbol{u} \cdot \nabla S = \nabla \cdot (\boldsymbol{\kappa}_S \nabla S),$$

where $\boldsymbol{u}_h = (u, v)$ is horizontal velocity ($\text{m s}^{-1}$), $w$ is vertical velocity ($\text{m s}^{-1}$), $f = 2\Omega \sin\phi$ is the Coriolis parameter ($\text{s}^{-1}$), $b = -g(\rho - \rho_0)/\rho_0$ is buoyancy ($\text{m s}^{-2}$), $\nu_h = 1000\text{ m}^2\text{ s}^{-1}$ and $\kappa_h = 200\text{ m}^2\text{ s}^{-1}$ are horizontal eddy viscosity and diffusivity, and vertical turbulent mixing is closed via a NEMO TKE turbulence closure.

Key configuration details of the production Scotian Shelf ocean run (`TethysFlow/configs/scotian_shelf.toml`) are:

- **Grid and topography**: A shelf-aligned Lambert Conformal Conic grid rotated $35^\circ$ counterclockwise from east, centered at $(-62.0^\circ\text{E}, 44.5^\circ\text{N})$, spanning $1056 \times 640\text{ km}$ at $2.0\text{ km}$ isotropic horizontal resolution ($528 \times 320$ cells, resolving the baroclinic Rossby radius $R_d \approx 4\text{--}8\text{ km}$). Vertically, 23 stretched layers span $0$ to $-400\text{ m}$ ($3\text{--}5\text{ m}$ resolution in the upper $20\text{ m}$, expanding smoothly through the pycnocline and CIL with adjacent thickness ratios $1.09\text{--}1.19$). Real seafloor relief from ETOPO 2022 / Northwest Atlantic bathymetry [@ncei2022; @gebco2023] is discretized via cut-cell immersed boundaries [@verzicco2023] after 10 smoothing passes, with quadratic seabed drag ($C_d = 2.5 \times 10^{-3}$).
- **Surface atmospheric forcing**: Hourly ERA5 10 m winds and bulk air--sea heat fluxes (`open_meteo`), with kinematic wind stress parameterized via Large and Pond [-@large1981] and Wu [-@wu1982]:

  $$\boldsymbol{\tau}_{\text{kin}} = \frac{\rho_{\text{air}}}{\rho_{\text{water}}} C_d(U_{10}) |\boldsymbol{u}_{10}| \boldsymbol{u}_{10}, \qquad C_d(U_{10}) = \begin{cases} 1.2 \times 10^{-3}, & U_{10} \le 11.0\text{ m s}^{-1}, \\ (0.49 + 0.065 U_{10}) \times 10^{-3}, & U_{10} > 11.0\text{ m s}^{-1}, \end{cases}$$

  and kinematic surface heat flux $J_T = -Q_{\text{net}} / (\rho_0 c_p)$ ($\rho_0 c_p \approx 4.09 \times 10^6\text{ J m}^{-3}\,^\circ\text{C}^{-1}$) supplemented by Haney SST relaxation ($40\text{ W m}^{-2}\text{ K}^{-1}$).
- **Open boundaries and tides**: All four lateral boundaries relax toward seasonal GLORYS12V1 temperature, salinity, and velocity fields across a $50\text{ km}$ lateral sponge band ($\tau_{\text{sponge}} = 3600\text{ s}$) with Flather--Chapman radiation conditions. Astronomical barotropic tides ($M_2, S_2, N_2$ from TPXO9; [@egbert2002; @pugh2014]) enter through the open boundary sponge (`placement = "boundary"`), propagating dynamically into the interior and generating the $14.77\text{ d}$ spring--neap beat cycle ($T_{\text{beat}} = T_{M_2} T_{S_2} / |T_{M_2} - T_{S_2}|$). Because tidal currents are already resolved in the archived `hydrodynamics.zarr` velocity fields, `TethysDrift` adds no separate analytic tidal velocity, avoiding double-counting.
- **Time integration and spin-up**: Adaptive Courant--Friedrichs--Lewy stepping [@courant1928] ($\text{CFL}_{\text{adv}} \le 0.45$, $\text{CFL}_{\text{wave}} \le 0.36$, $\Delta t \in [5, 360]\text{ s}$) integrates from `2019-12-01T00:00:00Z` through a 31-day December spin-up ($744\text{ h}$), archiving reprojected geographic fields (`EPSG:4326`) every 3 hours from `2020-01-01` through `2021-06-01` ($517\text{ d}$, 4137 snapshots).
- **Tidal mixing front diagnostic**: Bank-scale mixing fronts are diagnosed via the generalized Simpson--Hunter parameter [@simpson1974; @garrett1978; @loder1986]:

  $$\chi = \log_{10}\!\left(\frac{h}{U_{\text{tide}}^3 + \gamma U_{\text{wind}}^3}\right),$$

  where $h$ is water depth ($\text{m}$), $U_{\text{tide}}$ and $U_{\text{wind}}$ are tidal and wind-driven shear velocity scales ($\text{m s}^{-1}$), and $\gamma \approx 0.05$. Values $\chi < 1.5$ identify vertically well-mixed bank crests, $1.5 \le \chi \le 2.0$ mark transitional tidal mixing fronts, and $\chi > 2.0$ denote stratified shelf basins.

## 2.3 Individual-Based Lagrangian Particle Tracking SDE (`TethysDrift`)

Individual larval trajectories $\boldsymbol{x}_p(t) = (\lambda_p, \phi_p, z_p)$ are integrated at $\Delta t = 300\text{ s}$ ($5\text{ min}$, archived every $6\text{ h}$) via a stochastic Langevin equation discretized with the Euler--Maruyama scheme [@kloeden1992; @north2009; @hunter1993; @visser1997]:

$$\boldsymbol{x}_h^{n+1} = \boldsymbol{x}_h^n + \left[f_{\text{bbl}}(z^n)\,\boldsymbol{u}_h(\boldsymbol{x}^n, t^n)\right]\Delta t + \sqrt{2\kappa_h \Delta t}\,\boldsymbol{\xi}_h^n,$$

$$z^{n+1} = z^n + \left[w(\boldsymbol{x}^n, t^n) + w_{\text{swim}}(z^n, t^n) + w_{\text{sink}}(\text{stage}) + \frac{\partial \kappa_v}{\partial z}\right]\Delta t + \sqrt{2\kappa_v(z^n)\,\Delta t}\,\xi_z^n,$$

where $\boldsymbol{\xi}_h^n, \xi_z^n \sim \mathcal{N}(0, 1)$ are independent standard normal draws, horizontal eddy diffusivity is $\kappa_h = 10.0\text{ m}^2\text{ s}^{-1}$ [@okubo1971], and vertical eddy diffusivity is $\kappa_v = 10^{-4}\text{ m}^2\text{ s}^{-1}$.

- **Logarithmic Bottom Boundary Layer (BBL) shear**: Horizontal currents attenuate logarithmically within height $h_{\text{bbl}} = 10.0\text{ m}$ above the seabed ($z_0 = 10^{-3}\text{ m}$):

  $$f_{\text{bbl}}(z) = \mathrm{clamp}\!\left(\frac{\ln(\max(z_0, z - z_{\text{bed}}) / z_0)}{\ln(h_{\text{bbl}} / z_0)},\, 0,\, 1\right).$$

- **Passive gravitational sinking**: Stage-dependent negative buoyancy reflects progressive carapace calcification [@saintemarie1999; @sulkin1984]: $w_{\text{sink}} = -0.5\text{ mm s}^{-1}$ (Zoea I), $-1.0\text{ mm s}^{-1}$ (Zoea II), and $-2.5\text{ mm s}^{-1}$ (Megalopa).
- **Visser diffusive pseudo-drift**: The deterministic vertical drift term $\partial \kappa_v / \partial z$ satisfies the Fokker--Planck mass-conservation condition in inhomogeneous turbulence, preventing spurious particle accumulation in low-diffusivity pycnoclines [@visser1997].
- **Exact coastline masking and sub-grid coastal guard**: Smoothed hydrodynamic bathymetry can retain finite interpolated velocities across indented coastal bays and headlands. To guarantee strictly marine trajectories, `TethysDrift` converts Natural Earth 10m coastline geometry (`coastline.parquet`) into a complete set of closed land polygons (`_build_closed_land_polygons`): closed island rings (Cape Breton, Prince Edward Island, Newfoundland, Anticosti, Magdalen Islands) are retained directly, while open continental coastline linestrings sharing endpoints are stitched and closed through the western continental interior so all of mainland Nova Scotia, New Brunswick, Maine, Quebec, and Labrador is masked. These polygons are scanline-rasterized onto the 2D hydrodynamic wet mask (`wet2d`, requiring all four surrounding grid corners to be wet) and paired with a `coastal2d` flag on edge-intersecting cells that invokes exact Jordan-curve point-in-polygon rejection for sub-grid ($< 2\text{ km}$) headlands and islands. Vertical sea-surface and seabed boundaries are reflecting (no-flux) on $[z_{\text{bed}}, 0.0]$, and shorelines are impenetrable (no-flux).
- **Lateral domain-edge exit condition**: Any particle whose candidate step enters the lateral relaxation sponge band of width $\max(25.0, \text{buffer\_km}) = 50.0\text{ km}$ inward from the rotated hydrodynamic wet footprint is halted immediately, marked `:off_domain`, and excluded from further advection so boundary-sponge artifacts do not contaminate shelf connectivity statistics.

## 2.4 Larval Hatching Phenology, Vertical Behavior, Development, and Settlement

All physiological rate laws and parameter names in `TethysDrift` are synchronized with the sibling benthic population model `TethysBio` so pelagic and benthic dynamics share one consistent biological representation.

### A. Benthic Seeding and Arrhenius-Weighted Sole-Cohort Hatching
Ovigerous females are seeded on the continental shelf seabed within $50\text{--}300\text{ m}$ water depth, $0.5\text{--}3.0\text{ m}$ above $z_{\text{bed}}$, strictly inside the wet interior mask. Prior to hatching, individuals remain stationary in stage `:egg`. Hatch times for a single contiguous annual cohort spanning 1 January to 30 April ($\text{DOY } 1\text{--}120$) are drawn from a truncated cumulative Normal distribution ($\sigma = 20.0\text{ d}$) whose modal hatch day shifts earlier in warmer benthic water and later in colder water via a Boltzmann--Arrhenius rate factor [@kuhn2011]:

$$r(\bar{T}_{\text{bed}}) = \exp\!\left[-\frac{E_a}{k_B}\left(\frac{1}{\max(270.0,\, \bar{T}_{\text{bed}} + 273.15)} - \frac{1}{T_{\text{ref}} + 273.15}\right)\right],$$

$$\mu(\bar{T}_{\text{bed}}) = \mathrm{clamp}\!\left(\frac{60.0}{r(\bar{T}_{\text{bed}})},\, 11.0,\, 110.0\right),$$

where $E_a = 0.55\text{ eV}$ ($Q_{10} \approx 2.34$ at $3\,^\circ\text{C}$), $k_B = 8.617333 \times 10^{-5}\text{ eV K}^{-1}$, $T_{\text{ref}} = 3.0\,^\circ\text{C}$, and $\bar{T}_{\text{bed}}$ is the local annual-mean bottom temperature sampled from the hydrodynamic store. If the configured tracking horizon cannot accommodate the hatch window plus a minimum pelagic window ($150\text{ d}$), the model raises an explicit error rather than silently shifting hatching out of season.

### B. Post-Hatch Ascent and Context-Dependent Diel Vertical Migration (DVM)
Newly hatched Zoea I larvae exhibit strong negative geotaxis and positive phototaxis [@sulkin1984; @forward1988; @epifanio2016], swimming upward toward the epipelagic surface mixed layer ($z_{\text{target}} = -10.0\text{ m}$) with velocity:

$$w_{\text{ascent}}(z) = w_{\text{ascent,max}} \tanh\!\left(\frac{z_{\text{target}} - z}{L_{\text{relax}}}\right),$$

where $w_{\text{ascent,max}} = 10.0\text{ mm s}^{-1}$ and $L_{\text{relax}} = 10.0\text{ m}$, traversing a $150\text{ m}$ water column in roughly $4\text{ h}$. Upon reaching the upper mixed layer, larvae transition to stage-specific DVM [@incze1987; @lovrich1995; @saintemarie1999] phased to local solar time $t_{\text{solar}} = t + (\lambda / 15.0) \cdot 3600\text{ s}$ so that $z_{\text{target}} = z_{\text{night}}$ (shallow) at local solar midnight and $z_{\text{target}} = z_{\text{day}}$ (deep) at local solar noon:

$$z_{\text{target}}(t) = \frac{z_{\text{day}} + z_{\text{night}}}{2} + \frac{z_{\text{night}} - z_{\text{day}}}{2}\,\alpha_{\text{turb}}\cos\!\left(\frac{2\pi t_{\text{solar}}}{86400}\right), \qquad w_{\text{swim}}(z, t) = w_{\max}\tanh\!\left(\frac{z_{\text{target}}(t) - z}{L_{\text{relax}}}\right),$$

where $\alpha_{\text{turb}} \in [0, 1]$ represents turbidity light attenuation. Once a megalopa attains metamorphic competence, it switches from oscillating DVM to active downward benthic descent ($z_{\text{target}} = z_{\text{bed}}$) until reaching seabed proximity.

| Stage | Daytime Target ($z_{\text{day}}$) | Nighttime Target ($z_{\text{night}}$) | Max Speed ($w_{\max}$) | Vertical Niche |
| :--- | :--- | :--- | :--- | :--- |
| **Zoea I (Ascent)** | $-10.0\text{ m}$ | $-10.0\text{ m}$ | $10.0\text{ mm s}^{-1}$ | Post-hatch benthic-to-surface ascent |
| **Zoea I (DVM)** | $-50.0\text{ m}$ | $-10.0\text{ m}$ | $5.0\text{ mm s}^{-1}$ | Epipelagic mixed layer / upper thermocline |
| **Zoea II** | $-55.0\text{ m}$ | $-8.0\text{ m}$ | $5.0\text{ mm s}^{-1}$ | Pycnocline feeding / shallow nocturnal layer |
| **Megalopa** | $-120.0\text{ m}$ | $-60.0\text{ m}$ | $5.0\text{ mm s}^{-1}$ | Deep CIL staging and seabed search |
| **Instar I (Settled)** | $z_{\text{bed}}$ | $z_{\text{bed}}$ | $0.0\text{ mm s}^{-1}$ | Benthic nursery recruit |

### C. Arrhenius Degree-Day Accumulation, Calendar Gate, and Poisson-CDF Ecdysis
After hatching, each pelagic stage accumulates physiological degree-days relative to $T_0 = -1.5\,^\circ\text{C}$ [@kuhn2011] scaled by the Arrhenius factor and anchored at $(T_{\text{ref}} - T_0) = 4.5\,^\circ\text{C}\cdot\text{d day}^{-1}$, resetting to zero at each ecdysis:

$$DD_{\text{stage}}(t) = \int_{t_{\text{molt}}}^{t} (T_{\text{ref}} - T_0)\,r\!\left(T(\boldsymbol{x}(\tau), \tau)\right)\,d\tau.$$

Stage transitions (`zoea1` $\to$ `zoea2` $\to$ `megalopa` $\to$ competent) are governed by two complementary gates matching `TethysBio`:

- a **thermal gate** of $D_{\text{req}} = 270.0\,^\circ\text{C}\cdot\text{d}$ per stage (with individual variation drawn once per larva from a mean-preserving lognormal distribution, $\text{CV}_{\text{molt}} = 0.25$), evaluated through the continuous Poisson-CDF daily transition hazard ($h_0 = 0.35\text{ d}^{-1}$):

  $$p_{\text{trans}} = 1 - \exp\!\left(-h_0\,\mathrm{PoissonCDF}\!\left(D_{\text{req}};\, \lfloor DD_{\text{stage}} \rfloor\right)\Delta t\right);$$

- a **calendar gate** enforcing minimum observed intermolt durations of $36\text{ d}$ for Zoea I, $36\text{ d}$ for Zoea II, and $42\text{ d}$ for Megalopa [@incze1987; @ouellet2018].

Below $\sim 6\,^\circ\text{C}$ the thermal requirement binds ($270\,^\circ\text{C}\cdot\text{d} / 36\text{ d} = 7.5\,^\circ\text{C}\cdot\text{d day}^{-1}$, corresponding to $T = 6.0\,^\circ\text{C}$), lengthening pelagic stages in cold water; above $\sim 6\,^\circ\text{C}$ the calendar floor binds and developmental rate saturates, preventing unphysically short stages.

### D. Pelagic Survival Envelope and Over-Age Penalty
Instantaneous pelagic mortality combines a stage-specific baseline hazard scaled by a quadratic thermal penalty around the pelagic survival optimum $T_{\text{opt}} = 11.0\,^\circ\text{C}$ ($\sigma_T = 3.5\,^\circ\text{C}$; [@ouellet2018]) with a linear developmental over-age penalty once a larva exceeds $d_{\max} = 84.0\text{ d}$ in a single stage:

$$\mu_{\text{pelagic}}(T, d) = h_{\text{base,stage}}\!\left[1 + \frac{1}{2}\left(\frac{T - T_{\text{opt}}}{\sigma_T}\right)^2\right] + 0.05\,\frac{\max(0,\, d - d_{\max})}{10.0}.$$

In the connectivity-focused production configuration (`configs/snowcrab.toml`), pelagic baseline natural mortality is set to `[0.0, 0.0, 0.0]` (retaining the over-age arrest penalty and benthic settlement-habitat mortality) so cohort fate isolates physical advection, developmental competence, and nursery habitat suitability; full pelagic mortality (`[0.020, 0.020, 0.015] d^-1` with individual frailty $\text{CV}_{\text{mortality}} = 0.25$; [@rumrill1990]) remains configurable for absolute survival budgets.

### E. Tidally Filtered Benthic Settlement Suitability
Because semi-diurnal $M_2$ internal tides displace the thermocline over $12.42\text{ h}$ ($44{,}712\text{ s}$), seabed temperature is smoothed with an exponential low-pass filter:

$$\bar{T}_{\text{bed}}(t + \Delta t) = (1 - \alpha)\bar{T}_{\text{bed}}(t) + \alpha T_{\text{bed}}(t), \qquad \alpha = \mathrm{clamp}\!\left(\frac{\Delta t}{44712},\, 0.005,\, 1.0\right).$$

Competent megalopae descend toward the seabed and are tested for settlement into Instar I (`:instar1_settled`) once within `settlement_proximity_m = 20.0 m` of $z_{\text{bed}}$, settling when seabed depth satisfies $-500.0\text{ m} \le z_{\text{bed}} \le -10.0\text{ m}$ and $\bar{T}_{\text{bed}} \le 7.0\,^\circ\text{C}$ (evaluated with a fixed per-larva mean-preserving Beta inverse-CDF settlement propensity, $\text{CV}_{\text{settlement}} = 0.25$; [@dionne2003]). Competent larvae unable to locate suitable habitat within `competence_window_days = 15.0 d` experience settlement mortality (`:settled_unsuitable`, immediately freezing at `:dead`).

## 2.5 Climate Perturbation Framework

To evaluate sensitivity to projected Northwest Atlantic warming [@saba2016; @brickman2018; @oneill2016; @hobday2016], the package implements vertical temperature and salinity anomaly profiles across five benchmark regimes distributed over an epipelagic mixing scale $H_{\text{mix}} = 30.0\text{ m}$:

$$\Delta T(z) = \Delta T_{\text{deep}} + (\Delta\text{SST} - \Delta T_{\text{deep}})\exp\!\left(\frac{z}{H_{\text{mix}}}\right), \qquad \Delta S(z) = \Delta S_{\text{surface}}\exp\!\left(\frac{z}{H_{\text{mix}}}\right).$$

| Scenario | Regime | $\Delta\text{SST}$ ($^\circ\text{C}$) | $\Delta T_{\text{deep}}$ ($^\circ\text{C}$) | $\Delta S_{\text{surface}}$ (PSU) | Wind Stress Scaling |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **S0** (`historical`) | Historical baseline climatology | $0.0$ | $0.0$ | $0.00$ | $1.00\times$ |
| **S1** (`ssp126`) | CMIP6 SSP1-2.6 (2050) | $+1.1$ | $+0.5$ | $-0.25$ | $1.05\times$ |
| **S2** (`ssp245`) | CMIP6 SSP2-4.5 (2050) | $+1.8$ | $+0.9$ | $-0.45$ | $1.10\times$ |
| **S3** (`ssp585`) | CMIP6 SSP5-8.5 (2050) | $+3.5$ | $+1.9$ | $-0.85$ | $1.20\times$ |
| **S4** (`mhw`) | Transient Category IV Marine Heatwave | $+3.5$ | $+0.2$ | $-0.10$ | $0.80\times$ |

## 2.6 Spatial Metrics, Administrative CFA Polygons, and Analytical Infrastructure

Release and settlement locations are classified into Fisheries and Oceans Canada management zones via Jordan-curve horizontal ray-casting against exact administrative polygon vertices (`data/cfanorth.dat`, 15 vertices; `data/cfasouth.dat`, 26 vertices; `data/cfa4x.dat`, 28 vertices), plus a catch-all `Outside / Offshore` stratum for continental slope and adjacent shelf waters:

- **CFA North (CFAs 20--22)**: Eastern Cape Breton and Cabot Strait shelf
  (N-ENS in DFO stock-assessment terminology);
- **CFA South (CFAs 23--24)**: Middle and Eastern Scotian Shelf (S-ENS);
- **CFA 4X**: Southwestern Nova Scotia, Browns Bank, and Bay of Fundy approach;
- **Outside / Offshore**: Shelf-break, slope, and waters outside the three CFA polygons.

For surviving trajectories originating in zone $i$ and ending in zone $j$ (settled recruits plus any larvae still pelagic at the horizon, weighted by their survival probability), the transition probability matrix $P_{ij}$ is defined as:

$$P_{ij} = \frac{\sum_{p \in (i \to j)} S_p(t_{\text{end}})}{\sum_{k}\sum_{p \in (i \to k)} S_p(t_{\text{end}})},$$

with self-retention $S_i = P_{ii}$, cross-boundary export $E_i = \sum_{j \ne i} P_{ij}$, empty source strata defaulting to `NaN` rather than fabricated self-retention, and 95\% Jeffreys $\mathrm{Beta}(k_{ij} + 0.5,\, n_i - k_{ij} + 0.5)$ credible intervals for the conditional transition, where $n_i = \sum_j k_{ij}$ is the survival-weighted number of surviving trajectories from source $i$. Per-source unconditional settlement rates ($n_i / N_{\text{released},i}$) are reported alongside. Complementing the transition matrix, the analysis module computes gridded Eulerian mean velocity and effective Taylor eddy diffusivity fields, gridded settlement density, thermal exposure maps, and cohort-level stage progression diagnostics. All outputs are archived in Zstd-compressed Zarr (`particle_tracking.zarr`, `larval_dispersal_analysis.zarr`), NetCDF4 (`larval_dispersal_analysis.nc`), shelf-aligned $35^\circ$-rotated `CairoMakie` figures, and a standalone interactive HTML5/Leaflet.js dashboard (`interactive_larval_tracks.html` paired with a zlib-compressed `.data.zz` sidecar).

## 2.7 Explicit Modeling Assumptions and Scope Boundaries

Every biophysical model substitutes tractable mathematical proxies for unresolved physical and ecological processes. Grouping the assumptions explicitly clarifies where model outputs represent physical transport constraints and where they depend on operational simplifications.

### Physical and Hydrodynamic Assumptions
- **Hydrostatic Boussinesq dynamics at $2.0\text{ km}$**: Vertical accelerations are neglected relative to buoyancy and gravity, and eddies smaller than the grid scale ($\lesssim 4\text{--}6\text{ km}$ effective resolution) are parameterized through constant horizontal viscosity/diffusivity and a sub-grid random walk ($\kappa_h = 10\text{ m}^2\text{ s}^{-1}$, $\kappa_v = 10^{-4}\text{ m}^2\text{ s}^{-1}$). If sub-mesoscale fronts or narrow coastal jets dominate local retention in a bay, the $2.0\text{ km}$ field will smooth those pathways.
- **3-hourly Eulerian archiving**: Archiving $(u, v, w, T, S)$ every $3\text{ h}$ resolves semidiurnal tides ($M_2 = 12.42\text{ h}$) and inertial oscillations ($T_f \approx 17.1\text{ h}$), assuming linear temporal interpolation between snapshots introduces negligible phase error for $5\text{ min}$ particle steps. High-frequency internal waves and storm-driven surface bursts shorter than $3\text{ h}$ are smoothed.
- **No double-counted tides**: Barotropic tides ($M_2, S_2, N_2$) enter through `TethysFlow`'s TPXO9 boundary forcing and are read directly from `hydrodynamics.zarr`; `TethysDrift` adds no separate analytic tidal velocity.
- **Mass-conserving vertical dispersion**: Sub-grid vertical mixing includes the Visser [-@visser1997] pseudo-drift term $\partial \kappa_v / \partial z$ so particles do not accumulate artificially in low-diffusivity pycnoclines.
- **Hard shoreline and $50\text{ km}$ sponge boundaries**: Particles cannot step onto Natural Earth 10m land polygons (verified $0\%$ land occupancy) and are halted immediately (`:off_domain`) upon entering the $50\text{ km}$ lateral relaxation sponge, assuming larvae that exit into the boundary relaxation band do not re-enter the shelf interior.

### Biological and Behavioral Assumptions
- **Passive horizontal advection**: Horizontal larval swimming speeds ($< 5\text{ mm s}^{-1}$) are small relative to shelf currents ($0.10\text{--}0.50\text{ m s}^{-1}$); active movement is restricted to vertical ascent and stage-dependent DVM. If competent megalopae orient horizontally toward chemical or acoustic seabed cues over kilometer scales, actual shoreward settlement could exceed modeled rates.
- **Fixed diurnal DVM schedule**: Vertical swimming tracks prescribed stage-specific daytime and nighttime depths without dynamic behavioral plasticity (e.g., active avoidance of warm surface layers, predators, or prey-patch tracking) beyond CIL/turbidity bounds.
- **Temperature-controlled, food-unlimited development**: Stage progression depends solely on in-situ temperature via the Arrhenius degree-day integral and calendar floor; phytoplankton bloom timing and zooplankton prey availability are assumed non-limiting during the pelagic phase.
- **Single annual hatching cohort**: Hatching is bounded to DOY $1\text{--}120$ (Jan--Apr) and modulated by local annual-mean benthic temperature rather than explicitly separating primiparous and multiparous brooding histories or multi-year embryonic diapause inside the Lagrangian step.
- **Zero background pelagic predation in connectivity mode**: The baseline production run sets `larval_baseline_hazards = [0.0, 0.0, 0.0]` so $P_{ij}$ isolates physical transport, developmental competence, and settlement-habitat filtering. Absolute recruit survival requires enabling the stage-specific pelagic mortality rates (`[0.020, 0.020, 0.015] d^-1`) and accounting for spatial predation heterogeneity.
- **Depth and temperature as settlement habitat proxies**: Benthic suitability is evaluated solely from seabed depth ($-500\text{ to }-10\text{ m}$) and $M_2$-filtered bottom temperature ($\bar{T}_{\text{bed}} \le 7.0\,^\circ\text{C}$), omitting substrate grain size (mud/silt preference) and density-dependent benthic cannibalism by older instars [@dionne2003].

### Spatial and Statistical Assumptions
- **Uniform seabed seeding**: The baseline cohort seeds $n = 1200$ larvae uniformly across wet shelf seabed ($50\text{--}300\text{ m}$) within the buffered CFA envelope to map *potential* physical connectivity rather than *realized* demographic flux; weighting source zones by survey ovigerous female biomass is required for stock-level recruitment forecasts.
- **One-way offline coupling**: Larvae act as passive biological tracers that experience ocean physics without feeding back on water-column properties or competing with one another.

## 2.8 Numerical implementation and reproducibility

The tracker advances each particle with the Euler--Maruyama update of Section 2.3 at $\Delta t = 300\text{ s}$ and archives every $6\text{ h}$. Vertical positions are bounded by reflecting (no-flux) seabed and sea-surface clamps on $[z_{\text{bed}}, 0.0]$; a candidate horizontal step that would cross a land polygon or dry grid cell is rejected (holding the particle at its prior wet position), while a step into the $50\text{ km}$ lateral sponge is terminal (`:off_domain`). Stage transitions are evaluated at each step once the calendar floor (`intermolt_days_larval`) is met, using the per-larva lognormal-dispersed degree-day requirement (`cv_molt`) inside the continuous Poisson-CDF hazard integrated over $\Delta t$.

The flow field is streamed through a two-snapshot sliding window, so memory is bounded by two $719 \times 640 \times 23$ `Float32` slices rather than the full 4137-snapshot archive. Spatial interpolation is trilinear with wet-corner renormalization and temporal interpolation is linear. These choices are exposed in `src/driver.jl` and `src/data/store_reader.jl` rather than hidden in a library call.

A run is specified by a TOML configuration and an ocean store path:

```bash
julia --project=. TethysDriftRun.jl --config=configs/snowcrab.toml --all
```

The manuscript is built with the project Makefile:

```bash
make figures   # regenerate demonstration figures in media/
make pdf       # pandoc + pdflatex -> TethysDrift.pdf
make html      # standalone HTML
```

The CFA boundary polygons used for source and destination classification are stored in `data/cfa4x.dat`, `data/cfanorth.dat`, and `data/cfasouth.dat`. Figure assets are stored in `media/`. The build targets require Julia for the figure script and pandoc plus a LaTeX installation for the PDF.

---

# 3. Results

*Note: Sections 3.1--3.3 report verified empirical outputs from the production baseline climatology run (`configs/snowcrab.toml`, `2020-01-01` start, $n = 1200$, zero land crossings, $50\text{ km}$ boundary margin). Section 3.4 outlines the companion behavioral-ablation and CMIP6 warming experiments to be executed under this unified `270 DD` Arrhenius/Poisson-CDF formulation; earlier preliminary numbers computed under the superseded cumulative `65/130/200 DD` parameterization have been retired and are not quoted.*

## 3.1 Baseline Hydrodynamic Regime

Under contemporary seasonal forcing (`2020-01-01` through `2021-06-01`, $517\text{ d}$ post-spinup), the $2.0\text{ km}$ `TethysFlow` realization reproduces the primary circulation and stratification features of the Scotian Shelf:

- a persistent southwestward Nova Scotia Current along the inner shelf paired with shelf-break transport along the outer banks;
- bank-scale tidal mixing over Browns, Western, and Sable Island Banks contrasting with persistent seasonal stratification and Cold Intermediate Layer preservation over Emerald, LaHave, and central shelf basins;
- seasonal warming of the surface mixed layer from winter minima through late-summer maxima while deeper shelf basins retain cold CIL water suitable for benthic snow crab settlement.

## 3.2 Baseline Larval Phenology, Transport, and Cohort Fate

Across the $n = 1200$ benthic shelf cohort released under baseline climatology (`start_date = 2020-01-01`, `DOY 1`, `larval_baseline_hazards = [0, 0, 0]`), we report both the full-domain seeding ($n = 1200$) and the subset originating in viable benthic snow crab habitat ($\text{HSI} > 0$, $n = 695$, of which $491$ occupy optimal $\text{HSI} \ge 0.5$ habitat):

| Metric | Full-Domain Releases ($n = 1200$) | Viable-Habitat Releases ($\text{HSI} > 0$, $n = 695$) |
| :--- | :--- | :--- |
| **Hatching window, all releases (days from Jan 1)** | $0.8\text{--}116.2\text{ d}$ (med $47.2\text{ d}$, 17 Feb; mean $48.9\text{ d}$) | $0.8\text{--}116.2\text{ d}$ (med $56.0\text{ d}$, 26 Feb; mean $56.3\text{ d}$) |
| **Hatching window, settled subset** | $1.2\text{--}112.5\text{ d}$ (med $54.5\text{ d}$, 24 Feb; mean $54.4\text{ d}$) | $2.2\text{--}112.5\text{ d}$ (med $59.9\text{ d}$, 1 Mar; mean $59.1\text{ d}$) |
| **Successful settlement (`:settled_successful`)** | $503 / 1200$ ($41.9\%$; zero pelagic predation) | $392 / 695$ ($56.4\%$; zero pelagic predation) |
| **Unsuitable habitat mortality (`:settled_unsuitable`)** | $521 / 1200$ ($43.4\%$) | $222 / 695$ ($31.9\%$) |
| **Lateral boundary exit (`:off_domain`, $50\text{ km}$ sponge)** | $134 / 1200$ ($11.2\%$) | $44 / 695$ ($6.3\%$) |
| **Remaining pelagic at day 340 (`:pelagic`)** | $42 / 1200$ ($3.5\%$; $6$ surviving) | $37 / 695$ ($5.3\%$; $5$ surviving) |
| **Settlement timing (settled recruits)** | $129.0\text{--}333.0\text{ d}$ (med $226.0\text{ d}$, 14 Aug; mean $228.4\text{ d}$) | $147.8\text{--}333.0\text{ d}$ (med $234.5\text{ d}$, 22 Aug; mean $236.6\text{ d}$) |
| **Realized Pelagic Larval Duration (PLD, settled)** | $174.0 \pm 32.9\text{ d}$ (med $168.5\text{ d}$, $119.2\text{--}274.5\text{ d}$) | $177.5 \pm 32.9\text{ d}$ (med $174.5\text{ d}$, $119.5\text{--}274.5\text{ d}$) |
| **Mean pelagic exposure temperature** | All: $5.22 \pm 2.60\,^\circ\text{C}$; Settled: $3.46 \pm 1.99\,^\circ\text{C}$ | All: $4.06 \pm 2.40\,^\circ\text{C}$; Settled: $3.07 \pm 1.83\,^\circ\text{C}$ |
| **Net horizontal displacement (all / settled)** | $228.9 \pm 146.0\text{ km}$ / $201.4 \pm 125.9\text{ km}$ | $227.2 \pm 136.8\text{ km}$ / $202.4 \pm 125.9\text{ km}$ |

Restricting releases to viable benthic habitat ($\text{HSI} > 0$) raises successful settlement from $41.9\%$ to $56.4\%$ and nearly halves lateral domain loss ($11.2\%$ to $6.3\%$), while shifting mean hatching later by $\sim 7\text{ d}$ (from 19 February to 26 February) because viable snow crab grounds sit in colder CIL bottom water.

## 3.3 Baseline Inter-CFA Demographic Connectivity

Classifying surviving recruits against the exact DFO CFA boundary polygons yields both per-source unconditional survival/settlement rates and the conditional transition probability matrix $P_{ij}$ with 95\% Jeffreys credible intervals.

#### Full-Domain Releases ($n = 1200$; $509$ surviving: $503$ settled + $6$ pelagic)

| Source Stratum ($N_{\text{rel}}$, $n_{\text{surv}}$, Rate) | CFA North (20--22) | CFA South (23--24) | CFA 4X (SW NS) | Outside / Offshore |
| :--- | :--- | :--- | :--- | :--- |
| **CFA North** ($39$, $19$, $48.7\%$) | **0.211** $[0.076, 0.426]$ (4) | 0.474 $[0.266, 0.688]$ (9) | 0.053 $[0.006, 0.221]$ (1) | 0.263 $[0.108, 0.484]$ (5) |
| **CFA South** ($439$, $146$, $33.3\%$) | 0.048 $[0.022, 0.092]$ (7) | **0.534** $[0.453, 0.614]$ (78) | 0.185 $[0.128, 0.254]$ (27) | 0.233 $[0.170, 0.306]$ (34) |
| **CFA 4X** ($247$, $29$, $11.7\%$) | 0.000 $[0.000, 0.082]$ (0) | 0.276 $[0.140, 0.454]$ (8) | **0.724** $[0.546, 0.860]$ (21) | 0.000 $[0.000, 0.082]$ (0) |
| **Outside / Offshore** ($475$, $315$, $66.3\%$) | 0.102 $[0.072, 0.139]$ (32) | 0.210 $[0.167, 0.257]$ (66) | 0.000 $[0.000, 0.008]$ (0) | **0.689** $[0.636, 0.738]$ (217) |

#### Viable-Habitat Releases ($\text{HSI} > 0$, $n = 695$; $397$ surviving: $392$ settled + $5$ pelagic)

| Source Stratum ($N_{\text{rel}}$, $n_{\text{surv}}$, Rate) | CFA North (20--22) | CFA South (23--24) | CFA 4X (SW NS) | Outside / Offshore |
| :--- | :--- | :--- | :--- | :--- |
| **CFA North** ($39$, $19$, $48.7\%$) | **0.211** $[0.076, 0.426]$ (4) | 0.474 $[0.266, 0.688]$ (9) | 0.053 $[0.006, 0.221]$ (1) | 0.263 $[0.108, 0.484]$ (5) |
| **CFA South** ($276$, $102$, $37.0\%$) | 0.069 $[0.031, 0.130]$ (7) | **0.559** $[0.462, 0.652]$ (57) | 0.078 $[0.038, 0.143]$ (8) | 0.294 $[0.212, 0.387]$ (30) |
| **CFA 4X** ($20$, $7$, $35.0\%$) | 0.000 $[0.000, 0.292]$ (0) | 0.000 $[0.000, 0.292]$ (0) | **1.000** $[0.708, 1.000]$ (7) | 0.000 $[0.000, 0.292]$ (0) |
| **Outside / Offshore** ($360$, $269$, $74.7\%$) | 0.108 $[0.075, 0.149]$ (29) | 0.197 $[0.153, 0.248]$ (53) | 0.000 $[0.000, 0.009]$ (0) | **0.695** $[0.638, 0.748]$ (187) |

Comparing the two matrices isolates the effect of seeding only within viable adult habitat:

- **Strong mid-shelf retention in CFA South**: Under viable-habitat releases, CFA South ($276$ of $439$ full-domain releases viable; $37.0\%$ survival, $102/276$) retains $55.9\%$ ($[0.462, 0.652]$) locally and supplies a smaller downstream subsidy to CFA 4X ($0.078$, $[0.038, 0.143]$ vs. $0.185$ when warm non-viable western shelf releases are included).
- **Downstream export from CFA North**: Every CFA North shelf release ($39/39$) lies in viable cold habitat ($48.7\%$ survival), with $0.474$ ($[0.266, 0.688]$) exported southwestward to CFA South, $0.211$ ($[0.076, 0.426]$) retained locally, and $0.263$ ($[0.108, 0.484]$) exported offshore.
- **Habitat contraction and isolation in CFA 4X**: Only $8.1\%$ ($20/247$) of full-domain CFA 4X shelf area satisfies viable cold snow crab habitat ($\text{HSI} > 0$). Filtering out the warm non-viable releases raises CFA 4X's per-source survival rate from $11.7\%$ to $35.0\%$ ($7/20$) and eliminates the apparent return to CFA South ($0.000$, $[0.000, 0.292]$), leaving CFA 4X highly self-retentive ($1.000$, $[0.708, 1.000]$) yet spatially restricted.

#### Receiving-side settlement accounting (N-ENS)

A transition matrix is read by row, so the N-ENS column of the table above is easily misread as "N-ENS receives almost nothing". Summing the columns instead gives the receiving-side budget. Counts are surviving trajectories (settled recruits plus the 6 and 5 larvae still pelagic at the horizon in the full-domain and viable-habitat cohorts, respectively):

| Receiving stratum | Full-domain survivors (%) | Viable-habitat survivors (%) | Survivors per $10^3\,\mathrm{km}^2$ (full; viable) | Largest supplier |
| :--- | :--- | :--- | :--- | :--- |
| **N-ENS (CFA North)** | $43/509$ ($8.5\%$) | $40/397$ ($10.1\%$) | $1.91$; $1.78$ | Outside / Offshore ($32$; $29$) |
| **S-ENS (CFA South)** | $161/509$ ($31.6\%$) | $119/397$ ($30.0\%$) | $0.50$; $0.37$ | CFA South ($78$; $57$) |
| **CFA 4X** | $49/509$ ($9.6\%$) | $16/397$ ($4.0\%$) | $0.27$; $0.09$ | CFA South ($27$; $8$) |
| **Outside / Offshore** | $256/509$ ($50.3\%$) | $222/397$ ($55.9\%$) | n/a (no polygon) | Outside / Offshore ($217$; $187$) |

The per-area column uses the planimetric polygon areas computed from the vertices in `data/cfa*.dat` ($2.25\times10^4$, $3.20\times10^5$, and $1.80\times10^5\,\mathrm{km}^2$ for N-ENS, S-ENS, and 4X). The polygons are not clipped to land, so the areas are upper bounds and the per-area densities are lower bounds; the ranking is nevertheless set by the order-of-magnitude size contrast.

Three features of this accounting bear on the apparent N-ENS minimum:

- **N-ENS is small and source-limited, not unproductive.** Only $39$ of $1200$ releases ($3.3\%$) start there, yet its per-source survival is the highest of the three CFA strata ($19/39$, $48.7\%$; all $39$ releases lie in viable habitat) and it receives $8.5\text{--}10.1\%$ of all survivors, more than its release share. Normalizing by receiving area reverses the apparent ranking: N-ENS receives $1.91$ survivors per $10^3\,\mathrm{km}^2$ ($1.78$ viable), roughly four times S-ENS ($0.50$; $0.37$) and seven to twenty times CFA 4X ($0.27$; $0.09$). The minimum in the settlement-density map is therefore a consequence of a small polygon embedded in a large offshore field, not of weak local settlement, and it should not be read as poor local nursery habitat.
- **Most settlement into N-ENS is imported.** Local releases supply only $4$ of the $43$ full-domain ($4$ of $40$ viable-habitat) survivors received by N-ENS; the Outside / Offshore stratum supplies $32$ ($74\%$) and $29$ ($72\%$), respectively. That stratum includes the Cabot Strait and northern shelf-break corridor, so the N-ENS budget is dominated by inflow across a boundary the run does not seed as Gulf habitat (Section 4.4).
- **CFA 4X supplies no survivors to N-ENS in either matrix, and its own estimates carry the widest uncertainty.** The nearshore 4X subset is the least constrained part of the analysis: $247$ releases yield $29$ survivors ($11.7\%$), only $20$ releases ($8.1\%$) originate in viable habitat, and the viable subset contains $7$ recruits. Its row is therefore a small-sample estimate: 4X $\to$ S-ENS is $0.276$ ($[0.140, 0.454]$) full-domain but $0.000$ ($[0.000, 0.292]$) viable-habitat. The point estimate of $1.000$ self-retention for viable 4X releases ($[0.708, 1.000]$) is consistent with weak exchange, but it does not establish isolation.

## 3.4 Planned behavioral-ablation and climate-scenario experiments

To complete the full experimental matrix under the harmonized `270 DD` Arrhenius/Poisson-CDF formulation, two companion ensembles will be executed and archived alongside `S0`:

- **Behavioral ablation suite** (against baseline `S0` hydrodynamics): passive surface drifters ($z = -5\text{ m}$), passive mid-depth drifters ($z = -40\text{ m}$), active DVM without BBL attenuation, and full active DVM + BBL + sinking (`S0`), quantifying the exact fractional increase in shelf retention attributable to vertical shear exploitation and megalopal deepening.
- **CMIP6 climate perturbation suite** (`S1` SSP1-2.6, `S2` SSP2-4.5, `S3` SSP5-8.5, and `S4` Category IV MHW): re-running both `TethysFlow` stratification anomalies and `TethysDrift` cohorts to quantify changes in (i) realized PLD under the calendar-floor saturation limit ($114\text{ d}$ minimum), (ii) over-age arrest vs. unsuitable benthic settlement mortality, and (iii) shifts in inter-CFA connectivity $P_{ij}$ and southern nursery contraction in CFA 4X.

## 3.5 Figure products and diagnostic outputs

Three contextual figures accompany the model description, shown earlier to avoid duplicating them in the results: the seasonal-cycle diagram summarizes the annual coincidence of hatching, pelagic development, settlement, and fishery activity that the phenology model encodes (Figure 1); the Northwest Atlantic circulation figure places the Scotian Shelf within the larger Gulf Stream--Labrador Current system whose warm-core rings and shelf-break jets supply the boundary forcing (Figure 2); and the consolidated Maritimes figure shows the bathymetric landmarks and CFA boundaries against which source and destination strata are classified (Figure 3).

The source and destination strata are defined by the exact DFO polygon vertices stored in `data/cfa4x.dat`, `data/cfanorth.dat`, and `data/cfasouth.dat` (Figure 4). Classifying the 509 surviving trajectories (503 settled recruits plus 6 larvae still pelagic at the horizon) against these polygons produces the baseline transition matrices of Section 3.3 (Figure 5).

![Crab Fishing Area boundary polygons used to classify release and settlement locations.](media/cfa_domains.png){#fig:cfadomains width=75%}

![Baseline inter-CFA transition probabilities among N-ENS (CFA North), S-ENS (CFA South), CFA 4X, and the outside/offshore stratum, for full-domain and viable-habitat releases. Rows are source strata and columns are destination strata; each row sums to one. The matrices are stored as CSV snapshots in `media/connectivity_matrix_*.csv` so the figure cannot drift from the tables in Section 3.3.](media/connectivity_matrix.png){#fig:connectivity width=85%}

The production pipeline additionally writes 21 diagnostic PNGs, the Zarr and NetCDF analysis archives, and the interactive dashboard described in Appendix B.3. Together these products separate three classes of output: physical fields (velocity, diffusivity, stratification, bottom temperature), biological state (stage, degree-days, depth, survival), and management-relevant summaries ($P_{ij}$, $S_i$, $E_i$). The connectivity summaries are the only outputs that depend simultaneously on all three model layers, and they are therefore the ones reported with explicit counts and denominators in Section 3.3.

---

# 4. Discussion

## 4.1 Biophysical Mechanisms of Shelf Retention and Connectivity

The baseline trajectories illustrate that snow crab dispersal across the Scotian Shelf is neither purely diffusive nor a simple unidirectional conveyor belt. Although the mean Nova Scotia Current flows southwestward, net displacement among settled recruits ($201.4 \pm 125.9\text{ km}$) remains substantially shorter than unattenuated surface drift over a $\sim 170\text{ d}$ pelagic duration. Three physical--biological interactions account for this retention:

- **Vertical shear exploitation via ontogenetic DVM**: Early zoeae occupy upper waters nocturnally and descend into cooler, slower sub-thermocline layers during local solar daytime, while competent megalopae actively descend to within $20\text{ m}$ of the seabed, coupling their final weeks of drift to slower deep-shelf and basin return flows.
- **Topographic gyres and tidal rectification**: Anticyclonic circulation over shallow banks (Western, Sable Island, Browns) and cyclonic recirculation in inner basins (Emerald, LaHave) trap settling megalopae over cold shelf depressions, contributing to mid-shelf self-retention in CFA South ($0.534$ full-domain; $0.559$ viable-habitat) and to northeastward transport from CFA 4X into CFA South ($0.276$ full-domain; no viable-habitat recruits).
- **Boundary export and nursery filtering**: Roughly $11.2\%$ of released larvae exit across the $50\text{ km}$ lateral boundary sponge, while $43.4\%$ fail to locate suitable cold seabed habitat within the $15\text{ d}$ competence window, underscoring that physical transport alone overestimates realized recruitment unless paired with benthic habitat filtering.

The receiving-side budget of Section 3.3 sharpens these mechanisms at the northern margin. N-ENS lies at the upstream end of the southwestward Nova Scotia Current: a larva hatching there is more likely to be carried toward S-ENS ($0.474$) or offshore ($0.263$) than to remain ($0.211$), so local retention is the residual of a strongly directional flow rather than a trapping mechanism. The same circulation that makes N-ENS a net exporter makes it a destination for the Outside / Offshore stratum, so its recruitment is supplied largely through the Cabot Strait corridor rather than locally. At the southwestern margin, CFA 4X behaves as the opposite extreme: a warm, mostly non-viable nearshore source whose few viable releases are retained locally, with transition probabilities too uncertain to support a claim of isolation. More broadly, half of the survivors end outside the three CFA polygons ($50.3\%$ full-domain; $55.9\%$ viable), so the CFA transition matrix describes only the within-management half of settlement; the offshore catch-all is both the dominant destination and the dominant supplier to N-ENS.

## 4.2 Phenological Alignment, the Thermal Squeeze Hypothesis, and Range Contraction

Under progressive ocean warming, stenothermal shelf crustaceans face a dual *thermal squeeze* operating across both the pelagic and benthic phases:

- **Pelagic compression and calendar saturation**: Because per-stage degree-day development accelerates with temperature until hitting the calendar floor (`[36, 36, 42] d`, total $\ge 114\text{ d}$), moderate warming reduces PLD and contracts horizontal dispersal kernels, potentially weakening downstream subsidies from CFA North and CFA South into CFA 4X. Under extreme epipelagic warming or marine heatwaves, surface temperatures exceeding $T_{\text{opt}} + \sigma_T$ elevate pelagic thermal stress unless larvae depress their nocturnal vertical migration into cooler sub-surface layers.
- **Benthic nursery contraction**: Even when megalopae survive the pelagic phase, bottom warming above the $6\text{--}7\,^\circ\text{C}$ settlement threshold in shallow and southwestern grounds (CFA 4X) converts previously viable nurseries into mortality sinks (`:settled_unsuitable`). This dual mechanism offers a testable, mechanistic explanation for empirical survey observations of northeastward distribution shifts and declining southern recruitment on the Scotian Shelf [@boudreau2011; @choi2012].

## 4.3 Implications for Ecology, Stock Assessment, and Spatial Management

Distinguishing structural findings (driven by shelf geometry, mean circulation, and thermal thresholds) from scenario-dependent sensitivities yields four operational implications for Scotian Shelf snow crab assessment and spatial management:

- **Asymmetric coupling across management boundaries (N-ENS $\to$ S-ENS)**: In the baseline matrix, CFA North exports a larger share of its surviving recruits to CFA South ($0.474$, $[0.266, 0.688]$) and offshore grounds ($0.263$) than it retains locally ($0.211$, $[0.076, 0.426]$). Although the N-ENS sample is small ($N_{\text{rel}} = 39$; $19$ survivors), treating N-ENS and S-ENS as demographically closed units misattributes downstream recruitment subsidies; conversely, N-ENS's own persistence likely depends on upstream larval inflow from the southern Gulf of St. Lawrence through Cabot Strait.
- **Demographic vulnerability of CFA 4X**: CFA 4X exhibits the lowest per-source settlement rate on the shelf ($11.7\%$, $29/247$ full-domain; $35.0\%$, $7/20$ in viable habitat) and receives a downstream subsidy from CFA South ($0.185$, $[0.128, 0.254]$ full-domain; $0.078$, $[0.038, 0.143]$ viable-habitat). Because CFA 4X sits at the warm southwestern thermal margin of the species' range, declines in local spawning biomass or warming of benthic nurseries above $6\text{--}7\,^\circ\text{C}$ cannot be readily buffered by upstream rescue, supporting conservative, area-specific harvest control rules.
- **Mid-shelf retention hubs and MPA design**: CFA South retains $53.4\%$ ($[0.453, 0.614]$; $55.9\%$, $[0.462, 0.652]$ in viable habitat) of its surviving recruits and receives recruits from both CFA North ($0.474$) and CFA 4X ($0.276$ full-domain; none from viable 4X habitat). Cold inner- and mid-shelf basins and bank flanks within CFA South function as persistent biophysical retention hubs where spatial protections (such as seasonal benthic gear restrictions during peak June--September megalopal settlement and Instar I recruitment) can protect multi-area recruitment capacity.
- **Direct coupling to population assessment (`TethysBio`)**: Because `TethysDrift` and `TethysBio` share identical physiological degree-day, calendar-gate, and survival formulations, the transition matrix $P_{ij}$ can be supplied directly as an explicit spatial recruitment operator in stock-assessment and ecosystem models rather than relying on static stock--recruit curves that ignore circulation variability.

## 4.4 Weaknesses, Structural Limitations, and Priorities for Validation

A candid evaluation of model weaknesses defines where the current framework is reliable (diagnostic transport pathways, relative retention patterns, and thermal-threshold sensitivities) and where it should not be over-interpreted as an absolute recruitment forecast:

- **Single climatological realization vs. interannual variability**: The current baseline tracks a single annual cycle (`2020`, `517 d` hydrodynamic span). It resolves seasonal stratification and spring--neap tides but omits interannual variability in the North Atlantic Oscillation, Labrador Current transport, and episodic Gulf Stream warm-core ring intrusions onto the shelf. Multi-year hydrodynamic hindcasts (e.g., 10--20 years) are required to estimate interannual variance $\sigma^2(P_{ij})$ and distinguish persistent connectivity corridors from single-year anomalies.
- **Uniform seabed seeding vs. biomass-weighted maternal output**: Uniform spatial seeding ($50\text{--}300\text{ m}$) characterizes *potential* physical connectivity per unit area, not *realized* larval production. Weighting source particles by empirical ovigerous female abundance and fecundity from the annual DFO snow crab bottom trawl survey will shift absolute inter-CFA recruit fluxes toward high-density spawning basins.
- **Northern boundary truncation at Cabot Strait**: Because the $50\text{ km}$ lateral relaxation sponge lies close to Cabot Strait, larvae advected onto the eastern Scotian Shelf from the southern Gulf of St. Lawrence (NAFO 4T) are not currently seeded, and particles exiting northward are halted as `:off_domain`. The receiving-side accounting (Section 3.3) shows the consequence: the Outside / Offshore catch-all, which contains the Cabot Strait corridor, is the largest supplier to N-ENS, so Gulf inflow and offshore retention cannot be separated. Extending seeding or nesting an upstream Gulf boundary inflow is necessary to close the recruitment budget of N-ENS.
- **Grid resolution ($2.0\text{ km}$) and smoothed nearshore bathymetry**: Although $2.0\text{ km}$ resolves the shelf baroclinic Rossby radius ($4\text{--}8\text{ km}$), 10-pass bathymetric smoothing and hydrostatic dynamics under-resolve steep submarine canyon walls, sub-mesoscale fronts, and narrow coastal embayments. While the stitched Natural Earth 10m coastline mask prevents particles from crossing onto land ($0\%$ land occupancy), near-shore trajectories remain bounded by the $2.0\text{ km}$ velocity representation.
- **Omission of food limitation and match--mismatch dynamics**: Degree-day growth assumes sufficient planktonic prey throughout the pelagic phase. In reality, mismatch between spring hatching and the Scotian Shelf spring phytoplankton/copepod bloom can retard zoeal growth and elevate starvation mortality independently of temperature.
- **Simplified pelagic mortality and behavioral plasticity**: Disabling baseline pelagic predation (`[0, 0, 0]`) in connectivity mode avoids imposing an unvalidated uniform mortality rate, but implies that survival-weighted $P_{ij}$ does not capture spatially varying visual predation (which is likely higher in warm, well-lit surface layers and over shallow banks). Likewise, prescribed DVM depths do not yet allow active behavioral thermoregulation during extreme heatwaves.
- **Missing benthic substrate and post-settlement biotic filters**: Settlement suitability currently filters on depth ($-500\text{ to }-10\text{ m}$) and $M_2$-filtered bottom temperature ($\le 7.0\,^\circ\text{C}$), omitting surficial sediment grain size (early benthic instars strongly favor fine mud/silt over bedrock or coarse gravel; [@dionne2003]) and post-settlement predation or cannibalism by older juvenile and adult cohorts. Incorporating existing Scotian Shelf substrate grain-size layers (`scotian_shelf_substrate_grain_size.parquet`) is a direct, high-value refinement.
- **Settlement-density kernels are per-cell counts, not habitat-normalized densities**: The nursery-settlement map counts only successfully settled larvae, and the archived gridded field counts settled larvae (successful plus unsuitable habitat); dead, off-domain, and still-pelagic larvae are excluded. Even so, the kernel is a count per grid cell with no area or habitat normalization, so spatial minima (such as over the small N-ENS polygon) should not be read as recruitment minima. The CFA transition matrices are the quantitative summary.
- **Limited direct observational validation of larval trajectories**: Model phenology agrees with seasonal Scotian Shelf timing (winter--spring hatch, summer--autumn settlement), but direct spatial validation of zoeal and megalopal drift pathways remains constrained by sparse pelagic plankton surveys. Targeted ichthyoplankton/zooplankton sampling across CFA boundaries, coupled with genetic or otolith/microchemical connectivity markers and drifter comparisons, is needed to test the predicted retention hubs and CFA 4X $\to$ CFA South return pathway.

---

# 5. Conclusions

This study establishes an auditable, decoupled biophysical modeling framework (`TethysFlow`--`TethysDrift`) for snow crab (*Chionoecetes opilio*) larval dispersal and demographic connectivity across the Scotian Shelf, harmonized in biological rate laws with `TethysBio`. Under verified baseline climatology with local-solar-time DVM, active calendar and `cv_molt` gates, seabed-proximity settlement, exact Natural Earth 10m shoreline masking (zero land crossings), and $50\text{ km}$ lateral sponge stopping, spring-hatched larvae (hatch median 17 February; settled-subset hatch median 24 February) experience a realized pelagic duration of $174.0 \pm 32.9\text{ d}$ ($177.5 \pm 32.9\text{ d}$ for viable-habitat releases), disperse a mean of $201.4 \pm 125.9\text{ km}$ among settled recruits, and settle successfully at a zero-pelagic-mortality rate of $41.9\%$ between May and December (settlement median 14 August; 22 August for viable-habitat releases). Inter-regional connectivity is characterized by mid-shelf self-retention in CFA South ($0.534$, $[0.453, 0.614]$ full-domain; $0.559$, $[0.462, 0.652]$ viable-habitat), pronounced southwestward export from N-ENS to S-ENS ($0.474$, $[0.266, 0.688]$), and the lowest per-source settlement in CFA 4X ($11.7\%$ full-domain; $35.0\%$ in viable habitat) with high self-retention ($0.724$ full-domain; $1.000$, $[0.708, 1.000]$ viable-habitat). Completing the companion behavioral-ablation and CMIP6 warming ensembles under this unified formulation will quantify how projected upper-ocean and benthic warming reshape these source--sink pathways and inform adaptive spatial management across Atlantic Canada.

---

# Data and code availability

The TethysDrift source, configuration files, CFA boundary polygons (`data/cfa*.dat`), manuscript figures (`media/`), and this manuscript are maintained in the TethysDrift repository. The hydrodynamic store is external input produced by TethysFlow and is read-only; it is not redistributed with the package. Interactive results are published at the project GitHub Pages site. The Julia environment is specified by `Project.toml` (the resolved `Manifest.toml` is local to a working copy), and the manuscript is built by the project Makefile.

---

# 6. References

::: {#refs}
:::

*(Full BibTeX database provided in [`references.bib`](references.bib).)*

---

# Appendix A: Empirical Parameter Audit

The table below audits the active `TethysDrift` production parameters (`configs/snowcrab.toml`) against the snow crab biological literature [@incze1987; @lovrich1995; @saintemarie1999; @dionne2003; @kuhn2011; @epifanio2016; @ouellet2018].

## A.1 Phenology, Hatching, and Molting

| Parameter / Process | Production Setting (`snowcrab.toml`) | Empirical Benchmark | Assessment |
| :--- | :--- | :--- | :--- |
| **Hatching window** | DOY $1\text{--}120$ (Jan 1 -- Apr 30), modal peak DOY $60$ at $3\,^\circ\text{C}$, $\sigma = 20\text{ d}$ | Late winter to spring release on Scotian Shelf [@choi2012; @kuhn2011] | Consistent; Arrhenius modulation shifts modal hatch earlier in warmer bottom water ($E_a = 0.55\text{ eV}$, $Q_{10} \approx 2.34$). |
| **Base temperature ($T_0$)** | $-1.5\,^\circ\text{C}$ (`temp_base_degreedays`) | $-1.5\,^\circ\text{C}$ [@kuhn2011; @saintemarie1999] | Consistent; avoids sub-zero truncation in CIL water. |
| **Per-stage degree-days** | $270.0\,^\circ\text{C}\cdot\text{d}$ per stage (`[0, 270, 270, 270]`), reset at ecdysis | $30\text{--}45\text{ d}$ per stage [@incze1987; @ouellet2018] | Consistent; replaces superseded cumulative `65/130/200 DD` values that yielded unphysically short $31\text{ d}$ PLDs. |
| **Calendar floor** | `[0, 36, 36, 42] d` (`intermolt_days_larval`) | Minimum observed stage durations [@ouellet2018] | Complementary to thermal gate; rate saturates near $6\,^\circ\text{C}$ ($270/36 = 7.5\,^\circ\text{C}\cdot\text{d day}^{-1}$). |
| **Individual molt dispersion** | Mean-preserving lognormal, $\text{CV}_{\text{molt}} = 0.25$ | Individual developmental heterogeneity | Strictly positive, mean-preserving, fixed quantile per larva (prevents stage oscillation). |

## A.2 Vertical Movement, Mortality, and Settlement

| Parameter / Process | Production Setting (`snowcrab.toml`) | Empirical Benchmark | Assessment |
| :--- | :--- | :--- | :--- |
| **Post-hatch ascent** | $w_{\text{ascent}} \le 10\text{ mm s}^{-1}$ to $-10\text{ m}$ | $5\text{--}15\text{ mm s}^{-1}$ [@forward1988; @epifanio2016] | Consistent ($\sim 4\text{ h}$ ascent from $150\text{ m}$). |
| **Stage DVM targets** | Z1: $-50/-10\text{ m}$; Z2: $-55/-8\text{ m}$; Meg: $-120/-60\text{ m}$ | Plankton surveys [@incze1987; @lovrich1995; @saintemarie1999] | Accurate ontogenetic deepening from epipelagic zoeae to semi-benthic megalopae. |
| **DVM swimming speed** | $w_{\max} = 5\text{ mm s}^{-1}$ (`zoea2_depth_factor = 1.0`, `megalopa_swim_factor = 1.0`) | Zoeae $3\text{--}8\text{ mm s}^{-1}$; Megalopae $10\text{--}20\text{ mm s}^{-1}$ | Accurate for zoeae; conservative for megalopae (adjustable via `megalopa_swim_factor`). |
| **Passive sinking** | Z1: $-0.5$; Z2: $-1.0$; Meg: $-2.5\text{ mm s}^{-1}$ | Excess body density [@sulkin1984; @saintemarie1999] | Physically sound progression with carapace calcification. |
| **Pelagic survival optimum** | $T_{\text{opt}} = 11.0\,^\circ\text{C}$, $\sigma_T = 3.5\,^\circ\text{C}$; over-age penalty past $84\text{ d}$ | Maximal survival $10\text{--}12\,^\circ\text{C}$; max stage $\sim 84\text{ d}$ [@ouellet2018; @incze1987] | Aligned with `TethysBio`; `larval_baseline_hazards = [0, 0, 0]` in baseline connectivity runs isolates physical/settlement fate. |
| **Benthic settlement bounds** | $-500\text{ m} \le z_{\text{bed}} \le -10\text{ m}$, $\bar{T}_{\text{bed}} \le 7.0\,^\circ\text{C}$ ($M_2$-filtered) | Shelf basins $50\text{--}250\text{ m}$, core CIL $0.5\text{--}3.5\,^\circ\text{C}$, upper tolerance $6\text{--}7\,^\circ\text{C}$ [@dionne2003; @tremblay1997] | Broad shelf envelope in `snowcrab.toml`; Beta dispersion ($\text{CV}_{\text{settlement}} = 0.25$) avoids boundary clipping bias. |

---

# Appendix B: Software Architecture, Configuration, and Operational Workflows

## B.1 Package Module Structure

| Source Path | Responsibility | Key Exports / Entry Points |
| :--- | :--- | :--- |
| `src/TethysDrift.jl` | Package entry point and public API exports | Module root |
| `src/config/{configuration,conversion,defaults,domains,io,options}.jl` | Sectioned TOML loading, validation, and `HydrodynamicOptions` mapping | `load_configuration`, `configuration_to_options`, `options_to_configuration`, `save_configuration` |
| `src/data/{manifest,store_reader}.jl` | Read-only access to `TethysFlow` Zarr stores and metadata | `open_hydrodynamics`, `extract_hydrodynamic_dataset`, `variable` |
| `src/biology/larval_behavior.jl` | Hatching, ascent, DVM, BBL shear, sinking, Arrhenius degree-days, Poisson-CDF molting, mortality, settlement, SDE tracker | `initialize_larval_particles`, `sample_brood_hatch_times`, `arrhenius_hatch_rate`, `diel_vertical_migration_velocity`, `track_larval_cohort` |
| `src/analysis/{empirical_analysis,larval_storage}.jl` | Taylor dispersion fields, CFA ray-casting, connectivity matrices, Zarr/NetCDF archival, ensemble averaging | `load_cfa_polygons`, `compute_empirical_connectivity`, `estimate_empirical_movement`, `save_simulation_run!`, `compute_ensemble_model_average` |
| `src/driver.jl` | End-to-end segmented pipeline, sliding-window 4D flow interpolator, stitched coastline rasterization, 50 km domain-interior guard | `run_segment_tracking`, `run_segment_metrics`, `run_segment_visualize`, `render_all_figures` |
| `src/output/{visualization,biology_diagnostics}.jl` & `src/output/figures/*.jl` | Shelf-aligned `CairoMakie` diagnostics and standalone HTML5/Leaflet.js dashboard | `plot_particle_trajectories`, `plot_connectivity_matrix`, `plot_molt_progression`, `export_interactive_tracks_html` |

## B.2 Production CLI Execution and Reproducibility

Production runs are driven by `TethysDriftRun.jl` against a version-controlled TOML configuration (`configs/snowcrab.toml` or `configs/default.toml`):

```bash
# Full pipeline: Segment 6 (tracking) -> Segment 7 (metrics/export) -> Segment 8 (figures/HTML)
julia --project=. TethysDriftRun.jl --config=configs/snowcrab.toml --all

# Regenerate all static PNG figures and interactive HTML dashboard from stored trajectories
julia --project=. TethysDriftRun.jl --config=configs/snowcrab.toml --viz

# Re-track against a different realized ocean store
julia --project=. TethysDriftRun.jl --config=configs/snowcrab.toml --hydro-file=../lakehouse/TethysFlow/scotian_shelf/hydrodynamics.zarr --all

# Execute the package unit test suite
julia --project=. test/runtests.jl
```

## B.3 Interactive Dashboard and Static Diagnostics

- **Static diagnostics**: Segment 8 renders 21 `CairoMakie` PNG figures (most on the $35^\circ$-rotated shelf frame) covering larval trajectories, DVM profiles, settlement density, empirical velocity/diffusivity fields, regional CFA connectivity matrices, thermal exposure, molt progression, degree-day growth, survival curves, and Eulerian hydrodynamic fields (advection, tracers, stratification, cross-sections, station time series, Hovmöller depth--time profiles, bottom temperature, and T--S diagrams).
- **Interactive Leaflet.js dashboard**: `export_interactive_tracks_html` writes a paired HTML5 shell (`interactive_larval_tracks.html`) and RFC 1950 zlib-compressed sidecar (`interactive_larval_tracks.data.zz`, decimated to `max_points_per_track = 550` with `preferCanvas: true`). Features include ESRI Ocean / CartoDB Dark basemaps, playback scrubbing (`Space`, arrow keys, `1x--16x`), outcome and life-stage filters (including pre-hatch `:egg`), single-click `n`-nearest release divergence inspection (`Click-Map Nearest Releases`), individual larva dropdown focus with depth/temperature sparkline and CSV export, and floating hover tooltips. Local viewing (`file://` picker or `python -m http.server`) and orphan `gh-pages` deployment instructions are documented in [`README.md`](README.md).

---

# Appendix C: Principal symbols

| Symbol | Meaning | Units |
| :--- | :--- | :--- |
| $\boldsymbol{x}_p = (\lambda_p, \phi_p, z_p)$ | Particle position (longitude, latitude, depth) | deg, deg, m |
| $\boldsymbol{u}_h = (u, v)$ | Horizontal velocity | m s$^{-1}$ |
| $w$ | Vertical velocity | m s$^{-1}$ |
| $T, S$ | Temperature and salinity | °C, PSU |
| $\kappa_h, \kappa_v$ | Horizontal and vertical eddy diffusivity | m$^2$ s$^{-1}$ |
| $z_{\text{bed}}, T_{\text{bed}}$ | Seabed depth and bottom temperature | m, °C |
| $\bar{T}_{\text{bed}}$ | $M_2$-filtered bottom temperature | °C |
| $DD_{\text{stage}}$ | Accumulated degree-days in the current stage | °C·d |
| $D_{\text{req}}$ | Degree-day requirement per stage (270) | °C·d |
| $T_0$ | Degree-day base temperature ($-1.5$) | °C |
| $h_0$ | Poisson-CDF ecdysis hazard scale (0.35) | d$^{-1}$ |
| $d_{\max}$ | Over-age penalty onset (84) | d |
| $H_{i,t}$ | Normalized viable habitat for stage $i$ | -- |
| $P_{ij}$ | Source $i$ to destination $j$ transition probability | -- |
| $S_i, E_i$ | Self-retention and export of stratum $i$ | -- |
| $\chi$ | Simpson--Hunter stratification parameter | -- |
