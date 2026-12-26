---
title: "Biophysical Drivers of Snow Crab (*Chionoecetes opilio*) Larval Dispersal and Demographic Connectivity Across the Scotian Shelf"
subtitle: "A coupled TethysFlow-TethysDrift Lagrangian modelling framework"
author: "Jae S. Choi"
date: "2026"
bibliography: references.bib
citeproc: true
documentclass: article
papersize: letter
fontsize: 10pt
geometry: margin=2.0cm
colorlinks: true
linkcolor: NavyBlue
urlcolor: RoyalBlue
header-includes:
  - \usepackage{etoolbox}
  - \usepackage{listings}
  - \AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.15}}
  - \lstset{basicstyle=\ttfamily\scriptsize,breaklines=true,breakatwhitespace=false,columns=fullflexible,keepspaces=true,frame=none}
  - \setlength{\emergencystretch}{1.5em}
  - \sloppy
keywords:
  - Chionoecetes opilio
  - Lagrangian particle tracking
  - Oceananigans.jl
  - Diel Vertical Migration
  - Degree-day phenology
  - Scotian Shelf
  - Population connectivity
---

# Abstract

Snow crab (*Chionoecetes opilio*) is a stenothermal, subarctic decapod crustacean whose southern commercial range limit in the Northwest Atlantic lies on the Scotian Shelf. Spatial recruitment and population persistence across Fisheries and Oceans Canada Crab Fishing Areas (CFAs 20-22, 23-24, and 4X) depend on the coupling between shelf-scale circulation, maternal hatching phenology, vertical larval behavior, temperature-regulated development, and the availability of cold benthic nursery habitat at settlement.

This study documents and applies a coupled biophysical modeling framework separating 3D hydrostatic free-surface ocean hydrodynamics (`TethysFlow`, built on `Oceananigans.jl`) from offline individual-based Lagrangian larval tracking (`TethysDrift`), with physiological parameterizations harmonized to a sibling benthic population model (`TethysBio`). The ocean half integrates a $2.0\text{ km}$ shelf-aligned Lambert Conformal Conic grid (32 stretched vertical levels to $500\text{ m}$) forced by ETOPO/NWA bathymetry, ERA5 hourly atmospheric fluxes, TPXO9 boundary tides ($M_2, S_2, N_2$), and GLORYS12V1 lateral boundary relaxation across a $50\text{ km}$ sponge zone. The Lagrangian half steps individual larvae at $\Delta t = 300\text{ s}$ through the realized 4D flow fields using an Euler-Maruyama stochastic differential equation incorporating logarithmic bottom boundary layer shear, passive gravitational sinking, Visser diffusive pseudo-drift, post-hatch active ascent, stage-dependent Diel Vertical Migration (DVM), Arrhenius-weighted January-April hatching, per-stage degree-day molting ($270\,^\circ\text{C}\cdot\text{d}$ above $T_0 = -1.5\,^\circ\text{C}$ with a Poisson-CDF ecdysis hazard and calendar floor), and $M_2$-filtered benthic settlement criteria.

Under the verified baseline climatology run ($n = 1200$ benthic shelf releases, `2020-01-01` start, zero land crossings across all 70 closed Natural Earth 10m shoreline polygons, zero clamped velocity steps, and background pelagic predation disabled as `larval_baseline_hazards = [0, 0, 0]` to isolate transport, competence, and nursery-habitat filtering), larvae hatch between days $0.5$ and $117.8$ (median day $49.1$, 19 February) and settle successfully at a zero-pelagic-mortality rate of $41.3\%$ ($496/1200$) across the full domain, rising to $54.2\%$ ($388/716$) when filtered to releases originating in viable benthic snow crab habitat ($\text{HSI} > 0$, depth $10$ to $500\text{ m}$, bottom $T \le 7.0\,^\circ\text{C}$). Among viable-habitat recruits, realized Pelagic Larval Duration (PLD) is $177.9 \pm 31.9\text{ d}$ (median settlement 23 August; mean pelagic temperature $2.94 \pm 1.58\,^\circ\text{C}$) with a net settled displacement of $205.6 \pm 132.8\text{ km}$. Filtering to viable-habitat releases shows that $100\%$ of CFA North shelf releases ($40/40$) and $61.9\%$ of CFA South releases ($279/451$) lie in viable habitat, whereas only $9.0\%$ of CFA 4X shelf releases ($22/244$) do. In the inter-CFA transition matrix, CFA South retains $0.609$ (95\% CI $[0.516, 0.696]$ full-domain; $0.589$, $[0.475, 0.697]$ viable-habitat) of its surviving recruits, CFA North exports $0.389$ ($[0.194, 0.617]$) to CFA South and $0.556$ ($[0.332, 0.763]$) offshore while retaining only $0.056$ ($[0.006, 0.232]$) locally, and CFA 4X exhibits $16.0\%$ full-domain survival ($39/244$; $50.0\%$, $11/22$ viable-habitat) with substantial northeastward return to CFA South ($0.462$, $[0.313, 0.616]$ full-domain; $0.545$, $[0.270, 0.800]$ viable-habitat). Moving-window spatial settlement analysis ($R = 45\text{ km}$, area $6{,}362\text{ km}^2$) resolves the apparent N-ENS minimum on raw count maps: N-ENS has the highest local settlement count per neighborhood (median $12.0$, mean $10.8$ settled larvae) and local settlement ratio (median $0.694$, mean $0.945$), exceeding S-ENS (median $4.0$, ratio $0.333$) and CFA 4X (median $0.0$, ratio $0.091$), because $82.1\%$ ($32/39$) of full-domain recruits settling in N-ENS are imported from the Outside / Offshore stratum encompassing the Cabot Strait corridor. These baseline transition matrices and spatial settlement diagnostics establish a mechanistic basis for spatial stock assessment, harvest control rules, and marine protected area evaluation on the Scotian Shelf.

---

# 1. Introduction

There are two complementary ways to represent recruitment connectivity in marine metapopulations: a macroscopic, empirical description of stock-level abundance and spatial correlation, and a microscopic, mechanistic description of individual larval trajectories advected through a time-varying three-dimensional ocean. In fisheries management, harvest boundaries are typically drawn at macroscopic administrative scales, whereas the physical and physiological processes that determine whether a hatched larva recruits to a natal bank or is exported downstream operate at fine spatial ($1 to 10\text{ km}$) and temporal (minutes to days) scales. Linking these two scales requires an explicit, auditable biophysical representation in which physical forcing, biological rate laws, and spatial boundaries are stated without hidden defaults.

The snow crab (*Chionoecetes opilio*, Brachyura: Oregoniidae) is a cold-water stenothermal decapod distributed across the North Pacific, Bering Sea, and Northwest Atlantic, where it functions as a keystone benthic predator and supports high-value commercial fisheries [@lovrich1995; @saintemarie1996; @saintemarie1999]. In the Northwest Atlantic, the Scotian Shelf and eastern Gulf of Maine constitute the southern limit of commercial viability [@tremblay1997; @boudreau2011; @choi2012]. Because juvenile and adult snow crab are physiologically constrained to cold benthic waters (generally $< 3 to 4\,^\circ\text{C}$, with early benthic tolerance extending to $\sim 6 to 7\,^\circ\text{C}$), spatial recruitment across the shelf is governed by three coupled stages:

- maternal brooding and spring egg hatching phenology (January-April on the Scotian Shelf, peaking near March);
- planktonic advective-diffusive transport during three pelagic larval stages (Zoea I, Zoea II, and Megalopa), modulated by stage-specific vertical swimming and temperature-dependent development;
- benthic habitat suitability (depth and tidally filtered seabed temperature) at the time megalopae reach metamorphic competence and descend to settle as Instar I juveniles.

![Annual biological and management seasonal cycles of Scotian Shelf snow crab.](media/snowcrab_seasonal_cycles.png)

## 1.1 Physical Oceanographic Setting of the Scotian Shelf

The Scotian Shelf is a topographically irregular continental shelf bounded by the Laurentian Channel to the northeast, the Northeast Channel and Gulf of Maine to the southwest, and the continental slope to the southeast [@loder1997; @hannah2001]. Its bathymetry alternates between deep inner and central basins (Emerald, LaHave, and Sambro Basins, $> 250\text{ m}$), shallow outer offshore banks (Western, Sable Island, Middle, Banquereau, and Browns Banks, $30 to 80\text{ m}$), and cross-shelf saddles and canyons (Scotian Gulf, The Gully). Shelf circulation is structured by four interacting dynamical regimes:

- the southwestward **Nova Scotia Current (NSC)** along the inner shelf, driven by low-salinity buoyancy outflow exiting the Gulf of St. Lawrence through Cabot Strait;
- the **Labrador Current** shelf-break jet along the outer slope, interacting with offshore **Gulf Stream warm-core rings** (anticyclonic eddies in the Slope Sea) that drive episodic intrusions of warm, saline slope water through Northeast Channel, Scotian Gulf, The Gully, and Laurentian Channel;
- energetic barotropic **$M_2$ and $S_2$ tidal currents** over shallow offshore banks and the Bay of Fundy approaches, generating non-linear tidal rectification, anticyclonic bank gyres, and localized tidal mixing fronts [@simpson1974; @garrett1978; @loder1986; @egbert2002];
- seasonal three-layer vertical stratification featuring a warm summer surface mixed layer, a persistent sub-surface **Cold Intermediate Layer (CIL)** ($50 to 150\text{ m}$), and deeper warm slope water in the shelf basins.

![Northwest Atlantic and Maritimes regional circulation, bathymetry, and warm-core ring pathways.](media/nw_atlantic_maritimes_circulation.png)

![Scotian Shelf circulation, bathymetric landmarks, and administrative Crab Fishing Area (CFA) boundaries.](media/maritimes_consolidated_circulation_areas.png)

## 1.2 Rapid Warming in the Northwest Atlantic

Continental shelf waters of the Northwest Atlantic are warming substantially faster than the global ocean mean [@saba2016; @loder2015; @brickman2018]. Downscaled CMIP6 projections for the Scotian Shelf indicate progressive upper-ocean warming ($\Delta\text{SST} \approx +1.1\text{ to }+3.5\,^\circ\text{C}$ by mid-century), sub-surface CIL warming and volume contraction, surface freshening ($\Delta S \approx -0.25\text{ to }-0.85\text{ PSU}$) that strengthens vertical density stratification, and an increasing frequency of transient marine heatwaves [@oneill2016; @hobday2016]. Because snow crab embryonic incubation, pelagic larval duration (PLD), pelagic survival, and benthic nursery suitability are all sensitive functions of temperature [@kuhn2011; @ouellet2018], warming alters both the duration of pelagic transport and the spatial footprint of viable settlement habitat.

## 1.3 Study Objectives and Mechanistic Hypotheses

This work consolidates the mathematical formulation, software architecture, parameter audit, and baseline climatology results of the coupled `TethysFlow`--`TethysDrift` biophysical modeling system. The investigation addresses three mechanistic questions:

- **Physical-behavioral coupling**: How do post-hatch ascent, stage-dependent Diel Vertical Migration (DVM), bottom boundary layer shear, and sub-grid vertical mixing interact with realistic 3D shelf circulation and tidal rectification to govern net dispersal distance, shelf retention, and lateral domain export?
- **Inter-CFA demographic connectivity**: Under contemporary climatological forcing on the Scotian Shelf, what are the realized source-sink transition probabilities ($P_{ij}$), self-retention rates ($S_i$), and export fractions ($E_i$) across Fisheries and Oceans Canada Crab Fishing Areas (CFA North 20-22, CFA South 23-24, CFA 4X, and offshore waters)?
- **Sensitivity to ocean warming**: Under downscaled CMIP6 warming regimes and marine heatwaves, how does temperature-driven shortening of PLD interact with upper-ocean thermal stress and benthic nursery warming to shift recruitment connectivity and southern range margins?

---

# 2. Materials and Methods

## 2.1 Model Structure in Plain Terms

At its core, the modeling system asks a simple question: *if a snow crab egg hatches at a given point on the Scotian Shelf seabed in late winter or spring, where do ocean currents carry the larva, how fast does water temperature drive it through its pelagic stages, and does it reach a cold benthic nursery before leaving the shelf or dying?*

To answer that question without entangling ocean physics, larval biology, and stock-level population dynamics in a single monolithic code base, the system is organized into four loosely coupled layers:

- **`Tethys` (shared data registry)**: Stores all physical inputs once per machine (bathymetry, Natural Earth 10m coastlines, ERA5 winds and heat fluxes, TPXO9 tidal harmonics, GLORYS12V1 ocean boundaries) with recorded provenance hashes.
- **`TethysFlow` (3D ocean circulation model)**: Integrates the hydrostatic ocean equations (`Oceananigans.jl`) on a $2.0\text{ km}$ shelf-aligned grid with 32 depth layers (to $500\text{ m}$) and archives 3-hourly snapshots of 3D currents $(u, v, w)$, temperature $T$, and salinity $S$ into a single Zarr store (`hydrodynamics.zarr`).
- **`TethysDrift` (offline individual-based larval tracker)**: Reads the archived `hydrodynamics.zarr` store, seeds individual eggs on the shelf seabed, and steps each larva forward every $5\text{ min}$ ($\Delta t = 300\text{ s}$) through four sequential life-history phases until it settles on the seabed, dies in unsuitable habitat, or exits the model domain.
- **`TethysBio` (sibling benthic population model)**: Shares identical physiological rate constants and stage definitions with `TethysDrift` so that larval connectivity matrices ($P_{ij}$) can feed directly into stock-level recruitment without unit or parameter translation.

```text
[1. Tethys Data Registry]      Bathymetry, coastline, ERA5 atmosphere, TPXO9 tides, GLORYS12V1 boundaries
            |
            v
[2. TethysFlow: 3D Ocean]      2.0 km shelf grid, 32 z-levels (to 500 m), 31-day spin-up -> 517 d of 3-h (u, v, w, T, S)
            |  coupled solely by Zarr store path (`hydrodynamics.zarr`)
            v
[3. TethysDrift: Larval IBM]   Each individual larva p = 1..N follows 4 biological phases plus boundary guard (e):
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
| **Ocean (`TethysFlow`)** | $u, v, w, T, S, \eta$ | ETOPO/NWA bathy, ERA5, TPXO9, GLORYS12V1 | $2.0\text{ km}$, $5\text{ to }600\text{ s}$ step, $3\text{ h}$ save | Read-only 4D `hydrodynamics.zarr` |
| **Larval Motion (`TethysDrift`)** | $\lambda_p, \phi_p, z_p$ | Trilinear-interpolated $(u, v, w)$, $\kappa_h, \kappa_v$, DVM | $300\text{ s}$ step, $6\text{ h}$ save | Strictly marine 4D particle tracks |
| **Larval Physiology (`TethysDrift`)** | Stage, $DD_{\text{stage}}$, age, $S_p$, $\bar{T}_{\text{bed}}$ | In-situ $T(\boldsymbol{x}_p, t)$, bottom $z_{\text{bed}}$ and $T_{\text{bed}}$ | Daily hazard evaluated per step | Hatch date, stage transitions, fate |
| **Connectivity Analysis** | Source/destination CFA strata | `../lakehouse/TethysDrift/data/cfa*.dat` polygons, terminal recruit states | Management zone ($100 to 400\text{ km}$) | $P_{ij}$, $S_i$, $E_i$, Taylor dispersion fields |

Decoupling the ocean and larval models by realized store path (`[storage] ocean_model`) enforces two practical invariants:

- the ocean domain, bathymetric relief, vertical levels, and calendar clock belong solely to `hydrodynamics.zarr`, preventing silent grid or time-origin drift between the physical and biological halves;
- many larval cohorts, behavioral ablations, or biological parameterizations can be tested against the same realized 4D ocean without re-running the GPU hydrodynamic integration.

To keep memory bounded on the reprojected $797 \times 751 \times 32$ geographic grid, `TethysDrift` streams `hydrodynamics.zarr` through a two-snapshot sliding window (`_FlowWindowInterpolator`) holding only the two `Float32` 3D slices bracketing the current simulation time ($\sim 766\text{ MB}$ across $u, v, w, T, S$), using wet-corner-renormalized trilinear interpolation in space and linear interpolation in time.

## 2.2 Regional 3D Hydrodynamic Model (`TethysFlow`)

Hydrodynamic circulation is simulated with `Oceananigans.jl` [@ramadhan2020; @marshall1997; @vallis2017], integrating the 3D hydrostatic Boussinesq primitive equations:

$$\frac{\partial \boldsymbol{u}_h}{\partial t} + (\boldsymbol{u} \cdot \nabla)\boldsymbol{u}_h + f\hat{\boldsymbol{k}} \times \boldsymbol{u}_h = -\frac{1}{\rho_0}\nabla_h p + \nabla_h \cdot (\nu_h \nabla_h \boldsymbol{u}_h) + \frac{\partial}{\partial z}\!\left(\nu_v \frac{\partial \boldsymbol{u}_h}{\partial z}\right),$$

$$\frac{\partial p}{\partial z} = -\rho g = b \rho_0, \qquad \nabla \cdot \boldsymbol{u} = 0,$$

$$\frac{\partial T}{\partial t} + \boldsymbol{u} \cdot \nabla T = \nabla \cdot (\boldsymbol{\kappa}_T \nabla T), \qquad \frac{\partial S}{\partial t} + \boldsymbol{u} \cdot \nabla S = \nabla \cdot (\boldsymbol{\kappa}_S \nabla S),$$

where $\boldsymbol{u}_h = (u, v)$ is horizontal velocity ($\text{m s}^{-1}$), $w$ is vertical velocity ($\text{m s}^{-1}$), $f = 2\Omega \sin\phi$ is the Coriolis parameter ($\text{s}^{-1}$), $b = -g(\rho - \rho_0)/\rho_0$ is buoyancy ($\text{m s}^{-2}$), $\nu_h = 200.0\text{ m}^2\text{ s}^{-1}$ and $\kappa_h = 5.0\text{ m}^2\text{ s}^{-1}$ are horizontal eddy viscosity and diffusivity, and vertical turbulent mixing is closed via a prognostic CATKE TKE turbulence closure.

Key configuration details of the production Scotian Shelf ocean run (`TethysFlow/configs/scotian_shelf.toml`) are:

- **Grid and topography**: A shelf-aligned Lambert Conformal Conic grid rotated $24.5^\circ$ counterclockwise from east, centered at $(-61.5^\circ\text{E}, 45.95^\circ\text{N})$, spanning $1152 \times 896\text{ km}$ at $2.0\text{ km}$ isotropic horizontal resolution ($576 \times 448$ cells, resolving the baroclinic Rossby radius $R_d \approx 4$ to $8\text{ km}$). Vertically, 32 stretched layers (33 faces) span $0$ to $-500\text{ m}$ ($3$ to $5\text{ m}$ resolution in the upper $20\text{ m}$, expanding smoothly through the pycnocline, CIL, and Laurentian Channel). Real seafloor relief from ETOPO 2022 / Northwest Atlantic bathymetry [@ncei2022; @gebco2023] is discretized via `GridFittedBottom` immersed boundaries [@verzicco2023] after 2 Laplacian smoothing passes, with quadratic seabed drag ($C_d = 2.5 \times 10^{-3}$).
- **Surface atmospheric forcing**: Hourly ERA5 10 m winds and bulk air-sea heat fluxes (`open_meteo`), with kinematic wind stress parameterized via Large and Pond [-@large1981] and Wu [-@wu1982]:

  $$\boldsymbol{\tau}_{\text{kin}} = \frac{\rho_{\text{air}}}{\rho_{\text{water}}} C_d(U_{10}) |\boldsymbol{u}_{10}| \boldsymbol{u}_{10}, \qquad C_d(U_{10}) = \begin{cases} 1.2 \times 10^{-3}, & U_{10} \le 11.0\text{ m s}^{-1}, \\ (0.49 + 0.065 U_{10}) \times 10^{-3}, & U_{10} > 11.0\text{ m s}^{-1}, \end{cases}$$

  and kinematic surface heat flux $J_T = -Q_{\text{net}} / (\rho_0 c_p)$ ($\rho_0 c_p \approx 4.09 \times 10^6\text{ J m}^{-3}\,^\circ\text{C}^{-1}$) supplemented by Haney SST relaxation ($15\text{ W m}^{-2}\text{ K}^{-1}$).
- **Open boundaries and tides**: All four lateral boundaries relax toward seasonal GLORYS12V1 temperature, salinity, and velocity fields across a $50\text{ km}$ lateral sponge band ($\tau_{\text{sponge}} = 3600\text{ s}$) with Flather-Chapman radiation conditions. Astronomical barotropic tides ($M_2, S_2, N_2$ from TPXO9; [@egbert2002; @pugh2014]) enter through the open boundary sponge (`placement = "boundary"`), propagating dynamically into the interior and generating the $14.77\text{ d}$ spring-neap beat cycle ($T_{\text{beat}} = T_{M_2} T_{S_2} / |T_{M_2} - T_{S_2}|$). Because tidal currents are already resolved in the archived `hydrodynamics.zarr` velocity fields, `TethysDrift` adds no separate analytic tidal velocity, avoiding double-counting.
- **Time integration and spin-up**: Adaptive Courant-Friedrichs-Lewy stepping [@courant1928] ($\text{CFL}_{\text{adv}} \le 0.55$, $\text{CFL}_{\text{wave}} \le 0.70$, $\Delta t \in [5, 600]\text{ s}$) integrates from `2019-12-01T00:00:00Z` through a 31-day December spin-up ($744\text{ h}$), archiving reprojected geographic fields (`EPSG:4326`) every 3 hours from `2020-01-01` through `2021-06-01` ($517\text{ d}$, 4137 snapshots).
- **Tidal mixing front diagnostic**: Bank-scale mixing fronts are diagnosed via the generalized Simpson-Hunter parameter [@simpson1974; @garrett1978; @loder1986]:

  $$\chi = \log_{10}\!\left(\frac{h}{U_{\text{tide}}^3 + \gamma U_{\text{wind}}^3}\right),$$

  where $h$ is water depth ($\text{m}$), $U_{\text{tide}}$ and $U_{\text{wind}}$ are tidal and wind-driven shear velocity scales ($\text{m s}^{-1}$), and $\gamma \approx 0.05$. Values $\chi < 1.5$ identify vertically well-mixed bank crests, $1.5 \le \chi \le 2.0$ mark transitional tidal mixing fronts, and $\chi > 2.0$ denote stratified shelf basins.

## 2.3 Individual-Based Lagrangian Particle Tracking SDE (`TethysDrift`)

Individual larval trajectories $\boldsymbol{x}_p(t) = (\lambda_p, \phi_p, z_p)$ are integrated at $\Delta t = 300\text{ s}$ ($5\text{ min}$, archived every $6\text{ h}$) via a stochastic Langevin equation discretized with the Euler-Maruyama scheme [@kloeden1992; @north2009; @hunter1993; @visser1997]:

$$\lambda_p^{n+1} = \lambda_p^n + \frac{180}{\pi R_E \cos\phi_p^n}\left[f_{\text{bbl}}(z^n)\,u(\boldsymbol{x}^n, t^n)\,\Delta t + \sqrt{2\kappa_h \Delta t}\,\xi_x^n\right],$$

$$\phi_p^{n+1} = \phi_p^n + \frac{180}{\pi R_E}\left[f_{\text{bbl}}(z^n)\,v(\boldsymbol{x}^n, t^n)\,\Delta t + \sqrt{2\kappa_h \Delta t}\,\xi_y^n\right],$$

$$z^{n+1} = z^n + \left[w(\boldsymbol{x}^n, t^n) + w_{\text{topo}}(\boldsymbol{x}^n, t^n) + w_{\text{swim}}(z^n, t^n) + w_{\text{sink}}(\text{stage}) + \frac{\partial \kappa_v}{\partial z}\right]\Delta t + \sqrt{2\kappa_v(z^n)\,\Delta t}\,\xi_z^n,$$

where $R_E = 6.371 \times 10^6\text{ m}$ is mean Earth radius, $\xi_x^n, \xi_y^n, \xi_z^n \sim \mathcal{N}(0, 1)$ are independent standard normal draws, horizontal eddy diffusivity is $\kappa_h = 10.0\text{ m}^2\text{ s}^{-1}$ [@okubo1971], and vertical eddy diffusivity is $\kappa_v = 10^{-4}\text{ m}^2\text{ s}^{-1}$. Within the bottom boundary layer ($z - z_{\text{bed}} \le h_{\text{bbl}}$), kinematic topographic steering adds $w_{\text{topo}} = u\,\partial h/\partial x + v\,\partial h/\partial y$ along the seabed slope.

- **Logarithmic Bottom Boundary Layer (BBL) shear**: Horizontal currents attenuate logarithmically within height $h_{\text{bbl}} = 10.0\text{ m}$ above the seabed ($z_0 = 10^{-3}\text{ m}$):

  $$f_{\text{bbl}}(z) = \mathrm{clamp}\!\left(\frac{\ln(\max(z_0, z - z_{\text{bed}}) / z_0)}{\ln(h_{\text{bbl}} / z_0)},\, 0,\, 1\right).$$

- **Passive gravitational sinking**: Stage-dependent negative buoyancy reflects progressive carapace calcification [@saintemarie1999; @sulkin1984]: $w_{\text{sink}} = -0.5\text{ mm s}^{-1}$ (Zoea I), $-1.0\text{ mm s}^{-1}$ (Zoea II), and $-2.5\text{ mm s}^{-1}$ (Megalopa).
- **Visser diffusive pseudo-drift**: The deterministic vertical drift term $\partial \kappa_v / \partial z$ satisfies the Fokker-Planck mass-conservation condition in inhomogeneous turbulence, preventing spurious particle accumulation in low-diffusivity pycnoclines [@visser1997].
- **Exact coastline masking and sub-grid coastal guard**: Smoothed hydrodynamic bathymetry can retain finite interpolated velocities across indented coastal bays and headlands. To guarantee strictly marine trajectories, `TethysDrift` converts Natural Earth 10m coastline geometry (`coastline.parquet`) into a complete set of closed land polygons (`_build_closed_land_polygons`): closed island rings (Cape Breton, Prince Edward Island, Newfoundland, Anticosti, Magdalen Islands) are retained directly, while open continental coastline linestrings sharing endpoints are stitched and closed through the western continental interior so all of mainland Nova Scotia, New Brunswick, Maine, Quebec, and Labrador is masked. These polygons are scanline-rasterized onto the 2D hydrodynamic wet mask (`wet2d`, requiring all four surrounding grid corners to be wet) and paired with a `coastal2d` flag on edge-intersecting cells that invokes exact Jordan-curve point-in-polygon rejection for sub-grid ($< 2\text{ km}$) headlands and islands. Vertical sea-surface and seabed boundaries are reflecting (no-flux) on $[z_{\text{bed}}, 0.0]$, and shorelines are impenetrable (no-flux).
- **Lateral domain-edge exit condition**: Any particle whose candidate step enters the lateral relaxation sponge band of width $\max(25.0, \text{buffer\_km}) = 50.0\text{ km}$ inward from the rotated hydrodynamic wet footprint is halted immediately, marked `:off_domain`, and excluded from further advection so boundary-sponge artifacts do not contaminate shelf connectivity statistics.

## 2.4 Larval Hatching Phenology, Vertical Behavior, Development, and Settlement

All physiological rate laws and parameter names in `TethysDrift` are synchronized with the sibling benthic population model `TethysBio` so pelagic and benthic dynamics share one consistent biological representation.

### A. Benthic Seeding and Arrhenius-Weighted Sole-Cohort Hatching
Ovigerous females are seeded on the continental shelf seabed within $50 to 300\text{ m}$ water depth, $0.5 to 3.0\text{ m}$ above $z_{\text{bed}}$, strictly inside the wet interior mask. Prior to hatching, individuals remain stationary in stage `:egg`. Hatch times for a single contiguous annual cohort spanning 1 January to 30 April ($\text{DOY } 1 to 120$) are drawn from a truncated cumulative Normal distribution ($\sigma = 20.0\text{ d}$) whose modal hatch day shifts earlier in warmer benthic water and later in colder water via a Boltzmann-Arrhenius rate factor [@kuhn2011]:

$$r(\bar{T}_{\text{bed}}) = \exp\!\left[-\frac{E_a}{k_B}\left(\frac{1}{\max(270.0,\, \bar{T}_{\text{bed}} + 273.15)} - \frac{1}{T_{\text{ref}} + 273.15}\right)\right],$$

$$\mu(\bar{T}_{\text{bed}}) = \mathrm{clamp}\!\left(\frac{60.0}{r(\bar{T}_{\text{bed}})},\, 11.0,\, 110.0\right),$$

where $E_a = 0.55\text{ eV}$ ($Q_{10}(3 \to 13\,^\circ\text{C}) \approx 2.24$), $k_B = 8.617333 \times 10^{-5}\text{ eV K}^{-1}$, $T_{\text{ref}} = 3.0\,^\circ\text{C}$, and $\bar{T}_{\text{bed}}$ is the local annual-mean bottom temperature sampled from the hydrodynamic store. If the configured tracking horizon cannot accommodate the hatch window plus a minimum pelagic window ($150\text{ d}$), the model raises an explicit error rather than silently shifting hatching out of season.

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

$$DD_{\text{stage}}(t) = \int_{t_{\text{molt}}}^{t} (T_{\text{ref}} - T_0)\,r\!\left(T(\boldsymbol{x}(\tau), \tau)\right)\,\frac{d\tau}{86400},$$

where $\tau$ is in seconds (so $d\tau / 86400$ converts to days). Stage transitions (`zoea1` $\to$ `zoea2` $\to$ `megalopa` $\to$ competent) are governed by two complementary gates matching `TethysBio`:

- a **thermal gate** of $D_{\text{req}} = 270.0\,^\circ\text{C}\cdot\text{d}$ per stage (with individual variation drawn once per larva from a mean-preserving lognormal distribution, $\text{CV}_{\text{molt}} = 0.25$), evaluated through the continuous Poisson-CDF daily transition hazard ($h_0 = 0.35\text{ d}^{-1}$, matching Julia's `cdf(Poisson(D_req), floor(DD))` argument order):

  $$p_{\text{trans}} = 1 - \exp\!\left(-h_0\,\mathrm{PoissonCDF}\!\left(\lfloor DD_{\text{stage}} \rfloor;\, \lambda = D_{\text{req}}\right)\frac{\Delta t}{86400}\right);$$

- a **calendar gate** enforcing minimum observed intermolt durations of $36\text{ d}$ for Zoea I, $36\text{ d}$ for Zoea II, and $42\text{ d}$ for Megalopa [@incze1987; @ouellet2018].

Under the Arrhenius degree-day formulation ($T_{\text{ref}} = 3.0\,^\circ\text{C}$, $T_0 = -1.5\,^\circ\text{C}$, $E_a = 0.55\text{ eV}$, $Q_{10}(3 \to 13\,^\circ\text{C}) \approx 2.24$), the rate equals $5.77\,^\circ\text{C}\cdot\text{d day}^{-1}$ at $6.0\,^\circ\text{C}$ and crosses the $36\text{ d}$ zoeal calendar floor ($270 / 36 = 7.5\,^\circ\text{C}\cdot\text{d day}^{-1}$) at $T \approx 9.2\,^\circ\text{C}$ (under a linear $T - T_0$ rule, the crossover would occur at $6.0\,^\circ\text{C}$); the $42\text{ d}$ megalopa calendar floor ($270 / 42 = 6.43\,^\circ\text{C}\cdot\text{d day}^{-1}$) binds earlier at $T \approx 7.3\,^\circ\text{C}$. Above each crossover, the calendar floor binds and developmental rate saturates, preventing unphysically short stages.

### D. Pelagic Survival Envelope and Over-Age Penalty
Instantaneous pelagic mortality combines a stage-specific baseline hazard scaled by a quadratic thermal penalty around the pelagic survival optimum $T_{\text{opt}} = 11.0\,^\circ\text{C}$ ($\sigma_T = 3.5\,^\circ\text{C}$; [@ouellet2018]) with a linear developmental over-age penalty once a larva exceeds $d_{\max} = 84.0\text{ d}$ in a single stage:

$$\mu_{\text{pelagic}}(T, d) = h_{\text{base,stage}}\!\left[1 + \frac{1}{2}\left(\frac{T - T_{\text{opt}}}{\sigma_T}\right)^2\right] + 0.05\,\frac{\max(0,\, d - d_{\max})}{10.0}.$$

In the connectivity-focused production configuration (`configs/snowcrab.toml`), pelagic baseline natural mortality is set to `[0.0, 0.0, 0.0]` (retaining the over-age arrest penalty and benthic settlement-habitat mortality) so cohort fate isolates physical advection, developmental competence, and nursery habitat suitability; full pelagic mortality (`[0.020, 0.020, 0.015] d^-1` with individual frailty $\text{CV}_{\text{mortality}} = 0.25$; [@rumrill1990]) remains configurable for absolute survival budgets.

### E. Tidally Filtered Benthic Settlement Suitability
Because semi-diurnal $M_2$ internal tides displace the thermocline over $12.42\text{ h}$ ($44{,}712\text{ s}$), seabed temperature is smoothed with an exponential low-pass filter:

$$\bar{T}_{\text{bed}}(t + \Delta t) = (1 - \alpha)\bar{T}_{\text{bed}}(t) + \alpha T_{\text{bed}}(t), \qquad \alpha = \frac{\Delta t}{44712}, \qquad 0 < \Delta t \le 44{,}712\text{ s}.$$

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

Release and settlement locations are classified into Fisheries and Oceans Canada management zones via Jordan-curve horizontal ray-casting against exact administrative polygon vertices (`../lakehouse/TethysDrift/data/cfanorth.dat`, 15 vertices; `../lakehouse/TethysDrift/data/cfasouth.dat`, 26 vertices; `../lakehouse/TethysDrift/data/cfa4x.dat`, 28 vertices), plus a catch-all `Outside / Offshore` stratum for continental slope and adjacent shelf waters:

- **CFA North (CFAs 20-22)**: Eastern Cape Breton and Cabot Strait shelf
  (N-ENS in DFO stock-assessment terminology);
- **CFA South (CFAs 23-24)**: Middle and Eastern Scotian Shelf (S-ENS);
- **CFA 4X**: Southwestern Nova Scotia, Browns Bank, and Bay of Fundy approach;
- **Outside / Offshore**: Shelf-break, slope, and waters outside the three CFA polygons.

For surviving trajectories originating in zone $i$ and ending in zone $j$ (settled recruits plus any larvae still pelagic at the horizon, weighted by their survival probability), the transition probability matrix $P_{ij}$ is defined as:

$$P_{ij} = \frac{\sum_{p \in (i \to j)} S_p(t_{\text{end}})}{\sum_{k}\sum_{p \in (i \to k)} S_p(t_{\text{end}})},$$

with self-retention $S_i = P_{ii}$, cross-boundary export $E_i = \sum_{j \ne i} P_{ij}$, empty source strata defaulting to `NaN` rather than fabricated self-retention, and 95\% Jeffreys $\mathrm{Beta}(k_{ij} + 0.5,\, n_i - k_{ij} + 0.5)$ credible intervals for the conditional transition, where $n_i = \sum_j k_{ij}$ is the survival-weighted number of surviving trajectories from source $i$. Per-source unconditional settlement rates ($n_i / N_{\text{released},i}$) are reported alongside. Complementing the transition matrix, the analysis module computes gridded Eulerian mean velocity and effective Taylor eddy diffusivity fields, gridded settlement density, thermal exposure maps, and cohort-level stage progression diagnostics. All outputs are archived in Zstd-compressed Zarr (`larval_trajectories.zarr`, `larval_dispersal_analysis.zarr`), NetCDF4 (`larval_dispersal_analysis.nc`), shelf-aligned $24.5^\circ$-rotated `CairoMakie` figures, and a standalone interactive HTML5/Leaflet.js dashboard (`interactive_larval_tracks.html` paired with a zlib-compressed `.data.zz` sidecar).

## 2.7 Explicit Modeling Assumptions and Scope Boundaries

Every biophysical model substitutes tractable mathematical proxies for unresolved physical and ecological processes. Grouping the assumptions explicitly clarifies where model outputs represent physical transport constraints and where they depend on operational simplifications.

### Physical and Hydrodynamic Assumptions
- **Hydrostatic Boussinesq dynamics at $2.0\text{ km}$**: Vertical accelerations are neglected relative to buoyancy and gravity, and eddies smaller than the grid scale ($\lesssim 4 to 6\text{ km}$ effective resolution) are parameterized through constant horizontal viscosity/diffusivity and a sub-grid random walk ($\kappa_h = 10\text{ m}^2\text{ s}^{-1}$, $\kappa_v = 10^{-4}\text{ m}^2\text{ s}^{-1}$). If sub-mesoscale fronts or narrow coastal jets dominate local retention in a bay, the $2.0\text{ km}$ field will smooth those pathways.
- **3-hourly Eulerian archiving**: Archiving $(u, v, w, T, S)$ every $3\text{ h}$ resolves semidiurnal tides ($M_2 = 12.42\text{ h}$) and inertial oscillations ($T_f \approx 17.1\text{ h}$), assuming linear temporal interpolation between snapshots introduces negligible phase error for $5\text{ min}$ particle steps. High-frequency internal waves and storm-driven surface bursts shorter than $3\text{ h}$ are smoothed.
- **No double-counted tides**: Barotropic tides ($M_2, S_2, N_2$) enter through `TethysFlow`'s TPXO9 boundary forcing and are read directly from `hydrodynamics.zarr`; `TethysDrift` adds no separate analytic tidal velocity.
- **Mass-conserving vertical dispersion**: Sub-grid vertical mixing includes the Visser [-@visser1997] pseudo-drift term $\partial \kappa_v / \partial z$ so particles do not accumulate artificially in low-diffusivity pycnoclines.
- **Hard shoreline and $50\text{ km}$ sponge boundaries**: Particles cannot step onto Natural Earth 10m land polygons (verified $0\%$ land occupancy) and are halted immediately (`:off_domain`) upon entering the $50\text{ km}$ lateral relaxation sponge, assuming larvae that exit into the boundary relaxation band do not re-enter the shelf interior.

### Biological and Behavioral Assumptions
- **Passive horizontal advection**: Horizontal larval swimming speeds ($< 5\text{ mm s}^{-1}$) are small relative to shelf currents ($0.10 to 0.50\text{ m s}^{-1}$); active movement is restricted to vertical ascent and stage-dependent DVM. If competent megalopae orient horizontally toward chemical or acoustic seabed cues over kilometer scales, actual shoreward settlement could exceed modeled rates.
- **Fixed diurnal DVM schedule**: Vertical swimming tracks prescribed stage-specific daytime and nighttime depths without dynamic behavioral plasticity (e.g., active avoidance of warm surface layers, predators, or prey-patch tracking) beyond CIL/turbidity bounds.
- **Temperature-controlled, food-unlimited development**: Stage progression depends solely on in-situ temperature via the Arrhenius degree-day integral and calendar floor; phytoplankton bloom timing and zooplankton prey availability are assumed non-limiting during the pelagic phase.
- **Single annual hatching cohort**: Hatching is bounded to DOY $1 to 120$ (Jan-Apr) and modulated by local annual-mean benthic temperature rather than explicitly separating primiparous and multiparous brooding histories or multi-year embryonic diapause inside the Lagrangian step.
- **Zero background pelagic predation in connectivity mode**: The baseline production run sets `larval_baseline_hazards = [0.0, 0.0, 0.0]` so $P_{ij}$ isolates physical transport, developmental competence, and settlement-habitat filtering. Absolute recruit survival requires enabling the stage-specific pelagic mortality rates (`[0.020, 0.020, 0.015] d^-1`) and accounting for spatial predation heterogeneity.
- **Depth and temperature as settlement habitat proxies**: Benthic suitability is evaluated solely from seabed depth ($-500\text{ to }-10\text{ m}$) and $M_2$-filtered bottom temperature ($\bar{T}_{\text{bed}} \le 7.0\,^\circ\text{C}$), omitting substrate grain size (mud/silt preference) and density-dependent benthic cannibalism by older instars [@dionne2003].

### Spatial and Statistical Assumptions
- **Uniform seabed seeding**: The baseline cohort seeds $n = 1200$ larvae uniformly across wet shelf seabed ($50 to 300\text{ m}$) within the buffered CFA envelope to map *potential* physical connectivity rather than *realized* demographic flux; weighting source zones by survey ovigerous female biomass is required for stock-level recruitment forecasts.
- **One-way offline coupling**: Larvae act as passive biological tracers that experience ocean physics without feeding back on water-column properties or competing with one another.

## 2.8 Numerical implementation and reproducibility

The tracker advances each particle with the Euler-Maruyama update of Section 2.3 at $\Delta t = 300\text{ s}$ and archives every $6\text{ h}$. Vertical positions satisfy no-flux mirror reflection on $[z_{\text{bed}}, 0.0]$ (`z_lo + span_z - abs(mod(z_new - z_lo, 2 * span_z) - span_z)`), avoiding simple boundary clamping that pins particles where $f_{\text{bbl}} = 0$; a candidate horizontal step that would cross a land polygon or dry grid cell is rejected (holding the particle at its prior wet position), while a step into the $50\text{ km}$ lateral sponge is terminal (`:off_domain`). Note that `src/driver.jl` falls back to `rotation_deg = 35.0` if the attribute is absent from the Zarr store (the production run inherits $24.5^\circ$ from `TethysFlow`), and `configs/snowcrab.toml` inherits `max_current_speed = 3.0 m s^-1` from `src/config/options.jl`. Stage transitions are evaluated at each step once the calendar floor (`intermolt_days_larval`) is met, using the per-larva lognormal-dispersed degree-day requirement (`cv_molt`) inside the continuous Poisson-CDF hazard integrated over $\Delta t$.

The flow field is streamed through a two-snapshot sliding window, so memory is bounded by two $797 \times 751 \times 32$ `Float32` slices across five variables ($\sim 766\text{ MB}$) rather than the full 4137-snapshot archive. Spatial interpolation is trilinear with wet-corner renormalization and temporal interpolation is linear. These choices are exposed in `src/driver.jl` and `src/data/store_reader.jl` rather than hidden in a library call.

A run is specified by a TOML configuration and an ocean store path:

```bash
julia --project=. TethysDriftRun.jl --config=configs/snowcrab.toml --all
```

The manuscript is built with the project Makefile:

```bash
make figures   # regenerate cfa_domains.png & connectivity_matrix.png (checks other PNGs)
make pdf       # pandoc + pdflatex -> TethysDrift.pdf
make html      # standalone HTML
```

The CFA boundary polygons used for source and destination classification are stored in `../lakehouse/TethysDrift/data/cfa4x.dat`, `../lakehouse/TethysDrift/data/cfanorth.dat`, and `../lakehouse/TethysDrift/data/cfasouth.dat`. Figure assets are stored in `media/`. The build targets require Julia for the figure script and pandoc plus a LaTeX installation for the PDF.

---

# 3. Results

*Note: Sections 3.1-3.3 report verified empirical outputs from the production baseline climatology run (`configs/snowcrab.toml`, `2020-01-01` start, $n = 1200$, zero land crossings, $50\text{ km}$ boundary margin). Section 3.4 outlines the companion behavioral-ablation and CMIP6 warming experiments to be executed under this unified `270 DD` Arrhenius/Poisson-CDF formulation; earlier preliminary numbers computed under the superseded cumulative `65/130/200 DD` parameterization have been retired and are not quoted.*

## 3.1 Baseline Hydrodynamic Regime

Under contemporary seasonal forcing (`2020-01-01` through `2021-06-01`, $517\text{ d}$ post-spinup), the $2.0\text{ km}$ `TethysFlow` realization reproduces the primary circulation and stratification features of the Scotian Shelf:

- a persistent southwestward Nova Scotia Current along the inner shelf paired with shelf-break transport along the outer banks;
- bank-scale tidal mixing over Browns, Western, and Sable Island Banks contrasting with persistent seasonal stratification and Cold Intermediate Layer preservation over Emerald, LaHave, and central shelf basins;
- seasonal warming of the surface mixed layer from winter minima through late-summer maxima while deeper shelf basins retain cold CIL water suitable for benthic snow crab settlement.

## 3.2 Baseline Larval Phenology, Transport, and Cohort Fate

Across the $n = 1200$ benthic shelf cohort released under baseline climatology (`start_date = 2020-01-01`, `DOY 1`, `larval_baseline_hazards = [0, 0, 0]`), we report both the full-domain seeding ($n = 1200$) and the subset originating in viable benthic snow crab habitat ($\text{HSI} > 0$, $n = 716$, of which $509$ occupy optimal $\text{HSI} \ge 0.5$ habitat):

| Metric | Full-Domain Releases ($n = 1200$) | Viable-Habitat Releases ($\text{HSI} > 0$, $n = 716$) |
| :--- | :--- | :--- |
| **Hatching window, all releases (days from Jan 1)** | $0.5$ to $117.8\text{ d}$ (med $49.1\text{ d}$, 19 Feb; mean $49.4\text{ d}$) | $1.8$ to $117.8\text{ d}$ (med $56.8\text{ d}$, 27 Feb; mean $56.9\text{ d}$) |
| **Hatching window, settled subset** | $1.8$ to $117.8\text{ d}$ (med $55.9\text{ d}$, 26 Feb; mean $55.8\text{ d}$) | $1.8$ to $117.8\text{ d}$ (med $60.6\text{ d}$, 2 Mar; mean $59.7\text{ d}$) |
| **Successful settlement (`:settled_successful`)** | $496 / 1200$ ($41.3\%$; zero pelagic predation) | $388 / 716$ ($54.2\%$; zero pelagic predation) |
| **Unsuitable habitat mortality (`:settled_unsuitable`)** | $347 / 1200$ ($28.9\%$) | $179 / 716$ ($25.0\%$) |
| **Lateral boundary exit (`:off_domain`, $50\text{ km}$ sponge)** | $309 / 1200$ ($25.8\%$) | $108 / 716$ ($15.1\%$) |
| **Remaining pelagic at day 340 (`:pelagic`)** | $48 / 1200$ ($4.0\%$; $5$ surviving) | $41 / 716$ ($5.7\%$; $5$ surviving) |
| **Settlement timing (settled recruits)** | $125.8$ to $338.5\text{ d}$ (med $228.9\text{ d}$, 17 Aug; mean $229.5\text{ d}$) | $125.8$ to $338.5\text{ d}$ (med $235.4\text{ d}$, 23 Aug; mean $237.7\text{ d}$) |
| **Realized Pelagic Larval Duration (PLD, settled)** | $173.7 \pm 32.6\text{ d}$ (med $171.9\text{ d}$, $116.5$ to $304.2\text{ d}$) | $177.9 \pm 31.9\text{ d}$ (med $178.5\text{ d}$, $117.8$ to $271.2\text{ d}$) |
| **Mean pelagic exposure temperature** | All: $4.86 \pm 2.24\,^\circ\text{C}$; Settled: $3.37 \pm 1.82\,^\circ\text{C}$ | All: $3.88 \pm 2.05\,^\circ\text{C}$; Settled: $2.94 \pm 1.58\,^\circ\text{C}$ |
| **Net horizontal displacement (all / settled)** | $231.7 \pm 137.3\text{ km}$ / $206.0 \pm 129.9\text{ km}$ | $245.3 \pm 143.5\text{ km}$ / $205.6 \pm 132.8\text{ km}$ |

Restricting releases to viable benthic habitat ($\text{HSI} > 0$) raises successful settlement from $41.3\%$ to $54.2\%$ and cuts lateral domain loss from $25.8\%$ to $15.1\%$, while shifting median hatching later by $7.7\text{ d}$ (from 19 February to 27 February) because viable snow crab grounds sit in colder CIL bottom water.

## 3.3 Baseline Inter-CFA Demographic Connectivity

Classifying surviving recruits against the exact DFO CFA boundary polygons yields both per-source unconditional survival/settlement rates and the conditional transition probability matrix $P_{ij}$ with 95\% Jeffreys credible intervals.

#### Full-Domain Releases ($n = 1200$; $501$ surviving: $496$ settled + $5$ pelagic)

| Source Stratum ($N_{\text{rel}}$, $n_{\text{surv}}$, Rate) | CFA North (20-22) | CFA South (23-24) | CFA 4X (SW NS) | Outside / Offshore |
| :--- | :--- | :--- | :--- | :--- |
| **CFA North** ($40$, $18$, $45.0\%$) | **0.056** $[0.006, 0.232]$ (1) | 0.389 $[0.194, 0.617]$ (7) | 0.000 $[0.000, 0.129]$ (0) | 0.556 $[0.332, 0.763]$ (10) |
| **CFA South** ($451$, $110$, $24.4\%$) | 0.055 $[0.023, 0.109]$ (6) | **0.609** $[0.516, 0.696]$ (67) | 0.145 $[0.089, 0.220]$ (16) | 0.191 $[0.126, 0.272]$ (21) |
| **CFA 4X** ($244$, $39$, $16.0\%$) | 0.000 $[0.000, 0.062]$ (0) | 0.462 $[0.313, 0.616]$ (18) | **0.538** $[0.384, 0.687]$ (21) | 0.000 $[0.000, 0.062]$ (0) |
| **Outside / Offshore** ($465$, $334$, $71.8\%$) | 0.096 $[0.068, 0.131]$ (32) | 0.234 $[0.191, 0.281]$ (78) | 0.003 $[0.000, 0.014]$ (1) | **0.668** $[0.616, 0.717]$ (223) |

#### Viable-Habitat Releases ($\text{HSI} > 0$, $n = 716$; $393$ surviving: $388$ settled + $5$ pelagic)

| Source Stratum ($N_{\text{rel}}$, $n_{\text{surv}}$, Rate) | CFA North (20-22) | CFA South (23-24) | CFA 4X (SW NS) | Outside / Offshore |
| :--- | :--- | :--- | :--- | :--- |
| **CFA North** ($40$, $18$, $45.0\%$) | **0.056** $[0.006, 0.232]$ (1) | 0.389 $[0.194, 0.617]$ (7) | 0.000 $[0.000, 0.129]$ (0) | 0.556 $[0.332, 0.763]$ (10) |
| **CFA South** ($279$, $73$, $26.2\%$) | 0.041 $[0.012, 0.106]$ (3) | **0.589** $[0.475, 0.697]$ (43) | 0.096 $[0.044, 0.179]$ (7) | 0.274 $[0.182, 0.384]$ (20) |
| **CFA 4X** ($22$, $11$, $50.0\%$) | 0.000 $[0.000, 0.200]$ (0) | 0.545 $[0.270, 0.800]$ (6) | **0.455** $[0.200, 0.730]$ (5) | 0.000 $[0.000, 0.200]$ (0) |
| **Outside / Offshore** ($375$, $291$, $77.6\%$) | 0.082 $[0.055, 0.118]$ (24) | 0.237 $[0.191, 0.288]$ (69) | 0.000 $[0.000, 0.009]$ (0) | **0.680** $[0.625, 0.732]$ (198) |

Comparing the two matrices isolates the effect of seeding only within viable adult habitat:

- **Strong mid-shelf retention in CFA South**: Under viable-habitat releases, CFA South ($279$ of $451$ full-domain releases viable; $26.2\%$ survival, $73/279$) retains $58.9\%$ ($[0.475, 0.697]$; $60.9\%$ full-domain) locally and supplies a smaller downstream subsidy to CFA 4X ($0.096$, $[0.044, 0.179]$ vs. $0.145$ when warm non-viable western shelf releases are included).
- **Strong export and minimal local retention from CFA North**: Every CFA North shelf release ($40/40$) lies in viable cold habitat ($45.0\%$ survival), yet only $0.056$ ($[0.006, 0.232]$, $1/18$) is retained locally. Most survivors are exported offshore ($0.556$, $[0.332, 0.763]$, $10/18$) or southwestward to CFA South ($0.389$, $[0.194, 0.617]$, $7/18$).
- **Habitat contraction and northeastward return from CFA 4X**: Only $9.0\%$ ($22/244$) of full-domain CFA 4X shelf area satisfies viable cold snow crab habitat ($\text{HSI} > 0$). Filtering out the warm non-viable releases raises CFA 4X's per-source survival rate from $16.0\%$ ($39/244$) to $50.0\%$ ($11/22$). In both matrices, CFA 4X exports roughly half of its surviving recruits back to CFA South ($0.462$, $[0.313, 0.616]$ full-domain; $0.545$, $[0.270, 0.800]$ viable-habitat) while retaining the remainder locally ($0.538$ full-domain; $0.455$ viable-habitat).

#### Receiving-side settlement accounting and moving-window spatial analysis (N-ENS)

A transition matrix is read by row, so the N-ENS column above is easily misread as "N-ENS receives almost nothing". Summing the columns instead gives the receiving-side budget. Counts are surviving trajectories (settled recruits plus the 5 larvae still pelagic at the horizon in both the full-domain and viable-habitat cohorts):

| Receiving stratum | Full-domain survivors (%) | Viable-habitat survivors (%) | Survivors per $10^3\,\mathrm{km}^2$ (full; viable) | Largest supplier |
| :--- | :--- | :--- | :--- | :--- |
| **N-ENS (CFA North)** | $39/501$ ($7.8\%$) | $28/393$ ($7.1\%$) | $1.74$; $1.25$ | Outside / Offshore ($32$; $24$) |
| **S-ENS (CFA South)** | $170/501$ ($33.9\%$) | $125/393$ ($31.8\%$) | $0.53$; $0.39$ | Outside / Offshore ($78$; $69$) |
| **CFA 4X** | $38/501$ ($7.6\%$) | $12/393$ ($3.1\%$) | $0.21$; $0.07$ | CFA 4X ($21$); CFA South ($7$) |
| **Outside / Offshore** | $254/501$ ($50.7\%$) | $228/393$ ($58.0\%$) | n/a (no polygon) | Outside / Offshore ($223$; $198$) |

The per-area column uses the planimetric polygon areas computed from the vertices in `../lakehouse/TethysDrift/data/cfa*.dat` ($2.24\times10^4$, $3.18\times10^5$, and $1.79\times10^5\,\mathrm{km}^2$ for N-ENS, S-ENS, and 4X). The polygons are not clipped to land, so the areas are upper bounds and the per-area densities are lower bounds; the ranking is nevertheless set by the order-of-magnitude size contrast.

To evaluate spatial differences in settlement rate without polygon-size distortion or the sparseness of unsmoothed grid-cell histograms, we also compute circular moving-window counts (radii $R = 40$, $45$, and $50\text{ km}$, areas $5{,}027$, $6{,}362$, and $7{,}854\text{ km}^2$) on a regular $0.1^\circ$ grid for summary statistics (archived in `media/settlement_moving_window_summary.csv`) and a $0.06^\circ$ grid for mapping (Figure 4). The local settlement ratio is defined as `settled / released` within each neighborhood and evaluated where at least $3$ larvae were released:

| Radius ($R$, area) | Stratum (grid $n$) | Settled count: med / mean / p90 / max | Released count: med / mean | Local ratio (`settled / released`): med / mean |
| :--- | :--- | :--- | :--- | :--- |
| $40\text{ km}$ ($5{,}027\text{ km}^2$) | **N-ENS** ($271$) | $9.0$ / $8.5$ / $14.0$ / $17$ | $11.0$ / $10.9$ | $0.625$ / $0.887$ |
| | **S-ENS** ($2090$) | $2.0$ / $4.5$ / $12.0$ / $21$ | $13.0$ / $12.0$ | $0.333$ / $0.403$ |
| | **CFA 4X** ($1020$) | $0.0$ / $2.1$ / $7.0$ / $22$ | $10.0$ / $11.0$ | $0.071$ / $0.194$ |
| $45\text{ km}$ ($6{,}362\text{ km}^2$) | **N-ENS** ($271$) | $12.0$ / $10.8$ / $18.0$ / $20$ | $14.0$ / $13.9$ | $0.694$ / $0.945$ |
| | **S-ENS** ($2090$) | $4.0$ / $5.7$ / $15.0$ / $25$ | $16.0$ / $15.2$ | $0.333$ / $0.415$ |
| | **CFA 4X** ($1020$) | $0.0$ / $2.6$ / $9.0$ / $24$ | $13.0$ / $13.9$ | $0.091$ / $0.193$ |
| $50\text{ km}$ ($7{,}854\text{ km}^2$) | **N-ENS** ($271$) | $15.0$ / $13.5$ / $20.0$ / $24$ | $18.0$ / $17.3$ | $0.778$ / $1.123$ |
| | **S-ENS** ($2090$) | $5.0$ / $7.0$ / $18.0$ / $28$ | $19.0$ / $18.7$ | $0.344$ / $0.442$ |
| | **CFA 4X** ($1020$) | $1.0$ / $3.3$ / $11.0$ / $24$ | $16.0$ / $17.0$ | $0.100$ / $0.206$ |

![Moving-window spatial settlement analysis ($R = 45\text{ km}$, neighborhood area $6{,}362\text{ km}^2$, $n = 1200$ releases, $496$ successful settlements; minor NaN-aware Gaussian smoothing, $\sigma = 1.2$ grid cells $\approx 8\text{ km}$, plotted on a $\log_{10}$ color scale). Panel A shows released larvae count within $45\text{ km}$; Panel B shows successfully settled larvae count within $45\text{ km}$; Panel C shows the local settlement ratio (`settled / released`, diverging scale centered at $1.0$, masked where fewer than $3$ larvae were released). Ratios above $1.0$ (warm tones) highlight net-import corridors, notably along the northern N-ENS margin adjoining Cabot Strait. Summary statistics for $R = 40$, $45$, and $50\text{ km}$ are stored in `media/settlement_moving_window_summary.csv`.](media/settlement_moving_window.png){#fig:movingwindow width=100%}

To link these spatial settlement patterns to transport pathways, we also map the Gaussian-smoothed ($\sigma = 25\text{ km}$, cutoff $60\text{ km}$) net displacement and circular mean drift bearing from release to settlement across the $496$ successfully settled larvae (Figure 5; vector-component smoothing on $(\cos\theta, \sin\theta)$ prevents wraparound artifacts across $0^\circ / 360^\circ$). Note that all $5$ surviving pelagic larvae at day $340$ reside in `Outside / Offshore`, reconciling the $254$ survivors in the receiving-side budget above with the $249$ settled recruits below. Because directional coherence $R$ is low to moderate ($0.234$ to $0.439$), mean bearings should be interpreted as central tendencies of broad, partly multimodal arrival distributions rather than narrow corridors. Summary values by receiving stratum are archived in `media/settlement_distance_direction_summary.csv`:

| Receiving stratum ($n_{\text{settled}}$) | Net displacement: med / mean $\pm$ SD / p90 (km) | Mean bearing ($^\circ$CW from N) | Resultant length $R$ |
| :--- | :--- | :--- | :--- |
| **N-ENS (CFA North)** ($39$) | $245.8$ / $242.3 \pm 105.6$ / $384.0$ | $293.4^\circ$ (WNW) | $0.329$ |
| **S-ENS (CFA South)** ($170$) | $211.8$ / $225.7 \pm 122.1$ / $386.1$ | $156.2^\circ$ (SSE) | $0.406$ |
| **CFA 4X** ($38$) | $134.6$ / $143.1 \pm 85.9$ / $235.8$ | $253.6^\circ$ (WSW) | $0.439$ |
| **Outside / Offshore** ($249$) | $165.2$ / $196.5 \pm 139.8$ / $426.9$ | $347.5^\circ$ (NNW) | $0.234$ |

![Smoothed spatial map of distance travelled and mean drift direction before settlement (Gaussian kernel $\sigma = 25\text{ km}$, cutoff $60\text{ km}$, settled $n = 496$). Panel A shows kernel-weighted mean net displacement (release to settlement, km) with $100$, $200$, and $300\text{ km}$ contours. Panel B shows the kernel-weighted circular mean drift bearing ($^\circ$CW from North) on a cyclic color scale (`romaO`), with black arrows drawn where directional coherence $R \ge 0.20$.](media/settlement_distance_direction.png){#fig:distdir width=100%}

Three features of this combined accounting explain why N-ENS appears sparse in raw settlement-density maps despite high local settlement rates:

- **N-ENS is small and source-limited, not unproductive.** Only $40$ of $1200$ releases ($3.3\%$) start in N-ENS, yet its full-domain per-source survival is the highest of the three CFA strata ($18/40$, $45.0\%$; all $40$ releases lie in viable habitat) and it receives $7.8\%$ ($39/501$) of all survivors, more than double its release share. On an equal-area basis, N-ENS receives $1.74$ survivors per $10^3\,\mathrm{km}^2$ ($1.25$ viable), over three times S-ENS ($0.53$; $0.39$) and eight to eighteen times CFA 4X ($0.21$; $0.07$). The moving-window analysis confirms this ranking at all three radii: at $R = 45\text{ km}$, N-ENS has a median of $12.0$ settled larvae per window (versus $4.0$ in S-ENS and $0.0$ in CFA 4X) despite a slightly *lower* median release count ($14.0$ versus $16.0$ in S-ENS).
- **Local settlement in N-ENS is overwhelmingly imported.** Only $1$ of the $39$ full-domain ($1$ of $28$ viable-habitat) survivors received by N-ENS originates inside N-ENS itself ($2.6\%$ local contribution). The Outside / Offshore stratum supplies $32$ ($82.1\%$) and $24$ ($85.7\%$), respectively, and CFA South supplies $6$ ($15.4\%$) and $3$ ($10.7\%$). Because the Outside / Offshore stratum includes the Cabot Strait and northern shelf-break corridor, the mean local ratio in N-ENS reaches $0.945$ at $R = 45\text{ km}$ and $1.123$ at $R = 50\text{ km}$, exceeding $2.0$ along the northeastern edge adjoining Cabot Strait (Figure 4C).
- **CFA 4X has the lowest spatial settlement rate on the shelf, but viable releases contribute back to S-ENS.** Across $1020$ grid nodes inside CFA 4X, median settled counts are $0.0$ at both $R = 40$ and $45\text{ km}$ (and $1.0$ at $R = 50\text{ km}$), with local settlement concentrated near the cold outer margin (max $24$ at $R = 45\text{ km}$). Full-domain per-source survival is $16.0\%$ ($39/244$), rising to $50.0\%$ ($11/22$) when filtered to viable habitat ($\text{HSI} > 0$). Although the viable 4X subset remains small ($n = 22$, $11$ survivors), both matrices show zero supply to N-ENS and substantial northeastward return to CFA South ($0.462$ full-domain; $0.545$ viable-habitat).

## 3.4 Planned behavioral-ablation and climate-scenario experiments

To complete the full experimental matrix under the harmonized `270 DD` Arrhenius/Poisson-CDF formulation, two companion ensembles will be executed and archived alongside `S0`:

- **Behavioral ablation suite** (against baseline `S0` hydrodynamics): passive surface drifters ($z = -5\text{ m}$), passive mid-depth drifters ($z = -40\text{ m}$), active DVM without BBL attenuation, and full active DVM + BBL + sinking (`S0`), quantifying the exact fractional increase in shelf retention attributable to vertical shear exploitation and megalopal deepening.
- **CMIP6 climate perturbation suite** (`S1` SSP1-2.6, `S2` SSP2-4.5, `S3` SSP5-8.5, and `S4` Category IV MHW): re-running both `TethysFlow` stratification anomalies and `TethysDrift` cohorts to quantify changes in (i) realized PLD under the calendar-floor saturation limit ($114\text{ d}$ minimum), (ii) over-age arrest vs. unsuitable benthic settlement mortality, and (iii) shifts in inter-CFA connectivity $P_{ij}$ and southern nursery contraction in CFA 4X.

## 3.5 Figure products and diagnostic outputs

Three contextual figures accompany the model description, shown earlier to avoid duplicating them in the results: the seasonal-cycle diagram summarizes the annual coincidence of hatching, pelagic development, settlement, and fishery activity that the phenology model encodes (Figure 1); the Northwest Atlantic circulation figure places the Scotian Shelf within the larger Gulf Stream-Labrador Current system whose warm-core rings and shelf-break jets supply the boundary forcing (Figure 2); and the consolidated Maritimes figure shows the bathymetric landmarks and CFA boundaries against which source and destination strata are classified (Figure 3).

The source and destination strata are defined by the exact DFO polygon vertices stored in `../lakehouse/TethysDrift/data/cfa4x.dat`, `../lakehouse/TethysDrift/data/cfanorth.dat`, and `../lakehouse/TethysDrift/data/cfasouth.dat` (Figure 6). Classifying the $501$ surviving trajectories ($496$ settled recruits plus $5$ larvae still pelagic at the horizon) against these polygons produces the baseline transition matrices of Section 3.3 (Figure 7), a $45\text{ km}$ circular moving window resolves spatial differences in local settlement rate on a $\log_{10}$ scale (Figure 4), and kernel-smoothed displacement and bearing maps summarize transport distance and drift direction before settlement (Figure 5).

![Crab Fishing Area boundary polygons used to classify release and settlement locations.](media/cfa_domains.png){#fig:cfadomains width=75%}

![Baseline inter-CFA transition probabilities among N-ENS (CFA North), S-ENS (CFA South), CFA 4X, and the outside/offshore stratum, for full-domain and viable-habitat releases. Rows are source strata and columns are destination strata; each row sums to one. The matrices are stored as CSV snapshots in `media/connectivity_matrix_*.csv` so the figure cannot drift from the tables in Section 3.3.](media/connectivity_matrix.png){#fig:connectivity width=85%}

The production pipeline additionally writes 21 diagnostic PNGs, the Zarr and NetCDF analysis archives, and the interactive dashboard described in Appendix B.3. Together these products separate three classes of output: physical fields (velocity, diffusivity, stratification, bottom temperature), biological state (stage, degree-days, depth, survival), and management-relevant summaries ($P_{ij}$, $S_i$, $E_i$). The connectivity summaries are the only outputs that depend simultaneously on all three model layers, and they are therefore the ones reported with explicit counts and denominators in Section 3.3.

---

# 4. Discussion

## 4.1 Biophysical Mechanisms of Shelf Retention and Connectivity

The baseline trajectories illustrate that snow crab dispersal across the Scotian Shelf is neither purely diffusive nor a simple unidirectional conveyor belt. Although the mean Nova Scotia Current flows southwestward, net displacement among settled recruits ($206.0 \pm 129.9\text{ km}$) remains substantially shorter than unattenuated surface drift over a $\sim 174\text{ d}$ pelagic duration. Three physical-biological interactions account for this retention:

- **Vertical shear exploitation via ontogenetic DVM**: Early zoeae occupy upper waters nocturnally and descend into cooler, slower sub-thermocline layers during local solar daytime, while competent megalopae actively descend to within $20\text{ m}$ of the seabed, coupling their final weeks of drift to slower deep-shelf and basin return flows.
- **Topographic gyres and tidal rectification**: Anticyclonic circulation over shallow banks (Western, Sable Island, Browns) and cyclonic recirculation in inner basins (Emerald, LaHave) trap settling megalopae over cold shelf depressions, contributing to mid-shelf self-retention in CFA South ($0.609$ full-domain; $0.589$ viable-habitat) and to northeastward transport from CFA 4X into CFA South ($0.462$ full-domain; $0.545$ viable-habitat).
- **Boundary export and nursery filtering**: Roughly $25.8\%$ of released larvae exit across the $50\text{ km}$ lateral boundary sponge, while $28.9\%$ fail to locate suitable cold seabed habitat within the $15\text{ d}$ competence window, underscoring that physical transport alone overestimates realized recruitment unless paired with benthic habitat filtering.

The receiving-side budget and moving-window map of Section 3.3 clarify these mechanisms at both shelf margins. N-ENS lies at the upstream end of the southwestward Nova Scotia Current: a larva hatching there is far more likely to be carried offshore ($0.556$) or toward S-ENS ($0.389$) than to remain ($0.056$), so local retention is weak under directional advection. Yet the same circulation makes N-ENS a strong receiving zone for the Outside / Offshore stratum, yielding the highest equal-area and $45\text{ km}$ moving-window settlement density on the Scotian Shelf (median $12.0$ settled larvae per window, mean ratio $0.945$). What looks like poor settlement in raw N-ENS count maps is therefore a combination of small polygon area and heavy dependence on external upstream supply through Cabot Strait. At the southwestern margin, CFA 4X is a warm, mostly non-viable nearshore area ($9.0\%$ viable) whose median settled count per $45\text{ km}$ window is $0.0$; however, its few viable cold-water releases survive at $50.0\%$ ($11/22$) and export roughly half of their recruits back to CFA South. More broadly, half of all survivors end outside the three CFA polygons ($50.7\%$ full-domain; $58.0\%$ viable), so the CFA transition matrix describes only the within-management half of settlement; the offshore catch-all is both the dominant destination and the dominant supplier to both N-ENS ($32/39$) and S-ENS ($78/170$).

## 4.2 Phenological Alignment, the Thermal Squeeze Hypothesis, and Range Contraction

Under progressive ocean warming, stenothermal shelf crustaceans face a dual *thermal squeeze* operating across both the pelagic and benthic phases:

- **Pelagic compression and calendar saturation**: Because per-stage degree-day development accelerates with temperature until hitting the calendar floor (`[36, 36, 42] d`, total $\ge 114\text{ d}$), moderate warming reduces PLD and contracts horizontal dispersal kernels, potentially weakening downstream subsidies from CFA North and CFA South into CFA 4X. Under extreme epipelagic warming or marine heatwaves, surface temperatures exceeding $T_{\text{opt}} + \sigma_T$ elevate pelagic thermal stress unless larvae depress their nocturnal vertical migration into cooler sub-surface layers.
- **Benthic nursery contraction**: Even when megalopae survive the pelagic phase, bottom warming above the $6 to 7\,^\circ\text{C}$ settlement threshold in shallow and southwestern grounds (CFA 4X) converts previously viable nurseries into mortality sinks (`:settled_unsuitable`). This dual mechanism offers a testable, mechanistic explanation for empirical survey observations of northeastward distribution shifts and declining southern recruitment on the Scotian Shelf [@boudreau2011; @choi2012].

## 4.3 Implications for Ecology, Stock Assessment, and Spatial Management

Distinguishing structural findings (driven by shelf geometry, mean circulation, and thermal thresholds) from scenario-dependent sensitivities yields four operational implications for Scotian Shelf snow crab assessment and spatial management:

- **Asymmetric coupling across management boundaries (N-ENS $\to$ S-ENS)**: In the baseline matrix, CFA North exports nearly all of its surviving recruits offshore ($0.556$, $[0.332, 0.763]$) and to CFA South ($0.389$, $[0.194, 0.617]$), retaining only $0.056$ ($[0.006, 0.232]$) locally. Although the N-ENS source sample is small ($N_{\text{rel}} = 40$; $18$ survivors), N-ENS shows the highest local settlement density on the shelf (median $12.0$ settled larvae per $45\text{ km}$ window; $1.74$ survivors per $10^3\,\mathrm{km}^2$), supplied overwhelmingly by the Outside / Offshore stratum ($32/39$, $82.1\%$). Treating N-ENS and S-ENS as demographically closed units misattributes both downstream subsidies to S-ENS and upstream inflow to N-ENS from Cabot Strait.
- **Demographic vulnerability of CFA 4X**: CFA 4X exhibits the lowest full-domain per-source settlement rate on the shelf ($16.0\%$, $39/244$; $50.0\%$, $11/22$ in viable habitat), the lowest moving-window settlement density (median $0.0$ settled larvae per $45\text{ km}$ window), and receives a downstream subsidy from CFA South ($0.145$, $[0.089, 0.220]$ full-domain; $0.096$, $[0.044, 0.179]$ viable-habitat). Because CFA 4X sits at the warm southwestern thermal margin of the species' range, declines in local spawning biomass or warming of benthic nurseries above $6$ to $7\,^\circ\text{C}$ cannot be readily buffered by upstream rescue, supporting conservative, area-specific harvest control rules.
- **Mid-shelf retention hubs and MPA design**: CFA South retains $60.9\%$ ($[0.516, 0.696]$; $58.9\%$, $[0.475, 0.697]$ in viable habitat) of its surviving recruits and receives recruits from both CFA North ($0.389$) and CFA 4X ($0.462$ full-domain; $0.545$ viable-habitat). Cold inner- and mid-shelf basins and bank flanks within CFA South function as persistent biophysical retention hubs where spatial protections (such as seasonal benthic gear restrictions during peak June to September megalopal settlement and Instar I recruitment) can protect multi-area recruitment capacity.
- **Direct coupling to population assessment (`TethysBio`)**: Because `TethysDrift` and `TethysBio` share identical physiological degree-day, calendar-gate, and survival formulations, the transition matrix $P_{ij}$ can be supplied directly as an explicit spatial recruitment operator in stock-assessment and ecosystem models rather than relying on static stock-recruit curves that ignore circulation variability.

## 4.4 Weaknesses, Structural Limitations, and Priorities for Validation

A candid evaluation of model weaknesses defines where the current framework is reliable (diagnostic transport pathways, relative retention patterns, and thermal-threshold sensitivities) and where it should not be over-interpreted as an absolute recruitment forecast:

- **Single climatological realization vs. interannual variability**: The current baseline tracks a single annual cycle (`2020`, `517 d` hydrodynamic span). It resolves seasonal stratification and spring-neap tides but omits interannual variability in the North Atlantic Oscillation, Labrador Current transport, and episodic Gulf Stream warm-core ring intrusions onto the shelf. Multi-year hydrodynamic hindcasts (e.g., 10-20 years) are required to estimate interannual variance $\sigma^2(P_{ij})$ and distinguish persistent connectivity corridors from single-year anomalies.
- **Uniform seabed seeding vs. biomass-weighted maternal output**: Uniform spatial seeding ($50 to 300\text{ m}$) characterizes *potential* physical connectivity per unit area, not *realized* larval production. Weighting source particles by empirical ovigerous female abundance and fecundity from the annual DFO snow crab bottom trawl survey will shift absolute inter-CFA recruit fluxes toward high-density spawning basins.
- **Northern boundary truncation at Cabot Strait**: Because the $50\text{ km}$ lateral relaxation sponge lies close to Cabot Strait, larvae advected onto the eastern Scotian Shelf from the southern Gulf of St. Lawrence (NAFO 4T) are not currently seeded, and particles exiting northward are halted as `:off_domain`. The receiving-side accounting (Section 3.3) shows the consequence: the Outside / Offshore catch-all, which contains the Cabot Strait corridor, is the largest supplier to N-ENS, so Gulf inflow and offshore retention cannot be separated. Extending seeding or nesting an upstream Gulf boundary inflow is necessary to close the recruitment budget of N-ENS.
- **Grid resolution ($2.0\text{ km}$) and smoothed nearshore bathymetry**: Although $2.0\text{ km}$ resolves the shelf baroclinic Rossby radius ($4$ to $8\text{ km}$), 2-pass bathymetric smoothing and hydrostatic dynamics under-resolve steep submarine canyon walls, sub-mesoscale fronts, and narrow coastal embayments. While the stitched Natural Earth 10m coastline mask prevents particles from crossing onto land ($0\%$ land occupancy), near-shore trajectories remain bounded by the $2.0\text{ km}$ velocity representation.
- **Omission of food limitation and match-mismatch dynamics**: Degree-day growth assumes sufficient planktonic prey throughout the pelagic phase. In reality, mismatch between spring hatching and the Scotian Shelf spring phytoplankton/copepod bloom can retard zoeal growth and elevate starvation mortality independently of temperature.
- **Simplified pelagic mortality and behavioral plasticity**: Disabling baseline pelagic predation (`[0, 0, 0]`) in connectivity mode avoids imposing an unvalidated uniform mortality rate, but implies that survival-weighted $P_{ij}$ does not capture spatially varying visual predation (which is likely higher in warm, well-lit surface layers and over shallow banks). Likewise, prescribed DVM depths do not yet allow active behavioral thermoregulation during extreme heatwaves.
- **Missing benthic substrate and post-settlement biotic filters**: Settlement suitability currently filters on depth ($-500\text{ to }-10\text{ m}$) and $M_2$-filtered bottom temperature ($\le 7.0\,^\circ\text{C}$), omitting surficial sediment grain size (early benthic instars strongly favor fine mud/silt over bedrock or coarse gravel; [@dionne2003]) and post-settlement predation or cannibalism by older juvenile and adult cohorts. Incorporating existing Scotian Shelf substrate grain-size layers (`scotian_shelf_substrate_grain_size.parquet`) is a direct, high-value refinement.
- **Settlement-density kernels are per-cell counts, not habitat-normalized densities**: The nursery-settlement map counts only successfully settled larvae, and the archived gridded field counts settled larvae (successful plus unsuitable habitat); dead, off-domain, and still-pelagic larvae are excluded. Even so, the kernel is a count per grid cell with no area or habitat normalization, so spatial minima (such as over the small N-ENS polygon) should not be read as recruitment minima. The CFA transition matrices are the quantitative summary.
- **Limited direct observational validation of larval trajectories**: Model phenology agrees with seasonal Scotian Shelf timing (winter-spring hatch, summer-autumn settlement), but direct spatial validation of zoeal and megalopal drift pathways remains constrained by sparse pelagic plankton surveys. Targeted ichthyoplankton/zooplankton sampling across CFA boundaries, coupled with genetic or otolith/microchemical connectivity markers and drifter comparisons, is needed to test the predicted retention hubs and CFA 4X $\to$ CFA South return pathway.

---

# 5. Conclusions

This study establishes an auditable, decoupled biophysical modeling framework (`TethysFlow`-`TethysDrift`) for snow crab (*Chionoecetes opilio*) larval dispersal and demographic connectivity across the Scotian Shelf, harmonized in biological rate laws with `TethysBio`. Under verified baseline climatology with local-solar-time DVM, active calendar and `cv_molt` gates, seabed-proximity settlement, exact Natural Earth 10m shoreline masking (zero land crossings), and $50\text{ km}$ lateral sponge stopping, spring-hatched larvae (hatch median 19 February; settled-subset hatch median 26 February) experience a realized pelagic duration of $173.7 \pm 32.6\text{ d}$ ($177.9 \pm 31.9\text{ d}$ for viable-habitat releases), disperse a mean of $206.0 \pm 129.9\text{ km}$ among settled recruits, and settle successfully at a zero-pelagic-mortality rate of $41.3\%$ ($496/1200$; $54.2\%$, $388/716$ in viable habitat) between May and December (settlement median 17 August; 23 August for viable-habitat releases). Inter-regional connectivity is characterized by mid-shelf self-retention in CFA South ($0.609$, $[0.516, 0.696]$ full-domain; $0.589$, $[0.475, 0.697]$ viable-habitat), strong export from N-ENS offshore ($0.556$) and to S-ENS ($0.389$) with minimal local retention ($0.056$), and the lowest full-domain per-source settlement in CFA 4X ($16.0\%$ full-domain; $50.0\%$ in viable habitat) with substantial return transport to CFA South ($0.462$ full-domain; $0.545$ viable-habitat). Equal-area and $45\text{ km}$ moving-window settlement mapping demonstrates that N-ENS actually exhibits the highest local settlement density and ratio on the Scotian Shelf (median $12.0$ settled larvae per window, ratio $0.694$), supported overwhelmingly by larval import across the Cabot Strait / offshore boundary ($82.1\%$), whereas CFA 4X exhibits the lowest (median $0.0$ settled larvae, ratio $0.091$). Completing the companion behavioral-ablation and CMIP6 warming ensembles under this unified formulation will quantify how projected upper-ocean and benthic warming reshape these source-sink pathways and inform adaptive spatial management across Atlantic Canada.

---

# Data and code availability

The TethysDrift source, configuration files, CFA boundary polygons (`../lakehouse/TethysDrift/data/cfa*.dat`), manuscript figures (`media/`), and this manuscript are maintained at [https://github.com/mum0n/TethysDrift](https://github.com/mum0n/TethysDrift). The hydrodynamic store is external input produced by TethysFlow and is read-only; it is not redistributed with the package. Interactive larval tracking results are published via GitHub Pages at [https://mum0n.github.io/TethysDrift/](https://mum0n.github.io/TethysDrift/). The Julia environment is specified by `Project.toml` (the resolved `Manifest.toml` is local to a working copy), and the manuscript is built by the project Makefile.

---

# References

::: {#refs}
:::

*(Full BibTeX database provided in [`references.bib`](references.bib).)*

---

# Appendix A: Empirical Parameter Audit

The table below audits the active `TethysDrift` production parameters (`configs/snowcrab.toml`) against the snow crab biological literature [@incze1987; @lovrich1995; @saintemarie1999; @dionne2003; @kuhn2011; @epifanio2016; @ouellet2018].

## A.1 Phenology, Hatching, and Molting

| Parameter / Process | Production Setting (`snowcrab.toml`) | Empirical Benchmark | Assessment |
| :--- | :--- | :--- | :--- |
| **Hatching window** | DOY $1 to 120$ (Jan 1 -- Apr 30), modal peak DOY $60$ at $3\,^\circ\text{C}$, $\sigma = 20\text{ d}$ | Late winter to spring release on Scotian Shelf [@choi2012; @kuhn2011] | Consistent; Arrhenius modulation shifts modal hatch earlier in warmer bottom water ($E_a = 0.55\text{ eV}$, $Q_{10}(3 \to 13\,^\circ\text{C}) \approx 2.24$). |
| **Base temperature ($T_0$)** | $-1.5\,^\circ\text{C}$ (`temp_base_degreedays`) | $-1.5\,^\circ\text{C}$ [@kuhn2011; @saintemarie1999] | Consistent; avoids sub-zero truncation in CIL water. |
| **Per-stage degree-days** | $270.0\,^\circ\text{C}\cdot\text{d}$ per stage (`[0, 270, 270, 270]`), reset at ecdysis | $30 to 45\text{ d}$ per stage [@incze1987; @ouellet2018] | Consistent; replaces superseded cumulative `65/130/200 DD` values that yielded unphysically short $31\text{ d}$ PLDs. |
| **Calendar floor** | `[0, 36, 36, 42] d` (`intermolt_days_larval`) | Minimum observed stage durations [@ouellet2018] | Complementary to thermal gate; Arrhenius rate reaches $7.5\,^\circ\text{C}\cdot\text{d day}^{-1}$ near $9.2\,^\circ\text{C}$ for zoeae ($6.43$ near $7.3\,^\circ\text{C}$ for megalopae; linear $T - T_0$ crossover is $6.0\,^\circ\text{C}$). |
| **Individual molt dispersion** | Mean-preserving lognormal, $\text{CV}_{\text{molt}} = 0.25$ | Individual developmental heterogeneity | Strictly positive, mean-preserving, fixed quantile per larva (prevents stage oscillation). |

## A.2 Vertical Movement, Mortality, and Settlement

| Parameter / Process | Production Setting (`snowcrab.toml`) | Empirical Benchmark | Assessment |
| :--- | :--- | :--- | :--- |
| **Post-hatch ascent** | $w_{\text{ascent}} \le 10\text{ mm s}^{-1}$ to $-10\text{ m}$ | $5 to 15\text{ mm s}^{-1}$ [@forward1988; @epifanio2016] | Consistent ($\sim 4\text{ h}$ ascent from $150\text{ m}$). |
| **Stage DVM targets** | Z1: $-50/-10\text{ m}$; Z2: $-55/-8\text{ m}$; Meg: $-120/-60\text{ m}$ | Plankton surveys [@incze1987; @lovrich1995; @saintemarie1999] | Accurate ontogenetic deepening from epipelagic zoeae to semi-benthic megalopae. |
| **DVM swimming speed** | $w_{\max} = 5\text{ mm s}^{-1}$ (`zoea2_depth_factor = 1.0`, `megalopa_swim_factor = 1.0`; pkg defaults `1.2`, `1.5`) | Zoeae $3\text{ to }8\text{ mm s}^{-1}$; Megalopae $10\text{ to }20\text{ mm s}^{-1}$ | Accurate for zoeae; conservative for megalopae (adjustable via `megalopa_swim_factor`). |
| **Passive sinking** | Z1: $-0.5$; Z2: $-1.0$; Meg: $-2.5\text{ mm s}^{-1}$ | Excess body density [@sulkin1984; @saintemarie1999] | Physically sound progression with carapace calcification. |
| **Pelagic survival optimum** | $T_{\text{opt}} = 11.0\,^\circ\text{C}$, $\sigma_T = 3.5\,^\circ\text{C}$; over-age penalty past $84\text{ d}$ | Maximal survival $10\text{ to }12\,^\circ\text{C}$; max stage $\sim 84\text{ d}$ [@ouellet2018; @incze1987] | Aligned with `TethysBio`; `snowcrab.toml` overrides `larval_baseline_hazards` from `[0.020, 0.020, 0.015]` to `[0, 0, 0]` to isolate physical/settlement fate. |
| **Benthic settlement bounds** | $-500\text{ m} \le z_{\text{bed}} \le -10\text{ m}$, $\bar{T}_{\text{bed}} \le 7.0\,^\circ\text{C}$ ($M_2$-filtered; pkg default `6.0`) | Shelf basins $50\text{ to }250\text{ m}$, core CIL $0.5\text{ to }3.5\,^\circ\text{C}$, upper tolerance $6\text{ to }7\,^\circ\text{C}$ [@dionne2003; @tremblay1997] | Broad shelf envelope in `snowcrab.toml`; Beta dispersion ($\text{CV}_{\text{settlement}} = 0.25$) avoids boundary clipping bias. |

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

- **Static diagnostics**: Segment 8 renders 21 `CairoMakie` PNG figures (most on the $24.5^\circ$-rotated shelf frame) covering larval trajectories, DVM profiles, settlement density, empirical velocity/diffusivity fields, regional CFA connectivity matrices, thermal exposure, molt progression, degree-day growth, survival curves, and Eulerian hydrodynamic fields (advection, tracers, stratification, cross-sections, station time series, Hovmöller depth-time profiles, bottom temperature, and T-S diagrams).
- **Interactive Leaflet.js dashboard**: `export_interactive_tracks_html` writes a paired HTML5 shell (`interactive_larval_tracks.html`) and RFC 1950 zlib-compressed sidecar (`interactive_larval_tracks.data.zz`, decimated to `max_points_per_track = 550` with `preferCanvas: true`). Features include ESRI Ocean / CartoDB Dark basemaps, playback scrubbing (`Space`, arrow keys, `1x-16x`), outcome and life-stage filters (including pre-hatch `:egg`), single-click `n`-nearest release divergence inspection (`Click-Map Nearest Releases`), individual larva dropdown focus with depth/temperature sparkline and CSV export, and floating hover tooltips. Local viewing (`file://` picker or `python -m http.server`) and orphan `gh-pages` deployment instructions are documented in [`README.md`](README.md).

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
| $R_E$ | Mean Earth radius ($6.371 \times 10^6$) | m |
| $E_a, k_B$ | Arrhenius activation energy ($0.55$) and Boltzmann constant | eV, eV K$^{-1}$ |
| $T_{\text{ref}}, T_{\text{opt}}, \sigma_T$ | Reference ($3.0$), survival optimum ($11.0$), and width ($3.5$) | °C |
| $w_{\text{swim}}, w_{\text{sink}}, w_{\text{topo}}$ | Active DVM, passive sinking, and BBL slope-steering vertical speeds | m s$^{-1}$ |
| $f_{\text{bbl}}, h_{\text{bbl}}, z_0$ | BBL shear factor, thickness ($10.0$), and roughness length ($10^{-3}$) | -, m, m |
| $\text{CV}_{\text{molt}}$ | Individual lognormal degree-day dispersion ($0.25$) | - |
| $P_{ij}$ | Source $i$ to destination $j$ transition probability | - |
| $S_i, E_i$ | Self-retention and export of stratum $i$ | - |
| $\chi$ | Simpson-Hunter stratification parameter | - |
