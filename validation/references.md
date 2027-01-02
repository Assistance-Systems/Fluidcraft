<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Reference datasets: inventory and provenance

Every number in a `reference.csv` comes from one of the sources below. For each dataset we
record what it is, where the numbers come from (published table, digitised figure, public
database), and what we know about its terms of use. Values are transcribed from published
tables or digitised from figures. Where a database's terms do not allow its files or an extract
of them to be shipped, only a few values are cited and the case README says where to get the
rest.

**Provenance codes:** `T` typed in from a published table · `D` digitised from a figure (tool,
resolution and estimated digitising error stated in the case README) · `W` public web database
· `A` analytic or correlation · `C` code-to-code (another solver's published results).

**Terms:** numbers transcribed from a table, with a citation, are what every validation manual
does. Data files downloaded from databases have their own terms, recorded in the "Terms" column;
"verify" means somebody must read the terms before a file is committed. This is a working list,
not legal advice.

## In use

| Dataset | Used by | Kind | Prov. | Terms | Status |
|---|---|---|---|---|---|
| Poiseuille exact solution | lbm-poiseuille, fv-poiseuille | exact | A | none | in use |
| Method of manufactured solutions (Roache 2002; Salari & Knupp 2000) | fv-mms | verification | A | none | in use |
| Schäfer & Turek (1996), DFG benchmark 2D-1/2D-2, Notes Numer. Fluid Mech. 52, 547–566; FEATFLOW high-accuracy values (featflow.de) | lbm-cylinder-2d1/2d2, lbm-gpu-parity, fv-cylinder-2d1/2d2 | numerical benchmark | T, W | values cited; FEATFLOW pages public | in use |
| Schiller & Naumann (1933) drag correlation (as in Clift, Grace & Weber 1978) | lbm-sphere-re100 | correlation of experiments | A | none | in use |
| Ghia, Ghia & Shin (1982), J. Comput. Phys. 48, 387–411, Table I | fv-cavity-re100 | numerical benchmark | T | values cited | in use (u on vertical centreline; v on horizontal centreline still to add) |
| Rigid-body dynamics: free fall, damped oscillator, Euler's torque-free equations | val-07-motion | analytic | A | none | in use |
| Box-barge hydrostatics (draft, GM, GZ, trim) | val-14-floating | analytic | A | none | in use |
| Martin & Moyce (1952), Phil. Trans. R. Soc. A 244, 312–324, Table 2 | vof-dam-break | experiment | T | values cited | in use (every value checked row by row against a page image of Table 2, 2026-11-30) |
| VOF advection shapes (Zalesak disk, single vortex) | vof-advection | exact (shape returns to start) | A | none | in use |
| Hydrostatic tank at rest | vof-hydrostatic | exact | A | none | in use |
| Lyn, Einav, Rodi & Park (1995), J. Fluid Mech. 304, 285–319; Rodi et al. (1997), J. Fluids Eng. 119 | lbm-square-cylinder-re22000 | experiment (LDV) | T | values cited | in use (mean values only; profiles to add) |
| NASA Turbulence Modeling Resource (Rumsey, Smith & Huang 2010, AIAA 2010-4742), 2D zero-pressure-gradient flat plate, SST: incompressible C_f at x = 0.97 from FUN3D, SC/Tetra and GHOST (file FlatPlate/validation/cf_incomp_results_sstv.dat) | fv-flat-plate-sst, fv-flat-plate-rke | code-to-code | C, W | values cited; NASA site, no data files copied | in use (C_f at x = 0.97; velocity and k, ω profiles to add) |
| NASA Turbulence Modeling Resource (Rumsey, Smith & Huang 2010, AIAA 2010-4742), 2D zero-pressure-gradient flat plate, Wilcox2006-klim-m: C_f at x = 0.97 from CFL3D and FUN3D (compressible, M = 0.2; file FlatPlate/W06/cf_convergence_w06.dat); C_f along the plate and u+, k, ω, ν_t profiles at x = 0.97 from CFL3D (cf_plate_w06.dat, flatplate_u+y+_w06.dat, w06_omega_k.dat, mut_0.97_w06.dat) | fv-flat-plate-kw | code-to-code | C, W | values cited; NASA site, no data files copied | in use (C_f at x = 0.97 asserted; profiles compared in the case README) |
| NASA Turbulence Modeling Resource (Rumsey, Smith & Huang 2010, AIAA 2010-4742), 2D zero-pressure-gradient flat plate, Spalart–Allmaras: incompressible C_f at x = 0.97 from FUN3D and SC/Tetra (file FlatPlate/validation/cf_incomp_results_sa.dat); CFL3D compressible C_f at x = 0.97 and along the plate (FlatPlate/SA/cf_convergence.dat, FlatPlate/SA/cf_plate.dat); TMR's SA velocity profile u+(y+) at x = 0.97 (FlatPlate/SA/flatplate_u+y+.dat) | fv-flat-plate-sa | code-to-code | C, W | values cited; NASA site, no data files copied | in use (C_f at x = 0.97 and along the plate; u+ at x = 0.97 checks SA's law of the wall; velocity and ν_t profiles of the solution to add) |
| NASA Turbulence Modeling Resource, 2D zero-pressure-gradient flat plate, SA: incompressible C_f at x = 0.97 from FUN3D and SC/Tetra (file FlatPlate/validation/cf_incomp_results_sa.dat); with the SST set above; White's correlation (Viscous Fluid Flow) and Kármán–Schoenherr (Hopkins & Inouye 1971, AIAA J. 9(6), 993–1003); the log law (κ = 0.41, B = 5.0) | fv-flat-plate-rke | code-to-code + correlations | C, W, A | values cited; NASA site, no data files copied | in use (C_f at x = 0.97, log law at x = 0.97) |
| Driver & Seegmiller (1985), AIAA J. 23(2), 163–171, doi:10.2514/3.8890, backward-facing step with a straight roof: x_r/H, C_f, C_p and u profiles as given by NASA TMR (case 2DBFS, files Backstep_validation/cf.exp.dat, cp.expnew.dat, profiles.exp.dat); TMR's CFL3D SSTm results on the second-finest grid (backstep_cfl3d_cf_sst.dat, backstep_cfl3d_cp_sst.dat, backstep_cfl3d_vel_sst.dat) | fv-backstep | experiment + code-to-code | W, C | values cited; NASA site, no data files copied | in use (x_r, C_f, C_p, u profiles; shear-stress profiles to add) |
| ERCOFTAC Classic Collection, case 020: Roach & Brierley (1992), T3A, T3A− and T3B (summary files t3ay.dat, t3amy.dat, t3by.dat from cfd.mace.manchester.ac.uk/ercoftac, fetched 2026-11-30) | fv-transition-plate, fv-t3a-gamma-retheta, fv-t3b-gamma-retheta | experiment | W | the ERCOFTAC wiki is CC BY-NC-SA 4.0 (non-commercial): no extract committed; values cited (transition start and end, a few free-stream turbulence intensities) | in use (cited values; fv-transition-plate compares station by station with a local file the user fetches) |
| de Vahl Davis (1983), Int. J. Numer. Meth. Fluids 3, 249–264, benchmark solution table | fv-heated-cavity | numerical benchmark | T | values cited | in use |
| Kays & Crawford (1993), Convective Heat and Mass Transfer, 3rd ed., §13: St Pr^0.4 = 0.0287 Re_x^−0.2 | fv-heated-plate | correlation of experiments | A | none | in use |
| Gnielinski (1976), Int. Chem. Eng. 16, 359; Dittus & Boelter (1930) as given by McAdams; Dean (1978), J. Fluids Eng. 100, 215 | fv-heated-channel | correlations of experiments | A | none | in use |
| Brethouwer (2017), J. Fluid Mech. 828, 424–458 (arXiv:1612.00254), table 1: friction Reynolds numbers of both walls of a channel that turns about its span, for rotation numbers 0 to 1.2 | fv-rotating-channel | numerical benchmark (direct simulation) | T | values cited | in use |
| Shabbir & George (1992), NASA TM 105955 (NTRS 19930007195); J. Fluid Mech. 275 (1994) 1–32, Gaussian fits | fv-buoyant-plume | experiment | T | values cited; NASA report public | in use |
| Compressible laminar similarity solutions (White, *Viscous Fluid Flow*, 3rd ed., ch. 7): flat plate in Howarth–Dorodnitsyn variables, two-dimensional stagnation point in Levy–Lees variables (Hiemenz 1911 at constant properties), both solved by shooting in fv/tests/navier_stokes.rs; Rayleigh pitot formula (Anderson, *Modern Compressible Flow*, ch. 3) | ns-flat-plate-mach2, ns-stagnation-heat-cylinder | exact (similarity) | A | none | in use |
| Zhao & Faltinsen (1993), J. Fluid Mech. 246, 593–612, similarity solution for a 30° wedge, as tabulated by Iafrati (arXiv:1212.6699) and de Divitiis & de Socio (arXiv:0901.3444) | vof-wedge | similarity solution (numerical) | T | values cited | in use |
| Zhao, Faltinsen & Aarsnes (1996), Proc. 21st Symp. Naval Hydrodynamics, 408–423, MARINTEK wedge drop: force and velocity as redrawn in Rahaman, Akimoto & Ali (2013), J. Naval Arch. Marine Eng. 10(1), 49–58 | vof-wedge-drop | experiment | D | values cited; digitising details in the case README | in use |
| TalTech wedge slamming dataset, doi:10.48726/j0mys-2dr75, described in Data in Brief 56 (2024) 110818 | vof-taltech-wedge | experiment | W | CC BY 4.0, attributed in README.md | in use |
| Tokyo 2015 Workshop on CFD in Ship Hydrodynamics, Case 2.1: KCS calm-water resistance, KRISO towing tank | kcs-resistance | experiment | T | values cited; the hull geometry is not committed (no stated terms) | in use (not validated yet) |
| Tokyo 2015 Workshop, Case 2.10: KCS in regular head waves, FORCE Technology measurements from the case workbook | kcs-waves | experiment | W | the workbook states no terms: no extract committed; three values cited (heave, pitch and C_T at λ/Lpp = 1.15) | in use (not validated yet) |
| Ahmed, Ramm & Faltin (1984), SAE 840300, the shape of the Ahmed body and its drag at 60 m/s | fv-ahmed-body | geometry, experiment | T | dimensions published; values cited | in use |
| Meile, Brenn, Reppenhagen, Lechner & Fuchs (2011), CFD Letters 3 (1), 32–39: drag and lift of the Ahmed body at 25° and 35°, 40 m/s | fv-ahmed-body | experiment | T (printed in Figure 4) | open paper; values cited | in use |
| ERCOFTAC Knowledge Base Wiki, Best Practice Advice AC1-05 (Manceau & Bonnet; updated by Menter, 2024): what turbulence models do on the slant of the Ahmed body | fv-ahmed-body | advice, no data taken | – | public page, cited | in use |
| Hoerner (1965), *Fluid-Dynamic Drag*, chapter 3: drag of simple shapes, as reprinted in the notes of MIT course 16.01, Fluids, lecture 10 | fv-simple-bodies | collection of experiments | T | values cited; notes public | in use |
| Brevoort & Joyner (1934), NACA TN 489: the drag of hemispherical cups, measured below the critical Reynolds number of a sphere | fv-simple-bodies | what a measurement holds for, no value taken | – | NACA report public | in use |
| Richards, Hoxey & Short (2001), J. Wind Eng. Ind. Aerodyn. 89, 1553–1564: mean pressures on the 6 m cube at Silsoe in the wind, as drawn in Figure 7 of Gough et al. (2019) | fv-silsoe-cube | experiment, full scale | D (read by eye off the figure, about 0.02) | open paper; 16 values cited | in use |
| Ladson (1988), NASA TM 4074, Table IX: lift and drag of the section NACA 0012, transition fixed | fv-naca0012-lift | experiment | T | NASA report public | in use |
| Jacobs (1931), NACA TN 385, Table IV: lift and drag of a rectangular wing with the section NACA 0012 and a span of 6 chords | fv-rectangular-wing | experiment | T | NACA report public | in use |

## To collect

| Dataset | For | Kind | Prov. (planned) | Terms | Status |
|---|---|---|---|---|---|
| NASA Turbulence Modeling Resource: 2D bump-in-channel (turbmodels.larc.nasa.gov) | VAL-03 | code-to-code (CFL3D/FUN3D) + theory | W | US government site; verify terms of the grid/data files | to collect |
| Lienhart & Becker (2003), SAE 2003-01-0656, Ahmed body 25°/35° LDA profiles | VAL-04 | experiment | W (ERCOFTAC database) | ERCOFTAC terms: verify (may require registration) | to collect |
| Koshizuka & Oka (1996), Nucl. Sci. Eng. 123, 421–434, dam break | VAL-05 (L0) | experiment | D | verify | optional |
| Wagner (1932), ZAMM 12, 193–215 | VAL-06 (L1) | theory | A | none | to implement |
| Yettou, Desrochers & Champoux (2006), Ocean Eng. 33, 556–574, free-falling wedge | VAL-08 (L2) | experiment | D | verify | to collect |
| Chuang (1966), J. Ship Res. 10, flat-bottom slamming with trapped air | VAL-09b (L3) | experiment | D | verify | to collect |
| Greenhow & Lin (1983), MIT Dept. Ocean Eng. report 83-19, cylinder entry | VAL-09a (L4) | experiment (photographs) | D | verify | to collect |
| Truscott / Aristoff sphere water-entry cavity studies | VAL-09a (L5) | experiment | D | verify | optional |
| Generic free-fall lifeboat studies (JMSA 2026, IST, Chalmers) | VAL-10 (L7) | code-to-code | D | verify | to collect |
| Boef (1992); Tregde / NTNU (2014), model-scale drops | VAL-13 | experiment | ? | availability unknown | ask SINTEF/NTNU |

## Rules for adding a dataset

1. Add a row here first, with the full citation and the planned provenance code.
2. Record digitising details in the case README: tool, number of points, axis calibration, and
   the estimated digitising error (it belongs in the tolerance).
3. A reference with a quoted uncertainty (experiments, Ghia's ~1 %) caps how tight a tolerance
   can meaningfully be: do not tighten below it.
4. Clean-room: papers, public reports and public databases only, never another CFD code's source.
