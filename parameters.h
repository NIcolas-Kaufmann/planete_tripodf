implicit none


! PLANET PARAMETERS
! =================


! integration of the internal structure equations
! -----------------------------------------------


! Maximum number of points for the internal structure of the planets
! NUMERICS
integer, parameter :: nfmax = 30000

! Number of physical quantities stored in the internal structure arrays (MP_X and related).
! They are set by set_X_masse() and energy(). The indexes are:
! - 1: radius
! - 2: luminosity
! - 3: pressure
! - 4: temperature
! - 5: density (set by energy())
! - 6: gradient (set by energy())
! - 7: entropy (set by energy())
! - 8: internal energy (set by energy())
! - 9: cpcv, i.e. adiabatic index (set by energy())
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: nvar = 9

! Number of differential equations for the envelope structure. The indexes are:
! - 1: pressure
! - 2: temperature
! - 3: mass
! - 4: luminosity
! - 5: surface density above (only with opac_ormel)
! - 6: optical depth to the surface (only with opac_ormel)
! - 7: m_star (only with opac_ormel)
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: nequ = 7

! Number of interpolated quantities for the envelope structure, as needed by DERIVEE_ENVELOPPE_RK() / DERIVEE_ENVELOPPE_BS(). The indexes are:
! - 1: Z (metallicity)
! - 2..10: Gas species
! - 11..13: Gas sources
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: nint = 13

! Maximum number of steps during internal structure calculation; should be identical to nfmax.
! NUMERICS
integer, parameter :: KMAXX = 30000

! Parameter for internal structure calculation by Bulirsch-Stoer
! NUMERICS
integer, parameter :: KMAXXBS = 8

! Size of the second dimension of the MP_Lcont array. The following information is stored:
! - 1: uncorrected contraction luminosity
! - 2: estimated energy of the new envelope structure
! - 3: core luminosity
! - 4: radiogenic luminosity
! - 5: luminosity due to gas accretion
! - 6: luminosity from deuterium burning
! - 7: average number of eddys in planet envelope (radially)
! - 8: mixing time scale in the envelope
! - 9: gravitational pressure of the mass residing over tau=2/3
! - 10: ram pressure due to the accretion shock
! - 11: true luminosity from the diff of energy between 2 structures
! - 12: radiation pressure on top of the planetary envelope
! - 13: mass loss rate due to Roche lobe overflow
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: sizeLcont = 14

! Minimum core mass (Mearth) to have the internal structure calculation.  Below this, the envelope is always set to a very simple model (see MODEL_NOENV).
! This can be set to a very large value (like 1000) to disable envelope structure calculation entirely and study terrestrial planets only.
! PHYSICS
double precision, parameter :: mass_no_env = 0.01

! Minimum envelope mass (Mearth). If the envelope computed with the internal structure calculation result in a mass lower than this value, it is set to a simple model instead (see MODEL_NOENV). Note that for comparison atmosphere mass of Earth is about 10^-6 MEarth.
! PHYSICS
double precision, parameter :: min_env_mass = 1.d-8

! Type of internal structures that are computed. Possible values are:
! - 0: No structures calculated at all. All planets uncondtionally accrete at the maximum gas accretion rate. (For comparison with DIPSY.)
! - 1: Only the attached phase is computed. (LEGACY To reproduce the old version of planete that did not have the structure in the detached phase.)
! - 2: Both the attached and detached phase are computed
! PHYSICS
integer, parameter :: structure_mode_default = 2

! Minimal envelope mass (Mearth) to calculate internal structure in detached phase.
! Also no gas accretion in the detached phase if the envelope mass is less than this value at the time of switch from attached to detached.
! PHYSICS, TUNING
double precision, parameter :: min_env_mass_newstrmax = 1.d-6

! How to handle cases where the total energy is positive in the detached phase. Possible values are:
! - 0: Eject the entire envelope
! - 1: Remove enough mass for the energy to become negative again, do not record
! - 2: Remove enough mass for the energy to become negative again, record mass loss
! - 3: Remove enough mass for the energy to become negative again, record mass loss, and add it back afterwards
! - 4: Do not reduce envelope mass, but reduce instead luminosity until a negative total energy is reached
! PHYSICS
integer, parameter :: positive_energy_detached_mode_default = 4

! Method for iteration on the envelope mass in the attached phase. Possible values
! - midpoint: bisection
! - interpol: linear interpolation
! - riddersM: Ridders method (not tested)
! - brentroo: Brent rooter (fastest method, in number of required iterations)
! NUMERICS
character(len=8), parameter :: type_iteration_Menve = 'brentroo'

! Type of integration scheme to use for the internal structure in the attached phase. Possible values are:
! - 'RK': Runge-Kutta
! - 'BS': Bulirsch-Stoer, computationally intensive and provide a too coarse radial resolution to reliably compute the envelope energy, better to not use
! NUMERICS
character(len=2), parameter :: type_integration_attached = 'RK'

! Type of integration scheme to use for the internal structure in the detached phase. Possible values are:
! - 'RK': Runge-Kutta
! - 'BS': Bulirsch-Stoer; same problems as for the attached phase
! NUMERICS
character(len=2), parameter :: type_integration_detached = 'RK'

! When either type_integration_attached or type_integration_detached is set to 'BS', use one last integration with Runge-Kutta to set the internal structure arrays.
! This is needed because BS does not provide enough radial points to correctly compute the envelope energy (binding and thermal).
! NUMERICS
logical, parameter :: final_integration_RK = .true.

! Force SCvH (https://ui.adsabs.harvard.edu/abs/1995ApJS...99..713S) equation of state irrespective of completo's configuration
! Otherwise, the equation of state is selected according to the configuration of completo.
! Incompatible with envelope enrichment.
! PHYSICS
logical, parameter :: force_scvh_eos_default = .false.

! Envelope luminosity
! -------------------


! Method to compute energy (hence luminosity)
! - 0: total energy (nominal); see Mordasini et al. A&A 547, A111 (2012b), sect. 3.2.
! - 1: envelope energy (do not use with detached phase)
! - 2: envelope energy when attached, total energy when detached
! LEGACY
integer, parameter :: type_kenerg = 0

! Include core contraction luminosity. Useful only with envelope energy only, as the different contributions cannot be separated otherwise.
! LEGACY
logical, parameter :: include_Lcontractioncore = .true.

! Include envelope contraction luminosity
! LEGACY
logical, parameter :: includeLcont = .true.

! Type of iteration to find kenerg in the attached phase
!  0: No iteration (use corrLesti instead if enabled)
! -1: Always iterate until kenerg is consistently found
!  1: A single correction step
! EXPERIMENTAL
integer, parameter :: iterateonLcont = 0

! Maximum number of iteration to find kenerg when iterateonLcont is -1.
! NUMERICS
integer, parameter :: Maxkenerg = 100

! Type of iteration to find kenerg in the detached phase
!  0: No iteration (use corrLesti instead)
! -1: Iterate only if corrLesti leads to an incoherent structure
! -2: Always iterate until kenerg is consistently found
! EXPERIMENTAL
integer, parameter :: iterateKenergMax = 0

! When type_kenerg=0, use the old radius corrected for mass increase to estimate the new total energy in the attached phase.
! This is to solve a numerical instability. But seems to lead to artifical envelope ejection in some cases, as a decreasing mass generates a
! larger luminosity via the smaller radius, which ejects even more mass etc. This needs to be revised! 
! NUMERICS
logical, parameter :: energy_use_old_radius = .true.

! Use luminosity correction factor (corrLesti) in the attached phase; factor "C" in Eq. (9) of Mordasini et al. A&A 547, A111 (2012b).
! Only works with type_kenerg==0 and iterateonLcont==0. This improves energy conservation without needing another convergence loop.
! NUMERICS
logical, parameter :: corrLesti_attached = .true.

! Number of previous steps to average over to compute the new corrLesti value.
! NUMERICS
integer, parameter :: n_corrLvect = 4

! Use more stringent limits on possible range of corrLesti.
! This renders internal structure calcuation more stable, but may violate energy conservation.
! Set to true for population synthesis, to false otherwise
! NUMERICS
logical, parameter :: strict_corrlesti = .true.

! Mode how the luminosity varies radially inside of the structure:
! 0: dLdM=0, i.e. radially constant luminosity. The only mode to be used at the moment.
! 1: dLdM=cst, but not 0: uniform energy source model. EXPERIMENTAL
!    This simple model for the L(r) is based on this statement of Zhu+2012:
!    The uniform energy source model should afford a fairly good approximation of gravitationally contracting stars (Cox 1968, chap. 17).
!    Here, L(Mcore)=Lcore and L(Mtot)=Ltot. Thus dL/dm=(Ltot-Lcore)/(Mtot-Mcore).
! 2: calculated with dL/dm = - TdS/dt. The real thing, but numerically difficult to deal with
! EXPERIMENTAL, do not use. NOT FULLY IMPLEMENTED.
integer, parameter :: modedLdm = 0

! Include additional term in the envelope luminosity due to entropy, change by gas accretion.
! EXPERIMENTAL
logical, parameter :: includeAccretionEntroInL = .false.

! Efficiency factor for the accretion shock to radiate away the energy.
! Possible values are between 0 (hot accretion) and 1 (cold accretion).
! PHYSICS, reasonanble values from radiation hydrodynamics simulations are between 0.9 and 0.95 (Marleau+ 2019).
double precision, parameter :: eta_default = 0.9d0

! Use Qshock method from Marleau et al. 2017 (Planetary Accretion Shock II.). 
! It acts like an adaptive eta and replaces the eta_default parameter. Early tests show it usually corresponds to eta ~ 0.96 (cold start).
logical, parameter :: useQshock_default = .false. 

! Additional heat reservoir in the core.
! EXPERIMENTAL, NOT FULLY IMPLEMENTED
logical, parameter :: core_cooling = .false.

! When core_cooling is enabled, fraction of planetesimal accretion energy heating the core
! EXPERIMENTAL
double precision, parameter :: alpha_core = 0.9

! Include radiactive decay luminosity in planet cores because of long-lived radionucleids
! See Mordasini et al. A&A 547, A112 (2012c), sect. 2.3.1.
! PHYSICS
logical, parameter :: includeLradio = .true.

! Include radiactive decay luminosity of Al 26 in planet cores
! See Mordasini et al. A&A 547, A112 (2012c), sect. 2.3.2.
! PHYSICS
logical, parameter :: incLradio26Al = .false.

! Include deuterium burning luminosity, see Molliere & Mordasini. A&A 547, A105 (2012).
! PHYSICS
logical, parameter :: includeDburn = .true.

! Primordial deuterium abundance
! PHYSICS
double precision, parameter :: xDeuPrim = 2.e-5

! Add mass and luminosity due to giant impact in a consistent way
! See Emsenhuber et al. A&A 656, A69 (2021; NGPPS I), sect. 5.2.3.
! PHYSICS
logical, parameter :: includeLimpact = .true.

! Timescale over which mass and luminosity of giant impacts is added for the consistent model (in years)
! The default value comes from Broeg & Benz, A&A 538, A90 (2012), page 2, right column, end of second paragrah.
! NUMERICS
double precision, parameter :: tauLimpact = 1.e4

! Compute the energy of giant impacts; if .false., only the core mass is added and the total energy is disregarded.
! This applies irrespectively of includeLimpact.
! PHYSICS
logical, parameter :: computeImpactEnergy = .true.

! Transfer impact mass and luminosity (if applicable) to new target if another collision of the target with a bigger object occurs within 6 tauLimpact
! Only used if includeLimpact is set. If not set, the mass and energy of the previous impact is lost. Relevant for global instabilities where multiple impacts occur over a short time.
! NUMERICS
logical, parameter :: transfer_Impact = .true.

! Bloating of close-in planets. Which model?
! 0: no bloating
! 1: Sarkis & Mordasini 2020
! 2: Thorgren & Fortney 2018
! 3: Huang & Cumming 2012 Bfixed
! 4: Huang & Cumming 2012 Bvar
! 5: Tremblin Chabrier et al. 2017
! 6: Tremblin Chabrier et al. 2017 V2
! 7: fixed fraction given by epsilonGS.
! PHYSICS
integer, parameter :: ibloatingmodel = 1

! fraction of incoming stellar flux going into Lbloat, usually on a percent level. Only used for ibloatingmodel=7.
! Set epsilonGS=0D0 to disactivate bloating (for all ibloatingmodel values).
! PHYSICS
double precision, parameter :: epsilonGS = 0.01d0


! Outer boundary conditions of the envelope structure
! ---------------------------------------------------


! How to compute the outer radius in the attached phase:
! - 0: Minimum of Hill and Bondi radii
! - 1: Accourding to Eq. (3) of Lissauer et al. Icarus 199, 338-350 (2009).
! LEGACY
integer, parameter :: rout_mode_default = 1

! Calculate the Hill sphere radius only with the core mass for low envelope masses.
! LEGACY
logical, parameter :: Roche_core = .false.

! Whether to use the adiabatic or isothermal sound speed; only for planets.
! Mostly affects the calculation of the Bondi radius.
! PHYSICS
logical, parameter :: adiabatic_sound_speed_default = .true.

! Shift of the location where to retrieve the disk properties for the boundary conditions, in Hill radii.
! This might be needed when using torque densities for migration, to avoid taking the values at the bottom of the gap.
! Can be positive (outside the planet's location) or negative (inside the planet's location).
! PHYSICS
double precision, parameter :: shift_loc_cl_default = 0.

! include the planet luminosity on the outer temperature
! - false: Tout = Tneb
! - true: Eqs. (15) and (16) of Mordasini et al. A&A 547, A111 (2012b) or Eq. (47) of Emsenhuber et al. A&A 656, A69 (2021).
! PHYSICS
logical, parameter :: include_l_in_cl_default = .true.

! include the effect of ram pressure on the outer pressure (only in the detached phase).
! See Eqs. (18) and (19) of Mordasini et al. A&A 547, A111 (2012b) or Eq. (57) of Emsenhuber et al. A&A 656, A69 (2021).
! PHYSICS
logical, parameter :: effetMdotgazonCL = .true.


! Core radius and planetesimals capture radius
! --------------------------------------------


! How to determine the core density and radius. Possible values are:
! - 0: constant density given in the initial conditions
! - 1: According to eq. (9) of Valencia et al., A&A 516, A20 (2010).
! - 2: As completo: according to Mordasini et al., A&A 547, A112 (2012c), but with BICEPS.
! PHYSICS
integer, parameter :: coredensity_model_default = 2

! How to compute the planetesimals capture radius. Possible values are:
! - 0: The core radius (no envelope effect)
! - 1: Using DGA
! - 2: According to Eq. (17) of Inaba & Ikoma, A&A 410, 711-723 (2003), only in the attached phase, not including fragmentation
! - 3: According to Eq. (17) of Inaba & Ikoma, A&A 410, 711-723 (2003), both in attached and detached phases, not including fragmentation
! - 4: According to Eq. (17) of Inaba & Ikoma, A&A 410, 711-723 (2003), only in the attached phase, with fragmentation
! - 5: According to Eq. (17) of Inaba & Ikoma, A&A 410, 711-723 (2003), both in attached and detached phases, with fragmentation
! PHYSICS, "only in the attached phase" is LEGACY
integer, parameter :: capture_radius_mode_default = 5


! Fixed solids accretion rate
! ---------------------------


! Enable test mode with fixed solids accretion rate no matter the local disk properties.
! Can be used to test the structure in the attached phase without feedback BUT DOES NOT CONSERVE MASS as it is completely artificial.
! EXPERIMENTAL
logical, parameter :: fixed_solid_accretion_test = .false.

! Fixed value of the solids accretion rate in Mearth/yr
! EXPERIMENTAL
double precision, parameter :: fixed_solid_acc_rate_default = 1d-3


! Pebble accretion
! ----------------


! Pebble accretion model to use; requires twopop. Possible values are:
! - 0: No pebble accretion at all
! - 1: 2D rate of Ormel (2017). With torque densities, gap formation automatically causes pebble isolation. 
! - 2: idem plus effect of pebble isolation mass
! - 3: 3D and 2D rates of Ormel (2017)
! - 4: idem plus effect of pebble isolation mass
! - 5: Ormel (2017) with smooth transition between the regimes
! - 6: idem plus effect of pebble isolation mass
! - 7: Johansen & Lambrechts (2017) with Morbidelli et al. (2015) 2D / 3D transition criterion
! - 8: idem plus effect of pebble isolation mass
! - 9: Johansen & Lambrechts (2017)
! - 10: idem plus effect of pebble isolation mass
! PHYSICS
integer, parameter :: pebble_accretion_mode_default = 0

! Pebble isolation mass prescription to use; requires pebble_accretion_mode_default with an even value. Possible values are:
! - 1: Lambrechts et al. (2014)
! - 2: Bitsch et al. (2018)
! - 3: Ataiee et al. (2018)
integer, parameter :: peb_iso_mass_mode_default = 1

! Include the effect of planet eccentricity and inclination on the relative velocity between pebbles and planet
logical, parameter :: include_e_and_i_effects = .true.


! Planetesimals accretion
! -----------------------


! Method to compute planetesimals accretion. Possible values are:
! - 0: No planetesimals accretion at all. For example for pure pebble accretion.
! - 11: No separation between the feeding zones; mass in overlapping regions is distributed proportionally to the normalised accretion rate
! - 14: The feeding zone of a planet is reduced when approaching another planet. Therefore, no planets are simultaneously in the same FZ.
! - 15: Same as 14, but between each timestep, the surface density is between touching feeding zones. Problematic with many embryos because this can lead to equalization over a large region of the disc
! PHYSICS
integer, parameter :: imethod_default = 14

! Take into account the eccentricity of planet on the feeding zone
! - true => a(1-e) to a(1+e)
! - false => a only
! In both cases, the actual feeding zone is larger by several Hill radii on each side depending on the eccentricity of the planetesimals (or see FZ).
! PHYSICS
logical, parameter :: effecteonFZ = .true.

! Method to separate overlaping feeding zones
! - 1: at the mid-separation between the two planets
! - 2: proportional to the square root of the mass
! - 3: at the mid-point between the edge of the feeding zones
! - 4: proportional to the normalised accretion rate
! - 5: proportional to the cube root of the mass
! PHYSICS
integer, parameter :: type_separation = 5

! When FZ is shared, we limit the FZ to be smaller than the previous FZ
! NUMERICS
logical, parameter :: FZlimitedtooriginalvalue = .false.

! With type_separation 3 and 4, minimum feeding zone size on each side of the planet, relative to the nearest neighbour.
! NUMERICS
double precision, parameter :: eps_zones = 1.e-5

! Separate overlapping planetesimal feeding zone for accretion.
! If enabled, feeding zones that would overlap are instead separated according to type_separation.
! It only affects imethod 14 and 15, so that there is no convergence to perform in MP_STRUCTURE().
! In imethod 15, this does NOT affect the surface density equalization.
! NUMERICS
logical, parameter :: separatezonesforacc = .true.

! Separate overlapping planet feeding zones for the evolution of the planetesimals dynamical state.
! If enabled, feeding zones that would overlap are instead separated at the mid distance between adjacent planets.
! NUMERICS
logical, parameter :: separatezonesforei = .true.


! Envelope enrichment and Z profile
! ---------------------------------


! Compute envelope enrichment in heavy elements by ablation of volatiles from accreted planetesimals.
! Refractories are uncondtionally assumed to be accreted by the core; ablation of pebbles not implemented yet (?)
! Requires force_scvh_eos to be .false.
! EXPERIMENTAL
logical, parameter :: envelope_enrichment_solid_default = .false.

! Account for heavy elements elements in the gas disk for envelope metallicity
! EXPERIMENTAL
logical, parameter :: envelope_enrichment_gas_default = .false.

! How to distribute the heavy elements in the envelope
! Possible values are:
! - 0: Homogenously (constant Z as function of radius/mass)
! - 1: Based on Helled & Stevenson 2017, i.e. ratios of solid and gas accrtion rates
! - 2: as 1, but smoothing the resulting Z profile
! EXPERIMENTAL
integer, parameter :: envelope_enrichment_distribution = 0

! If envelope_enrichment_distribution=2, smooth over how many points
integer, parameter :: nsmoothbase_enrichment = 50

! Maximum number of history steps to keep when computing Z as function of envelope mass
! MEMORY
integer, parameter :: nmax_Z_hist = 100000

! Maximum Z allowed in the EOS and envelope opacity. Mainly for testing. Set to 1.0 for consistent results. When setting to a lower value, the actual value used in the EOS
! and the opacity and the values of Z elsehwhere are not self-consisent. FIXME - not yet  implemented in EOS and opacity
double precision, parameter :: Z_max_eos_opacity = 0.9d0
	      

! Maximum gas accretion rate on the planets
! -----------------------------------------


! How many consecutive time steps where the gas accretion rate is above the maximum are needed for low-mass planets to detach from the disk
! NUMERICS
integer, parameter :: n_taux_max_lowmassplanet = 6

! How many consecutive time steps where the gas accretion rate is above the maximum are needed for high-mass planets to detach from the disk
! NUMERICS
integer, parameter :: n_taux_max_highmassplanet = 3

! Mass (MEarth) for the transition between "low-mass" and "high-mass" for n_taux_max_lowmassplanet / n_taux_max_highmassplanet.
! NUMERICS
double precision, parameter :: frontiere_tauxmax = 4.

! Mass (Mearth) above which a single step is sufficient to detach.
! NUMERICS
double precision, parameter :: frontiere_tauxmaxOne = 50.

! How to limit the maximum gas accretion rate by the radial flow of the gas disk. Possible values are:
! - 0: No limit on this criterion
! - 1: The equilibrium rate at the location of the planet
! - 2: The effective rate at the location of the planet
! - 3: The flow rate at aplanete + 10 Rhills (Coleman & Nelson 2014), equilibrium version
! - 4: Same, but the effective rate instead of only equilibrium
! - 5: With the flow geometry (Mordasini et al. 2012)
! PHYSICS
integer, parameter :: radial_flow_mode_default = 0

! Whether to take into account the local reservoir when using the radial gas flow to determine the maximum gas accretion rate.
! If both this and radial_flow_mode are disabled, only the Bondi rate is used.
! PHYSICS
logical, parameter :: includeLocalGasMass = .false.

! How to limit the maximum gas accretion rate by the local properties of gas disk. Possible values are:
! - 0: No limit
! - 1: Bondi a la Mordasini et al (2012)
! - 2: Bondi a la DAngelo & Lubow (2010)
! - 3: Machida+2010
! - 4: Bodenheimer+2013
! - 5: Bondi a la DIPSY
! - 6: Schib et al. (2022), based on DAngelo et al. (2010)
! - 7: Choksi et al. (2023)
! Only Bodenheimer already includes effect of reduction by gap; others are affected by type_gap_acc_default.
! PHYSICS
integer, parameter :: BMB_mode_default = 4

! Multiply the maximum gas accretion provided by the radial flow of the disk by this factor.
! Only used with (radial_flow_mode_default > 0 or includeLocalGasMass) and BMB_mode > 0.
! PHYSICS
double precision, parameter :: reduce_limit_factor = 1.0

! Multiply disc-limited accretion rate (mdotgasmax) with this factor in the detached phase.
! This is only applied in the detached phase; NOT in the attached phase (i.e. when checking for detachment).
! PHYSICS
double precision, parameter :: kLubow_default = 0.9d0

! Method to compute the reduction factor for the surfacce density during the calculation of the maximum gas accretion rate.
! Can be "crida", "kanag", "fungz", "fungp", "waffe" or "none ".
! ONLY FOR THE CALCULATION OF THE MAXIMUM GAS ACCRETION RATE! There is type_gap_mig_default for migration!
! VALUES OTHERS THAN "none" ARE LIKELY UNPHYSICAL, DO NOT CHANGE
character(len=5), parameter :: type_gap_acc_default = 'none '

! Limit gas accretion of low-mass cores in the detached phase phase (as defined by the next two settings)
! This is to solve problems for multi-planets systems where planet can spend time outside (thus go in the detached phase) the disk and then go back inside the disk again, where they would accrete at the maximum rate and end up with urealistic large masses.
! NUMERICS
logical, parameter :: nogazaccmaxlow = .true.

! If core mass less than this (MEarth), no gas accretion at all in the detached phase
! NUMERICS
double precision, parameter :: minMassAccMaxLow = 1.0

! If core mass less than this (MEarth), limited gas accretion in the detached phase
! NUMERICS
double precision, parameter :: limMassAccMaxLow = 4.0

! Whether to re-attach envelope when the outer radius is greater than the one in the attached phase. Possible values are:
! - 0: never
! - 1: only when an collision occurs (and includeLimpact is .true.)
! - 2: always
! NUMERICS
integer, parameter :: reattach = 1

! Number of consecutive time steps the radius must remain above the maximum before the envelope is re-attached to the disk.
! NUMERICS
integer, parameter :: n_timesteps_max_rad = 5

! Limit the gas accretion rate if the planet overflows the outer radius
! NUMERICS
logical, parameter :: useLimMdotmaxOver = .true.

! include the effect of roche lobe overflow in the detached phase
! PHYSICS
logical, parameter :: include_overflow = .true.


! Circumplanetary disk (CPD)
! --------------------------


! NOTE: CPD calculations have no back reaction of the remainder of the model and are only enabled when "write_cpd" is enabled.
! All the settings below are physical parameters of the model.

! alpha viscosity parameter
double precision, parameter :: alphaCPD = 2D-3

! CPD size: 1/5 to 1/3 to 0.6 Rhill
double precision, parameter :: fractionRrocheCPD = 1D0 / 3D0

! Add Lshock to planet luminosity which irradiates the disk?
! If false, disk luminosity is usually close to analyt. esimate except for highest intrinsic luminosities. If true, disk is brighter.
logical, parameter :: AddLshockToIrrCPD = .TRUE.

! include heating of CPD surface by infall of gas (accretion shock)
logical, parameter :: infall_heatingCPD = .true.

! He mass fraction in CPD
double precision, parameter :: YdisqueCPD = 0.27D0

! max nbr of iterations of surf dens and temp structure
integer, parameter :: niterCPDmax = 100

! Prescription to use for computing the vertical structure of the CPD. Same possibilities as mode_temperature_default.
integer, parameter :: mode_temperatureCPD = 0

! Prescription to use for the irradiation in mode_temperatureCPD 0. Same possibilities as mode_irrad_default.
integer, parameter :: mode_irradCPD = 2

! How to deal with the inner CPD edge truncation
! 0: dynamically depending on magenetospheric radius
! 1: always truncated
! 2: never truncated
integer, parameter :: mode_truncation = 1

! Atmospheric escape of planet atmospheres
! ---------------------------------------------


! Atmospheric evaporation model to use in PLANETE and COMPLETO.
! Possible values are (see completo/evapV2CO.f90 and atmos_escape.f90):
! - 0: DISABLED
! - 1: Jin et al. (2014)
! - 2: Owen & Alvarez (2016)
! - 3: Kubyshkina & Fossati (2021)
! - 4: Simple energy limited
! - 5: Kubyshkina et al. (2019) (KuFoLu)
! - 6: Jeans escape
! - 7: Johnstone (2019); for Z=1, i.e. water
! - 8: Jin et al. (2014) & Johnstone et al. (2019) (for H/He+H2O mixtures, uses Z)
! - 9: Kubyshkina et al. (2019) & Johnstone et al. (2019) (for H/He+H2O mixtures, uses Z)
! - 10: Kubyshkina & Fossati (2021) & Johnstone et al. (2019) (for H/He+H2O mixtures, uses Z)
! - 11: Kubyshkina et al. (2022); perliminary, only for 1 Msun (experimental, do not use)
! Values < 100 will be combined with the best L_X/L_EUV method (Johnstone et al. (2021) model if enabled, McDonald tables otherwise).
! Otherwise, the LXUV and the escape model is chosen following the approach in COMPLETO.
! PHYSICS
integer, parameter :: evap_mode_default = 1


! DISK PARAMETERS
! ===============


! Gas disk
! --------


! Outer edge of the gas disc when type_disk is 2 or 3, in AU
! NUMERICS
double precision, parameter :: Rout_disk = 1D3

! lowest value of gas surface density, in gram/cm^2
! NUMERICS
double precision, parameter :: Sigmin = 1.d-4

! How to space points on the radial grid and which time step criterion to use. Possible values are:
! - 1: Equally spaced in log with the time step set by relative changes
! - 2: Equally spaced in log with the time step set by the maximum of relative change and CFL.
! - 3: Equally spaced in sqrt with the time step set by CFL
! - 4: Equally spaced in sqrt with the time step set by the maximum of relative change and CFL.
! NUMERICS
integer, parameter :: grid_mode_default = 1

! maximum number of radial points for the gas disk
! This is also the number of points unless overridden in "input" with npoints_rad_disque.
! NUMERICS
integer, parameter :: nrad_max = 500

! Size of kernel used for smoothing with boxfilter
! Used if smooth_Qplan, smooth_gap_sd, or smooth_pebble_accretion_sink are set
! Should cover a few scale heights but numerical cost increases with size.
! NUMERICS
integer, parameter :: kernelsize = 21

! use new disk model: outer boundary conditions if sigma(1000AU)=0.
! LEGACY
logical, parameter :: newdisk = .true.

! How to reduce the gas disk mass due to accreted by the planets:
! - 0: No reduction (mass is NOT conserved at all)
! - 1: Simple prescription based on the current accretion rate (mass is not conserved if part of the zone is empty)
! - 2: Accounting for the mass really removed to ensure conservation
! - 3: Separate from gas disk evolution, like in DIPSY
! PHYSICS
integer, parameter :: redMdisk = 2

! Whether to use a smoother profile for the sink term due to mass accretion.
! NUMERICS
logical, parameter :: smooth_QPlan = .false.

! Radial extent (half-width) of the gas feeding zone, both to compute the local reservoir and to remove the accreted mass, in Hill radii
! Note that BMB_mode 5 and 6 remove mass consistently from where it is accreted and do not use this parameter.
! PHYSICS
double precision, parameter :: gas_zone_width_default = 1.0d0

! Take into account eccentricity of planet for the radial extent of the gas feeding zone
! - true  => "rmin" to "rmax" if use_mean_distance is true, "a(1-e)" to "a(1+e)" otherwise
! - false =>     "rmean"      if use_mean_distance is true,         "a"          otherwise
! In both cases, the actual feeding zone is larger on each side by the amount of Hill radii given in gas_zone_width/gas_zone_width_default.
! PHYSICS
logical, parameter :: include_ecc_in_gas_FZ = .true.

! How to check if the planet is still in the gas disk:
! - 0: Always in the gas disk
! - 1: According to the gas surface density in the feeding zone
! - 2: Following Monsch et al. (2021a), if there is still gas inwards of the planet location
!                                       and the surface density at the 3:2 outer MMR is at least 0.01 g/cm^2
! - 3: If both criterion 1 (however, with a fixed zone of 5 Hill radi on each side of the planet) and 2 are fulfiled.
!      This is optimized for when torque densities are used.
! NUMERICS
integer, parameter :: outside_disk_mode_default = 1

! Criterion to determine when the gas disk has dispersed. Possible values are:
! - 1: Either when the total mass or surface density are below minimum level
! - 2: When disk no longer observable and all planets are no longer in the disk
! - 3: Combine 1 and 2 (when either is fulfiled, the disk is considered gone)
! NUMERICS
integer, parameter :: disk_gone_mode_default = 1

! Artificial maximum disk lifetime.
! When set to a positive value, the disk will be taken as having dispersed at the latest on the provided value (in years).
! PHYSICS
double precision, parameter :: disk_gone_time_default = -1.d0

! Time scale for the transition of p, T, and opacity after the gas disk is gone [an]
! The total transition time is 10 times the given time scale.
! Needed to have smooth transition in local P and T at the end of the gas disk lifetime.
! NUMERICS
double precision, parameter :: time_remove_disk = 5e4

! Whether to use a common opacity transition period for all planets
! - true: the opacity transition is done at the same time as p and T (i.e., starting at disk dispersal)
! - false: the opacity transition starts as soon as the planet gets outside the disk
! NUMERICS
logical, parameter :: common_transition = .true.

! 0: no gap modeled as a change in alpha around planets
! 1: gap modeled based on crida2006 criterion
! EXPERIMENTAL, NOT TO BE USED WITH TORQUE DENSITIES
integer, parameter :: alpha_gap_mode_default = 0

! Turbulent alpha viscosity calculation mode.
! - 0: constant alpha. Nominal.
! - 1: Assuming a fixed radius for the dead zone, with dead inside and active outside of this. Uses alpha_vis_dz, alpha_vis_nominal, and r_dz
! - 2: Assuming fully active with alpha=fact_enhance_alpha_vis*alpha_vis_nominal if T>Tfull_alpha_vis. Uses fact_enhance_alpha_vis, Tfull_alpha_vis. Similar to Coleman et al. 2021.
! - 3: Similar to 2, but transition inspired by Jankovic+2022, EXPERIMENTAL, NOT TESTED. Convergence issues
! - 4: Based on Pinilla et al. 2016, Eq. 3. Outer active zone, transition dependent on sigma. Do NOT use, unstable (gives rings...)
! - 5: As 4, but other approach to calculate transition radius of outer active zone
! - 6: combination of 2 and 5: best physics (hopefully!) model. We assume that the alpha in the inner and outer active zone is the same. This could be different.
! - 7: Ring with the gaussian profile
! - 8: Kanagawa Gap -> at 5 au change the input
! PHYSICS
integer, parameter :: alpha_vis_mode_default = 0

! Whether the disk should be in equilibrium with its alpha value upon initialization
! If set to false, the disk will dynamically adjust in an initial phase.
! If true, equilibrium is obtained using iteration over T and alpha and neglecting direct irradiation.
! PHYSICS
logical,parameter :: equilibrium_disk_start = .false.

! Additional viscosity for instability occurring due to radial pressure gradient (radial scale height smaller than vertical)
! Is not used in constant alpha mode but in all others
! PHYSICS
logical, parameter :: use_alpha_rad_unstable = .false.

! Alpha viscosity enhancement factor where MRI is fully active.
! Used in alpha_vis_mode 2, 3, and 6.
! for alpha_vis_nominal=1e-3, this should be ~20, for 1-e4, 200, such that alpha in zone with fully developed MRI is about 0.02.
double precision, parameter :: alpha_vis_enhance_fact_default = 200D0

! Temperature [K] where full MRI starts
double precision, parameter :: Tfull_alpha_vis_default = 1000D0

! Critical sigma where full MRI in g/cm**2. This is the farther out case VII in Pinilla et al. 2016, to get closer to 100 AU as in Lesur et al. PPVII review
double precision, parameter :: chi_pinilla_default = 7.5D0

! Pinilla et al. 2016. Controls how smooth is transition outer zone. Only for alpha_vis_mode=4
double precision, parameter :: eps_pinilla_default = 0.2D0

! Velocity of the jets launched by MHD winds; used to compute the column between the star and each point of the disc
! Default value is 70 km/s (given in cm/s); as in Pascucci et al. (2022; PPVII review)
! PHYSICS
double precision, parameter :: mhd_jet_velocity = 70.d5

! Adiabatic index of the gas disk. The value of 7/5 is for a diatomic gas, such as H2.
! PHYSICS
double precision, parameter :: gamma_disk = 7.d0 / 5.d0


! Vertical structure of the gas disk
! ----------------------------------


! How to set the vertical structure of the gas disk:
! - true: vertically-integrated approach (not really "analytical"), according to mode_temperature
! - false: use the old precomputed tables
! LEGACY
logical, parameter :: analytical_disk_model = .true.

! Method to use for computing the temperature in the "analytical" disk model. Possible values are:
! - 0: Actual temperature following Nakamoto & Nagakawa. ApJ 421, 640-650 (1994).
! - 1: Powerlaw as Tstar*(rloc/(2D0*Rstar))**(-0.5) (optically thin disk)
! - 2: Fixed scale height and viscosity (for comparison with DISPY)
! - 3: Fixed scale height and viscosity computed using alpha
! - 4: Viscosity proportional to distance with constant alpha, i.e. H prop. to R^(5/4) (for comparison with SPOCK)
! - 5: Passively-irradiated disk a la Chambers (2009)
! - 6: Passively-irradiated disk a la Zormpas et al. (2022)
! - 7: Similar to Nakamoto&Nakagawa for accretion in active layer Mori+2021
! PHYSICS
integer, parameter :: mode_temperature_default = 0

! Stellar irradiation prescription for mode_temperature 0:
! - 0: no irradiation
! - 1: Eq. (32) of Chambers. ApJ 705, 1206-1214 (2009).
! - 2: Eq. (24) of Hueso and Guillot. A&A 442, 703-725 (2005).
! PHYSICS
integer, parameter :: mode_irrad_default = 2

! Whether to use viscous heating for mode_temperature 0
! PHYSICS
logical, parameter :: viscous_heating = .true.

! Minimal temperature in disk for mode_temperature 0.
! Use 10 K for cloud heating or 3 K for cosmic microwave background.
! PHYSICS
double precision, parameter :: Tmin_disk_default = 10.

! Minimal aspect ratio to use in irradation equation in mode_irrad 2.
! NUMERICS
double precision, parameter :: minaspect_analytical = 1.d-3

! Fixed flaring angle for irradiation equation in mode_irrad 2.
! Equilibrium value is 9/7: Chiang & Goldreich. ApJ 490, 368-376, (1997).
! PHYSICS
double precision, parameter :: beta_H_fixed_analytical = 1.2857143

! Fixed aspect ratio. Only for mode_temperature 2, 3, and 4.
! For mode 4, it is the value at the characteristic radius.
! PHYSICS
double precision, parameter :: H_fixed_default = 0.05d0

! Fixed viscosity. Only for mode_temperature 2.
! PHYSICS
double precision, parameter :: nu_fixed_analytical = 1.016d15

! in the "analytical" disk model, include direct heating from star through the midplane.
! This is needed to provide the correct transition from the stage where the planet is embedded in the gas disc and when directly exposed to stellar irradiation.
! PHYSICS, DO NOT CHANGE
logical, parameter :: include_directirradiation = .true.

! Whether to use the floor value for the viscous heating only. Relevant for alpha_vis_mode > 0
! PHYSICS
logical, parameter :: use_floor_alpha_for_heating = .false.


! Photoevaporation
! ----------------


! Internal photoevaporation prescription to use:
! - 0: No internal photoevaporation
! - 1: Clarke et al. (2001)
! - 2: Owen (2012) X-Ray. Need L_X as input parameter.
! - 3: Clarke et al. (2001) plus Owen (2012) in case of hole. Need L_X as input parameter.
! - 4: Picogna et al. (2019) X-Ray. DOES NOT WELL HANDLE STELLAR MASSES OTHER THAN 0.7 Msun. Need L_X as input parameter.
! - 5: Ercolano et al. (2021) and Picogna et al. (2021) X-Ray, plus Picogna et al. (2019) for transition discs. Need L_X as input parameter.
! - 6: Sum of 1 and 5 (EUV + X-ray). Need L_X as input parameter.
! - 7: Alexander & Armitage (2007), EUV photoevaporation similar to Clarke et al. (2001) but with a radial profile.
! - 8: Ercolano et al. (2021) and Picogna et al. (2021) X-Ray, plus Picogna et al. (2019) for transition discs - all divided by 10 (following Sellek+2024). Need L_X as input parameter.
! PHYSICS, SAFE TO CHANGE ALTHOUGH IT REQUIRES DIFFERENT PARAMETERS (see documentation of each mode)
integer, parameter :: internal_photoevaporation_mode_default = 1

! for the Clarke internal evaporation rate, include scaling with stellar mass for the flux of ionizing photons
! - 0: old default (no scaling)
! - 1: scales the flux with sqrt(Mstar/Msol)
! - 2: scales the flux according to Gorti&Hollenbach+2009 with (Mstar/Msol)**1.5
! PHYSICS
integer, parameter :: scaleflux = 2

! External photoevaporation prescription to use:
! - 0: No external photoevaporation
! - 1: Old model of Alibert et al. (2005). Needs M_wind and Rg as input parameters
! - 2: Matsuyama et al. (2003). Need M_wind as input parameter.
! - 3: Haworth et al. (2018), i.e. FRIED grid. Needs uvfs (Ultra Violet Field Strength [g0]) as input parameter.
! - 4: Haworth et al. (2023), i.e. FRIEDv2. Needs uvfs (Ultra Violet Field Strength [G0]) as input parameter (fPAH and grain_growth are optional).
! PHYSICS, SAFE TO CHANGE ALTHOUGH IT REQUIRES DIFFERENT PARAMETERS (see documentation of each mode)
integer, parameter :: external_photoevaporation_mode_default = 2

! for the FRIEDv2: relative polycyclic aromatic hydrocarbon (PAH) abundance (see Haworth+2023 for definition)
! possible values are:
! - 0.1: 
! - 0.5: 
! - 1.0: 
! PHYSICS
double precision, parameter :: fPAH_default = 0.1

! for the FRIEDv2: option for grain growth to have occurred or not in the disc
! possible values are:
! - false: no grain growth (ISM like dust)
! - true: grain growth included
! PHYSICS
logical, parameter :: grain_growth_default = .true.

! for the FRIEDv2: option for time evolving FUV field
! possible values are:
! - false: temporally constant FUV field
! - true: read time evolution from FUV_t_evo.dat
! PHYSICS
logical, parameter :: fuv_t_evo_default = .false.

! formation time of the system [an] - used when doing stellar cluster calculations where the fuv field is given at the age of the cluster
! PHYSICS
double precision, parameter :: t_form_default = 0.0


! Artificial gap for solid disk calculations
! ------------------------------------------


! Gap profile (depth and shape) to apply for the gas disk profile seen by twopop and planetesimals.
! This allows to mimic a migration-induced gap to reduce the drift of pebbles (hence accretion) even when this effect is not directly modelled in the gas disk profile.
! Possible values are:
! - none: no modification to the gas disk profile
! - kanag: Kanagawa+ (2016, 2018) gap profile, no recalculation of the vertical structure
! - kanvs: Kanagawa+ (2016, 2018) gap profile, with recalculation of the vertical structure
! PHYSICS
character(len=5), parameter :: type_gap_sd_default = 'none '

! Smooth the substitute disk with a boxfilter of the extent of the vertical scale height
! NUMERICS
logical, parameter :: smooth_gap_sd = .false.

!Artificicial gap time scale in terms of orbits; disabled when number is negative
double precision, parameter :: gap_sd_timescale = 1.0


! PPD episodic disk infall
! ------------------------


! infall mode. Possible values are:
! - 0: no infall
! - 1: Kuznetosva+2022
! PHYSICS
integer, parameter :: infallmode_default = 0

! Centrifugal radius in AU (outer edge of infall zone)
! PHYSICS
double precision, parameter :: Rcentri_default = 60.d0

! Inner edge of infall zone in AU. Must be smaller than Rcentri
! PHYSICS
double precision, parameter :: Rininfall_default = 30.d0

! Accretion rate in Msol/an during infall episode -> 1e-6 in Kuznetsova+2022
! PHYSICS
double precision, parameter :: Mdotin_default = 1.d-5

! Starting time infall in years relative to t=0
! PHYSICS
double precision, parameter :: t0infall_default = 4.d4

! Duration episodic infall in years -> 1.5e4 in Kuznetsova+2022
! PHYSICS
double precision, parameter :: tep_default = 1.5d4

! Take into account increase of turbulent alpha because of infall
! PHYSICS
logical, parameter :: modialphainfall_default = .true.

! growth timescale of alpha in units of T_i (nominal 12)
! PHYSICS
double precision, parameter :: tgrowalpha_default = 12.d0

! decrease timescale of alpha in units of T_c (nominal 78)
! PHYSICS
double precision, parameter :: tdecalpha_default = 78.d0


! Composition
! -----------


! Number of refractory elements (Fe, Si, Mg, C, O, Al, N, Ca, S, Ni, others).
! Their number and order is hardcoded in COMPUTE_SOLID_COMPOSITION(), which is located in composition.f90.
! MEMORY
integer, parameter :: Nref = 11

! Number of ices (water, CO, CO2, CH4, H2S, N2, NH3, CH3OH)
! In addition to their definitions in this file (volatile_num_frac, volatile_mass_mol, S_sticking),
! their condensation curve is set in Psat(), which is located in composition.f90.
! Thus, Psat() has to be kept in sync with the definitions here when adding or changing the species here.
! MEMORY
integer, parameter :: Nice = 8

! number of volatiles entrapped in water matrix
! Model assumeses on water in first index
! When adding entrapped species, also adjust ftrap parameter below AND Nspecies parameter above!
! NUMERICS
integer, parameter :: Ntrap_in_H2O = 0

! Fraction of entrapped mass for each volatile which can be entrapped
! Example setting (/ 0.1 , 0.8, 0.1/)
! PHYSICS
! (/ 0.5, 0.5, 1., 0., 0., 1. /)
double precision, dimension(max(Ntrap_in_H2O,1)), parameter :: ftrap_in_H2O = 0.d0

! number of volatiles entrapped in CO2 matrix
! Model assumes CO2 in third index
! When adding entrapped species, also adjust ftrap parameter below AND Nspecies parameter above!
! NUMERICS
integer, parameter :: Ntrap_in_CO2 = 0

! Fraction of entrapped mass for each volatile which can be entrapped in CO2.
! PHYSICS
!(/ 0.5 /)
double precision, dimension(max(Ntrap_in_CO2,1)), parameter :: ftrap_in_CO2 = 0.d0

! number of volatiles entrapped in any species
! NUMERICS
integer, parameter :: Ntrap = Ntrap_in_H2O + Ntrap_in_CO2

! Number of gaseous species
! Same as Nice, plus H/He as last entry.
! MEMORY
integer, parameter :: Ngas = Nice + 1

! Total number of species
! MEMORY
integer, parameter :: Nspecies = Nref + Nice + Ntrap + Ngas

! Initial NUMBER abundances relative to H2 of the volatile species, for a 1% dust-to-gas ratio as in the ISM.
! Data is from Table 2, case of CO:CO2=1:1, of Marboeuf et al. (2014a). A&A 570, A35.
! PHYSICS
double precision, dimension(Nice), parameter :: volatile_num_frac = (/ &
   5.95d-4, & ! H2O
   1.19d-4, & ! CO
   1.19d-4, & ! CO2
   3.57d-5, & ! CH4
   1.19d-5, & ! H2S
   4.16d-5, & ! N2
   4.16d-5, & ! NH3
   8.92d-5  & ! CH3OH
   /)

! Molar mass of the volatile species.
! PHYSICS
double precision, dimension(Nice), parameter :: volatile_mass_mol = (/ &
   18.000, & ! H2O
   28.010, & ! CO
   44.009, & ! CO2
   16.011, & ! CH4
   34.025, & ! H2S
   28.014, & ! N2
   17.011, & ! NH3
   32.010  & ! CH3OH
   /)

! Sticking coefficients for volatile species onto grains, prefactor for condensation
! PHYSICS
double precision, dimension(Nice), parameter :: S_sticking = (/ &
   0.3, & ! H2O
   0.3, & ! CO
   0.3, & ! CO2
   0.3, & ! CH4
   0.3, & ! H2S
   0.3, & ! N2
   0.3, & ! NH3
   0.3  & ! CH3OH
   /)

! Whether to have smooth composition transition at the respective ice lines (by keeping keep the
! saturating vapor pressure in the gas) or sharp transition (either fully evaporated or fully condensed).
! PHYSICS
logical, parameter :: volatiles_smooth_ice_line_transition = .false.

! Maximum molecule number in the solids composition tables
! MEMORY
integer, parameter :: dnbmol = 50

! Block sizes in the "merge.txt" file
! MEMORY
integer, parameter :: bin_t = 281
integer, parameter :: bin_p = 64
integer, parameter :: bin_mol = 32

! Composition tracking according to Thiabaud et al. (2014, 2015).
! Otherwise, only the solid disks assume only two components: refractories and water.
! For twopop, see twopop_compo.
! PHYSICS
logical, parameter :: track_composition = .false.

! Formation of clathrates or not :
logical, parameter :: form_clathrates = .false.
double precision, parameter :: nb_mol_h2o_hydrate = 1.0
double precision, parameter :: nb_mol_h2o_clathrate = 5.75
integer, dimension(4), parameter :: order_clathrates = (/5, 4, 2, 6/)


! If the composition should be equalized with sigma in feeding zone
! Assumes equal scattering of pltsml in the full zone and no sublimation
! has no effect if the feeding zone is never equalized (see imethod)
! LEGACY
logical, parameter :: equalize_composition_feeding = .true.


! Planetesimal disk
! -----------------


! maximum number of radial bins in the P2 disk
! NUMERICS
integer, parameter :: dim_np2 = 200000

! number of size bins
! NUMERICS
integer, parameter :: nbinp2 = 1

! Base number of additional quantities for the planetesimal disk:
! indexes: 1: density, 2: planetesimal radius, 3: ice fraction, 4: type
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: ndatap2_base = 4

! Total number of additional data for the planetesimal disk. First, there are the base points, then the composition.
! MEMORY, ONLY CHANGE IF YOU NEED TO ADAPT THE CODE
integer, parameter :: ndatap2 = ndatap2_base + Nref + Nice + Ntrap

! lowest value of the solid surface density, in gram/cm^2
! NUMERICS
double precision, parameter :: Sigmin_P2 = 1.d-20

! Compute the planetesimals dynamical state. Required for planetesimals accretion, drift, fragmentation, and growth.
! Can be turned off for disc-only calculations where the planetesimals dynamic state is not required. Can also be turned off for pebble accretion only.
! NUMERICS
logical, parameter :: planetesimal_dyn_state_default = .true.

! Consider planetesimals e and i in oligarchic and out of equilibrium. Otherwise, behavior is set by newei.
! LEGACY
logical, parameter :: eioutofequilibrium = .true.

! Consider planetesimals e and i in oligarchic and in equilibrium. Otherwise, in runaway regime.
! LEGACY
logical, parameter :: newei = .true.

! minimum e and i for the planetesimals, set to zero if none
! NUMERICS
double precision, parameter :: e_i_min = 1.d-12

! include turbulent diffusion, see formula 8 of Ormel/Kobayashi
! EXPERIMENTAL
logical, parameter :: include_turbulent_diffusion = .false.

! initial e, i are set equal to eplan0, iplan0 in the whole disk
! LEGACY
logical, parameter :: give_e0 = .false.

! If give_e0 is enabled, initial planetesimals eccentricity
! LEGACY
double precision, parameter :: eplan0 = 1d-6

! If give_e0 is enabled, initial planetesimals inclination
! LEGACY
double precision, parameter :: iplan0 = 1d-6

! initial e, i set to the equilibrium by the stirring of protoplanets and the damping of the gas everywhere in the disc
! INCONSISTENT, DO NOT ENABLE.
logical, parameter :: initial_eq = .false.

! Evolve planetesimals e and i in all the disc
! Needed for multiplanets or with N-body.
! LEGACY
logical, parameter :: all_the_grid = .true.

! write relevant timescales for the planetesimals in the disk (valid only for nbody or all_the_grid is true)
! OUTPUT
logical, parameter :: write_timescales = .false.

! write e and i in the disk (only for nbody or all_the_grid is true)
! OUTPUT
logical, parameter :: write_e_i = .false.

! write the initial values of e and i in the disk
! OUTPUT
logical, parameter :: write_e_i_initial = .false.

! write timescales and other important things only when one planet is considered
! OUTPUT
logical, parameter :: WriteTimescalesOnlyOnePlanet = .false.

! Include the self-stirring terms for planetesimals e and i evolution.
! PHYSICS
logical, parameter :: p_p_interaction = .true.

! Include stirring by density fluctuations for the planetesimals dynamical state evolution.
! PHYSICS
logical, parameter :: stirring_by_density_fluctuations = .false.

! Remove supplementary points in the planetesimals disk outside of planet feeding zones when too close to other points.
! NUMERICS
logical, parameter :: remove_points_plan_disk = .true.

! Whether to compute planetesimals accretion in oligarchic regime; otherwise it is taken in the runaway regime.
! Keep consistent with the values of eioutofequilibrium and newei.
! LEGACY
logical, parameter :: oligarchic = .true.

! Method to compute the gravitation focusing when not in oligarchic growth. Possible values are:
! - PT99: Papaloizou & Terquem (1999)
! - Po96: Pollack et al. (1996)
! - GrLi: Greenzweig & Lissauer (1992, 1994)
! LEGACY and PHYSICS
character(len=4), parameter :: fgrav_method = 'GrLi'

! size of the feeding zone 5RH rather than using eccentricity of planetesimals
! Needed in oligarchic mode to avoid numerical instability.
! NUMERICS
logical, parameter :: FZ = .true.

! include fragmentation of planetesimals.
! EXPERIMENTAL
logical, parameter :: fragmentation = .false.

! use two size bins for planetesimals, large and small with fixed splitting
! The fraction of two_plts_size_splitting is used for the smaller size surface density (zero to disable)
! EXPERIMENTAL
double precision, parameter :: two_plts_size_splitting = 0.0d0

! include growth of planetesimals
! EXPERIMENTAL
logical, parameter :: planetesimal_growth = .false.


! Different power law exponent for the initial planetesimals disk profile
! -----------------------------------------------------------------------


! Different exponent for the surface density profile of the planetesimals disc. If negative, use the same of the gas disk.
! Not used for the initial twopop profile.
! PHYSICS
double precision, parameter :: expo_p_default = 1.5d0

! Factor for the exponential cutoff radius compared to the gas disc. Only if expo_p_default (or "expo_p" in input) is positive.
! PHYSICS
double precision, parameter :: acore_p_factor_default = 0.5

! Initial surface density model for the planetesimals disc. Only if expo_p_default (or "expo_p" in input) is positive. Values:
! - 0: same as gas disc (given in input or donnees file)
! - 1-3: forced to this model; same meaning as for values for gas disc
! - 4: as 3 but with fixed quad exp cutoff at acore*cutoff_factor_p2
! - 5: gaussian ring of planetesimals with muplaring sigmaplaring defined below and Sigma_0 as Sigma value at muplaring.
! - 6: Chambers (2001)-like, linear between rmini and rcore, then exponetial to rmaxi. Sigma_0 is taken at rcore.
! PHYSICS
integer, parameter :: type_disk_initial_p2_default = 4

! If type_disk_initial_p2=5 mu (max) of gaussian pla.mal ring in AU.
! PHYSICS
double precision, parameter :: muplaring = 41

! If type_disk_initial_p2=5 sigma (width) of gauss. pla.mal ring in AU.
! PHYSICS
double precision, parameter :: sigmaplaring = 3.9


! Numerical treatment of the planetesimals
! ----------------------------------------


! Linearly interpolate planetesimals e and i between enclosing points of the current location; otherwise take the value at the closest inner radius
! LEGACY
logical, parameter :: interp_ei = .true.

! recalculate the location of zones in the disk p2
! EXPERIMENTAL
logical, parameter :: rezonning = .false.

! scaling of the new zones with respect to the viscosity zone
! EXPERIMENTAL
double precision, parameter :: factor_rezonning = 0.

! put all planetesimals in the largest size bin at the beginning
! EXPERIMENTAL
logical, parameter :: startlargep2 = .false.

! Put icy and rocky planetesimals in different bins; needed to have different sizes for rocky and icy planetesimals.
! Requires nbinp2=2 and track_composition=.false.
! PHYSICS
logical, parameter :: sep_bin_p2_nature = .false.


! Planetesimals drift
! -------------------


! General switch to enable drift of planetesimals
! EXPERIMENTAL
logical, parameter :: drift_planetesimals = .false.

! e and i are advected with the planetesimals.
! EXPERIMENTAL NOT IMPLEMENTED.
logical, parameter :: advection = .false.

! 1: Stepinski/Valageas approach (TBChecked), 2 : chambers08
! EXPERIMENTAL
integer, parameter :: driftmode = 2

! first drift a grid, then interpolate in this grid
! EXPERIMENTAL
logical, parameter :: usegridfordrift = .true.

! use method based on time to drift the grid
! EXPERIMENTAL
logical, parameter :: usetimetodrift = .true.

! remove points in drifting if they are too close
! EXPERIMENTAL
logical, parameter :: remove_points_in_drifting = .false.

! new definition of the mass: sigmap2(i,j) is the surface density between rp2(i,j) and rp2(i+1,j), and no the surface density at rp2(i,j)
! EXPERIMENTAL
logical, parameter :: use_new_mass_definition = .false.


! Characteristics of planetesimals
! --------------------------------


! use mean density over the zone for planetesimals
! LEGACY
logical, parameter :: usemeandensityforplanetesimals = .true.

! use old determination of the planetesimal type (related to iceline)
! LEGACY
logical, parameter :: use_old_type_pla = .false.

! drag coefficient of planetesimals in the quadratic regime
! PHYSICS
double precision, parameter :: C_D = 1.0

! Variable planetesimals radius across the disk; needed for planetesimals growth.
! EXPERIMENTAL
logical, parameter :: variable_rayonP = .false.


! Ice line
! --------


! Compute the water ice line location following Fray & Schmitt 2009 (see also Marboeuf+2014 A&A 570, A35).
! Otherwise, computed according to below.
! PHYSICS
logical, parameter :: use_FraySchmitt_Iceline = .true.

! Include the pressure effect on the ice sublimation temperature.
! Otherwise, use the fixed temperature provided in the input file.
! LEGACY
logical, parameter :: includeeffectPinTice = .true.

! Assume the surface density of gas follows a power law to determine the location of the iceline
! Only for the planetesimals disk.
! LEGACY: VERY OLD STUFF, BETTER TO NOT USE.
logical, parameter :: usepowerlawforiceline = .false.


! Aluminium Degassing
! -------------------


! Enabling degassing of water because of aluminium 26 decay heat for planetesimals
! Incompatible with twopop
! LEGACY
logical, parameter :: Al_degas = .false.


! Pebble/Dust tri-population evolution
! ------------------------------------


logical, parameter :: use_tripod = .true.

logical, parameter :: tripod_substepping = .false.


! Pebble/Dust two-population evolution
! ------------------------------------


! Enables the evolution of the two-population dust/pebble disk (Birnstiel,Klahr,Ercolano 2012); required for planetesimal formation and pebble accretion
! PHYSICS
logical, parameter :: twopop_default = .false.

! Smoothing in radial direction when substracting mass from twopop disk due to pebble accretion by the planets
! NUMERICS
logical, parameter :: smooth_pebble_accretion_sink = .false.

! Enables tracking of composition of pebbles; requires track_composition.
! PHYSICS
logical, parameter :: twopop_compo = .false.


! Composition with evaporation and condensation
! ---------------------------------------------

! Turning on or off the consistent sublimation of ices on pebbles, requires twopop_compo and twopop
! PHYSICS
logical, parameter :: evaporate_pebble_ice = .true.

! Whether to use a limiter for the diffusive flux for each gaseous species
! NUMERICS
logical, parameter :: flim_diff_gas_species = .true.

! Whether to use a limiter for the diffusive flux for each solid species
! NUMERICS
logical, parameter :: flim_diff_solid_species = .true.

! Limitation for evaporation by distributing pebble flux over x scale heights. Values < 0.01 will be ignored
! PHYSCIS,NUMERICS
double precision, parameter :: scale_height_limit = 1.d0

! Whether the structure of the pebbles is considered as layered or uniformly mixed
! uniform mixing done by mass instead of volume, do not use
! PHYSICS
logical, parameter :: layered_evaporation = .true.

! Number of quantities in the twopop disk array
! MEMORY
integer, parameter :: ndatap_tp_base = 8
integer, parameter :: ndatap_tp = ndatap_tp_base + Nref + Nice + Ntrap

! Initial mass fraction of solids that are put in planetesimals, the rest is put in the dust and pebble disk (twopop).
! PHYSICS
double precision, parameter :: fract_pla = 0.d0

! Multiply headwind-induced (due to pressure gradient) radial drift velocity by this factor.
! To mimic reduction of drift because of substructures in the gas disk.
! PHYSICS
double precision, parameter :: fudge_drift_default = 1.0d0

! Delay the start of the twopop disk until the outer radius reached an evolving equilibrium
! The actual value is limited by the values of delay_twopop_start_min and delay_twopop_start_max.
! PHYSICS
logical, parameter :: delay_twopop_equilibrium = .true.

! (Minimum) time delay for the start of the twopop disk evolution in years.
! If delay_twopop_equilibrium is true, this is the minimum time.
! If delay_twopop_equilibrium is false, this is the fixed delay.
! PHYSICS
double precision, parameter :: delay_twopop_start_min = 1.0e2 !if using alpha_vis_mode >0, set to 1e4 years

! Maximum time delay for the start of the twopop disk evolution, in years.
! This is only used if delay_twopop_equilibrium is true.
! PHYSICS
double precision, parameter :: delay_twopop_start_max = 5.e4

! Enable the removal of dust due to entrainment in photoevaporative winds. (see Sellek+2020 MNRAS 492, 1279)
! PHYSICS
logical, parameter :: dust_entrainment = .true.

! Enable the removal of dust by radiation pressure
! PHYSICS
logical, parameter :: dust_radiation_pressure = .true.

! Enable the radial drift of dust due to Poynting-Robertson drag
! PHYSICS
logical, parameter :: dust_Poynting_Robertson = .true.

! Whether to reduce the gas velocity for the drift calculation in twopop as if gas back-reaction was acting. Note: does not change the gas flow in the rest of the code
! PHYSICS
logical, parameter :: reduce_vgas_in_twopop = .true.

! Output twopop variables in twopop_... files (one quantity per file (col: radial loc, row: time))
! OUTPUT
logical, parameter :: output_twopop = .false.


! Planetesimal formation
! ----------------------


! Enables planetesimal formation by Lenz et al. 2019
! PHYSICS
logical, parameter :: planetesimal_formation = .true.


!whether to considder the planetesimal formation via the Lenz model -> flux based
logical, parameter :: lenz_planetesimal_formation = .False.


! Efficiency of direct gravitational collapse planetesimal formation. Suggested value range if usage is desired: 1e-3 - 1e-5
! Uses a criterion for planetesimal formation where dust/gas ratios are large. The efficiency is a prefactor for the formation rate, can be set to zero to turn the effect off.
! PHYSICS
double precision, parameter :: eff_dgc = 0.d0

! Enables boosted planetesimal formation around the iceline
! EXPERIMENTAL
logical, parameter :: planetesimal_iceline_formation = .false.


! OUTPUT PARAMETERS
! =================


! Envelope internal structure
! ---------------------------


! Format to use for internal structure files. Possible values are:
! 0: disabled (not written), 1: old format, 2: current format
integer, parameter :: format_struct_default = 0

! Whether to append all internal structures
logical, parameter :: keep_struct_default = .false.

! time when structure will begin to be saved (in years).
double precision, parameter :: struct_start_default = 0D0

! time when structure will stop to be saved (in years).
double precision, parameter :: struct_end_default = 1D10

! Timestep for writing the structure (in years).
double precision, parameter :: struct_dt_default = 0D0

! Disk structure
! --------------

! Write gas disk file (structure_disk.outputdat)
logical, parameter :: write_disk_default = .false.

! write planetesimals disc files (one per size bin)
logical, parameter :: write_diskP_default = .false.

! write tot mass for each chem species in plan disk (one per size bin)
logical, parameter :: write_diskP_mass_budget_default = .false.

! write dust and pebble disk (twopop)
logical, parameter :: write_disk_tp_default = .false.

! write tot mass for each chem species in dust and pebble (twopop) disk
logical, parameter :: write_disk_tp_mass_budget = .true.

! write tot mass for each chem species in the gas disk
logical, parameter :: write_disk_gas_mass_budget = .true.

! keep/append all disk structures
logical, parameter :: keep_disk_default = .true.

! time when structure should be saved
double precision, parameter :: disk_start_default = 0D0

! time when we stop saving the structure
double precision, parameter :: disk_end_default = 1D10

! timestep for writing the structure in years
double precision, parameter :: disk_dt_default = 1D6

! Other
! -----

! Write a migration map file at the same time as the disk structure.
logical, parameter :: write_migration_map_default = .false.

! First quantity to vary in the migration maps. Possible values are:
! - r: Distance
! - M: Mass
! - e: Eccentricity
! - i: Inclination
character(len=1), parameter :: mig_map_var1_default = 'r'

! Second quantity to vary in the migration maps. Same possibilities as for mig_map_var1_default.
character(len=1), parameter :: mig_map_var2_default = 'M'

! Write disk mm emission profile. Can be changed using the "input" file.
logical, parameter :: write_disk_emission_default = .false.

! Whether to write additional disk emission output including the disk at ninc_emi different inclinations
logical, parameter :: extended_emission_output = .false.

! How many different inclinations (0-90 degrees) to assume for the disk emission. Only used with extended_emission_output.
integer, parameter :: ninc_emi = 9

! Minimum timestep for writing of the integrated_emission.outputdat file.
double precision, parameter :: write_disk_emission_dt_default = 1D0

! Write system.outputdat file. It contains system-wide properties (i.e. planet-independent)
logical, parameter :: write_system_default = .true.

! Minimum timestep for writing of the system.outputdat file.
double precision, parameter :: system_dt_default = 1D0

! Continue to write tracks, resultat, and composition files even once planets are no longer present. If disabled, write_system can enabled instead to obtain global properties at each time step.
logical, parameter :: always_write_default = .false.

! Columns format of the tracks files. Possible values are:
! - 0: disabled (the file is not written)
! - 1: old normal
! - 2: extended
! - 3: condensed (without structure information)
integer, parameter :: format_tracks_default = 2

! Whether to use the raw mass from the structure arrays (.true.) or include corrections (.false.) in tracks and resultat files.
logical, parameter :: tracks_raw_mass_default = .true.

! Write a header file containing a row per column of the tracks file
logical, parameter :: write_tracks_header_default = .false.

! Columns format of the resultats files. Same possibilities as for format_tracks_default.
integer, parameter :: format_resultat_default = 0

! write composition files. Only if track_composition is .true.
logical, parameter :: write_composition_default = .true.

! write magnitude files.
logical, parameter :: write_magnitudes_default = .false.

! Write circumplanetary disk structure.
! Actually, enable CPD calculation.
logical, parameter :: write_cpd_default = .false.

! write the posvel_body file. Doing this slows down cluster a lot
logical, parameter :: write_posvel_body = .false.

! write the orbital_elements.outputdat file. Not really useful because all data is already present in the tracks files.
logical, parameter :: write_orbital_elements = .false.

! write the posvel.outputdat file. It contains the position, velocity and migration time scales of each body that can be used to perform N-body alone
logical, parameter :: write_posvel_default = .true.

! method to calculate disc size written in system.outputdat
! - 0: outermost non-zero surface density
! - 1: radius containing 90% of the mass
! - 2: 12CO radius according to Toci+2023 (uses xi_CO)
! PHYSICS
integer, parameter :: disc_size_mode = 0

! relative 12CO to H2 abundance (Toci+2023) as used in Weder+2026
! PHYSICS
double precision, parameter :: xi_CO = 1d-5

! Common
! ------

! Flush after writing to each output file; improves consistency but requires larger amount of I/O.
logical, parameter :: flush_output_default = .true.

! Truncate the output files to the correct length when restarting from a dumpfile.
logical, parameter :: truncate_output_default = .false.


! N-BODY AND COLLISIONS
! =====================


! Default setting to whether to use N-body when multiple planets or a binary star are present.
! PHYSICS
logical, parameter :: nbody_default = .true.

! Use distances from the N-body instead of orbital elements to compute minimum/mean/maximum location of the planet in the remainder of the model.
! Should provide more stable values when massive planets are present; the limiting case at low mass in the same in both variants.
! LEGACY
logical, parameter :: use_mean_distance = .true.

! How to treat collisions
! 0: ignore
! 1: uncondtionally as mergers (for the cores; envelopes have a special treatment, see above)
! 2: more realistic for the cores in case a tiny envelope (< 1%)
!    Using this mode requires additional changes to the code; do not use unless you know what you are doing.
! EXPERIMENTAL
integer, parameter :: collision_mode_default = 1

! Method to set the radius for collision detection in collision_mode 1
! - 0: zero (no collision);
! - 1: old, bogus method;
! - 2: assume core density;
! - 3: as 2, but capture radius in detached phase
! - 4: as 2, but outer radius in detached phase
! - 5: using the relationship of Emsenhuber et al., ApJ 891, 6 (2020)
! PHYSICS, BETTER NOT CHANGE IT
integer, parameter :: collision_radius_mode_1 = 3

! Method to set the radius for collision detection in collision_mode 2.
! Same possibilities as above; this should remain to value 5 to be consistent with the collision model used in this case.
! PHYSICS, BETTER NOT CHANGE IT
integer, parameter :: collision_radius_mode_2 = 5

! N-body time step override. If positive, the internal step of the N-body will be fixed to this duration, in days.
! PHYSICS, BETTER NOT CHANGE IT
double precision, parameter :: nbody_step_default = 0.d0


! COLLISIONS WITHOUT N-BODY
! =========================


! General switch to enable detection of close embryos (but only in radial distance)
! LEGACY
logical, parameter :: includecollisions = .true.

! Minimum radial distance in Hill radii for a collision
! LEGACY
double precision, parameter :: minimumdistance = 7.


! GAS-DRIVEN PLANETARY MIGRATION
! ==============================


! Migration
! ---------


! Default setting to whether to enable gas-driven migration.
! Only used when the "input" file is used for initial conditions, otherwise the value from "controles" is always used.
! PHYSICS
logical, parameter :: migration_default = .true.

! Whether to apply the computed migration and damping rates to the planets.
! If disabled and using torque densities, the torque is still applied to the gas disk.
! PHYSICS
logical, parameter :: apply_migration_default = .true.

! Default mode for the type I migration mode. Possible values are listed in the kai_migration.f90 file.
! Only used when the "input" file is used for initial conditions, otherwise the value from "controles" is always used.
! PHYSICS
integer, parameter :: type_mig1_default = 14

! Include dynamical corotation torque (only important for low viscosity)
! PHYSICS
logical, parameter :: include_dynCRT = .false.

! Default mode for the type II migration mode. Possible values are listed in the kai_migration.f90 file.
! Only used when the "input" file is used for initial conditions, otherwise the value from "controles" is always used.
! PHYSICS
integer, parameter :: type_mig2_default = 3

! Transition between type I and II migration. Can be "none", "roche", "crida", "kanag", "waffe" or a special format (see evolution_a_init()).
! Only used when the "input" file is used for initial conditions, otherwise the value from "controles" is always used.
! PHYSICS
character(len=5), parameter :: passage1_2_default = 'crida'

! Method to compute the reduction factor for the surfacce density during migration. Can be "crida", "kanag", "fungz", "fungp", "waffe" or "none ".
! ONLY FOR MIGRATION! There is type_gap_acc_default for the calculation of the maximum gas accretion rate!
! PHYSICS
character(len=5), parameter :: type_gap_mig_default = 'crida'

! Radial extent (in Hill radii) over which to average gas disk quantities for migration purposes
! - Positive value means to use for both radial gradients and averages
! - Negative value means to use only for radial gradients (local quantities are taken at the planet value)
! A minimum of 10% the planet distance is always used for radial gradients
! NUMERICS
double precision, parameter :: mig_mean_default = 0.d0

! Relative radial extent over which to compute radial gradients in the gas disk for migration purposes
! NUMERICS
double precision, parameter :: mig_grad_default = 0.1d0

! Default value for the viscosity factor for mode "8" of type I migration
! Only used when the "input" file is used for initial conditions, otherwise the value from "controles" is always used.
! PHYSICS; BETTER NOT CHANGE
double precision, parameter :: fvisc_kai_default = 0.55d0

! Calculation mode for the thickness of the accretion layer used for calculation of the type2torque_v16 migration mode
! - 1: Accretion layer thickness set by the parameter below (acc_layer_thickness)
! - 2: Accretion layer thickness set by the parameter below (acc_layer_thickness), but accretion velocity limited to sonic speed.
! - 3: Accretion layer thickness calculated assuming sonic accretion speed.
! PHYSICS
integer, parameter :: Sigma_active_mode = 1
 
! Thickness of the accretion layer. Used for MHD migration mode type2torque_v16 in units of [g/cm^2]
! PHYSICS
double precision, parameter :: acc_layer_thickness = 1d0

! Reducing the maximum gas accretion according to Nelson+2023
! PHYSICS
logical, parameter :: redMgasmax_MHD = .false.
logical, parameter :: accMgasacc_MHD = .false.

! Eccentricity and inclination damping or stirring
! ------------------------------------------------


! Prescription to use for the damping during Type 1 migration. Possible values are:
! - 0: No damping
! - 1 or 11: Papaloizou & Larwood (2000)
! - 2 or 12: Fogg & Nelson (2007)
! - 3 or 13: Cresswell & Nelson (2008)
! - 4 or 14: Ida et al. (2020)
! Modes 11, 12, 13, and 14 additionally modify the migration timescale to account for the angular momentum change due to
! eccentricity and inclination damping. See the beginning of section 2.2 and equation (D3) of Ida et al. (2020).
! PHYSICS
integer, parameter :: damping_mig1_default = 3

! Scaling factor for damping in Fogg & Nelson (2007)
! PHYSICS
double precision, parameter :: Q_e_mig = 0.1

! Turbulent stirring (Kobayashi & Ormel 2011, Kobayashi+2016)
! EXPERIMENTAL; NUMERICALLY UNSTABLE
logical, parameter :: stirring_by_density_fluctuations_planets = .false.


! Outward migration if two planets merge their gaps
! -------------------------------------------------


! EXPERIMENTAL
logical, parameter :: GrandTack = .false.
double precision, parameter :: ratio_min = 0.2
double precision, parameter :: ratio_max = 0.5
logical, parameter :: use_type2mig = .true.
double precision, parameter :: scale_tmig = 10.


! Migration switch dependance on timescale
! ----------------------------------------


! EXPERIMENTAL
logical, parameter :: include_Tgap = .false.


! STELLAR PARAMETERS
! ==================


! Central star
! ------------


! Model for the evolution of the star (used both in PLANETE and COMPLETO)
! - 0: Fixed values set in the "input" file
! - 1: Demircan+ 1991 MS scaling
! - 2: PISA
! - 3: LYON for<1.4 Msun, PISA above
! - 4: GENEVA (only for Kepler-444)
! - 5: Spada et al. (2013)
! - 6: Spada et al. (2013) plus Johnstone et al. (2021) rotation evolution
! - 7: As 6, but using the provided L_X before disk dispersal
! PHYSICS
integer, parameter :: star_model_default = 3


! Binary star
! -----------


! cut the planetesimal disk by a binary
! EXPERIMENTAL
logical, parameter :: cutdiskP = .false.

! cut the gas disk by a binary
! EXPERIMENTAL
logical, parameter :: cutdiskG = .false.

! type of cutoff (in binary.f90)
! EXPERIMENTAL
integer, parameter :: type_cutdiskP = 1

! type of cutoff (in binary.f90)
! EXPERIMENTAL
integer, parameter :: type_cutdiskG = 2

! set an exponential decay at the outer boundary. In this case, MW is set to 0.
! EXPERIMENTAL
logical, parameter :: exp_decay_at_outer_boundary = .false.

! set a fixed value for the radius where there is exponential decay
! EXPERIMENTAL
logical, parameter :: R_decay_fixed = .true.

! if the value is not fixed, we calculate it in the CALCUL_RDECAY()
! EXPERIMENTAL
integer, parameter :: type_Rdecay = 2

! if the value is fixed, this is this value (in AU)
! EXPERIMENTAL
double precision, parameter :: R_decay = 20.

! timescale for exponential decay
! EXPERIMENTAL
double precision, parameter :: T_decay = 3.e6

! the second star prevents the extension of the disk. We use 0-flux boundary condition at the radius given by type_cutdiskG.
! EXPERIMENTAL
logical, parameter :: sheperding_by_second_star = .false.

! type of sheperding (in binary.f90)
! EXPERIMENTAL
integer, parameter :: type_sheperdG = 2


! INITIAL CONDITIONS
! ==================


! number of planets to load from donnees_MP if starting_mass_mode > 0 or starting_location_mode > 0.
integer, parameter :: nplanetes_from_data_default = 0

! How to initialize the envelope structure when the core mass is larger than mass_no_env.
! - .false.: Compute the envelope mass for the given luminosity, using the provided envelope mass as the initial guess
!            The luminosity only accounts for the (estimated) core accretion rate and does not take into account contraction or cooling.
! - .true.: Compute the luminosity such that the core and envelope have the prescribed masses
logical, parameter :: initial_structure_fixed_mass = .false.

! Calculate the starting time of embryos using TaccrGLP.
! Used to compute the starting time of large embryos (0.6 MEarth) as in Mordasini et al. A&A 501, 1139-1160 (2009).
! LEGACY, ONLY WORKS WITH RUNAWAY PLANETESIMALS ACCRETION.
logical, parameter :: startingtimelocal = .false.

! How to set the initial embryo mass. Values > 0 are "local" and incompatible with startingtimelocal.
! Possible values are:
! - 0: Use the values from donnees_MP
! - 1: Set a fixed mass (initial_core_mass below)
! - 2: Set randomly within given range (between initial_min_core_mass and initial_max_core_mass below)
! - 3: Set the mass at the end of runaway according to Mordasini+2009
! - 4: Set the mass at the end of runaway according to Ormel+2010
! - 5: Set the mass at the pebble isolation mass
integer, parameter :: starting_mass_mode_default = 0

! Remove the initial core mass from the planetesimal disk when starting a planet
logical, parameter :: removeMcorewhenstarting = .false.

! Delay past delay_iceline when the embryos are started when starting_mass_mode > 0.
double precision, parameter :: delay_embryos_default = 0.d0

! How to place the initial embryos. Values > 0 are "local" and assume uniform spacing in log of the distance. Possible values are:
! - 0: Use the values from donnees_MP
! - 1: randomly
! - 2: on a grid, with the spacing set by the core mass
! - 3: on a grid, with the spacing set by the isolation mass
! - 4: on a grid, evenly distributed across the whole domain
integer, parameter :: starting_location_mode_default = 0

! Minimum spacing between the embryos in units of Roche radius
double precision, parameter :: roche_sep = 10.

! Generate an error when an embryo cannot be placed in the disk
! Otherwise, the number of embryos can be smaller than the requested value.
logical, parameter :: stop_no_location = .true.

! Allow to start a planet closer to 4 Rhills from another planet
logical, parameter :: startplanetinsideotherplanetFZ = .false.

! Set non-zero initial eccentricity beween 1e-5 and 1e-3 and i=e/2
logical, parameter :: min_initial_ecc_and_ie2 = .true.


! Initial embryo mass to use when starting_mass_mode > 0.
! -------------------------------------------------------


! Fixed initial core density; only used if starting_mass_mode > 0 and coredensity_model is 0.
! LEGACY
double precision, parameter :: initial_core_density = 3.2d0

! Fixed initial mass when starting_mass_mode is 1.
double precision, parameter :: initial_core_mass_default = 1.d-2

! Minimum initial mass when starting_mass_mode is 2.
double precision, parameter :: initial_min_core_mass_default = 1.d-4

! Maximum initial mass when starting_mass_mode is 2.
double precision, parameter :: initial_max_core_mass_default = 1.d-2


! Range in which to put the embryos when starting_location_mode > 0.
! ------------------------------------------------------------------


! Minimum absolute starting location of the embryos
double precision, parameter :: Rmini_emb_default = 0.d0

! Minimum stating location of the embryos in terms of the inner boundary of the solids disc
double precision, parameter :: Rmini_emb_factor_default = 2.d0

! Maximum starting location of the embryos in AU
double precision, parameter :: Rmaxi_emb_default = 40.d0

! Scale the maximum starting location of the embryos with the stellar mass
logical, parameter :: scale_rmaxidisk = .false.

! How to account for the planetesimals isolation mass for deciding when to place the initial embryos. Possible values are:
! - 0: No effect of the isolation mass at all (Needed for twopop.)
! - 1: Only start embryos where some mass is present, even if not enough
! - 2: Only start embryos where the isolation mass is at least the starting mass
! If removeMcorewhenstarting is .true., mass will not be removed for planets with a too low isolation mass.
integer, parameter :: astart_miso_mode_default = 1

! Start only when the planet is inside the cutoff radius of the planetesimals disc.
! If .false. but removeMcorewhenstarting is .true., mass will not be removed for planets outside of the cutoff
logical, parameter :: useCutoffAstart = .true.

! How to account for the iceline to determine the initial location of the embryos. Possible values are:
! - 0: do not use the ice line at all
! - 1: between aice and Rmaxidisk_initial
! - 2: between aice and aice + Range_iceline_emb_default * AU
integer, parameter :: astart_iceline_mode_default = 0

! Maximum starting location beyond the ice line in AU when astart_iceline_mode is 2
double precision, parameter :: Range_iceline_emb_default = 3.d0


! starting of embryo depending on disk conditions
! -----------------------------------------------


! Whether and how to start new embryos on the fly. Possible values are:
! - 0: Disabled. No embryos are started during the simulation.
! - 1: Create embryos at the bumps of planetesimals surface density; requires drift of planetesimals.
! - 2: Use SAPEC (Statistical Approach For Planetary Embryo Formation); requires twopop
! - 3: Use the direct planetesimal collapse
integer, parameter :: new_planets_mode_default = 0

! Minimum orbital seperation between embryos in Hill radii for SAPEC
double precision, parameter :: orbital_sep_default = 25.d0

! Inner edge of embryo formation in AU for SAPEC
double precision, parameter :: inner_cutoff_default = 0.1d0

! Outer edge of embryo formation in AU for SAPEC
double precision, parameter :: outer_cutoff_default = 1000.

! Radius of largest planetesimal in cm for the calculation of M_prot. Can be set independently from the planetesimal size here
double precision, parameter :: largest_planetesimal_radius_default = 3e7 ! 1e7 cm is 100 km

! Model for direct planetesimal collapse. Possible values are:
! - 0: Tommy 2022
! - 1: Jiang 2022
! - 2: Hubert
integer, parameter :: Planetesimal_imf_model_default = 0

! In the direct planetesimal collapse model, number of gas scale heights considered to check for embryo existence
double precision, parameter :: rad_gas_scale_factor_default = 5d0

! Whether to use the transition from oligarchic to runaway from Ormel+ 2010 instead of initial_core_mass for the initial embryo mass when using SAPEC
! PHYSICS
logical, parameter :: use_Ormel_runaway_oligarchic_transition_mass = .false.

! Whether to include pebble accretion onto the hypothetical growing protoplanets (can make a difference)
! PHYSICS
logical, parameter :: include_pebble_acc_Mprot = .true.

! Whether to use a simple formula for planetsimal accretion (based on Safronov) for the growth of hypothetical protoplanets
! If set to false uses the nominal planetesimal accretion model (see parameters oligarchic, newei, etc) with local quantities
! Capture radius enhancement is never used
! PHYSICS
logical, parameter :: Safronov_plts_acc_Mprot = .false.


! TIME STEP CALCULATION
! =====================


! Maximum core mass relative increase allowed during one time step
double precision, parameter :: fact_core = 0.01

! Maximum envelope mass relative increase allowed during one time step
! Default is verly large so criterion is disabled; otherwise it leads to numerical instability.
double precision, parameter :: fact_gas = 100000.

! Minimum time step in years
double precision, parameter :: dt_min_default = 1.

! Maximum time step for structure calculation when the gas disk is still present, in years
double precision, parameter :: dt_max_disk_default = 1.d3

! Maximum time step for structure calculation after the dispersal of the gas disk, but before time_switchp2c, in years
double precision, parameter :: dt_max_post_default = 1.d5

! Maximum time step for structure calculation after time_switchp2c, in years
double precision, parameter :: dt_max_evo_default = 1.d8

! Maximum time step when no planet is present, in years
double precision, parameter :: dt_no_pl_default = 1.d3

! Maximum number of timesteps
integer, parameter :: iteration_temp_max = 1000000

! Whether each planet has its own time step for its accretion and structure calculation.
! If false, all structures are calculated at each step.
logical, parameter :: individual_time_step_default = .false.

! When either individual time stepping is enabled or no planets are present, also limit the outer step with the time step of the gas disk.
! Provided that the gas disk time step is at least dt_min, no substepping in the gas disk occurs.
logical, parameter :: include_disk_step_default = .false.

! Method to compute the maximum and effective gas accretion rate when in the individual time step mode:
! - 1: Only the maximum gas accretion at the moment of the structure calculation is taken into account
! - 2: The available gas mass is accounted for at each sub step, but the effective accretion is performed only when computing the structure
! - 3: same as 2, but in the detached phase, the gas is accreted and removed at each sub step.
integer, parameter :: individual_gas_accretion_mode = 3

! Maximum times for different substeps, in years. In individual time step mode, this is the maximum outer step. Otherwise, this is the maximum N-body step.
double precision, parameter :: dt_substep_default = 2D2


! PLANETE -> COMPLETO SWITCH AND END CONDITIONS
! =============================================


! After which phase the model will end. Possible values:
! - 0: Only when the end time has elapsed
! - 1: At the dispersal of the gas disk
! - 2: At the end of the transition after the dispersal of the disk
integer, parameter :: end_mode_default = 0

! starts COMPLETO evolution code after disk removal; useless when end_mode/end_mode_default is 1 or 2
logical, parameter :: use_completo_default = .true.

! minimum time in years when to switch from planete to completo, stopping the N-body;
! another condition for the switch is that time is greater than gas disklifetime + 10 * time_remove_disk
double precision, parameter :: time_switch_p2c_default = 2.d7

! end time of the simulation in years (both with and without completo)
double precision, parameter :: time_end_default = 1.d10


! OPACITY
! =======


! For the planet
! --------------


! Use the new method to compute opacities in the envelope structure
! - .false.: Bell & Lin (1994)
! - .true.: Maximum of Bell & Lin (1994), with possible grain opacity reduction factor and grain-free opacity from Freedman et al. (2014).
! LEGACY
logical, parameter :: newopacity = .true.

! Allow for grain opacity reduction in the envelope when in the new opacity mode.
! If .false., full ISM grain opacities are uncondtionally used and f_opacity_default is disregarded (equivalent to be set to unity).
! PHYSICS
logical, parameter :: redopagrains = .true.

! In the new opacity mode, grain opacity reduction factor, following Mordasini (2014)
! PHYSICS
double precision, parameter :: f_opacity_default = 0.003

! Whether to scale grain opacities (Bell & Lin 1994) with envelope metallicity. Only when envelope_enrichment or envelope_enrichment_gas are .true..
! The results of Mordasini 2014 indicate that more grains do not necessarily increase the opacity (as faster coagulation - at least for perfect sticking)	      
! PHYSICS
logical, parameter :: scale_grain_opacities = .false.

! Whether to scale gas opacities (Freedman et al. 2014) with envelope metallicity. Only when envelope_enrichment or envelope_enrichment_gas are .true..
! Other the value of metallicityKappa below is used.
! PHYSICS
logical, parameter :: scale_gas_opacities = .true.


! For the disk
! ------------

! Model for planck and rosseland mean opacities
! - 1: Rosseland opacities from Bell & Lin 1994 & Freedman+2014, tau_planck=2.4*tau_rosseland
! - 2: Rosseland and Planck opacities from Marleau+2017,2019. (Malygin+2014, Semenov+2003)
! PHYSICS
integer, parameter :: opacity_version = 1

! Use the new method to compute opacities in the disk; same meaning as "newopacity".
! LEGACY
logical, parameter :: newopacity_disk = .true.

! Allow for grain opacity reduction in the disk when in the new opacity mode; same meaning as "redopagrains".
! PHYSICS
logical, parameter :: redopagrains_disk = .false.

! In the new opacity mode, which grain-free opacity to use.
! - .false.: According to Freedman et al. ApJS 174, 504 (2008). Do not use.
! - .true.: According to Freedman et al. ApJS 214, 25 (2014), located in COMPLETO.
! LEGACY
logical, parameter :: opafreedman2013_disk = .true.

! Grain opacity reduction factor in the disk in the new opacity mode with grain opacity reduction (both newopacity_disk and redopagrains_disk enabled).
! If using the old vertical structure tables and this parameter is not set 1.0, there is an inconsistency because when tabulating the vertical disk structure full grain opacity was assumed.
! Unused when reduce_disk_opacity_fpg is enabled.
! PHYSICS
double precision, parameter :: f_opacity_disk = 1D0

! Split solids into planetesimals and dust. It assumes no pebbles, but directly planetesimals (reduction_fpg) and dust (1-reduction_fpg; only used for opacity).
! This can be used for comparison to codes that split dust in pebbles and dust (Natacha).
! Incompatible with twopop.
! If newopacity_disk and redopagrains_disk are true, the following is used instead of f_opacity_disk: fpg * (1 - reduction_fpg) / 0.01.
! The dust-to-gas is multiplied by reduction_fpg, if this is enabled and independently of redopagrains_disk.
! PHYSICS
logical, parameter :: reduce_disk_opacity_fpg = .false.

! When reduce_disk_opacity_fpg is enabled, the mass fraction of solids that is in planetesimals (the rest is in dust contributing only to the opacity).
! PHYSICS
double precision, parameter :: reduction_fpg = 1.0

! For Freedman et al. (2014) opacity, this is the [M/H] of the gas (both for disk and planets).
! PHYSICS
double precision, parameter :: metallicityKappa = 0D0


! Ormel model
! -----------


! EXPERIMENTAL
logical, parameter :: opac_ormel = .false.
integer, parameter :: Ndata_mdep = 4
double precision, parameter :: rho_int_grains = 3.
double precision, parameter :: size_grains_ISM = 1.e-4
double precision, parameter :: Zgas_disk = 1.e-2


! DUMP FILE TO RESTART SIMULATION
! ===============================


! NOTE: the dump file is the mechanism to restart a simulation after it aborted (e.g. following a crash of the host machine). The following settings only affect if and when such a dump file (not any physics or numerics of the model).

! Default time interval in seconds between the writing of two dump files; zero to disable.
integer(8), parameter :: dump_every_default = 216000

! Only write dumps between 00:00 and 08:00 with a random offset, for usage on shared cluster with limited storage performance.
logical, parameter :: dump_cluster_default = .true.

! In cluster mode, default interval after which a dump write is forced, even when outside of the normal window. The default is one week.
integer(8), parameter :: dump_cluster_force_every_default = 604800

! Do not write dump when N-body is not used; either when a single planet is modelled or N-body has been explicitely deactivated.
! The code is sufficiently fast in this mode to not require a dump file, which otherwise causes a lot of I/O on the storage for synchronisation.
logical, parameter :: no_dump_no_nbody_default = .true.

! Write a dump when the simulation finishes
! Only in the case where completo is not used. A dump is uncondtionally written before switching to completo
logical, parameter :: dump_end_default = .false.

!to use pebbles only, set:
!integer, parameter :: pebble_accretion_mode_default > 0
!integer, parameter :: imethod_default = 0
!logical, parameter :: track_composition = .false.
!logical, parameter :: planetesimal_dyn_state_default = .false.
!logical, parameter :: twopop_default = .true.
!logical, parameter :: individual_time_step_default = .true.
!logical, parameter :: include_disk_step_default = .true.

!to have frequent dumps from which to restart during code developement, set:
!integer(8), parameter :: dump_every_default = 10  !for a dump every 10 sec
!logical, parameter :: dump_cluster_default = .false.
!integer(8), parameter :: dump_cluster_force_every_default = 10
!logical, parameter :: no_dump_no_nbody_default = .false.

!To compare to Pollack et al. 1996, set:
!logical, parameter :: includeLradio = .false.
!logical, parameter :: track_composition = .false.
!logical, parameter :: eioutofequilibrium = .false.
!logical, parameter :: newei = .false.
!logical, parameter :: give_e0 = .true.
!logical, parameter :: oligarchic = .false.
!logical, parameter :: FZ = .false.
!logical, parameter :: redopagrains = .false.
!In input file:
!rout_mode  0
!include_l_in_cl  false
!fixed_Tneb  150.
!fixed_RHOneb  5.d-11
!coredensity_model  0
!capture_radius_mode  3

!To have default (weak wind + constant torque) disk winds, set in input file (no changes in parameter.h necessary):
!alpha  5.3d-5 	viscous alpha
!dw_v 2			(1=strong wind, 2=weak wind)
!dw_torque_v 1 	(1=const. torque, 2=Sigma-dep. torque)
!If using Sigma-dep. torque, need to set also alpha_phi_z_0 3d-5 
