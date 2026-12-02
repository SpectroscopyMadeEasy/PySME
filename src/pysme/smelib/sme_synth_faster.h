#ifndef SME_DLL
#ifdef BUILDING_SME_WIN_DLL
#define SME_DLL __declspec(dllexport)
#else
#define SME_DLL
#endif
#endif

// The SME library version (and compilation date)
#ifndef VERSION
#define VERSION "6.13, June 2025"
#endif

/* Datafile locations */
// DATA_DIR is defined in platform.h

// #define DATAFILE_FE "Fe1_Bautista2017.dat.INTEL"
#define DATAFILE_FE "Fe1_Zatsarinny2019.dat.INTEL"
#define DATAFILE_NH "NH_Stancil2018.dat.INTEL"
#define DATAFILE_STEHLE "stehle_long.dat.INTEL"
#define DATAFILE_BPO "bpo_self.grid.INTEL"
#define DATAFILE_VCS "vcsbalmer.dat"

#ifndef IDL_DEFINE
#define IDL_DEFINE
// Define IDL String
typedef int IDL_STRING_SLEN_T;
#define IDL_STRING_MAX_SLEN 2147483647

typedef struct
{                         /* Define string descriptor */
  IDL_STRING_SLEN_T slen; /* Length of string, 0 for null */
  short stype;            /* type of string, static or dynamic */
  char *s;                /* Addr of string */
} IDL_STRING;
#endif
// define global parameter access
extern "C" int SME_DLL GetNLINES(void);
extern "C" short SME_DLL GetNRHOX(void);
extern "C" char *SME_DLL GetSPNAME(void);

// define the external methods
extern "C" const char *SME_DLL SMELibraryVersion(int n, void *arg[]); /* Return SME library version */
extern "C" const char *SME_DLL GetDataFiles(int n, void *arg[]);      /* Return the required data files */
extern "C" const char *SME_DLL GetLibraryPath(int n, void *arg[]);    /* Return the current data file directory */
extern "C" const char *SME_DLL SetLibraryPath(int n, void *arg[]);    /* Set the data file directory */
extern "C" const char *SME_DLL InputWaveRange(int n, void *arg[]);    /* Read in Wavelength range */
extern "C" const char *SME_DLL SetVWscale(int n, void *arg[]);        /* Set van der Waals scaling factor */
extern "C" const char *SME_DLL SetH2broad(int n, void *arg[]);        /* Set flag for H2 molecule */
extern "C" const char *SME_DLL ClearH2broad(int n, void *arg[]);      /* Clear flag for H2 molecule */
extern "C" const char *SME_DLL SetHlinopWarningMode(int n, void *arg[]); /* Set HLINPROF->HLINOP warning mode */
extern "C" const char *SME_DLL GetHlinopWarnings(int n, void *arg[]);    /* Return and clear HLINOP fallback warning summary */
extern "C" const char *SME_DLL SetHydrogenProfileMode(int n, void *arg[]); /* Hydrogen line profiles: 1 convolved (default), 0 earlier */
extern "C" int SME_DLL GetHydrogenProfileMode();                          /* Current hydrogen line profile mode */
extern "C" const char *SME_DLL SetHydrogenOccupation(int n, void *arg[]); /* H level occupation probabilities: mode (0 off, 1 on), neutral scale */
extern "C" int SME_DLL GetHydrogenOccupationMode();                        /* Current occupation-probability mode */
extern "C" const char *SME_DLL SetWavelengthMedium(int n, void *arg[]);   /* Wavelength medium: "air" or "vac" */
extern "C" const char *SME_DLL SetHydrogenTB09(int n, void *arg[]);       /* Stehle -> TB09 blending of H10-H22: mode, DLO, DHI, table path */
extern "C" int SME_DLL GetHydrogenTB09Mode();
extern "C" const char *SME_DLL GetWavelengthMedium(int n, void *arg[]);   /* "air", "vac" or "unset" */
extern "C" const char *SME_DLL SetLineInfoMode(int n, void *arg[]);   /* Set handling mode for precomputed line info */
extern "C" const char *SME_DLL SetAdaptiveTransferGridMode(int n, void *arg[]); /* Select batched/legacy adaptive transfer */
extern "C" const char *SME_DLL SetContinuumScatteringSourceMode(int n, void *arg[]); /* 0=Planck, 1=continuum J, 2=line-inclusive J */
extern "C" int SME_DLL ScatteringFeautrierGreyTest(double epsilon, double tau_max, int ndepth, double *surface_j, double *surface_source);
extern "C" const char *SME_DLL SetContinuumOpacityGrid(int n, void *arg[]); /* Configure exact/adaptive continuum opacity */
extern "C" const char *SME_DLL GetContinuumOpacityGridStats(int n, void *arg[]); /* Return continuum-grid counters */
extern "C" const char *SME_DLL SetEosWarmStartMode(int n, void *arg[]); /* Scope exact EOS history reuse */
extern "C" const char *SME_DLL SelectStrongLinesByBins(int n, void *arg[]); /* Select lines by cumulative metric in wavelength bins */
extern "C" const char *SME_DLL InputLinePrecomputedInfo(int n, void *arg[]); /* Input precomputed line ranges/strong mask */
// int nlines, optional int ids[nlines], int nk, double scale[nk], B[nk], mass[nk].
// (0,0) counts clear. On success GetLineRange returns centers until re-prepared.
extern "C" const char *SME_DLL SetIsotopologues(int n, void *arg[]);
// Output pointers: int enabled, nlines, nk; uint64_t generation, FNV-1a checksum.
extern "C" const char *SME_DLL GetIsotopologueState(int n, void *arg[]);
// Test-only, read-only: int line, int layer (zero-based), double out[5].
// Multiplier, mass (u), DOPL, ABO mass (u), VBAR (m/s). Inactive ABO gives NaNs.
extern "C" const char *SME_DLL GetIsotopologueDiagnostic(int n, void *arg[]);
extern "C" const char *SME_DLL InputLineList(int n, void *arg[]);     /* Read in line list */
extern "C" const char *SME_DLL OutputLineList(int n, void *arg[]);    /* Return line list */
extern "C" const char *SME_DLL UpdateLineList(int n, void *arg[]);    /* Change line list parameters */
extern "C" const char *SME_DLL UpdateLineList32(int n, void *arg[]);  /* Same, 32-bit line indices */
extern "C" const char *SME_DLL InputModel(int n, void *arg[]);        /* Read in model atmosphere */
extern "C" const char *SME_DLL InputDepartureCoefficients(int n, void *arg[]);
extern "C" const char *SME_DLL GetDepartureCoefficients(int n, void *arg[]);   /* Get NLTE b's for specific line */
extern "C" const char *SME_DLL GetNLTEflags(int n, void *arg[]);               /* Get line list NLTE flags */
extern "C" const char *SME_DLL ResetDepartureCoefficients(int n, void *arg[]); /* Reset LTE */
extern "C" const char *SME_DLL InputAbund(int n, void *arg[]);                 /* Read in abundances */
extern "C" const char *SME_DLL Opacity(int n, void *arg[]);                    /* Calculate opacities */
extern "C" const char *SME_DLL GetOpacity(int n, void *arg[]);                 /* Returns specific cont. opacity */
extern "C" const char *SME_DLL GetContinuumOpacityComponents(int n, void *arg[]); /* Returns true absorption, scattering, and total continuum opacity */
extern "C" const char *SME_DLL GetContinuumScatteringSource(int n, void *arg[]); /* Returns PP continuum scattering mean intensity and source */
extern "C" const char *SME_DLL Ionization(int n, void *arg[]);                 /* Perfrom EOS calculations */
extern "C" const char *SME_DLL GetFraction(int n, void *arg[]);                /* Returns species fractions/densities */
extern "C" const char *SME_DLL GetDensity(int n, void *arg[]);                 /* Returns density in g/cm^3 */
extern "C" const char *SME_DLL GetNatom(int n, void *arg[]);                   /* Returns atomic number density */
extern "C" const char *SME_DLL GetNelec(int n, void *arg[]);                   /* Returns electron number density */
extern "C" const char *SME_DLL Transf(int n, void *arg[]);                     /* Computes spectral synthesis */
extern "C" const char *SME_DLL CentralDepth(int n, void *arg[]);               /* Computes line central depths */
extern "C" const char *SME_DLL ALMAXRange(int n, void *arg[]);                 /* Compute preselection ALMAX and range */
extern "C" const char *SME_DLL GetLineOpacity(int n, void *arg[]);             /* Returns specific line opacity */
extern "C" const char *SME_DLL GetLineRange(int n, void *arg[]);               /* Get validity range for every line */
extern "C" const char *SME_DLL Contribution_functions(int n, void *arg[]); /*Compute the contribution functions */
