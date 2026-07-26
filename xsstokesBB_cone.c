/* stokesBB_cone v1.0 - polarized reflection from an axially symmetric surface
 *      of an optically thick cone-shaped reflector illuminated by an
 *      (un)polarised blackbody,
 *
 *        - an example of a polarisation subroutine for XSPEC using tables 
 *          computed with torus_integrator.py code
 *
 *    References: Podgorny et al. (2024), Podgorny (2025), Podgorny et al. (2026)
 *
 * par1 ... kTBB - blackbody temperature of the incident radiation
 * par2 ... cos_incl - cosine of the observer inclination (1.-pole, 0.-disc),
 *                    with XSET you can recalculate to inclination in degrees
 * par3 ... Theta - cone half-opening angle in degrees
 * par4 ... rhorhoin - the skew in the units of rho_in of the inner walls of the
 *                    cone between 1 and 10
 * par5 ... xi0 - the ionization parameter at the inner-most ring of the cone
 *                in the equatorial plane
 *                     xi0 >= 10 - it uses the local reflection STOKESBB tables
 *                           for partial ionization
 *                      CAUTION: DO NOT USE xi0 < 10 UNTIL NEW RELEASE!!!
 *                     10 > xi0 > 0 - it assumes fully neutral reflection and uses
 *                           the fully neutral local reflection STOKESBB tables
 *                     xi0 < 0 - it assumes fully ionized reflection with
 *                           100% albedo and uses Chandrasekhar's diffuse
 *                           reflection prescription; in this case
 *                           the model is renormalized to X-ray luminosity between
 *                           10^(-1.1) and 10^(2.4) keV
 *                           via L_X = -xi0 * n_H0 * (rho_in)^2 where
 *                           n_H0 = 10^{15} cm^{-3} as for the table reprocessing,
 *                           rho_in is the distance between the torus and the center;
 *                           with XSET you can calculate L_{2-10 keV} luminosity
 *                           in erg/s and rho_in in pc, provided the norm value,
 *                           expected n_H0 value and D_Mpc distance
 *                           to the source (variables  "NORMVAL", "D_MPC"
 *                           in Mpc and "NH0"  in cm^{-3}), if additionally the central
 *                           object's mass is provided in XSET (variable "MASS"
 *                           in M_sun), then rho_in in r_g is calculated
 * par6 ... beta - the power-law index for the ionization parameter profile
 *                 across the surface with distance from the source; this
 *                 parameter is a proxy for density profile; keep it frozen
 *                 at 2 for a constant density across the surface; do not currently
 *                 interpolate in this parameter, use only -2, 2, 6 values and
 *                 do not switch between them within one XSPEC session to prevent
 *                 excessive memory allocation
 * par7 ... NpNr - a switch between
 *                    = 1 - reflection + primary
 *                    = 0 - reflection only
 * par8 ... pol_deg  - anisotropy and intrinsic polarisation degree of
 *                    primary radiation
 *                    >= 0 - polarisation degree of isotropic central emission
 *                    = -1 - a particular prescription for anisotropy and
 *                           polarisation of an electron-scattering disc
 *                           atmosphere (Chandrasekhar's), keep par8
 *                           frozen, then par9 (chi) is not used
 * par9 ... chi - intrinsic polarisation angle (in degrees, -90 < chi < 90)
 *		       of primary radiation, the orientation is degenarate by 
 *		       180 degrees
 * par10 ... pos_ang - orientation of the system (in degrees, -90 < pos_ang < 90),
 *                    the orientation is degenarate by 180 degrees
 * par11 ... zshift  - overall redshift
 * par12 ... Stokes  - what should be stored in photar() array, i.e. as output
 *                    = -1 - the output is defined according to the XFLT0001 
 *                           keyword of the SPECTRUM extension of the data file,
 *                           where "Stokes:0" means photon number density flux,
 *                           "Stokes:1" means Stokes parameter Q devided by 
 *                           energy and "Stokes:2" means Stokes parameter U 
 *                           devided by energy
 *                    =  0 - array of photon number density flux per bin
 *                          (array of Stokes parameter I devided by energy)
 *                           with the polarisation computations switched off
 *                          (unpolarised primary is assumed)
 *                    =  1 - array of photon number density flux per bin
 *                          (array of Stokes parameter I devided by energy),
 *                           with the polarisation computations switched on
 *                    =  2 - array of Stokes parameter Q devided by energy
 *                    =  3 - array of Stokes parameter U devided by energy
 *                    =  4 - array of Stokes parameter V devided by energy
 *                    =  5 - array of degree of polarization
 *                    =  6 - array of polarization angle psi=0.5*atan(U/Q)
 *                    =  7 - array of "Stokes" angle
 *                           beta=0.5*asin(V/sqrt(Q*Q+U*U+V*V))
 *                    =  8 - array of Stokes parameter Q devided by I
 *                    =  9 - array of Stokes parameter U devided by I
 *                    = 10 - array of Stokes parameter V devided by I
 * par13 ... norm - equal to (1e2*rho_in/D_Mpc)^2*(n_H0/1e15) where rho_in is
 *                  the physical distance between the center and the torus in pc,
 *                  D_Mpc is the distance to the source in Mpc, and n_H0 is the
 *                  expected density at the inner edge of the torus in cm^{-3};
 *                  with XSET you can obtain 2-10 keV luminosity in erg/s
 *                  for a given norm (re-enter the norm value as XSET variable
 *                  "NORMVAL") and D_Mpc in Mpc (variable "D_MPC"); and additionally
 *                  rho_in in pc for a given expected n_H0 in cm^{-3} (variable
 *                  "NH0") and rho_in in r_g, provided additionally the central
 *                  object's mass (variable "MASS" in M_sun)
 *
 ******************************************************************************/

#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>
#include <errno.h>

/*******************************************************************************
*******************************************************************************/
#ifdef OUTSIDE_XSPEC

#define IFL    1
#define NPARAM 12
#define NE     160
#define E_MIN  2.
#define E_MAX  80.


int main() {

int stokesBBxicone(const double *ear, int ne, const double *param, int ifl,
               double *photar, double *photer, const char* init);

double ear[NE+1], photar[NE], photer[NE], param[NPARAM];
char   initstr[0] = "";
int    ie;

param[ 0] = 0.5;        // kTBB
param[ 1] = 0.775;      // cos_incl
param[ 2] = 60.;        // trTheta
param[ 3] = 1.5;        // rho/rho_in
param[ 4] = 100.;        // xi0
param[ 5] = 2.;        // beta
param[ 6] = 0.;        // NpNr
param[ 7] = 0.;         // pol_deg
param[ 8] = 0.;         // chi
param[ 9] = 0.;         // pos_ang
param[ 10] = 0.;         // zshift
param[ 11] = 1.;         // STOKES

for(ie = 0; ie <= NE; ie++) {
//  ear[ie] = E_MIN + ie * (E_MAX-E_MIN) / NE;
  ear[ie] = E_MIN * pow(E_MAX / E_MIN, ((double) ie) / NE);
}

stokesBBxicone(ear, NE, param, IFL, photar, photer, initstr);
return(0);
}

#endif
/*******************************************************************************
*******************************************************************************/

#define REFSPECTRAneu1 "tables/stokesBB-n-iso-UNPOL-cone.fits" // isotropic fully neutral UNPOLARISED
#define REFSPECTRAneu2 "tables/stokesBB-n-iso-VRPOL-cone.fits" // isotropic fully neutral VERTICALLY POLARISED
#define REFSPECTRAneu3 "tables/stokesBB-n-iso-45DEG-cone.fits" // isotropic fully neutral DIAGONALLY POLARISED
#define REFSPECTRAneu4 "tables/stokesBB-n-edisc-cone.fits" // edisc fully neutral
#define REFSPECTRAion1 "tables/stokesBB-i-iso-UNPOL-cone.fits" // isotropic fully ionized UNPOLARISED
#define REFSPECTRAion2 "tables/stokesBB-i-iso-VRPOL-cone.fits" // isotropic fully ionized VERTICALLY POLARISED
#define REFSPECTRAion3 "tables/stokesBB-i-iso-45DEG-cone.fits" // isotropic fully ionized DIAGONALLY POLARISED
#define REFSPECTRAion4 "tables/stokesBB-i-edisc-cone.fits" // edisc fully ionized

#define PI   3.14159265358979
#define E0 0.079432823
#define EC 251.18864
#define ERG 6.241509e8
#define CLIGHT 29979245800.
#define MSUN 1.9891e33
#define GCONST 6.6743e-8
#define PCCM 3.08567758128e18
#define NPAR 6
#define NPARc 5
#define NPARni 7

extern int    xs_write(char* wrtstr, int idest);
extern float  DGFILT(int ifl, const char* key);
extern void   FPMSTR(const char* value1, const char* value2);
extern char*  FGMSTR(char* dname);
extern void   tabintxflt(float* ear, int ne, float* param, const int npar, 
                         const char* filenm, const char **xfltname, 
                         const float *xfltvalue, const int nxflt,
                         const char* tabtyp, float* photar, float* photer);

static int get_optional_xset_double(const char *name, double *value)
{
    char name_buf[128];
    char *pname;
    char *xset_string;
    char *ptr;
    char *endptr;

    if (name == NULL || value == NULL) {
        fprintf(stderr, "get_optional_xset_double: null input.\n");
        return -1;
    }

    snprintf(name_buf, sizeof(name_buf), "%s", name);
    pname = name_buf;

    xset_string = FGMSTR(pname);

    /*
     * Depending on XSPEC/version/wrapper behavior, an unset string may come
     * back as NULL or as an empty/blank string. Treat both as "not set".
     */
    if (xset_string == NULL) {
        return 0;
    }

    ptr = xset_string;
    while (*ptr != '\0' && isspace((unsigned char)*ptr)) {
        ptr++;
    }

    if (*ptr == '\0') {
        return 0;
    }

    errno = 0;
    *value = strtod(ptr, &endptr);

    while (*endptr != '\0' && isspace((unsigned char)*endptr)) {
        endptr++;
    }

    if (endptr == ptr || *endptr != '\0' || errno == ERANGE || !isfinite(*value)) {
        fprintf(stderr,
                "Invalid XSPEC xset variable %s = '%s'. Please set a numeric value or leave it unset.\n",
                name, xset_string);
        return -1;
    }

    return 1;
}


/* -------------------------------------------------------------------------
 * Blackbody integration helpers.
 *
 * The integration is done in the dimensionless variable y = E/kT:
 *   integral E^p/(exp(E/kT)-1) dE = kT^(p+1) integral y^p/(exp(y)-1) dy.
 *
 * For y >= BB_TAIL_SWITCH the Wien approximation is used analytically:
 *   1/(exp(y)-1) = exp(-y)/(1-exp(-y)) ~= exp(-y).
 * At y=50 the neglected relative term is < exp(-50) ~= 1.9e-22,
 * far below double precision.  This avoids numerical quadrature failures in
 * extremely weak high-energy tails.
 * ------------------------------------------------------------------------- */
#define BB_EXP_THRESHOLD 700.0
#define BB_TAIL_SWITCH    50.0
#define BB_MAX_Y_STEP      1.0
#define BB_REL_TOL       1.0e-9
#define BB_ABS_TOL       1.0e-14
#define BB_MAX_DEPTH     28

static double safe_integrand1(double x, double kT)
{
    double arg, x2, x3;

    if (x <= 0.0) return 0.0;
    if (kT <= 0.0 || !isfinite(x) || !isfinite(kT)) return 0.0;

    arg = x / kT;
    x2 = x * x;
    x3 = x2 * x;

    if (arg == 0.0) return 0.0;
    if (arg < BB_EXP_THRESHOLD) {
        return x3 / expm1(arg);
    }

    return x3 * exp(-arg);
}

static double safe_integrand2(double x, double kT)
{
    double arg, x2;

    if (x <= 0.0) return 0.0;
    if (kT <= 0.0 || !isfinite(x) || !isfinite(kT)) return 0.0;

    arg = x / kT;
    x2 = x * x;

    if (arg == 0.0) return 0.0;
    if (arg < BB_EXP_THRESHOLD) {
        return x2 / expm1(arg);
    }

    return x2 * exp(-arg);
}

static double bb_dimless_integrand(double y, int power)
{
    double y2;

    if (y <= 0.0) return 0.0;
    if (!isfinite(y)) return 0.0;

    y2 = y * y;

    if (y < BB_EXP_THRESHOLD) {
        if (power == 2) {
            return y2 / expm1(y);
        }
        return y2 * y / expm1(y);
    }

    if (power == 2) {
        return y2 * exp(-y);
    }
    return y2 * y * exp(-y);
}

static double bb_wien_tail_integral(int power, double a, double b)
{
    double ea, eb, pa, pb;

    if (b <= a) return 0.0;
    if (a < 0.0 || !isfinite(a)) return 0.0;

    ea = exp(-a);
    eb = isfinite(b) ? exp(-b) : 0.0;

    if (power == 2) {
        pa = a * a + 2.0 * a + 2.0;
        pb = isfinite(b) ? (b * b + 2.0 * b + 2.0) : 0.0;
    } else {
        pa = ((a + 3.0) * a + 6.0) * a + 6.0;
        pb = isfinite(b) ? (((b + 3.0) * b + 6.0) * b + 6.0) : 0.0;
    }

    return pa * ea - pb * eb;
}

static double bb_simpson(double a, double b, double fa, double fm, double fb)
{
    return (b - a) * (fa + 4.0 * fm + fb) / 6.0;
}

static double bb_adaptive_simpson(int power,
                                  double a, double b,
                                  double fa, double fm, double fb,
                                  double whole, double eps, int depth)
{
    double m, lm, rm;
    double flm, frm;
    double left, right, delta;

    m  = 0.5 * (a + b);
    lm = 0.5 * (a + m);
    rm = 0.5 * (m + b);

    if (lm <= a || rm >= b) return whole;

    flm = bb_dimless_integrand(lm, power);
    frm = bb_dimless_integrand(rm, power);

    left  = bb_simpson(a, m, fa, flm, fm);
    right = bb_simpson(m, b, fm, frm, fb);
    delta = left + right - whole;

    if (depth <= 0 || fabs(delta) <= 15.0 * eps) {
        return left + right + delta / 15.0;
    }

    return bb_adaptive_simpson(power, a, m, fa, flm, fm,
                               left, 0.5 * eps, depth - 1) +
           bb_adaptive_simpson(power, m, b, fm, frm, fb,
                               right, 0.5 * eps, depth - 1);
}

static double bb_integral_dimless(int power, double ya, double yb)
{
    double total, a, b, numeric_yb;

    if (yb <= ya) return 0.0;
    if (yb <= 0.0) return 0.0;
    if (ya < 0.0) ya = 0.0;
    if (!isfinite(ya)) return 0.0;

    if (ya >= BB_TAIL_SWITCH) {
        return bb_wien_tail_integral(power, ya, yb);
    }

    numeric_yb = yb;
    if (!isfinite(numeric_yb) || numeric_yb > BB_TAIL_SWITCH) {
        numeric_yb = BB_TAIL_SWITCH;
    }

    total = 0.0;
    a = ya;

    while (a < numeric_yb) {
        double fa, fm, fb, m, whole, eps;

        b = a + BB_MAX_Y_STEP;
        if (b > numeric_yb) b = numeric_yb;

        m = 0.5 * (a + b);
        fa = bb_dimless_integrand(a, power);
        fm = bb_dimless_integrand(m, power);
        fb = bb_dimless_integrand(b, power);
        whole = bb_simpson(a, b, fa, fm, fb);
        eps = fmax(BB_ABS_TOL, BB_REL_TOL * fabs(whole));

        total += bb_adaptive_simpson(power, a, b, fa, fm, fb,
                                     whole, eps, BB_MAX_DEPTH);
        a = b;
    }

    if (yb > BB_TAIL_SWITCH || !isfinite(yb)) {
        total += bb_wien_tail_integral(power, BB_TAIL_SWITCH, yb);
    }

    return total;
}

static double bb_integral_power(int power, double Emin, double Emax, double kT)
{
    double y_min, y_max;

    if (Emax <= Emin) return 0.0;
    if (Emax <= 0.0) return 0.0;
    if (Emin < 0.0) Emin = 0.0;
    if (kT <= 0.0 || !isfinite(kT)) return 0.0;

    y_min = Emin / kT;
    y_max = Emax / kT;

    return pow(kT, (double) power + 1.0) *
           bb_integral_dimless(power, y_min, y_max);
}

static double bb_integral1(double Emin, double Emax, double kT)
{
    return bb_integral_power(3, Emin, Emax, kT);
}

static double bb_integral2(double Emin, double Emax, double kT)
{
    return bb_integral_power(2, Emin, Emax, kT);
}

int stokesBBxicone(const double *ear, int ne, const double *param, int ifl,
            double *photar, double *photer, const char* init) {


FILE   *fw;
//static int first = 1;
int status = 0;
static char   xsdir[255]="";
static char   pname[128]="XSDIR", pinc_degrees[128] = "inc_degrees";
static char   pRefl[128] = "RF", prho_in_out[128] = "rho_in_pc", prho_in_out_r_g[128] = "rho_in_r_g", pL_out[128] = "L";
static char refspectra[8][255];

// - if set try XSDIR directory, otherwise look in the working directory
// Initialize refspectra elements and visibility file path
{
    char *xsdir_tmp = FGMSTR(pname);

    if (xsdir_tmp == NULL) {
        xsdir[0] = '\0';
    } else {
        snprintf(xsdir, sizeof(xsdir), "%s", xsdir_tmp);
    }
}
//sprintf(xsdir, "%s", FGMSTR(pname));
if (strlen(xsdir) == 0) {
    strcpy(refspectra[0], REFSPECTRAneu1);
    strcpy(refspectra[1], REFSPECTRAneu2);
    strcpy(refspectra[2], REFSPECTRAneu3);
    strcpy(refspectra[3], REFSPECTRAneu4);
    strcpy(refspectra[4], REFSPECTRAion1);
    strcpy(refspectra[5], REFSPECTRAion2);
    strcpy(refspectra[6], REFSPECTRAion3);
    strcpy(refspectra[7], REFSPECTRAion4);
} else {
    if (xsdir[strlen(xsdir) - 1] == '/') {
        sprintf(refspectra[0], "%s%s", xsdir, REFSPECTRAneu1);
        sprintf(refspectra[1], "%s%s", xsdir, REFSPECTRAneu2);
        sprintf(refspectra[2], "%s%s", xsdir, REFSPECTRAneu3);
        sprintf(refspectra[3], "%s%s", xsdir, REFSPECTRAneu4);
        sprintf(refspectra[4], "%s%s", xsdir, REFSPECTRAion1);
        sprintf(refspectra[5], "%s%s", xsdir, REFSPECTRAion2);
        sprintf(refspectra[6], "%s%s", xsdir, REFSPECTRAion3);
        sprintf(refspectra[7], "%s%s", xsdir, REFSPECTRAion4);
    } else {
        sprintf(refspectra[0], "%s/%s", xsdir, REFSPECTRAneu1);
        sprintf(refspectra[1], "%s/%s", xsdir, REFSPECTRAneu2);
        sprintf(refspectra[2], "%s/%s", xsdir, REFSPECTRAneu3);
        sprintf(refspectra[3], "%s/%s", xsdir, REFSPECTRAneu4);
        sprintf(refspectra[4], "%s/%s", xsdir, REFSPECTRAion1);
        sprintf(refspectra[5], "%s/%s", xsdir, REFSPECTRAion2);
        sprintf(refspectra[6], "%s/%s", xsdir, REFSPECTRAion3);
        sprintf(refspectra[7], "%s/%s", xsdir, REFSPECTRAion4);
    }
}

int    i, j, ie, stokes;
double pol_deg, pos_ang, chi, p0, chi0;
const char*   xfltname = "Stokes";
float  xfltvalue;
float  Svector[3][ne];
float  Smatrix[9][ne];
float  fl_param[NPAR]={(float) param[0], (float) param[1], (float) param[2], (float) param[4], (float) param[3], (float) param[10]};
float  fl_paramni[NPARni]={(float) param[0], (float) param[1], (float) param[2], (float) param[5], (float) param[3], 1., (float) param[10]};
static char xi_files[4][3][255];
static const char *dummy_xfltname = "none";
static float dummy_xfltvalue = 0.0f;
const char*  tabtyp="add";
float  fl_ear[ne+1], fl_photer[ne];
double far[ne], qar[ne], uar[ne], var[ne], pd[ne], pa[ne], pa2[ne], 
       qar_final[ne], uar_final[ne], Dnorm, Dnormprim, refl_ratio, flux_refl, flux_prim;
double pamin, pamax, pa2min, pa2max, D, normval, L, L_X, mass, Emid;
double zzshift;
double norm_energy;
double photar1[ne];

FILE *file;
char *tok;
char *endptr;
int ntheta;
int nrho;
int it;
int ir;
int irho;
int found_theta;
int D_status;
int nH0_status;
int norm_status;
int M_status;
double r0;        /* assign this before using the interpolation block */
double r1;
double r2;
double wr;
double th1;
double th2;
double z1;
double z2;
double x0, x1, y1, x2, y2;
int count = 0;
double xival, betaval, rhoval, redshift, NpNr, Eh, El, kTBB, a0, rho_in, rho_in_cm, rho_in_pc, rho_in_r_g, n_H0, Theta, mue_tot;
char true_Theta_out[32], inc_degrees[32], Refl[32], rho_in_out[32], rho_in_out_r_g[32], L_out[32];

kTBB = (float) param[0];
mue_tot = (float) param[1];
Theta = (float) param[2];
rhoval = (float) param[3];
xival = (float) param[4];
betaval = (float) param[5];
NpNr = (float) param[6];
pol_deg = param[7];
chi = param[8]/180.*PI;
pos_ang = param[9]/180.*PI;
redshift = (float) param[10];
stokes = (int) param[11];

// Zero the output array up-front. The int return value of this routine is
// discarded by XSPEC's C-model wrapper, so on any early "return -1" path
// (invalid D_MPC/NORMVAL/NH0/MASS xset value, invalid redshift, ...) photar
// would otherwise retain stale flux from a previous call and the fit would
// silently proceed on garbage. Zeroing here makes any such failure show up as
// a visible (zero) model. On every successful path photar is fully overwritten
// below, so results are unchanged.
for (ie = 0; ie < ne; ie++) photar[ie] = 0.0;

if (strlen(xsdir) == 0) {
    snprintf(xi_files[0][0], sizeof(xi_files[0][0]),
             "tables/stokesBB-xi-iso-UNPOL-cone-beta2.fits");
    snprintf(xi_files[0][1], sizeof(xi_files[0][1]),
             "tables/stokesBB-xi-iso-UNPOL-cone-beta-2.fits");
    snprintf(xi_files[0][2], sizeof(xi_files[0][2]),
             "tables/stokesBB-xi-iso-UNPOL-cone-beta6.fits");
    snprintf(xi_files[1][0], sizeof(xi_files[1][0]),
             "tables/stokesBB-xi-iso-VRPOL-cone-beta2.fits");
    snprintf(xi_files[1][1], sizeof(xi_files[1][1]),
             "tables/stokesBB-xi-iso-VRPOL-cone-beta-2.fits");
    snprintf(xi_files[1][2], sizeof(xi_files[1][2]),
             "tables/stokesBB-xi-iso-VRPOL-cone-beta6.fits");
    snprintf(xi_files[2][0], sizeof(xi_files[2][0]),
             "tables/stokesBB-xi-iso-45DEG-cone-beta2.fits");
    snprintf(xi_files[2][1], sizeof(xi_files[2][1]),
             "tables/stokesBB-xi-iso-45DEG-cone-beta-2.fits");
    snprintf(xi_files[2][2], sizeof(xi_files[2][2]),
             "tables/stokesBB-xi-iso-45DEG-cone-beta6.fits");
    snprintf(xi_files[3][0], sizeof(xi_files[3][0]),
             "tables/stokesBB-xi-edisc-cone-beta2.fits");
    snprintf(xi_files[3][1], sizeof(xi_files[3][1]),
             "tables/stokesBB-xi-edisc-cone-beta-2.fits");
    snprintf(xi_files[3][2], sizeof(xi_files[3][2]),
             "tables/stokesBB-xi-edisc-cone-beta6.fits");
} else if (xsdir[strlen(xsdir) - 1] == '/') {
    snprintf(xi_files[0][0], sizeof(xi_files[0][0]),
             "%stables/stokesBB-xi-iso-UNPOL-cone-beta2.fits", xsdir);
    snprintf(xi_files[0][1], sizeof(xi_files[0][1]),
             "%stables/stokesBB-xi-iso-UNPOL-cone-beta-2.fits", xsdir);
    snprintf(xi_files[0][2], sizeof(xi_files[0][2]),
             "%stables/stokesBB-xi-iso-UNPOL-cone-beta6.fits", xsdir);
    snprintf(xi_files[1][0], sizeof(xi_files[1][0]),
             "%stables/stokesBB-xi-iso-VRPOL-cone-beta2.fits", xsdir);
    snprintf(xi_files[1][1], sizeof(xi_files[1][1]),
             "%stables/stokesBB-xi-iso-VRPOL-cone-beta-2.fits", xsdir);
    snprintf(xi_files[1][2], sizeof(xi_files[1][2]),
             "%stables/stokesBB-xi-iso-VRPOL-cone-beta6.fits", xsdir);
    snprintf(xi_files[2][0], sizeof(xi_files[2][0]),
             "%stables/stokesBB-xi-iso-45DEG-cone-beta2.fits", xsdir);
    snprintf(xi_files[2][1], sizeof(xi_files[2][1]),
             "%stables/stokesBB-xi-iso-45DEG-cone-beta-2.fits", xsdir);
    snprintf(xi_files[2][2], sizeof(xi_files[2][2]),
             "%stables/stokesBB-xi-iso-45DEG-cone-beta6.fits", xsdir);
    snprintf(xi_files[3][0], sizeof(xi_files[3][0]),
             "%stables/stokesBB-xi-edisc-cone-beta2.fits", xsdir);
    snprintf(xi_files[3][1], sizeof(xi_files[3][1]),
             "%stables/stokesBB-xi-edisc-cone-beta-2.fits", xsdir);
    snprintf(xi_files[3][2], sizeof(xi_files[3][2]),
             "%stables/stokesBB-xi-edisc-cone-beta6.fits", xsdir);
} else {
    snprintf(xi_files[0][0], sizeof(xi_files[0][0]),
             "%s/tables/stokesBB-xi-iso-UNPOL-cone-beta2.fits", xsdir);
    snprintf(xi_files[0][1], sizeof(xi_files[0][1]),
             "%s/tables/stokesBB-xi-iso-UNPOL-cone-beta-2.fits", xsdir);
    snprintf(xi_files[0][2], sizeof(xi_files[0][2]),
             "%s/tables/stokesBB-xi-iso-UNPOL-cone-beta6.fits", xsdir);
    snprintf(xi_files[1][0], sizeof(xi_files[1][0]),
             "%s/tables/stokesBB-xi-iso-VRPOL-cone-beta2.fits", xsdir);
    snprintf(xi_files[1][1], sizeof(xi_files[1][1]),
             "%s/tables/stokesBB-xi-iso-VRPOL-cone-beta-2.fits", xsdir);
    snprintf(xi_files[1][2], sizeof(xi_files[1][2]),
             "%s/tables/stokesBB-xi-iso-VRPOL-cone-beta6.fits", xsdir);
    snprintf(xi_files[2][0], sizeof(xi_files[2][0]),
             "%s/tables/stokesBB-xi-iso-45DEG-cone-beta2.fits", xsdir);
    snprintf(xi_files[2][1], sizeof(xi_files[2][1]),
             "%s/tables/stokesBB-xi-iso-45DEG-cone-beta-2.fits", xsdir);
    snprintf(xi_files[2][2], sizeof(xi_files[2][2]),
             "%s/tables/stokesBB-xi-iso-45DEG-cone-beta6.fits", xsdir);
    snprintf(xi_files[3][0], sizeof(xi_files[3][0]),
             "%s/tables/stokesBB-xi-edisc-cone-beta2.fits", xsdir);
    snprintf(xi_files[3][1], sizeof(xi_files[3][1]),
             "%s/tables/stokesBB-xi-edisc-cone-beta-2.fits", xsdir);
    snprintf(xi_files[3][2], sizeof(xi_files[3][2]),
             "%s/tables/stokesBB-xi-edisc-cone-beta6.fits", xsdir);
}

if(stokes == -1){
  xfltvalue = DGFILT(ifl, xfltname);
  if (xfltvalue == 0. || xfltvalue == 1. || xfltvalue == 2.){
    stokes = 1 + (int) xfltvalue;
  }
  else {
    xs_write("stBBcone: no or wrong information on data type (counts, q, u)", 5);
    xs_write("stBBcone: stokes = par8 = 0 (i.e. counts) will be used", 5);
    stokes=0;
  }
}

if (betaval != -2 && betaval != 2 && betaval != 6 && xival >= 10){
    xs_write("stBBcone: for partially ionized tables, other beta values than -2, 2, 6 currently cannot be used", 5);
    xs_write("stBBcone: beta = par6 = 2 (standard value) will be used", 5);
    betaval = 2;
}

if (xival == 0){
    xs_write("stBBcone: xi0 = 0 cannot be used", 5);
    xs_write("stBBcone: xi0 = par5 = 1 (standard value for cold reflection) will be used", 5);
    xival = 1.;
}

//Let's read and interpolate the FITS tables that we will need using internal
//XSPEC routine tabintxflt
//Note that we do not use errors here
for(ie = 0; ie <= ne; ie++) fl_ear[ie] = (float) ear[ie];
if(stokes){//we use polarised tables
//  if (first) {
// The status parameter must always be initialized.
    status = 0;
    if (xival >= 10){
        if (pol_deg == -1){
            if (betaval == -2){
                for (i = 0; i <= 2; i++){
                    xfltvalue = (float) i;
                    tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][1], &xfltname,
                                &xfltvalue, 1, tabtyp, Svector[i], fl_photer);
                }
            }else if (betaval == 2){
                for (i = 0; i <= 2; i++){
                    xfltvalue = (float) i;
                    tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][0], &xfltname,
                                &xfltvalue, 1, tabtyp, Svector[i], fl_photer);
                }
            }else{
                for (i = 0; i <= 2; i++){
                    xfltvalue = (float) i;
                    tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][2], &xfltname,
                                &xfltvalue, 1, tabtyp, Svector[i], fl_photer);
                }
            }
            for(ie = 0; ie < ne; ie++) {
                far[ie] = Svector[0][ie];
                qar[ie] = Svector[1][ie];
                uar[ie] = Svector[2][ie];
                var[ie] = 0.;
            }
        }else{
            if (betaval == -2){
            for (i = 0; i <= 2; i++)
                for (j = 0; j <= 2; j++){
                xfltvalue = (float) j;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[i][1], &xfltname,
                                &xfltvalue, 1, tabtyp, Smatrix[i*3+j], fl_photer);
                }
            }else if (betaval == 2){
                for (i = 0; i <= 2; i++)
                for (j = 0; j <= 2; j++){
                xfltvalue = (float) j;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[i][0], &xfltname,
                                &xfltvalue, 1, tabtyp, Smatrix[i*3+j], fl_photer);
                }
            }else{
                for (i = 0; i <= 2; i++)
                for (j = 0; j <= 2; j++){
                xfltvalue = (float) j;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[i][2], &xfltname,
                                &xfltvalue, 1, tabtyp, Smatrix[i*3+j], fl_photer);
                }
            }

            //Let's perform the transformation to initial primary polarisation degree and angle
            for(ie = 0; ie < ne; ie++) {
            for(j=0; j<=2; j++) Smatrix[j+3][ie] -= Smatrix[j][ie];
            for(j=0; j<=2; j++) Smatrix[j+6][ie] -= Smatrix[j][ie];

            far[ie] = Smatrix[0][ie] +
                                pol_deg * ( Smatrix[3][ie] * cos(2.*(chi)) +
                                            Smatrix[6][ie] * sin(2.*(chi)) );
            qar[ie] = Smatrix[1][ie] +
                                pol_deg * ( Smatrix[4][ie] * cos(2.*(chi))+
                                            Smatrix[7][ie] * sin(2.*(chi)) );
            uar[ie] = Smatrix[2][ie] +
                                pol_deg * ( Smatrix[5][ie] * cos(2.*(chi))+
                                            Smatrix[8][ie] * sin(2.*(chi)) );
            var[ie] = 0.;

            // far[ie] = ( 1. + pol_deg ) * Smatrix[0][ie] - pol_deg * Smatrix[3][ie];
            // qar[ie] = ( 1. + pol_deg ) * Smatrix[1][ie] - pol_deg * Smatrix[4][ie];
            // uar[ie] = ( 1. + pol_deg ) * Smatrix[2][ie] - pol_deg * Smatrix[5][ie];
            // var[ie] = 0.;
            }
        }
    }else if (xival >= 0. && xival < 10.){
        if (pol_deg == -1){
            for (i = 0; i <= 2; i++){
                    xfltvalue = (float) i;
                    tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[3], &xfltname,
                            &xfltvalue, 1, tabtyp, Svector[i], fl_photer);
            }
            for(ie = 0; ie < ne; ie++) {
                far[ie] = Svector[0][ie];
                qar[ie] = Svector[1][ie];
                uar[ie] = Svector[2][ie];
                var[ie] = 0.;
            }
        }else{
            for (i = 0; i <= 2; i++)
            for (j = 0; j <= 2; j++){
                xfltvalue = (float) j;
                tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[i], &xfltname,
                        &xfltvalue, 1, tabtyp, Smatrix[i*3+j], fl_photer);
                }

        //  first = 0;
        //  }


            //Let's perform the transformation to initial primary polarisation degree and angle
            for(ie = 0; ie < ne; ie++) {
            for(j=0; j<=2; j++) Smatrix[j+3][ie] -= Smatrix[j][ie];
            for(j=0; j<=2; j++) Smatrix[j+6][ie] -= Smatrix[j][ie];

            far[ie] = Smatrix[0][ie] +
                                pol_deg * ( Smatrix[3][ie] * cos(2.*(chi)) +
                                            Smatrix[6][ie] * sin(2.*(chi)) );
            qar[ie] = Smatrix[1][ie] +
                                pol_deg * ( Smatrix[4][ie] * cos(2.*(chi))+
                                            Smatrix[7][ie] * sin(2.*(chi)) );
            uar[ie] = Smatrix[2][ie] +
                                pol_deg * ( Smatrix[5][ie] * cos(2.*(chi))+
                                            Smatrix[8][ie] * sin(2.*(chi)) );
            var[ie] = 0.;

            // far[ie] = ( 1. + pol_deg ) * Smatrix[0][ie] - pol_deg * Smatrix[3][ie];
            // qar[ie] = ( 1. + pol_deg ) * Smatrix[1][ie] - pol_deg * Smatrix[4][ie];
            // uar[ie] = ( 1. + pol_deg ) * Smatrix[2][ie] - pol_deg * Smatrix[5][ie];
            // var[ie] = 0.;
            }
        }

    }else{
    if (pol_deg == -1){
            for (i = 0; i <= 2; i++){
                    xfltvalue = (float) i;
                    tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[4+3], &xfltname,
                            &xfltvalue, 1, tabtyp, Svector[i], fl_photer);
            }
            for(ie = 0; ie < ne; ie++) {
                far[ie] = Svector[0][ie];
                qar[ie] = Svector[1][ie];
                uar[ie] = Svector[2][ie];
                var[ie] = 0.;
            }
        }else{
            for (i = 0; i <= 2; i++)
            for (j = 0; j <= 2; j++){
                xfltvalue = (float) j;
                tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[4+i], &xfltname,
                        &xfltvalue, 1, tabtyp, Smatrix[i*3+j], fl_photer);
                }

        //  first = 0;
        //  }


            //Let's perform the transformation to initial primary polarisation degree and angle
            for(ie = 0; ie < ne; ie++) {
            for(j=0; j<=2; j++) Smatrix[j+3][ie] -= Smatrix[j][ie];
            for(j=0; j<=2; j++) Smatrix[j+6][ie] -= Smatrix[j][ie];

            far[ie] = Smatrix[0][ie] +
                                pol_deg * ( Smatrix[3][ie] * cos(2.*(chi)) +
                                            Smatrix[6][ie] * sin(2.*(chi)) );
            qar[ie] = Smatrix[1][ie] +
                                pol_deg * ( Smatrix[4][ie] * cos(2.*(chi))+
                                            Smatrix[7][ie] * sin(2.*(chi)) );
            uar[ie] = Smatrix[2][ie] +
                                pol_deg * ( Smatrix[5][ie] * cos(2.*(chi))+
                                            Smatrix[8][ie] * sin(2.*(chi)) );
            var[ie] = 0.;

            // far[ie] = ( 1. + pol_deg ) * Smatrix[0][ie] - pol_deg * Smatrix[3][ie];
            // qar[ie] = ( 1. + pol_deg ) * Smatrix[1][ie] - pol_deg * Smatrix[4][ie];
            // uar[ie] = ( 1. + pol_deg ) * Smatrix[2][ie] - pol_deg * Smatrix[5][ie];
            // var[ie] = 0.;
            }
        }
    }
}else{
  // The status parameter must always be initialized.
    status = 0;
    if (xival >= 10.){
        if (pol_deg == -1){
            if (betaval == -2){
                xfltvalue = 0.;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][1], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);
            }else if (betaval == 2){
                xfltvalue = 0.;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][0], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);
            }else{
                xfltvalue = 0.;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[3][2], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);
            }
            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }else{
            if (betaval == -2){
            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[0][1], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);

            }else if (betaval == 2){
            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[0][0], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);
            }else{
                xfltvalue = 0.;
                tabintxflt(fl_ear, ne, fl_param, NPAR, xi_files[0][2], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);
            }
            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }
    }else if (xival >= 0. && xival < 10.){
        if (pol_deg == -1){

            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[3], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);

            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }else{
            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[0], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);

            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }
    }else{
        if (pol_deg == -1){

            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[7], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);

            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }else{
            xfltvalue = 0.;
            tabintxflt(fl_ear, ne, fl_paramni, NPARni, refspectra[4], &xfltname, &xfltvalue,
                    1, tabtyp, Smatrix[0], fl_photer);

            for(ie = 0; ie < ne; ie++){
            far[ie] = Smatrix[0][ie];
            }
        }
    }
}

// let's transform trTheta back to true_theta

// The status parameter must always be initialized.
status = 0;
if (mue_tot > 1.) mue_tot = 1.;
if (mue_tot < -1.) mue_tot = -1.;
x0 = acos(mue_tot) / PI * 180.0;  // Interpolation point
sprintf(inc_degrees, "%12.6f", x0);
FPMSTR(pinc_degrees, inc_degrees);


// Let's calculate L_{2-10keV} and rho_in
rho_in = rho_in_cm = rho_in_pc = 0.;
D_status = get_optional_xset_double("D_MPC", &D);
norm_status = get_optional_xset_double("NORMVAL", &normval);

if (D_status < 0 || norm_status < 0) {
    return -1; /* D_MPC or NORMVAL was set but invalid */
}
if (D_status == 1 && norm_status == 1) {
    if (xival > 0.) {
        L_X = 1e15 * normval * D * D * xival * PCCM * PCCM / 1e4;
    } else {
        L_X = - 1e15 * normval * D * D * xival * PCCM * PCCM / 1e4;
    }
    norm_energy = bb_integral1(E0, EC, kTBB);
    if (norm_energy <= 0.0 || !isfinite(norm_energy)) {
        fprintf(stderr, "Invalid blackbody normalization integral for kTBB = %.12g.\n", kTBB);
        return -1;
    }
    L = L_X / norm_energy * bb_integral1(2.0, 10.0, kTBB);
    snprintf(L_out, sizeof(L_out), "%12.6e", L);
    FPMSTR(pL_out, L_out);

    nH0_status = get_optional_xset_double("NH0", &n_H0);
    if (nH0_status < 0) {
        return -1;  /* n_H0 was set but invalid */
    }
    if (nH0_status == 1) {
        if (xival > 0.) {
            rho_in_pc = sqrt(L_X / xival / n_H0 / PCCM / PCCM);
        } else {
            rho_in_pc = sqrt(- L_X / xival / n_H0 / PCCM / PCCM);
        }
        rho_in_cm = rho_in_pc * PCCM;
        snprintf(rho_in_out, sizeof(rho_in_out), "%12.6e", rho_in_pc);
        FPMSTR(prho_in_out, rho_in_out);

        M_status = get_optional_xset_double("MASS", &mass);
        if (M_status < 0) {
            return -1;  /* MASS was set but invalid */
        }
        if (M_status == 1) {
            rho_in_r_g = rho_in_cm * CLIGHT * CLIGHT / GCONST / mass / MSUN;
            snprintf(rho_in_out_r_g, sizeof(rho_in_out_r_g), "%12.6e", rho_in_r_g);
            FPMSTR(prho_in_out_r_g, rho_in_out_r_g);
        }else{
            FPMSTR(prho_in_out_r_g, "not set");
        }
    }else{
        FPMSTR(prho_in_out, "not set");
        FPMSTR(prho_in_out_r_g, "not set");
    }
}else{
    FPMSTR(prho_in_out, "not set");
    FPMSTR(prho_in_out_r_g, "not set");
    FPMSTR(pL_out, "not set");
}

// The reflection tables have to be multiplied by 10^29 for storage purposes,
// but the distance ratio (to be squared) is divided by 10^8: 29-2*8=13
Dnorm = 1e13;// * pow(distratio, 2.);
// For the primary we assume nH = 10^15 cm-3 in reflection tables
// and no storage factors, then 15-2*8 = -1
Dnormprim = 1e-1;// * pow(distratio, 2.);

// Let's normalize reflected spectra for a distant observer
// and convert to flux
if (xival >= 10.){
    for(ie = 0; ie < ne; ie++){
      // for partially ionized tables there is an extra storage factor of 10^(-20)
      far[ie] *= Dnorm * 1e20;
      if (stokes) {
        qar[ie] *= Dnorm * 1e20;
        uar[ie] *= Dnorm * 1e20;
        var[ie] *= Dnorm * 1e20;
      }
    }
}else if (xival >= 0. && xival < 10.){
    for(ie = 0; ie < ne; ie++){
      far[ie] *= Dnorm * xival;
      if (stokes) {
        qar[ie] *= Dnorm * xival;
        uar[ie] *= Dnorm * xival;
        var[ie] *= Dnorm * xival;
      }
    }
}else{
      for(ie = 0; ie < ne; ie++){
      far[ie] *= -Dnorm * xival / 5e4;
      if (stokes) {
        qar[ie] *= -Dnorm * xival / 5e4;
        uar[ie] *= -Dnorm * xival / 5e4;
        var[ie] *= -Dnorm * xival / 5e4;
      }
    }
}


// Let's add primary flux to the solution and redshift it
refl_ratio=-1.;
if ( Theta > x0 && NpNr != 0 ) {

  if (pol_deg == -1.){
      a0 = 2.0*mue_tot*(1.0+2.06*mue_tot)/(1.0+2.0*2.06/3.0);
  }else{
      a0 = 1.;
  }

  zzshift = 1.0 / (1.0 + redshift);

  if (zzshift <= 0.0) {
      fprintf(stderr, "Invalid redshift: z = %.12g gives 1/(1+z) <= 0.\n", redshift);
      return -1;
  }

  norm_energy = bb_integral1(E0, EC, kTBB);
  if (norm_energy <= 0.0 || !isfinite(norm_energy)) {
      fprintf(stderr, "Invalid blackbody normalization integral for kTBB = %.12g.\n", kTBB);
      return -1;
  }

  for (ie = 0; ie < ne; ie++) {
      El = fmax(ear[ie],     zzshift * E0);
      Eh = fmin(ear[ie + 1], zzshift * EC);

      if (Eh <= El) {
          photar1[ie] = 0.0;
      } else {
          /*
           * The bin limits are observed-frame limits.  Convert them back to
           * rest-frame energies for the blackbody shape, then multiply by
           * zzshift because dE_obs = zzshift * dE_rest.
           */
          photar1[ie] = zzshift *
                        bb_integral2(El / zzshift, Eh / zzshift, kTBB) /
                        norm_energy;
      }
  }

  for ( ie = 0; ie < ne; ie++ ){
    if (xival >= 0){
      photar1[ie] *= NpNr * Dnormprim * xival * ERG * a0 / 4. / PI;
    }else{
      photar1[ie] *= - NpNr * Dnormprim * xival * ERG * a0 / 4. / PI;
    }
  }

  flux_refl = flux_prim = 0.0;

  if (stokes) {
      if (pol_deg == -1.0) {
          p0 = 0.117 * (1.0 - mue_tot) / (1.0 + 3.582 * mue_tot);
          chi0 = PI/2.;
      } else {
          p0 = pol_deg;
          chi0 = chi;
      }
  }

  for (ie = 0; ie < ne; ie++) {
      Emid = 0.5 * (ear[ie] + ear[ie + 1]);

        if (photar1[ie] != 0.0) {
            flux_refl += far[ie] * Emid;
            flux_prim += photar1[ie] * Emid;
        }

      far[ie] += photar1[ie];

      if (stokes && photar1[ie] != 0.0) {
          qar[ie] += photar1[ie] * p0 * cos(2.0 * chi0);
          uar[ie] += photar1[ie] * p0 * sin(2.0 * chi0);
      }
  }

  if (flux_prim > 0.0) {
      refl_ratio = flux_refl / flux_prim;
  } else {
      refl_ratio = -1.0;
  }
}
snprintf(Refl, sizeof(Refl), "%e", refl_ratio);
FPMSTR(pRefl, Refl);




/******************************************************************************/
#ifdef OUTSIDE_XSPEC
// let's write the input parameters to a file
fw = fopen("parameters.txt", "w");
fprintf(fw, "kTBB        %12.6f\n", param[0]);
fprintf(fw, "cos_incl     %12.6f\n", param[1]);
fprintf(fw, "Theta         %12.6f\n", param[2]);
fprintf(fw, "rhorhoin   %12.6f\n", param[3]);
fprintf(fw, "xi0          %12.6f\n", param[4]);
fprintf(fw, "beta         %12.6f\n", param[5]);
fprintf(fw, "NpNr          %12.6f\n", param[6]);
fprintf(fw, "pol_deg        %12.6f\n", param[7]);
fprintf(fw, "chi         %12.6f\n", param[8]);
fprintf(fw, "pos_ang        %12.6f\n", param[9]);
fprintf(fw, "zshift      %12.6f\n", param[10]);
fprintf(fw, "Stokes      %12d\n", (int) param[11]);
fprintf(fw, "inc_degrees      %12.6f\n", x0);
fprintf(fw, "rho_in      %12.6f\n", rho_in_pc);
fprintf(fw, "rho_in_r_g      %12.6f\n", rho_in_r_g);
fprintf(fw, "n_H0      %12.6f\n", n_H0);
fprintf(fw, "refl_ratio      %12.6f\n", refl_ratio);
fclose(fw);
#endif
/******************************************************************************/

// interface with XSPEC
if (!stokes) for (ie = 0; ie < ne; ie++) photar[ie] = far[ie];
else {
//   let's change the orientation of the system 
  if(pos_ang != 0.)
    for( ie=0; ie<ne; ie++ ){
      qar_final[ie] = qar[ie] * cos(2*pos_ang) - uar[ie] * sin(2*pos_ang);
     uar_final[ie] = uar[ie] * cos(2*pos_ang) + qar[ie] * sin(2*pos_ang);
    }
   else
  for( ie=0; ie<ne; ie++ ){
      qar_final[ie] = qar[ie];
      uar_final[ie] = uar[ie];
    }
  pamin = 1e30;
  pamax = -1e30;
  pa2min = 1e30;
  pa2max = -1e30;
  for (ie = ne - 1; ie >= 0; ie--) {
    pd[ie] = sqrt(qar_final[ie] * qar_final[ie] + uar_final[ie] * uar_final[ie] 
                  + var[ie] * var[ie]) / (far[ie] + 1e-99);
    pa[ie] = 0.5 * atan2(uar_final[ie], qar_final[ie]) / PI * 180.;
    if (ie < (ne - 1)) {
      while ((pa[ie] - pa[ie + 1]) > 90.) pa[ie] -= 180.;
      while ((pa[ie + 1] - pa[ie]) > 90.) pa[ie] += 180.;
    }
    if (pa[ie] < pamin) pamin = pa[ie];
    if (pa[ie] > pamax) pamax = pa[ie];
    pa2[ie] = 0.5 * asin(var[ie] / sqrt(qar_final[ie] * qar_final[ie] 
                         + uar_final[ie] * uar_final[ie] + var[ie] * var[ie] 
                         + 1e-99)) / PI * 180.;
    if (ie < (ne - 1)) {
      while ((pa2[ie] - pa2[ie + 1]) > 90.) pa2[ie] -= 180.;
      while ((pa2[ie + 1] - pa2[ie]) > 90.) pa2[ie] += 180.;
    }
    if (pa2[ie] < pa2min) pa2min = pa2[ie];
    if (pa2[ie] > pa2max) pa2max = pa2[ie];
  }
  #ifdef OUTSIDE_XSPEC
  fw = fopen("stokes.dat", "w");
  #endif
  for (ie = 0; ie < ne; ie++) {
    if ((pamax + pamin) > 180.) pa[ie] -= 180.;
    if ((pamax + pamin) < -180.) pa[ie] += 180.;
    if ((pa2max + pa2min) > 180.) pa2[ie] -= 180.;
    if ((pa2max + pa2min) < -180.) pa2[ie] += 180.;
    #ifdef OUTSIDE_XSPEC
    fprintf(fw,
      "%E\t%E\t%E\t%E\t%E\t%E\t%E\t%E\n", 
      0.5 * (ear[ie] + ear[ie+1]), far[ie] / (ear[ie+1] - ear[ie]), 
      qar_final[ie] / (ear[ie+1] - ear[ie]), 
      uar_final[ie] / (ear[ie+1] - ear[ie]), 
      var[ie] / (ear[ie+1] - ear[ie]), pd[ie], pa[ie], pa2[ie]);
  #endif
//interface with XSPEC..........................................................
    if (stokes ==  1) photar[ie] = far[ie];
    if (stokes ==  2) photar[ie] = qar_final[ie];
    if (stokes ==  3) photar[ie] = uar_final[ie];
    if (stokes ==  4) photar[ie] = var[ie];
    if (stokes ==  5) photar[ie] = pd[ie] * (ear[ie + 1] - ear[ie]);
    if (stokes ==  6) photar[ie] = pa[ie] * (ear[ie + 1] - ear[ie]);
    if (stokes ==  7) photar[ie] = pa2[ie] * (ear[ie + 1] - ear[ie]);
    if (stokes ==  8) photar[ie] = qar_final[ie] / (far[ie]+1e-99) * (ear[ie + 1] - ear[ie]);
    if (stokes ==  9) photar[ie] = uar_final[ie] / (far[ie]+1e-99) * (ear[ie + 1] - ear[ie]);
    if (stokes == 10) photar[ie] = var[ie] / (far[ie]+1e-99) * (ear[ie + 1] - ear[ie]);
  }
  #ifdef OUTSIDE_XSPEC
  fclose(fw);
  #endif
}


return 0;
}
