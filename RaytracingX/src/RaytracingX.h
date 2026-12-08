#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <string.h>
#include "util_Table.h"
#include <math.h>

//ParticlesContainer thorn
#include "Photons.hxx"

#ifndef RAYTRACINGX
#define RAYTRACINGX

#ifndef MAX
#define MAX(X, Y) (((X) > (Y)) ? (X) : (Y))
#endif

#ifndef MIN
#define MIN(X, Y) (((X) < (Y)) ? (X) : (Y))
#endif

//debugging macros
#define DEBUG(X) fprintf(stderr, "%s\n", ("proc " + std::to_string(amrex::ParallelDescriptor::MyProc()) + ": " + X).c_str());             
#define ASSERT_FINITE(X) if (!std::isfinite(X)) { DEBUG(std::to_string(X) + " is not finite."); assert(std::isfinite(X)); }
#define ASSERT_FINITE1(X, Y) for (int ii = 0; ii < Y; ii++) { ASSERT_FINITE(X[ii]); }
#define ASSERT_FINITE2(X, Y, Z) for (int jj = 0; jj < Z; jj++) { for (int ii = 0; ii < Y; ii++) { ASSERT_FINITE(X[jj][ii]); } }

/** 
 * Macros to go from 4-metric symmetric tensor indices to linear indices
 * \anchor four_metric_macros
 */
#define G4_tt 0
#define G4_tx 1
#define G4_ty 2
#define G4_tz 3
#define G4_xx 4
#define G4_xy 5
#define G4_xz 6
#define G4_yy 7
#define G4_yz 8
#define G4_zz 9

/** 
 * Macros to go from 3-metric symmetric tensor indices to linear indices
 * \anchor three_metric_macros
 */
#define G3_xx 0
#define G3_xy 1
#define G3_xz 2
#define G3_yy 3
#define G3_yz 4
#define G3_zz 5
 
/**
 * Macros to make writing out lots of components of something not as annoying. For instance, if you
 * want to print a vector, you can do
 * 
 * fprintf(stderr, "vector  v=(%f, %f, %f)\n", UNPACKV(v));
 * 
 * or for a metric tensor,
 * 
 * fprintf(stderr, "tensor: %f, %f, %f\n        %f, %f, %f\n        %f, %f, %f\n", UNPACKM(gamma));
 */ 
#define UNPACKV(X) X[0], X[1], X[2] //converts "X" to "X[0], X[1], X[2]"
#define UNPACK4V(X) X[0], X[1], X[2], X[3]
#define UNPACK6V(X) X[0], X[1], X[2], X[3], X[4], X[5] 
#define UNPACK10V(X) X[0], X[1], X[2], X[3], X[4], X[5], X[6], X[7], X[8], X[9]
#define UNPACKM(X) X[G3_xx], X[G3_xy], X[G3_xz], \
                   X[G3_xy], X[G3_yy], X[G3_zz], \
                   X[G3_xz], X[G3_yz], X[G3_zz]
#define UNPACK4M(X) X[G4_tt], X[G4_tx], X[G4_ty], X[G4_tz], \
                    X[G4_tx], X[G4_xx], X[G4_xy], X[G4_xz], \
                    X[G4_ty], X[G4_xy], X[G4_yy], X[G4_yz], \
                    X[G4_tz], X[G4_xz], X[G4_yz], X[G4_zz]
#define UNPACK4M_COMP(A, B, G) A       , B[0]    , B[1]    , B[2]    , \
                               B[0]    , X[G4_xx], X[G4_xy], X[G4_xz], \
                               B[1]    , X[G4_xy], X[G4_yy], X[G4_yz], \
                               B[2]    , X[G4_xz], X[G4_yz], X[G4_zz]

/**
 * \brief Struct used to hold upper and lower bound information
 * 
 * Can either be accessed as an array or by each component for readability. Array stored as:
 * @li $x_{min}$ corresponds to arr[0]
 * @li $x_{max}$ corresponds to arr[1]
 * @li $y_{min}$ corresponds to arr[2]
 * @li $y_{max}$ corresponds to arr[3]
 * @li $z_{min}$ corresponds to arr[4]
 * @li $z_{max}$ corresponds to arr[5]
 */
struct PhotonBounds {
    private:
        CCTK_REAL arr[6];
    public:
        void set(const CCTK_REAL values[6]) { for (int i = 0; i < 6; ++i) { arr[i] = values[i]; } }
        void set_xmin(CCTK_REAL xmin) { arr[0] = xmin; }
        void set_xmax(CCTK_REAL xmax) { arr[1] = xmax; }
        void set_ymin(CCTK_REAL ymin) { arr[2] = ymin; }
        void set_ymax(CCTK_REAL ymax) { arr[3] = ymax; }
        void set_zmin(CCTK_REAL zmin) { arr[4] = zmin; }
        void set_zmax(CCTK_REAL zmax) { arr[5] = zmax; }
        const CCTK_REAL (&get() const)[6] { return arr; }
        CCTK_REAL get_xmin() const { return arr[0]; }
        CCTK_REAL get_xmax() const { return arr[1]; }
        CCTK_REAL get_ymin() const { return arr[2]; }
        CCTK_REAL get_ymax() const { return arr[3]; }
        CCTK_REAL get_zmin() const { return arr[4]; }
        CCTK_REAL get_zmax() const { return arr[5]; }
    };

namespace RaytracingX
{
    struct RaytracingPhotonsData : public GInX::PhotonsData
    {
        /**
         * \brief Struct describing information for particle data structure.
         *
         * This struct is used to extend the \ref BaseParticlesContainer particle data structure,
         * which itself extends the default AMReX particle data structure
         * to include information necessary for raytracing calculation and output/debugging purposes.
         * By default, AMReX particles only contain their position, their index into their own processor, 
         * and their processor number. Using this struct and by extending the \ref BaseParticlesContainer class
         * when creating the \ref RaytracingContainer class, additional real-value data fields are added to
         * the raytracing particle data structure, with the total number added being equal to
         * n_attributes. This struct also helps to convert the indices of the new data fields to descriptions of what
         * that data is.
         */

        enum
        {
            //evolution variables
            vx = 0,          /** Velocity with a lowered index in the x direction. */
            vy,              /** Velocity with a lowered index in the y direction. */
            vz,              /** Velocity with a lowered index in the z direction. */
            ln_E,            /** Natural logarithm of the photon's Energy. */
            tau,             /** Optical depth value. */

            //other variables used for debug and image generation purposes.
            pixel_number,    /** Number used to match particle to corresponding pixel in the image. Defined as a real since BaseParticleContainer does not have options for int parameters, unless defined at runtime, in which case they will not print with WriteAsciiFil */
            deletion_reason, /** Number used as debug information for why a particle was deleted. See struct DelReason for values. Also a real despite valid values being restricted to ints for some same reason as pixel number. */
            time,            /** Current time for the particle. Used to output time of particle deletion. */
            p_upt,           /** $p^t$ for the particle, used to determine if particle approaches sufficiently close to BH. */

            //store initial state values ($U$) and intermediate RK4 values ($k$) for use in RK4, needed because of the split RK4 implementation
            //translation from indices to their associated variable is given in struct Uidx.
            //later, $U$ and $k$ are defined to have an extra entry. This is for bookkeeping of deletion_reason during RK4 substeps only, and is not saved between iterations, hence why it is excluded here.
            U0, U1, U2, U3, U4, U5, U6, U7, /** if calculate_kerr_conserved=True */
            k0, k1, k2, k3, k4, k5, k6, k7, /** Only the most recent $k$ is stored, so between steps $k$=$k_4$. */

            n_attributes, /**< Total number of attributes*/
        };
    };

    /**
     * \brief Struct that converts indices for $U$ and $k$ in \ref compute_rhs() to descriptive names
    *
    */
    enum Uidx
    {
        x = 0,
        y,
        z,
        vx,
        vy,
        vz,
        lnE,
        tau,
        del_rsn
    };

    /**
     * \brief Replaces deletion error codes with descriptive names
    *
    * This struct is used to translate potential deletion reason names into corresponding error codes.
    */
    struct DelReason
    {
        //intended deletion

        //specified grid bounds
        static constexpr CCTK_REAL XHI = -1;
        static constexpr CCTK_REAL XLO = -2;
        static constexpr CCTK_REAL YHI = -3;
        static constexpr CCTK_REAL YLO = -4;
        static constexpr CCTK_REAL ZHI = -5;
        static constexpr CCTK_REAL ZLO = -6;
        //too close to horizon
        static constexpr CCTK_REAL HORIZON = -7;
        //tau>=1
        static constexpr CCTK_REAL PHOTOSPHERE = -8;
        //where banned regions start, -9 corresponding to banned region 0, -10 with 1, etc.
        static constexpr CCTK_REAL BANNED_REGION_OFFSET = -9;

        //errors

        //interpolation index outside grid bounds
        static constexpr CCTK_REAL FAILED_INTERP = -996;
        //currently unused
        static constexpr CCTK_REAL UNSTABLE = -997;
        //NaN or inf appearance in compute_rhs()
        static constexpr CCTK_REAL NONFINITE = -998;
        //currently unused
        static constexpr CCTK_REAL DEFAULT = -999;
    };
}

/**
 * \brief Struct that contains information about the metric interpolated at a point
 * 
 * This is a struct that contains metric information in an accessible format. Since it
 * contains more information than is neeeded, it should only be used for setup and 
 * 
 * The variables are stored in these names, with i, j being for 
 * each of x, y, and z, and mu, nu being for each of t, x, y, and z:
 * @li alpha = $\alpha$.
 * @li beta_i = $\beta^i$.
 * @li gamma_ij = $\gamma_{ij}$.
 * @li beta_li = $\beta_i$.
 * @li g_uumunu = $g^{\mu\nu}$.
 * These should only be read from, as changing them will change other stored values.
 * 
 * Other quantities can be found with the following methods:
 * @li g_tt() = $g_{tt}=-\alpha^2+\beta_k\beta^k$
 * @li inv_det_gamma() = $1/\det{\gamma}$
 * 
 * or by filling in an array passed to them:
 * @li \ref fillArrMetric() fills a passed-in array with $g_{\mu\nu}$.
 * @li \ref fillArrInvMetric() fills a passed-in array with $g^{\mu\nu}$.
 * @li \ref fillArrSpatialMetric() fills a passed-in array with $\gamma_{\mu\nu}$.
 * @li \ref fillArrInvSpatialMetric() fills a passed-in array with $\gamma_{\mu\nu}$.
 * 
 * There are also functions to convert them to strings for debugging purposes, meant
 * to be used as
 * 
 * fprintf(stderr, metric.to_string());
 * 
 * For the spatial metric, the following indices apply (see \ref three_metric_macros "3-Metric Macros"):
 * @li gamma[0] corresponds to g_xx.
 * @li gamma[1] corresponds to g_xy.
 * @li gamma[2] corresponds to g_xz.
 * @li gamma[3] corresponds to g_yy.
 * @li gamma[4] corresponds to g_yz.
 * @li gamma[5] corresponds to g_zz.
 * 
 * For the full 4-metric, the following indices apply (see \ref four_metric_macros "4-Metric Macros"):
 * @li g[0] corresponds to g_tt.
 * @li g[1] corresponds to g_tx.
 * @li g[2] corresponds to g_ty.
 * @li g[3] corresponds to g_tz.
 * @li g[4] corresponds to g_xx.
 * @li g[5] corresponds to g_xy.
 * @li g[6] corresponds to g_xz.
 * @li g[7] corresponds to g_yy.
 * @li g[8] corresponds to g_yz.
 * @li g[9] corresponds to g_zz.
 */
struct Metric {
    CCTK_REAL alpha;
    CCTK_REAL beta_x, beta_y, beta_z; //g_{tx}, g_{ty}, g_{tz}
    CCTK_REAL gamma_xx, gamma_xy, gamma_xz, gamma_yy, gamma_yz, gamma_zz; //g_{ii} <-> \gamma_{ii}
    CCTK_REAL beta_lx, beta_ly, beta_lz; //beta^i = \beta_j\gamma_{ij}
    CCTK_REAL g_uutt, g_uutx, g_uuty, g_uutz, g_uuxx, g_uuxy, g_uuxz, g_uuyy, g_uuyz, g_uuzz; //g^{\mu\nu}

    /**
     * \brief Constructor
     * 
     * See \ref generateMetric()
     */
    Metric(
        CCTK_REAL lapse,
        CCTK_REAL shift_x, CCTK_REAL shift_y, CCTK_REAL shift_z,
        CCTK_REAL spatial_metric_xx, CCTK_REAL spatial_metric_xy, CCTK_REAL spatial_metric_xz, 
                                     CCTK_REAL spatial_metric_yy, CCTK_REAL spatial_metric_yz,
                                                                  CCTK_REAL spatial_metric_zz)
    {
        generateMetric(lapse, shift_x, shift_y, shift_z, gamma_xx, gamma_xy, gamma_xz, gamma_yy, gamma_yz, gamma_zz);
    }

    /**
     * \brief Secondary constructor
     * 
     * See \ref generateMetric().
     */
    Metric(CCTK_REAL alpha, CCTK_REAL* beta, CCTK_REAL* gamma) : Metric(alpha, UNPACKV(beta), UNPACK6V(gamma)) {}

    /**
     * \brief Fills all appropriate fields with the data specified.
     * 
     * Fills all relevant data fields from inputs $\alpha$, $\beta^i$, $\gamma_{ij}$.
     * Uses $\beta_i=\beta^j\gamma_{ij}$, and all other fields are filled with \ref calcInvMetric().
     * 
     * @param lapse $\alpha
     * @param shift_x $\beta^x$
     * @param shift_y $\beta^y$
     * @param shift_z $\beta^z$
     * @param gamma_xx $\gamma_{xx}$
     * @param gamma_xy $\gamma_{xy}$
     * @param gamma_xz $\gamma_{xz}$
     * @param gamma_yy $\gamma_{yy}$
     * @param gamma_yz $\gamma_{yz}$
     * @param gamma_zz $\gamma_{zz}$
     */
    void generateMetric(
        CCTK_REAL lapse,
        CCTK_REAL shift_x, CCTK_REAL shift_y, CCTK_REAL shift_z,
        CCTK_REAL spatial_metric_xx, CCTK_REAL spatial_metric_xy, CCTK_REAL spatial_metric_xz, 
                                     CCTK_REAL spatial_metric_yy, CCTK_REAL spatial_metric_yz,
                                                                  CCTK_REAL spatial_metric_zz)
    {
        alpha = lapse;
        beta_x = shift_x;
        beta_y = shift_y;
        beta_z = shift_z;
        gamma_xx = spatial_metric_xx;
        gamma_xy = spatial_metric_xy;
        gamma_xz = spatial_metric_xz;
        gamma_yy = spatial_metric_yy;
        gamma_yz = spatial_metric_yz;
        gamma_zz = spatial_metric_zz;

        beta_lx = beta_x*gamma_xx + beta_y*gamma_xy + beta_z*gamma_xz;
        beta_ly = beta_x*gamma_xy + beta_y*gamma_yy + beta_z*gamma_yz;
        beta_lz = beta_x*gamma_xz + beta_y*gamma_yz + beta_z*gamma_zz;

        calcInvMetric();
    }

    /**
     * \brief Secondary metric generation method
     * 
     * See \ref generateMetric().
     */
    void generateMetric(CCTK_REAL alpha, CCTK_REAL* beta, CCTK_REAL* gamma)
    {
        generateMetric(alpha, UNPACKV(beta), UNPACK6V(gamma));
    }

    /**
     * \brief Returns $-\alpha^2+\beta_k\beta^k$
     * 
     * \return $-\alpha^2+\beta_k\beta^k$
     */
    CCTK_REAL g_tt() const
    { 
        return -pow(alpha, 2) + beta_x*beta_lx + beta_y*beta_ly + beta_z*beta_lz;
    }

    /**
     * \brief Returns $1/\det{\gamma}$
     * 
     * Calculates $1/\det(\gamma)$ with 
     * $\det(\gamma)=
     * \gamma_{xx}\gamma_{yy}\gamma_{zz}
     * +2\gamma_{xy}\gamma_{xz}\gamma_{yz}
     * -\gamma_{xz}^2\gamma_{yy}
     * -\gamma_{yz}^2\gamma_{xx}
     * -\gamma_{xy}\gamma_{zz}$,
     * which is the standard matrix determinant written explicitly.
     * 
     * \return $1/\det{\gamma}$
     */
    CCTK_REAL inv_det_gamma() const
    {
        return 1.0/(       gamma_xx * gamma_yy * gamma_zz
                    +2.0 * gamma_xy * gamma_xz * gamma_yz
                    -      gamma_xz * gamma_xz * gamma_yy
                    -      gamma_yz * gamma_yz * gamma_xx
                    -      gamma_xy * gamma_xy * gamma_zz);
    }

    /**
     * \brief Fills the $g^{\mu\nu}$ fields in this Metric object (g_uutt, g_uutx, etc.)
     * 
     * Fills the $g^{\mu\nu}$ fields in this Metric object (g_uutt, g_uutx, etc.) using
     * \ref fillArraySpatialInverse() to get $\gamma^{ij}$, then using
     * @li $g^{tt}=-1/\alpha^2$.
     * @li $g^{ti}=\beta^i/\alpha^2=-g^{tt}\beta^i$.
     * @li $g^{ij}=\gamma^{ij}-\beta^i\beta^j/\alpha^2=\gamma^{ij}-g^{ti}\beta^j$.
     */
    void calcInvMetric()
    {
        //\gamma^{ij}
        CCTK_REAL gamma_uu[6];
        fillArrSpatialInvMetric(gamma_uu);

        //g^{tt}=-1/\alpha^2
        g_uutt = -1/(pow(alpha,2));

        //g^{ti}=\beta^i/\alpha^2=-g^{tt}\beta^i
        g_uutx = -g_uutt*beta_x;
        g_uuty = -g_uutt*beta_y;
        g_uutz = -g_uutt*beta_z;

        //g^{ij}=\gamma^{ij}-\beta^i\beta^j/\alpha^2=\gamma^{ij}-g^{ti}\beta^j
        g_uuxx = gamma_uu[G3_xx]-g_uutx*beta_x;
        g_uuxy = gamma_uu[G3_xy]-g_uutx*beta_y;
        g_uuxz = gamma_uu[G3_xz]-g_uutx*beta_z;
        g_uuyy = gamma_uu[G3_yy]-g_uuty*beta_y;
        g_uuyz = gamma_uu[G3_yz]-g_uuty*beta_z;
        g_uuzz = gamma_uu[G3_zz]-g_uutz*beta_z;
    }

    /**
     * \brief Outputs the metric quantities as a string for debugging purposes.
     * 
     * Outputs the metric quantities as a string for debugging purposes.
     * Example: fprintf(stderr, metric.to_string());
     * will output
     * alpha: 1.0
     * beta: (0.0, 0.0, 0.0)
     * metric: -1.0, 0.0, 0.0, 0.0
     *         0.0, 1.0, 0.0, 0.0
     *         0.0, 0.0, 1.0, 0.0
     *         0.0, 0.0, 0.0, 1.0
     * for a flat metric.
     * 
     * \return The metric as a string
     */
    std::string to_string() {
        return "alpha: " + std::to_string(alpha) + "\n" +
               "beta: (" + std::to_string(beta_x) + ", " + std::to_string(beta_y) + ", " + std::to_string(beta_z) + ")\n" +
               "metric: " + std::to_string(g_tt() ) + ", " + std::to_string(beta_lx ) + ", " + std::to_string(beta_ly ) + ", " + std::to_string(beta_lz ) + "\n" +
               "        " + std::to_string(beta_lx) + ", " + std::to_string(gamma_xx) + ", " + std::to_string(gamma_xy) + ", " + std::to_string(gamma_xz) + "\n" +
               "        " + std::to_string(beta_ly) + ", " + std::to_string(gamma_xy) + ", " + std::to_string(gamma_yy) + ", " + std::to_string(gamma_yz) + "\n" +
               "        " + std::to_string(beta_lz) + ", " + std::to_string(gamma_xz) + ", " + std::to_string(gamma_yz) + ", " + std::to_string(gamma_zz) + "\n";
    }

    /**
     * \brief Outputs the inverse of the metric quantities as a string for debugging purposes.
     * 
     * Outputs the metric quantities as a string for debugging purposes.
     * Example: fprintf(stderr, metric.to_string_inv());
     * will output
     * metric inv: -1.0, 0.0, 0.0, 0.0
     *             0.0, 1.0, 0.0, 0.0
     *             0.0, 0.0, 1.0, 0.0
     *             0.0, 0.0, 0.0, 1.0
     * for a flat metric.
     * 
     * \return The inverse metric as a string
     */
    std::string to_string_inv() {
        return "metric inv: " + std::to_string(g_uutt) + ", " + std::to_string(g_uutx) + ", " + std::to_string(g_uuty) + ", " + std::to_string(g_uutz) + "\n" +
               "            " + std::to_string(g_uutx) + ", " + std::to_string(g_uuxx) + ", " + std::to_string(g_uuxy) + ", " + std::to_string(g_uuxz) + "\n" +
               "            " + std::to_string(g_uuty) + ", " + std::to_string(g_uuxy) + ", " + std::to_string(g_uuyy) + ", " + std::to_string(g_uuyz) + "\n" +
               "            " + std::to_string(g_uutz) + ", " + std::to_string(g_uuxz) + ", " + std::to_string(g_uuyz) + ", " + std::to_string(g_uuzz) + "\n";
    }

    /**
     * \brief Fills an array of length 10 with $g^{\mu\nu}$
     * 
     * For information on storage, see \ref four_metric_macros "4-Metric Macros".
     * 
     * @param arr Length 10 array for output values to be filled into.
     */
    void fillArrInvMetric(CCTK_REAL* arr) {
        arr[G4_tt] = g_uutt; arr[G4_tx] = g_uutx; arr[G4_ty] = g_uuty; arr[G4_tz] = g_uutz;
                                arr[G4_xx] = g_uuxx; arr[G4_xy] = g_uuxy; arr[G4_xz] = g_uuxz;
                                                        arr[G4_yy] = g_uuyy; arr[G4_yz] = g_uuyz;
                                                                                arr[G4_zz] = g_uuzz;
    }
    
    /**
     * \brief Fills an array of length 6 with $\gamma^{ij}$
     * 
     * Using $\gamma_{ik}\gamma^{kj}=\delta_i^j$, fills $\gamma^{ij}$ with the appropriate
     * values. The inverse of the determinant of $\gamma$ is found with \ref inv_det_gamma(), then
     * the standard adjoint method for matrix inverses is used.
     * For information on storage, see \ref three_metric_macros "3-Metric Macros".
     * 
     * @param arr Length 6 array for output values to be filled into.
     */
    void fillArrSpatialInvMetric(CCTK_REAL* arr) {
        const CCTK_REAL inv_det_g = inv_det_gamma();
        arr[G3_xx] = (gamma_yy*gamma_zz-gamma_yz*gamma_yz)*inv_det_g;
        arr[G3_xy] = (gamma_xz*gamma_yz-gamma_xy*gamma_zz)*inv_det_g;
        arr[G3_xz] = (gamma_xy*gamma_yz-gamma_yy*gamma_xz)*inv_det_g;
        arr[G3_xx] = (gamma_xx*gamma_zz-gamma_xz*gamma_xz)*inv_det_g;
        arr[G3_yy] = (gamma_xz*gamma_xy-gamma_xx*gamma_yz)*inv_det_g;
        arr[G3_zz] = (gamma_xx*gamma_yy-gamma_xy*gamma_xy)*inv_det_g;
    }

    /**
     * \brief Fills an array of length 10 with $g_{\mu\nu}$
     * 
     * For information on storage, see \ref four_metric_macros "4-Metric Macros".
     * 
     * @param arr Length 10 array for output values to be filled into.
     */
    void fillArrMetric(CCTK_REAL* arr) {
        arr[G4_tt] = g_tt(); arr[G4_tx] = beta_lx ; arr[G4_ty] = beta_ly;  arr[G4_tz] = beta_lz;
                             arr[G4_xx] = gamma_xx; arr[G4_xy] = gamma_xy; arr[G4_xz] = gamma_xz;
                                                    arr[G4_yy] = gamma_yy; arr[G4_yz] = gamma_yz;
                                                                           arr[G4_zz] = gamma_zz;
    }

    /**
     * \brief Fills an array of length 6 with $\gamma_{ij}$
     * 
     * For information on storage, see \ref three_metric_macros "3-Metric Macros".
     * 
     * @param arr Length 6 array for output values to be filled into.
     */
    void fillArrSpatialMetric(CCTK_REAL* arr) {
        arr[G3_xx] = gamma_xx; arr[G3_xy] = gamma_xy; arr[G3_xz] = gamma_xz;
                               arr[G3_yy] = gamma_yy; arr[G3_yz] = gamma_yz;
                                                      arr[G3_zz] = gamma_zz;
    }
};

/**
 * \brief Interpolates metric at a given point
 * 
 * This function wraps
 * \link https://einsteintoolkit.org/thornguide/CarpetX/CarpetX/documentation.html#x1-290009 DriverInterpolate \endlink
 * to interpolate the metric quantities at a given point. Only used in camera initialization, but is a useful
 * debugging tool.
 * 
 * @param metric_at_point An empty \ref Metric object that will be filled in with the appropriate data.
 * @param x The $x$ position of the point at which to interpolate the metric. Usually \ref camera_pos "camera_pos[0]"
 * unless used for debugging.
 * @param y The $y$ position of the point at which to interpolate the metric. Usually \ref camera_pos "camera_pos[1]"
 * unless used for debugging.
 * @param z The $z$ position of the point at which to interpolate the metric. Usually \ref camera_pos "camera_pos[2]"
 * unless used for debugging.
 */
void interpolateMetricAtPoint(CCTK_ARGUMENTS, Metric* metric_at_point, CCTK_REAL x, CCTK_REAL y, CCTK_REAL z); //InterpolateMetric.cc

/**
 * \brief Fills metric with flat spacetime values
 * 
 * @param metric_at_point An empty \ref Metric object that will be filled in with the appropriate data.
 */
void fillMetricFlat(CCTK_ARGUMENTS, Metric* metric_at_point);

/**
 * \brief This routine performs the Gram-Schmidt Process on the camera velocity, facing direction, and up direction to construct
 * an orthonormal basis for the camera.
 * 
 * Define the orthonormal basis
 * @li $e_0$ being the direction of the camera's worldline
 * @li $e_1$ being roughly the direction from the camera to the center of the image.
 * @li $e_2$ being roughly the direction from the image center to the center of the upper border of the image.
 * @li $e_3$ being roughly the direction from the image center to the center of the right border of the image.
 * 
 * To find these from the given 3-vectors \ref camera_pos ($\vec{x_{camera}}), \ref camera_up (\vec{v_up}), and
 * \ref camera_vel ($\vec{v}_camera$), start with $e_0$. Since the 4-velocity of the camera $u^/mu$ must follow
 * $u_\mu u^\mu=-1$, $u^t$ can be found by solving $u_\mu u^\mu=-1$ (see \ref getTimeComponentOf4Velocity()).
 * Then $e_0^\mu=
 * 
 * @param e0, e1, e2, e3 Empty arrays to store output in.
 * 
 * @param metric Metric quantities at camera in struct defined in RaytracingX.h.
 */
void gramSchmidtProcess(
    CCTK_ARGUMENTS,
    CCTK_REAL* e0,
    CCTK_REAL* e1,
    CCTK_REAL* e2,
    CCTK_REAL* e3,
    Metric* metric);

/**
 * \brief Returns $g_{\mu\nu}U^\muV^\nu$
 * 
 * @param U Array containing a four-vector
 * @param V Array containing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest
 * 
 * \return $g_{\mu\nu}U^\muV^\nu$
 */
CCTK_REAL innerProduct(
    const CCTK_REAL* U,
    const CCTK_REAL* V,
    const Metric* m);

/**
 * \brief Gives a four-vector $X$ that is orthogonal to $U$, $V$, and $W$.
 * 
 * Given by $X_\rho=\vareps_{\lambda\mu\nu\rho}U^\lambda V^\mu W^\nu$, 
 * utilizing the Levi-Cevita symbol, then raising
 * the indices via \ref oneFormToVector to get $X^\rho$.
 * 
 * Written out, this becomes
 * @li $X_t = -U^zV^xW^y +  U^yV^xW^z +  U^zV^yW^x + -U^xV^yW^z + -U^yV^zW^x +  U^xV^zW^y$.
 * @li $X_x =  U^zV^tW^y + -U^yV^tW^z + -U^zV^yW^t +  U^tV^yW^z +  U^yV^zW^t + -U^tV^zW^y$.
 * @li $X_y = -U^zV^tW^x +  U^xV^tW^z +  U^zV^xW^t + -U^tV^xW^z + -U^xV^zW^t +  U^tV^zW^x$.
 * @li $X_z =  U^yV^tW^x + -U^xV^tW^y + -U^yV^xW^t +  U^tV^xW^y +  U^xV^yW^t + -U^tV^yW^x$.
 * 
 * @param X Array in which to store the result
 * @param U Array containing a four-vector
 * @param V Array containing a four-vector
 * @param W Array containing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest
 */
void generalizedCrossProduct(
    CCTK_REAL* X,
    const CCTK_REAL* U,
    const CCTK_REAL* V,
    const CCTK_REAL* W,
    const Metric* m);

/**
 * \brief Calculates $X^\alpha=X_\beta g^{\alpha\beta}$ 
 * 
 * @param X_vector Array in which to store result
 * @param X_oneform Array containing a four-oneform (vector with lowered indices)
 * @param m Metric object containing the metric quantities at the point of interest.
 */
void oneFormToVector(
    CCTK_REAL* X_vector,
    const CCTK_REAL* X_oneform,
    const Metric* m);

/**
 * \brief Calculates $X_\alpha=X^\beta g_{\alpha\beta}$ 
 * 
 * @param X_oneform Array in which to store result (vector with lowered indices)
 * @param X_vector Array containing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest.
 */
void vectorToOneForm(
    CCTK_REAL* X_oneform,
    const CCTK_REAL* X_vector,
    const Metric* m);

/**
 * \brief Calculates $X_\alpha=X^\beta g_{\alpha\beta}$
 * 
 * For information on how the quantities are stored in the array,
 * see \ref Metric, \ref four_metric_macros "4-Metric Macros".
 * 
 * @param X_oneform Array in which to store result (vector with lowered indices)
 * @param X_vector Array containing a four-vector
 * @param metric_array Array containing metric quantities
 */
void vectorToOneFormArr(
    CCTK_REAL* X_oneform,
    const CCTK_REAL* X_vector,
    const CCTK_REAL* arr);

/**
 * \brief Projects $U$ onto $V$
 * 
 * Given by $X^\mu=\frac{U\cdot V}{V\cdot V}V^\mu$ (see \ref innerProduct).
 * 
 * @param X Array in which to store result
 * @param U Array containing a four-vector
 * @param V Array containing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest
 */
void projectUontoV(
    CCTK_REAL* X,
    const CCTK_REAL* U,
    const CCTK_REAL* V,
    const Metric* m);

/**
 * \brief Normalizes $X$
 * 
 * Given by $X_{norm}^\mu =\frac{X^\mu}{\sqrt{X\cdot X}}$ (see \ref innerProduct)
 * 
 * @param X_norm Array in which to store result
 * @param X Array containing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest
 */
void normalize(CCTK_REAL* X_norm, const CCTK_REAL* X, const Metric* m);

/**
 * \brief Gets the time-component of the 4-velocity for a massive particle from a 3-velocity
 * 
 * Gets the time-component of the four-velocity for a massive particle (i.e. the camera)
 * from a specified three-velocity. This is done so the camera velocity can be defined
 * by the x, y, and z components only (see \ref camera_vel), and thus matches the other camera quantities with
 * the number of components specified (those being \ref camera_pos, \ref camera_dir, \ref camera_up).
 * 
 * $g_{\mu\nu} v^\mu v^\nu = -1$ gives a quadratic equation for $v^0$ if $v^1$, $v^2$, and $v^3$ are known.
 * Expaned, it is
 * $g_{00} v^0 v^0 + 2v^0 (g_{01} v^1 + g_{02} v^2 + g_{03} v^3) + (g_{ij}) + 1 = 0$.
 * This is of the form
 * $A\xi^2 + B\xi + C = 0$
 * with $\xi=v^0$, $A = g_{00}$,
 * $B = 2(g_{01} v^1 + g_{02} v^2 + g_{03} v^3)$, and 
 * $C = g_{11} (v^1)^2 + 2g_{12} v^1v^2 + 2g_{13} v^1v^3 + g_{22}(v^2)^2 + 2g_{23} v^2v^3 + g_{33}(v^3)^2 + 1$.
 * 
 * @param X_norm Array in which to store result
 * @param X Array contianing a four-vector
 * @param m Metric object containing the metric quantities at the point of interest
 */
CCTK_REAL getTimeComponentOf4Velocity(
    const CCTK_REAL vx,
    const CCTK_REAL vy,
    const CCTK_REAL vz,
    Metric* m);

/**
 * \brief From the full 4-metric array, get $\gamma^{ij}$
 * 
 * Fills a given array with $\gamma^{ij}$ from $g_{ij}=\gamma_{ij}$.
 * See \ref fillArrSpatialInvMetric() as it's basically the same, but using
 * indices from \ref four_metric_macros "4-Metric Macros".
 * 
 * @param gamma_inv Array in which to store result
 * @param metric_arr An array containing the metric quantities at the point of interest
 */
void invertSpatialMetricArr(
    CCTK_REAL* gamma_inv,
    const CCTK_REAL* metric_arr);

/**
 * \brief Checks if a position is inside given bounds
 * 
 * Checks a position to see if it contained in the bounds stored in bounds_arr.
 * bounds_arr is the array representation of bounds stored in \ref PhotonBounds.
 * 
 * @param pos An array containing the position to check
 * @param bounds_arr The array representation of the bounds (see \ref PhotonBounds)
 * 
 * \return If the particle is out of bounds
 */
bool isOutOfBounds(
    const CCTK_REAL* pos,
    const CCTK_REAL* bounds_arr);

/**
 * \brief See if a ray intersects an axis-aligned box
 * 
 * Given the position and direction of a ray, see if, working in Newtonian Cartesian coordinates, the ray
 * intersects with an axis-aligned box specified by the bounds. The bounds are the array representation of
 * bounds stored in \ref PhotonBounds. If the ray intersects twice, as would be the case if it ouside the box,
 * then there will be two $t$ that the solve $x_{ray}+v_{ray}t=x_{intersection}$ with $x_{ray}$ being ray_origin
 * and $v_{ray}$ being ray_direction. $t_{min}$ will find when the ray enters the box and $t_{max}$ when the 
 * ray exits the box. If the ray is parallel to the box edge, this method returns false. If inside the box,
 * $t_min$ will be negative and $t_{max}$ will be positive.
 * 
 * @param ray_origin The starting point of the ray
 * @param ray_direction The direction of the ray
 * @param bounds The array representation of the bounds (see \ref PhotonBounds)
 * @param t_min A scalar in which to store $t_{min}$ from the intersection calculation
 * @param t_max A scalar in which to store $t_{max}$ from the intersection calculation
 * 
 * \return Whether or not the ray intersects the box
 */
bool rayBoxIntersection(
    const CCTK_REAL* ray_origin,
    const CCTK_REAL* ray_direciton,
    const CCTK_REAL* bounds,
    CCTK_REAL& t_min,
    CCTK_REAL& t_max);

#endif