#include "RaytracingX.h"

CCTK_REAL innerProduct(const CCTK_REAL* U, const CCTK_REAL* V, const Metric* m) {
    //g_{\mu\nu} U^\nu V\nu
    return m->g_tt()  * U[0] * V[0] + m->beta_lx  * U[1] * V[0] + m->beta_ly  * U[2] * V[0] + m->beta_lz  * U[3] *V[0]
         + m->beta_lx * U[0] * V[1] + m->gamma_xx * U[1] * V[1] + m->gamma_xy * U[2] * V[1] + m->gamma_xz * U[3] *V[1]
         + m->beta_ly * U[0] * V[2] + m->gamma_xy * U[1] * V[2] + m->gamma_yy * U[2] * V[2] + m->gamma_yz * U[3] *V[2]
         + m->beta_lz * U[0] * V[3] + m->gamma_xz * U[1] * V[3] + m->gamma_yz * U[2] * V[3] + m->gamma_zz * U[3] *V[3];
}

void generalizedCrossProduct(CCTK_REAL* X, const CCTK_REAL* U, const CCTK_REAL* V, const CCTK_REAL* W, const Metric* m) {
    //X_\rho=\vareps_{\lambda\mu\nu\rho}U^\lambda V^\mu W^\nu

    //get X with lowered indices
    CCTK_REAL temp[4];
    temp[0] = -U[3]*V[1]*W[2] +  U[2]*V[1]*W[3] +  U[3]*V[2]*W[1] + -U[1]*V[2]*W[3] + -U[2]*V[3]*W[1] +  U[1]*V[3]*W[2];
    temp[1] =  U[3]*V[0]*W[2] + -U[2]*V[0]*W[3] + -U[3]*V[2]*W[0] +  U[0]*V[2]*W[3] +  U[2]*V[3]*W[0] + -U[0]*V[3]*W[2];
    temp[2] = -U[3]*V[0]*W[1] +  U[1]*V[0]*W[3] +  U[3]*V[1]*W[0] + -U[0]*V[1]*W[3] + -U[1]*V[3]*W[0] +  U[0]*V[3]*W[1];
    temp[3] =  U[2]*V[0]*W[1] + -U[1]*V[0]*W[2] + -U[2]*V[1]*W[0] +  U[0]*V[1]*W[2] +  U[1]*V[2]*W[0] + -U[0]*V[2]*W[1];

    //raise indices
    oneFormToVector(X, temp, m);
}

void oneFormToVector(CCTK_REAL* X_vector, const CCTK_REAL* X_oneform, const Metric* m) {
    //X^\alpha=X_\beta g^{\alpha\beta}
    X_vector[0] = X_oneform[0]*m->g_uutt + X_oneform[1]*m->g_uutx + X_oneform[2]*m->g_uuty + X_oneform[3]*m->g_uutz;
    X_vector[1] = X_oneform[0]*m->g_uutx + X_oneform[1]*m->g_uuxx + X_oneform[2]*m->g_uuxy + X_oneform[3]*m->g_uuxz;
    X_vector[2] = X_oneform[0]*m->g_uuty + X_oneform[1]*m->g_uuxy + X_oneform[2]*m->g_uuyy + X_oneform[3]*m->g_uuyz;
    X_vector[3] = X_oneform[0]*m->g_uutz + X_oneform[1]*m->g_uuxz + X_oneform[2]*m->g_uuyz + X_oneform[3]*m->g_uuzz;
}

void vectorToOneForm(CCTK_REAL* X_oneform, const CCTK_REAL* X_vector, const Metric* m) {
    //X_\nu = g_{\mu\nu} X^\mu
    X_oneform[0] = X_vector[0] * m->g_tt()  + X_vector[1] * m->beta_lx  + X_vector[2] * m->beta_ly  + X_vector[3] * m->beta_lz;
    X_oneform[1] = X_vector[0] * m->beta_lx + X_vector[1] * m->gamma_xx + X_vector[2] * m->gamma_xy + X_vector[3] * m->gamma_xz;
    X_oneform[2] = X_vector[0] * m->beta_ly + X_vector[1] * m->gamma_xy + X_vector[2] * m->gamma_yy + X_vector[3] * m->gamma_yz;
    X_oneform[3] = X_vector[0] * m->beta_lz + X_vector[1] * m->gamma_xz + X_vector[2] * m->gamma_yz + X_vector[3] * m->gamma_zz;
}

void vectorToOneFormArr(CCTK_REAL* X_oneform, const CCTK_REAL* X_vector, const CCTK_REAL* metric_arr) {
    //X_\nu = g_{\mu\nu} X^\mu
    X_oneform[0] = X_vector[0] * metric_arr[G4_tt] + X_vector[1] * metric_arr[G4_tx] + X_vector[2] * metric_arr[G4_ty] + X_vector[3] * metric_arr[G4_tz];
    X_oneform[1] = X_vector[0] * metric_arr[G4_tx] + X_vector[1] * metric_arr[G4_xx] + X_vector[2] * metric_arr[G4_xy] + X_vector[3] * metric_arr[G4_xz];
    X_oneform[2] = X_vector[0] * metric_arr[G4_ty] + X_vector[1] * metric_arr[G4_xy] + X_vector[2] * metric_arr[G4_yy] + X_vector[3] * metric_arr[G4_yz];
    X_oneform[3] = X_vector[0] * metric_arr[G4_tz] + X_vector[1] * metric_arr[G4_xz] + X_vector[2] * metric_arr[G4_yz] + X_vector[3] * metric_arr[G4_zz];
}

void projectUontoV(CCTK_REAL* X, const CCTK_REAL* U, const CCTK_REAL* V, const Metric* m) {
    //X^\mu=\frac{U\cdot V}{V\cdot V}V^\mu
    CCTK_REAL r = innerProduct(U, V, m) / innerProduct(V, V, m);
    X[0] = r*V[0];
    X[1] = r*V[1];
    X[2] = r*V[2];
    X[3] = r*V[3];
}

void normalize(CCTK_REAL* X_norm, const CCTK_REAL* X, const Metric* m) { 
    //X\cdot X}
    CCTK_REAL mag2 = innerProduct(X, X, m);
    //do sqrt and inv
    CCTK_REAL inv_mag = 1.0/sqrt((mag2 > 0) ? sqrt(mag2) : sqrt(-mag2));

    //scale by mag
    X_norm[0] = X[0] * inv_mag;
    X_norm[1] = X[1] * inv_mag;
    X_norm[2] = X[2] * inv_mag;
    X_norm[3] = X[3] * inv_mag;
}

CCTK_REAL getTimeComponentOf4Velocity(const CCTK_REAL vx, const CCTK_REAL vy, const CCTK_REAL vz, Metric* m) {
    //from knowing v^1, v^2, v^3 and having v \cdot v = -1, find v^0
    //g_{\mu\nu} v^\mu v^\nu = -1
    //g_{00} v^0 v^0 + 2v^0 (g_{01} v^1 + g_{02} v^2 + g_{03} v^3) + (g_{ij}) + 1 = 0
    //A\xi^2 + B\xi + C = 0
    //$\xi=v^0$, $A = g_{00}
    CCTK_REAL A = m->g_tt();
    //B = 2(g_{01} v^1 + g_{02} v^2 + g_{03} v^3)
    CCTK_REAL B = 2*(m->beta_lx*vx + m->beta_ly*vy + m->beta_lz*vz);
    //C = g_{11} (v^1)^2 + 2g_{12} v^1v^2 + 2g_{13} v^1v^3 + g_{22}(v^2)^2 + 2g_{23} v^2v^3 + g_{33}(v^3)^2 + 1
    CCTK_REAL C = m->gamma_xx*vx*vx + 2*m->gamma_xy*vx*vy + 2*m->gamma_xz*vx*vz +
                                        m->gamma_yy*vy*vy + 2*m->gamma_yz*vy*vz +
                                                              m->gamma_zz*vz*vz + 1;
    //quadratic formula
    CCTK_REAL v0 = (-B - sqrt(B*B - 4*A*C))/(2*A);
    CCTK_REAL v[4] = {v0, vx, vy, vz};

    if (B*B-4*A*C < 0)
    {
        CCTK_VERROR("RaytracingX: Problem encountered with calculating the time component of the camera's 4-velocity from the 3-velocity: det=%f", B*B-4*A*C);
    }
    
    //The root with v0>0 is the physical solution, check g_{\mu\nu} v^\mu v^\nu = -1
    if (fabs(innerProduct(v, v, m) + 1) < 0.00001 && v0 > 0) {
        return v0;
    }
    v0 = (-B + sqrt(B*B - 4*A*C))/(2*A);
    v[0] = v0;
    if (fabs(innerProduct(v, v, m) + 1) < 0.00001 && v0 > 0) {
        return v0;
    }
    
    CCTK_VERROR("RaytracingX: Problem encountered with calculating the time component of the camera's 4-velocity from the 3-velocity");
    return -1;
}

void gramSchmidtProcess(CCTK_ARGUMENTS, CCTK_REAL* e0, CCTK_REAL* e1, CCTK_REAL* e2, CCTK_REAL* e3, Metric* metric) { //use Gram-Schmidt Process to turn e0, e1, e2, and e3 into orthonormal vectors for the camera's POV (see https://arxiv.org/pdf/1410.7775)
    DECLARE_CCTK_ARGUMENTS
    DECLARE_CCTK_PARAMETERS

    //Notation borrowed from https://en.wikipedia.org/wiki/Gram%E2%80%93Schmidt_process.
    fprintf(stderr, metric->to_string().c_str());
    fprintf(stderr, metric->to_string_inv().c_str());

    CCTK_REAL u0[4] = {getTimeComponentOf4Velocity(camera_vel[0], camera_vel[1], camera_vel[2], metric), camera_vel[0], camera_vel[1], camera_vel[2]}; // u0=v0 is 4-velocity of camera.
    CCTK_REAL u1[4];
    CCTK_REAL u2[4];
    CCTK_REAL v1[4] = {0, camera_point[0], camera_point[1], camera_point[2]}; //v1 is camera pointing direciton.
    CCTK_REAL v2[4] = {0, camera_up[0], camera_up[1], camera_up[2]}; //v2 is camera up direction.

    CCTK_REAL projv1_onto_u0[4];
    projectUontoV(projv1_onto_u0, v1, u0, metric);
    u1[0] = v1[0] - projv1_onto_u0[0];
    u1[1] = v1[1] - projv1_onto_u0[1];
    u1[2] = v1[2] - projv1_onto_u0[2];
    u1[3] = v1[3] - projv1_onto_u0[3];

    CCTK_REAL projv2_onto_u0[4];
    projectUontoV(projv2_onto_u0, v2, u0, metric);
    CCTK_REAL projv2_onto_u1[4];
    projectUontoV(projv2_onto_u1, v2, u1, metric);
    u2[0] = v2[0] - projv2_onto_u0[0] - projv2_onto_u1[0];
    u2[1] = v2[1] - projv2_onto_u0[1] - projv2_onto_u1[1];
    u2[2] = v2[2] - projv2_onto_u0[2] - projv2_onto_u1[2];
    u2[3] = v2[3] - projv2_onto_u0[3] - projv2_onto_u1[3];

    normalize(e0, u0, metric); //e0 is the unit vector in the direction of camera 4-velocity.
    normalize(e1, u1, metric); //e1 is the unit vector in the camera facting direction.
    normalize(e2, u2, metric); //e2 is the unit vector from the center of the camera to the center of the top edge.

    generalizedCrossProduct(e3, e0, e1, e2, metric); //e3 is an normalized vector orthogonal to e0, e1, e2, e3, and gives a unit vector in the direction from the center of the camera to the center of the right edge.

    fprintf(stderr, "u0: (%f, %f, %f, %f)\n", UNPACK4V(u0));
    fprintf(stderr, "IP: %f\n", innerProduct(u0, u0, metric));
    fprintf(stderr, "e0: (%f, %f, %f, %f)\n", UNPACK4V(e0));
    //fprintf(stderr, "e1: (%f, %f, %f, %f)\n", UNPACK4V(e1));
    //fprintf(stderr, "e2: (%f, %f, %f, %f)\n", UNPACK4V(e2));
    //fprintf(stderr, "e3: (%f, %f, %f, %f)\n", UNPACK4V(e3));

    //check that each vector is orthogonal to others.
    bool error = false;
    error |= !(abs(innerProduct(e0, e1, metric)) < 0.001);
    error |= !(abs(innerProduct(e0, e2, metric)) < 0.001);
    error |= !(abs(innerProduct(e0, e3, metric)) < 0.001);
    error |= !(abs(innerProduct(e1, e2, metric)) < 0.001);
    error |= !(abs(innerProduct(e1, e3, metric)) < 0.001);
    error |= !(abs(innerProduct(e2, e3, metric)) < 0.001);
    if (error) { CCTK_ERROR("Given camera coordinate system is invalid."); }
}

void invertSpatialMetricArr(CCTK_REAL* gamma_inv, const CCTK_REAL* metric_arr) {
    const CCTK_REAL inv_det_gamma = 1.0 / (        metric_arr[G4_xx] * metric_arr[G4_yy] * metric_arr[G4_zz]
                                           + 2.0 * metric_arr[G4_xy] * metric_arr[G4_xz] * metric_arr[G4_yz]
                                           -       metric_arr[G4_xz] * metric_arr[G4_xz] * metric_arr[G4_yy]
                                           -       metric_arr[G4_yz] * metric_arr[G4_yz] * metric_arr[G4_xx]
                                           -       metric_arr[G4_xy] * metric_arr[G4_xy] * metric_arr[G4_zz]);

    gamma_inv[G3_xx] = (metric_arr[G4_yy] * metric_arr[G4_zz] - metric_arr[G4_yz] * metric_arr[G4_yz]) * inv_det_gamma;
    gamma_inv[G3_xy] = (metric_arr[G4_yz] * metric_arr[G4_xz] - metric_arr[G4_xy] * metric_arr[G4_zz]) * inv_det_gamma;
    gamma_inv[G3_xz] = (metric_arr[G4_xy] * metric_arr[G4_yz] - metric_arr[G4_xz] * metric_arr[G4_yy]) * inv_det_gamma;
    gamma_inv[G3_yy] = (metric_arr[G4_xx] * metric_arr[G4_zz] - metric_arr[G4_xz] * metric_arr[G4_xz]) * inv_det_gamma;
    gamma_inv[G3_yz] = (metric_arr[G4_xz] * metric_arr[G4_xy] - metric_arr[G4_xx] * metric_arr[G4_yz]) * inv_det_gamma;
    gamma_inv[G3_zz] = (metric_arr[G4_xx] * metric_arr[G4_yy] - metric_arr[G4_xy] * metric_arr[G4_xy]) * inv_det_gamma;
}

bool isOutOfBounds(const CCTK_REAL* pos, const CCTK_REAL* bounds_arr) {
    return bounds_arr[0] > pos[0] || bounds_arr[1] < pos[0] ||
           bounds_arr[2] > pos[1] || bounds_arr[3] < pos[1] ||
           bounds_arr[4] > pos[2] || bounds_arr[5] < pos[2];
}

bool rayBoxIntersection(
    const CCTK_REAL* ray_origin,
    const CCTK_REAL* ray_direction,
    const CCTK_REAL* bounds,
    CCTK_REAL& tmin,
    CCTK_REAL& tmax)
{
    //x_{ray}+v_{ray}t=x_{intersection}
    //x_{ray} being ray_origin and v_{ray} being ray_direction

    //initialize time of intersection
    tmin = -INFINITY;
    tmax = INFINITY;

    //for each dimention
    for (int i = 0; i < 3; ++i) {

        //get the x and v for that dimension
        CCTK_REAL origin = ray_origin[i];
        CCTK_REAL dir    = ray_direction[i];

        //get where the bounds are
        CCTK_REAL bmin = bounds[2*i];
        CCTK_REAL bmax = bounds[2*i + 1];

        //handle rays parallel to the slab
        if (dir == 0.0) {
            //if outside the box
            if (origin < bmin || origin > bmax)
                return false;
            continue;
        }

        CCTK_REAL invDir = 1.0 / dir;

        //get times of intersection
        CCTK_REAL t1 = (bmin - origin) * invDir;
        CCTK_REAL t2 = (bmax - origin) * invDir;

        //make sure times correspond correctly
        if (t1 > t2) {
            CCTK_REAL temp = t1;
            t1 = t2;
            t2 = temp;
        }

        //update times
        tmin = fmax(tmin, t1);
        tmax = fmin(tmax, t2);

        //no intersection
        if (tmin > tmax)
            return false;
    }

    //intersection must be in front of the ray, if both negative, no intersection
    return tmax >= 0.0;
}