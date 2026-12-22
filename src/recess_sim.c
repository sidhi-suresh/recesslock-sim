/*
 * RecessLock planar quarter-car impact simulator.
 *
 * Model (side view, car moves +x, z up):
 *   - Body ("sprung mass") at (X, Z). Rig mode: Z fixed (sled on rails). Car mode: Z free.
 *   - Wheel center w = (X, Z) + s*u, where u = (-sin(theta), cos(theta)) is the fork direction
 *     (tilted back by theta). The fork angle is LOCKED during the run.
 *   - Spring + damper act along u, with progressive bump/rebound stops.
 *   - Tire: radial penalty spring/damper against a polyline road (flat road, pothole walls, edges),
 *     regularized Coulomb friction at each contact, wheel spin dynamics.
 *
 * Outputs peak forces the body ("frame") feels and peak tire force, for each run.
 *
 * Usage: recess_sim <params: rig|car> <road: pothole|step> depth_m length_m speed_mps theta_deg [dt]
 *        or:     recess_sim sweep <rig|car>   (reads cases from stdin: road depth length speed theta)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct {
    double R, mu_m, ms, Iw, kt, ct, ks, cs, fric, eps;
    double s_j, s_r, kbs, cbs;
    int rail;
    double g;
    double kb, cb; /* fore-aft bushing at the fork mount: 0 = rigid */
} Params;

typedef struct { int n; double px[8], pz[8]; double x_hit; } Road;

static Params rig_params(void) {
    Params p;
    p.R = 0.065; p.mu_m = 0.85; p.ms = 4.2; p.Iw = 0.0020;
    p.kt = 32000.0; p.ct = 15.0;
    p.ks = 1100.0; p.cs = 40.0;
    p.fric = 0.9; p.eps = 0.02;
    p.s_j = 0.025; p.s_r = 0.030; p.kbs = 60000.0; p.cbs = 150.0;
    p.rail = 1; p.g = 9.81; p.kb = 0; p.cb = 0;
    return p;
}

static Params car_params(void) {
    Params p;
    p.R = 0.32; p.mu_m = 40.0; p.ms = 400.0; p.Iw = 1.2;
    p.kt = 250000.0; p.ct = 300.0;
    p.ks = 25000.0; p.cs = 1900.0;
    p.fric = 0.9; p.eps = 0.05;
    p.s_j = 0.080; p.s_r = 0.100; p.kbs = 600000.0; p.cbs = 4000.0;
    p.rail = 0; p.g = 9.81; p.kb = 0; p.cb = 0;
    return p;
}

static Road make_road(const char *type, double depth, double length) {
    Road r;
    if (strcmp(type, "step") == 0) {
        /* up-step of height depth at x = 0 */
        r.n = 4;
        r.px[0] = -1e3; r.pz[0] = 0;
        r.px[1] = 0;    r.pz[1] = 0;
        r.px[2] = 0;    r.pz[2] = depth;
        r.px[3] = 1e3;  r.pz[3] = depth;
        r.x_hit = 0;
    } else {
        /* pothole: near edge at x = 0, floor at -depth, far lip at x = length */
        r.n = 6;
        r.px[0] = -1e3;   r.pz[0] = 0;
        r.px[1] = 0;      r.pz[1] = 0;
        r.px[2] = 0;      r.pz[2] = -depth;
        r.px[3] = length; r.pz[3] = -depth;
        r.px[4] = length; r.pz[4] = 0;
        r.px[5] = 1e3;    r.pz[5] = 0;
        r.x_hit = length;
    }
    return r;
}

/* Accumulate a single contact at road point (cx,cz). */
static void contact(const Params *p, double wx, double wz, double wvx, double wvz, double om,
                    double cx, double cz, double *Fx, double *Fz, double *tau)
{
    double dx = wx - cx, dz = wz - cz;
    double dist = sqrt(dx * dx + dz * dz);
    if (dist >= p->R || dist < 1e-9) return;
    double pen = p->R - dist;
    double nx = dx / dist, nz = dz / dist;          /* from contact point toward wheel center */
    double rx = cx - wx, rz = cz - wz;              /* contact point relative to center */
    double vpx = wvx - om * rz, vpz = wvz + om * rx; /* velocity of wheel material at contact */
    double vn = vpx * nx + vpz * nz;                /* >0 separating */
    double N = p->kt * pen - p->ct * vn;
    if (N <= 0) return;
    double tx = -nz, tz = nx;
    double vt = vpx * tx + vpz * tz;
    double Ff = -p->fric * N * tanh(vt / p->eps);
    double fx = N * nx + Ff * tx, fz = N * nz + Ff * tz;
    *Fx += fx; *Fz += fz;
    *tau += rx * fz - rz * fx;
}

/* Total tire force/torque from polyline road. */
static void tire_forces(const Params *p, const Road *rd, double wx, double wz, double wvx, double wvz,
                        double om, double *Fx, double *Fz, double *tau)
{
    *Fx = *Fz = *tau = 0;
    double tpar[8];
    for (int i = 0; i < rd->n - 1; i++) {
        double ax = rd->px[i], az = rd->pz[i], bx = rd->px[i + 1], bz = rd->pz[i + 1];
        double ex = bx - ax, ez = bz - az, L2 = ex * ex + ez * ez;
        double t = ((wx - ax) * ex + (wz - az) * ez) / L2;
        tpar[i] = t;
        if (t > 0 && t < 1) contact(p, wx, wz, wvx, wvz, om, ax + t * ex, az + t * ez, Fx, Fz, tau);
    }
    for (int j = 1; j < rd->n - 1; j++) {
        if (tpar[j - 1] >= 1 && tpar[j] <= 0)
            contact(p, wx, wz, wvx, wvz, om, rd->px[j], rd->pz[j], Fx, Fz, tau);
    }
}

typedef struct { double X, Z, s, xb, Xd, Zd, sd, xbd, om; } State;

typedef struct {
    double peak_back;     /* largest backward (−x) dynamic frame force on body, N */
    double peak_res;      /* largest magnitude of dynamic frame force, N */
    double peak_up;       /* largest upward dynamic frame force, N */
    double peak_tire;     /* largest total tire force magnitude, N */
    double peak_acc_x;    /* largest body deceleration, m/s^2 */
    double max_s;         /* max jounce along fork, m (relative to static) */
    double max_xb;        /* max fore-aft bushing deflection, m */
    int bottomed;         /* hit bump stop */
    double v_exit;
} Result;

static void solve(int n, double A[4][5], double *x) {
    for (int i = 0; i < n; i++) {
        int piv = i;
        for (int r = i + 1; r < n; r++) if (fabs(A[r][i]) > fabs(A[piv][i])) piv = r;
        if (piv != i) for (int k = 0; k <= n; k++) { double t = A[i][k]; A[i][k] = A[piv][k]; A[piv][k] = t; }
        for (int r = i + 1; r < n; r++) {
            double f = A[r][i] / A[i][i];
            for (int k = i; k <= n; k++) A[r][k] -= f * A[i][k];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        double sum = A[i][n];
        for (int k = i + 1; k < n; k++) sum -= A[i][k] * x[k];
        x[i] = sum / A[i][i];
    }
}

typedef struct { const Params *p; const Road *rd; double ux, uz, d0, N0; } Ctx;

/* Computes derivatives; also returns frame force on body and tire force magnitude. */
static void deriv(const Ctx *c, const State *y, State *dy, double *Fwb_x, double *Fwb_z, double *Ft_mag,
                  double *axb)
{
    const Params *p = c->p;
    int bush = p->kb > 0;
    double xb = bush ? y->xb : 0, xbd = bush ? y->xbd : 0;
    double wx = y->X + xb + y->s * c->ux, wz = y->Z + y->s * c->uz;
    double wvx = y->Xd + xbd + y->sd * c->ux, wvz = y->Zd + y->sd * c->uz;
    double Ftx, Ftz, tau;
    tire_forces(p, c->rd, wx, wz, wvx, wvz, y->om, &Ftx, &Ftz, &tau);

    double Fsp = -p->ks * (y->s + c->d0) - p->cs * y->sd;
    if (y->s > p->s_j) Fsp -= p->kbs * (y->s - p->s_j) + p->cbs * fmax(y->sd, 0);
    if (y->s < -p->s_r) Fsp += p->kbs * (-p->s_r - y->s) - p->cbs * fmin(y->sd, 0);
    double Fb = bush ? (-p->kb * xb - p->cb * xbd) : 0;

    double Mt = p->ms + p->mu_m, m = p->mu_m, g = p->g, ux = c->ux, uz = c->uz;
    double Qx = Ftx, Qz = Ftz - Mt * g, Qb = Ftx + Fb;
    double Qs = Ftx * ux + Ftz * uz - m * g * uz + Fsp;
    double Xdd = 0, Zdd = 0, xbdd = 0, sdd = 0;
    double A[4][5], sol[4];
    if (p->rail && !bush) {           /* q = (X, s) */
        double a[4][5] = {{Mt, m * ux, Qx}, {m * ux, m, Qs}};
        memcpy(A, a, sizeof a); solve(2, A, sol); Xdd = sol[0]; sdd = sol[1];
    } else if (p->rail && bush) {     /* q = (X, xb, s) */
        double a[4][5] = {{Mt, m, m * ux, Qx}, {m, m, m * ux, Qb}, {m * ux, m * ux, m, Qs}};
        memcpy(A, a, sizeof a); solve(3, A, sol); Xdd = sol[0]; xbdd = sol[1]; sdd = sol[2];
    } else if (!bush) {               /* q = (X, Z, s) */
        double a[4][5] = {{Mt, 0, m * ux, Qx}, {0, Mt, m * uz, Qz}, {m * ux, m * uz, m, Qs}};
        memcpy(A, a, sizeof a); solve(3, A, sol); Xdd = sol[0]; Zdd = sol[1]; sdd = sol[2];
    } else {                          /* q = (X, Z, xb, s) */
        double a[4][5] = {{Mt, 0, m, m * ux, Qx}, {0, Mt, 0, m * uz, Qz}, {m, 0, m, m * ux, Qb},
                          {m * ux, m * uz, m * ux, m, Qs}};
        memcpy(A, a, sizeof a); solve(4, A, sol); Xdd = sol[0]; Zdd = sol[1]; xbdd = sol[2]; sdd = sol[3];
    }
    dy->X = y->Xd; dy->Z = y->Zd; dy->s = y->sd; dy->xb = bush ? y->xbd : 0;
    dy->Xd = Xdd; dy->Zd = Zdd; dy->sd = sdd; dy->xbd = xbdd;
    dy->om = tau / p->Iw;

    /* Force from wheel assembly on body: Ft + wheel gravity - m * wheel accel */
    double wax = Xdd + xbdd + sdd * ux, waz = Zdd + sdd * uz;
    if (Fwb_x) *Fwb_x = Ftx - m * wax;
    if (Fwb_z) *Fwb_z = Ftz - m * g - m * waz;
    if (Ft_mag) *Ft_mag = sqrt(Ftx * Ftx + Ftz * Ftz);
    if (axb) *axb = Xdd;
}

static void axpy(State *o, const State *a, double h, const State *b) {
    o->X = a->X + h * b->X; o->Z = a->Z + h * b->Z; o->s = a->s + h * b->s;
    o->Xd = a->Xd + h * b->Xd; o->Zd = a->Zd + h * b->Zd; o->sd = a->sd + h * b->sd;
    o->om = a->om + h * b->om;
    o->xb = a->xb + h * b->xb; o->xbd = a->xbd + h * b->xbd;
}

static Result run(const Params *p, const Road *rd, double v, double theta_deg, double dt, int verbose)
{
    Ctx c; c.p = p; c.rd = rd;
    double th = theta_deg * M_PI / 180.0;
    c.ux = -sin(th); c.uz = cos(th);
    c.N0 = (p->ms + p->mu_m) * p->g;
    c.d0 = (c.N0 - p->mu_m * p->g) * c.uz / p->ks;

    State y;
    double pen0 = c.N0 / p->kt;
    y.X = rd->px[1] - 5.0 * p->R;   /* start 5 radii before the first feature */
    y.Z = p->R - pen0;              /* wheel center height at static (s = 0) */
    y.s = 0; y.xb = 0; y.xbd = 0; y.Xd = v; y.Zd = 0; y.sd = 0; y.om = -v / (p->R - pen0); /* pure rolling on compressed tire */
    double x_rec = rd->px[1] - 1.5 * p->R; /* record peaks only once the wheel is near the feature */

    /* settle check: static frame force should be (0, ms g) */
    Result res; memset(&res, 0, sizeof res);
    double Fs_z = p->ms * p->g;
    double x_end = rd->x_hit + 3.0 * p->R;
    double tmax = (x_end - y.X) / fmax(v, 0.3) * 3.0 + 0.5;
    double t = 0;
    while (t < tmax) {
        State k1, k2, k3, k4, tmp;
        double fbx, fbz, ftm, axb;
        deriv(&c, &y, &k1, &fbx, &fbz, &ftm, &axb);
        /* record */
        int rec = (y.X + y.xb + y.s * c.ux) > x_rec;
        double dfx = fbx, dfz = fbz - Fs_z;
        double mag = sqrt(dfx * dfx + dfz * dfz);
        if (rec) {
            if (-dfx > res.peak_back) res.peak_back = -dfx;
            if (mag > res.peak_res) res.peak_res = mag;
            if (dfz > res.peak_up) res.peak_up = dfz;
            if (ftm > res.peak_tire) res.peak_tire = ftm;
            if (-axb > res.peak_acc_x) res.peak_acc_x = -axb;
            if (y.s > res.max_s) res.max_s = y.s;
            if (fabs(y.xb) > res.max_xb) res.max_xb = fabs(y.xb);
            if (y.s > p->s_j || y.s < -p->s_r) res.bottomed = 1;
        }
        if (verbose && ((long)(t / dt)) % 200 == 0)
            printf("%.5f %.5f %.5f %.5f %.2f %.2f %.2f\n", t, y.X + y.s * c.ux, y.Z + y.s * c.uz, y.s, dfx, dfz, ftm);

        axpy(&tmp, &y, dt / 2, &k1); deriv(&c, &tmp, &k2, NULL, NULL, NULL, NULL);
        axpy(&tmp, &y, dt / 2, &k2); deriv(&c, &tmp, &k3, NULL, NULL, NULL, NULL);
        axpy(&tmp, &y, dt, &k3);     deriv(&c, &tmp, &k4, NULL, NULL, NULL, NULL);
        y.X  += dt / 6 * (k1.X + 2 * k2.X + 2 * k3.X + k4.X);
        y.Z  += dt / 6 * (k1.Z + 2 * k2.Z + 2 * k3.Z + k4.Z);
        y.s  += dt / 6 * (k1.s + 2 * k2.s + 2 * k3.s + k4.s);
        y.Xd += dt / 6 * (k1.Xd + 2 * k2.Xd + 2 * k3.Xd + k4.Xd);
        y.Zd += dt / 6 * (k1.Zd + 2 * k2.Zd + 2 * k3.Zd + k4.Zd);
        y.sd += dt / 6 * (k1.sd + 2 * k2.sd + 2 * k3.sd + k4.sd);
        y.om += dt / 6 * (k1.om + 2 * k2.om + 2 * k3.om + k4.om);
        y.xb += dt / 6 * (k1.xb + 2 * k2.xb + 2 * k3.xb + k4.xb);
        y.xbd += dt / 6 * (k1.xbd + 2 * k2.xbd + 2 * k3.xbd + k4.xbd);
        t += dt;
        if (y.X + y.xb + y.s * c.ux > x_end) break;
    }
    res.v_exit = y.Xd;
    return res;
}

int main(int argc, char **argv)
{
    if (argc >= 3 && strcmp(argv[1], "sweep") == 0) {
        Params p = strcmp(argv[2], "rig") == 0 ? rig_params() : car_params();
        double dt = argc >= 4 ? atof(argv[3]) : 5e-6;
        char line[256], road[16]; double depth, length, speed, theta, kb, cb;
        printf("road,depth_m,length_m,speed_mps,theta_deg,kb_N_per_m,peak_back_N,peak_res_N,peak_up_N,peak_tire_N,peak_decel_mps2,max_jounce_m,bottomed,v_exit,max_bushing_m\n");
        while (fgets(line, sizeof line, stdin)) {
            kb = 0; cb = 0;
            int nread = sscanf(line, "%15s %lf %lf %lf %lf %lf %lf", road, &depth, &length, &speed, &theta, &kb, &cb);
            if (nread < 5) continue;
            Params q = p; q.kb = kb; q.cb = cb;
            Road rd = make_road(road, depth, length);
            Result r = run(&q, &rd, speed, theta, dt, 0);
            printf("%s,%.4f,%.4f,%.3f,%.1f,%.0f,%.2f,%.2f,%.2f,%.2f,%.3f,%.5f,%d,%.4f,%.5f\n", road, depth, length, speed, theta, kb,
                   r.peak_back, r.peak_res, r.peak_up, r.peak_tire, r.peak_acc_x, r.max_s, r.bottomed, r.v_exit, r.max_xb);
            fflush(stdout);
        }
        return 0;
    }
    if (argc < 7) {
        fprintf(stderr, "usage: %s rig|car pothole|step depth length speed theta [dt] [verbose]\n", argv[0]);
        return 1;
    }
    Params p = strcmp(argv[1], "rig") == 0 ? rig_params() : car_params();
    Road rd = make_road(argv[2], atof(argv[3]), atof(argv[4]));
    double dt = argc >= 8 ? atof(argv[7]) : 5e-6;
    int verbose = argc >= 9 ? atoi(argv[8]) : 0;
    Result r = run(&p, &rd, atof(argv[5]), atof(argv[6]), dt, verbose);
    printf("peak_back=%.2f N  peak_res=%.2f N  peak_up=%.2f N  peak_tire=%.2f N  decel=%.2f  max_s=%.4f  bottomed=%d  v_exit=%.3f\n",
           r.peak_back, r.peak_res, r.peak_up, r.peak_tire, r.peak_acc_x, r.max_s, r.bottomed, r.v_exit);
    return 0;
}
