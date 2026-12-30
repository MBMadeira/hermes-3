/* Vacuum field of the W7-X standard configuration and field line tracing.
   Compiled by w7x.py. The field is calculated once from the coils (50 non-planar coils
   with equal currents) on a grid in R, Z and half a field period, then interpolated
   with cubic polynomials. The rest follows from the stellarator symmetry. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NS 240 /* segments per coil */
#define NR 141
#define NZ 169
#define NP 73
static float* B; /* B_R, B_phi, B_Z */

/* coils: Fourier coefficients in the format of simsopt/configs/W7-X.dat */
int make_field(const char* coils) {
  static double d[49][60];
  FILE* f = fopen(coils, "r");
  if (!f) {
    return 1;
  }
  char* l = malloc(100000);
  int nr = 0, nc = 0;
  while (fgets(l, 100000, f) && nr < 49) {
    nc = 0;
    for (char* t = strtok(l, ",\n"); t && nc < 60; t = strtok(NULL, ",\n")) {
      d[nr][nc++] = atof(t);
    }
    nr++;
  }
  if (nr < 49 || nc < 30) {
    return 2;
  }
  int N = 50 * NS;
  double *sx = malloc(6 * N * 8), *sy = sx + N, *sz = sy + N, *tx = sz + N, *ty = tx + N,
         *tz = ty + N;
  int k = 0;
  for (int c = 0; c < 5; c++) {
    double p[NS + 1][3];
    for (int i = 0; i <= NS; i++) {
      double t = 2 * M_PI * i / NS;
      for (int a = 0; a < 3; a++) {
        double s = d[0][6 * c + 2 * a + 1];
        for (int m = 1; m < nr; m++) {
          s += d[m][6 * c + 2 * a] * sin(m * t) + d[m][6 * c + 2 * a + 1] * cos(m * t);
        }
        p[i][a] = s;
      }
    }
    for (int per = 0; per < 5; per++) {
      for (int fl = 0; fl < 2; fl++) {
        double co = cos(2 * M_PI * per / 5), si = sin(2 * M_PI * per / 5),
               g = fl ? -1 : 1;
        for (int i = 0; i < NS; i++) {
          double a[3], b[3];
          for (int q = 0; q < 3; q++) {
            a[q] = p[i][q] * (q && fl ? -1 : 1);
            b[q] = p[i + 1][q] * (q && fl ? -1 : 1);
          }
          double ax = co * a[0] - si * a[1], ay = si * a[0] + co * a[1],
                 bx = co * b[0] - si * b[1], by = si * b[0] + co * b[1];
          sx[k] = .5 * (ax + bx);
          sy[k] = .5 * (ay + by);
          sz[k] = .5 * (a[2] + b[2]);
          tx[k] = g * (bx - ax);
          ty[k] = g * (by - ay);
          tz[k] = g * (b[2] - a[2]);
          k++;
        }
      }
    }
  }
  B = malloc(4L * 3 * NR * NZ * NP);
#pragma omp parallel for schedule(dynamic)
  for (int ip = 0; ip < NP; ip++) {
    for (int iz = 0; iz < NZ; iz++) {
      for (int ir = 0; ir < NR; ir++) {
        double ph = ip * 0.5 * M_PI / 180, R = 4.3 + 0.015 * ir, Z = -1.26 + 0.015 * iz,
               x = R * cos(ph), y = R * sin(ph), X = 0, Y = 0, W = 0;
#pragma omp simd reduction(+ : X, Y, W)
        for (int i = 0; i < N; i++) {
          double rx = x - sx[i], ry = y - sy[i], rz = Z - sz[i],
                 r2 = rx * rx + ry * ry + rz * rz, q = 1 / (r2 * sqrt(r2));
          X += q * (ty[i] * rz - tz[i] * ry);
          Y += q * (tz[i] * rx - tx[i] * rz);
          W += q * (tx[i] * ry - ty[i] * rx);
        }
        float* b = B + 3L * (ir + NR * (iz + (long)NZ * ip));
        b[0] = X * cos(ph) + Y * sin(ph);
        b[1] = -X * sin(ph) + Y * cos(ph);
        b[2] = W;
      }
    }
  }
  free(sx);
  free(l);
  return 0;
}
static inline void lag(double t, double* w) {
  w[0] = -t * (t - 1) * (t - 2) / 6;
  w[1] = (t + 1) * (t - 1) * (t - 2) / 2;
  w[2] = -(t + 1) * t * (t - 2) / 2;
  w[3] = (t + 1) * t * (t - 1) / 6;
}
/* Field at (R, Z, phi in degrees). Returns 1 outside the grid */
static int bf(double R, double Z, double pdeg, double* b) {
  double p = fmod(pdeg, 72.);
  if (p < 0) {
    p += 72.;
  }
  double fp = p / 0.5;
  int i0 = (int)floor(fp + 1e-9);
  double t = fp - i0;
  if (fabs(t) < 1e-9) {
    t = 0;
  }
  double wp[4];
  lag(t, wp);
  double s[3] = {0, 0, 0};
  for (int k = 0; k < 4; k++) {
    if (fabs(wp[k]) < 1e-12) {
      continue;
    }
    int ip = ((i0 - 1 + k) % 144 + 144) % 144;
    int m = ip > 72;
    double z = m ? -Z : Z;
    if (m) {
      ip = 144 - ip;
    }
    double fr = (R - 4.3) / 0.015, fz = (z + 1.26) / 0.015;
    int ir = floor(fr), iz = floor(fz);
    if (ir < 1 || iz < 1 || ir > NR - 3 || iz > NZ - 3) {
      return 1;
    }
    double wr[4], wz[4];
    lag(fr - ir, wr);
    lag(fz - iz, wz);
    double q[3] = {0, 0, 0};
    for (int a = 0; a < 4; a++) {
      for (int c = 0; c < 4; c++) {
        double w = wr[a] * wz[c];
        float* v = B + 3L * (ir - 1 + a + NR * (iz - 1 + c + (long)NZ * ip));
        q[0] += w * v[0];
        q[1] += w * v[1];
        q[2] += w * v[2];
      }
    }
    s[0] += wp[k] * (m ? -q[0] : q[0]);
    s[1] += wp[k] * q[1];
    s[2] += wp[k] * q[2];
  }
  b[0] = s[0];
  b[1] = s[1];
  b[2] = s[2];
  return 0;
}
static int rhs(double* y, double p, double* d) {
  double b[3];
  if (bf(y[0], y[1], p, b)) {
    return 1;
  }
  double R = y[0];
  d[0] = R * b[0] / b[1];
  d[1] = R * b[2] / b[1];
  d[2] = R * sqrt(1 + (b[0] * b[0] + b[2] * b[2]) / (b[1] * b[1]));
  return 0;
}
// integrate n steps of 1 deg*dir, y={R,Z,l}; store R,Z,l every `every` steps
int trace(double R, double Z, double p0, int n, int dir, int every, double* out) {
  double y[3] = {R, Z, 0}, h = dir * M_PI / 180;
  int m = 0;
  for (int i = 0; i < n; i++) {
    double p = p0 + dir * i, k1[3], k2[3], k3[3], k4[3], u[3];
    if (rhs(y, p, k1)) {
      return m;
    }
    for (int a = 0; a < 3; a++) {
      u[a] = y[a] + .5 * h * k1[a];
    }
    if (rhs(u, p + .5 * dir, k2)) {
      return m;
    }
    for (int a = 0; a < 3; a++) {
      u[a] = y[a] + .5 * h * k2[a];
    }
    if (rhs(u, p + .5 * dir, k3)) {
      return m;
    }
    for (int a = 0; a < 3; a++) {
      u[a] = y[a] + h * k3[a];
    }
    if (rhs(u, p + dir, k4)) {
      return m;
    }
    for (int a = 0; a < 3; a++) {
      y[a] += h * (k1[a] + 2 * k2[a] + 2 * k3[a] + k4[a]) / 6;
    }
    if ((i + 1) % every == 0) {
      out[3 * m] = y[0];
      out[3 * m + 1] = y[1];
      out[3 * m + 2] = fabs(y[2]);
      m++;
    }
  }
  return m;
}
void many(int N, double* R, double* Z, double p0, int n, int dir, int every, double* out,
          int* cnt) {
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < N; i++) {
    cnt[i] = trace(R[i], Z[i], p0, n, dir, every, out + 3L * (n / every) * i);
  }
}
// grad ln B (R, phi, Z components) and b at points
void geomB(int N, double* R, double* Z, double* pdeg, double* out) {
#pragma omp parallel for
  for (int i = 0; i < N; i++) {
    double b[3], h = 2e-3, hp = .25;
    double* o = out + 7L * i;
    if (bf(R[i], Z[i], pdeg[i], b)) {
      for (int a = 0; a < 7; a++) {
        o[a] = NAN;
      }
      continue;
    }
    double B0 = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
    for (int a = 0; a < 3; a++) {
      o[a] = b[a] / B0;
    }
    o[6] = B0;
    double q[2];
    for (int a = 0; a < 3; a++) {
      for (int s = 0; s < 2; s++) {
        double d = s ? 1 : -1;
        if (bf(R[i] + (a == 0) * d * h, Z[i] + (a == 2) * d * h,
               pdeg[i] + (a == 1) * d * hp, b)) {
          q[s] = NAN;
          continue;
        }
        q[s] = .5 * log(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
      }
      o[3 + a] = (q[1] - q[0]) / (a == 1 ? 2 * hp * M_PI / 180 * R[i] : 2 * h);
    }
  }
}
