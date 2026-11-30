#include <algorithm>
#include <cassert>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <vector>
#include "main.h"
#include "basecalling.h"

static float avg(const float* a, int n)
{
    double r = 0.;
    for (int i = 0; i < n; i++) r += a[i];
    return (float)(r/n);
}

static float vmax(const float* a, int n)
{
    assert(n >= 1);
    float m = a[0];
    for (int i = 1; i < n; i++) if (a[i] > m) m = a[i];
    return m;
}

static float vmin(const float* a, int n)
{
    assert(n >= 1);
    float m = a[0];
    for (int i = 1; i < n; i++) if (a[i] < m) m = a[i];
    return m;
}

static int linreg(float* x, float* y, int n, float* g, float* b)
{
    assert(n > 1);
    *g = 0.f;
    *b = 0.f;
    if (fabs(vmax(x, n) - vmin(x, n)) < 1.e-12) return 1;
    double sx = 0., sy = 0., sxx = 0., syx = 0.;
    for (int i = 0; i < n; i++) {
        sx += x[i];
        sxx += x[i] * x[i];
        sy += y[i];
        syx += y[i] * x[i];
    }
    double d = (n * sxx) - (sx * sx);
    if (fabs(d) < 1.e-12) return 1;
    *g = (float)((n * syx - sx * sy) / d);
    *b = (float)((sy - (*g) * sx) / n);
    return 0;
}



struct binpar {
    int   nb    = 20;
    float qx_hi = 0.97;
    float qx_lo = 0.70;
    float fx_hi = 1.;
    float fx_lo = 0.2;
    float qy    = 0.3;
};

class mat {
public:
    int rows, cols;
    float* data;
    mat(int r = 4, int c = 4) : rows(r), cols(c), data(new float[r*c]()) {}
    mat(const mat& o) : rows(o.rows), cols(o.cols), data(new float[o.rows*o.cols]) {
        memcpy(data, o.data, rows*cols*sizeof(float));
    }
    mat& operator=(const mat& o) {
        if (this != &o) {
            delete [] data;
            rows = o.rows; cols = o.cols;
            data = new float[rows*cols];
            memcpy(data, o.data, rows*cols*sizeof(float));
        }
        return *this;
    }
    ~mat() { delete [] data; }
    void identity_matrix() {
        for (int i = 0; i < rows*cols; i++) data[i] = 0.f;
        for (int i = 0; i < rows && i < cols; i++) data[i*cols+i] = 1.f;
    }
    mat inverse() const {
        mat r(rows, cols);
        inv(data, r.data, rows);
        return r;
    }
    float det() const {
        float* a = new float[rows*rows];
        memcpy(a, data, rows*rows*sizeof(float));
        int* idx = new int[rows];
        float d = 1.f;
        float v = 0.f;
        if (!lu(a, rows, idx, &d)) {
            v = d;
            for (int i = 0; i < rows; i++) v *= a[i*rows+i];
        }
        delete [] a;
        delete [] idx;
        return v;
    }
    mat operator*(const mat& b) const {
        mat r(rows, b.cols);
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < b.cols; j++) {
                float s = 0.f;
                for (int k = 0; k < cols; k++) s += data[i*cols+k] * b.data[k*b.cols+j];
                r.data[i*b.cols+j] = s;
            }
        return r;
    }
    mat operator*(float f) const {
        mat r(*this);
        for (int i = 0; i < rows*cols; i++) r.data[i] *= f;
        return r;
    }
};

struct scale_fail {};

#define SIGNUM(x) ((x) >= 0.f ? 1.f : -1.f);

static void bracket(float (*f)(float, void*), void* args, float* xa, float* xb, float* xc,
                    float* fa, float* fb, float* fc)
{
    float xx, xl, fx, t;
    *fa = (*f)(*xa, args);
    *fb = (*f)(*xb, args);
    if (*fb > *fa) {
        t = *xa; *xa = *xb; *xb = t;
        t = *fb; *fb = *fa; *fa = t;
    }
    *xc = (*xb) + 1.618034f * (*xb - *xa);
    *fc = (*f)(*xc, args);
    while (*fb > *fc) {
        float f1 = (*xb - *xa) * (*fb - *fc);
        float f2 = (*xb - *xc) * (*fb - *fa);
        float df = f2 - f1;
        if (fabs(df) < 1.0e-20) df = 1.0e-20 * SIGNUM(df);
        xx = (*xb) - ((*xb - *xc) * f2 - (*xb - *xa) * f1) / (2.f * df);
        xl = (*xb) + 100.f * (*xc - *xb);
        if ((*xb < xx) && (xx < *xc)) {
            fx = (*f)(xx, args);
            if (fx < *fc) {
                *xa = (*xb); *xb = xx;
                *fa = (*fb); *fb = fx;
                return;
            } else if (fx > *fb) {
                *xc = xx; *fc = fx;
                return;
            }
            xx = (*xc) + 1.618034f * (*xc - *xb);
            fx = (*f)(xx, args);
        } else if ((*xc < xx) && (xx < xl)) {
            fx = (*f)(xx, args);
            if (fx < *fc) {
                *xb = *xc; *xc = xx;
                xx = *xc + 1.618034f * (*xc - *xb);
                *fb = *fc; *fc = fx;
                fx = (*f)(xx, args);
            }
        } else if ((xx <= xl) && (xl <= *xc)) {
            xx = xl;
            fx = (*f)(xx, args);
        } else {
            xx = (*xc) + 1.618034f * (*xc - *xb);
            fx = (*f)(xx, args);
        }
        *xa = *xb; *xb = *xc; *xc = xx;
        *fa = *fb; *fb = *fc; *fc = fx;
    }
}

static int brent(float (*f)(float, void*), void* args, float* xb3, float xtol,
                 float* xmin, float* fmin, int* nc)
{
    float xl = (xb3[0] < xb3[2] ? xb3[0] : xb3[2]);
    float xr = (xb3[0] > xb3[2] ? xb3[0] : xb3[2]);
    float xb, x2, xp, fb, f2, fp, xc, fc;
    float xps = 0., xs = 0.;
    xb = x2 = xp = xb3[1];
    fb = f2 = fp = (*f)(xb3[1], args);
    *nc += 1;

    for (int it = 0; it < 50; it++) {
        float xm = (xr + xl)/2.f;
        float xi = (xr - xl);
        float tol = xtol * fabs(xb) + 1.e-10f;
        if (fabs(xb - xm) + xi/2.f <= 2.f*tol) {
            *xmin = xb;
            *fmin = fb;
            return 0;
        }
        int golden = 1;
        if (fabs(xps) > tol) {
            float a1 = xb - xp, a2 = xb - x2;
            float b1 = fb - fp, b2 = fb - f2;
            float num = a1*a1*b2 - a2*a2*b1;
            float den = 2.f*(a1*b2 - a2*b1);
            if (den != 0.f) {
                float ns = -num/den;
                float nx = xb + ns;
                if ((fabs(ns) < 0.5f * fabs(xps)) && (nx > xl) && (nx < xr)) {
                    golden = 0;
                    xps = xs;
                    xs = ns;
                    if ((nx - xl < 2.f*tol) || (xr - nx < 2.f*tol))
                        xs = tol * SIGNUM(xm - xb);
                }
            }
        }
        if (golden) {
            xps = (xb >= xm ? xl-xb : xr-xb);
            xs = 0.3819660f * xps;
        }
        if (fabs(xs) < tol)
            xs = tol * SIGNUM(xs);

        xc = xb + xs;
        fc = (*f)(xc, args); *nc += 1;

        if (fc <= fb) {
            if (xc >= xb) xl = xb;
            else          xr = xb;
            xp = x2; x2 = xb; xb = xc;
            fp = f2; f2 = fb; fb = fc;
        } else {
            if (xc < xb) xl = xc;
            else         xr = xc;
            if ((fc <= f2) || (x2 == xb)) {
                xp = x2; x2 = xc;
                fp = f2; f2 = fc;
            } else if ((fc <= fp) || (xp == xb) || (xp == x2)) {
                xp = xc;
                fp = fc;
            }
        }
    }
    *xmin = xb;
    *fmin = fb;
    return 1;
}

static void sort_f(float* a, size_t n)
{
    std::vector<float> v(a, a + n);
    std::sort(v.begin(), v.end());
    if (n) memcpy(a, &v[0], n * sizeof(float));
}

struct vi { float v; size_t i; };
static bool operator<(const vi& a, const vi& b) { return a.v < b.v; }

static void sort_idx(const float* a, size_t* idx, size_t n)
{
    std::vector<vi> v(n);
    for (size_t i = 0; i < n; i++) { v[i].v = a[i]; v[i].i = i; }
    std::sort(v.begin(), v.end());
    for (size_t i = 0; i < n; i++) idx[i] = v[i].i;
}

static float uni()
{
    return (float)rand()/(RAND_MAX+1.0f);
}

static float normal()
{
    static int have = 0;
    static float s = 0.;
    if (have) {
        have = 0;
        return s;
    }
    float a, b, r, t;
    do {
        a = -1. + 2. * uni();
        b = -1. + 2. * uni();
        r = a*a + b*b;
    } while ((r >= 1.) || (r == 0.));
    t = sqrt(-2. * log(r) / r);
    have = 1;
    s = a * t;
    return b * t;
}

static void randn(float* z, int n)
{
    for (int i = 0; i < n; i++) z[i] = normal();
}

static float bin_y(const float* d, int a, int b, const binpar& bp)
{
    int n = b - a;
    float* t = new float[n];
    memcpy(t, d + a, n * sizeof(float));
    sort_f(t, size_t(n));
    float v = t[(int)(bp.qy * n)];
    delete [] t;
    return v;
}

static void bin_xy(int r, int ni, int nk, const float* y, float* xr, float** ys, const binpar& bp)
{
    float* yr = new float[ni];
    for (int i = 0; i < ni; i++) yr[i] = y[r + i * nk];

    size_t* idx = new size_t[ni];
    sort_idx(yr, idx, size_t(ni));
    float lo = yr[idx[(int)(bp.qx_lo * ni)]];
    float hi = yr[idx[(int)(bp.qx_hi * ni)]];
    if (bp.fx_hi > 0.) hi = bp.fx_hi * hi;
    if (bp.fx_lo > 0.) lo = bp.fx_lo * hi;

    for (int b = 0; b < bp.nb; b++)
        xr[b] = lo + (b + 0.5) * (hi - lo) / bp.nb;

    std::vector<int> s(nk-1);
    for (int k = 0, a = 0; k < nk; k++)
        if (k != r) s[a++] = k;

    std::vector<float*> ysr(nk-1);
    for (int a = 0; a < nk-1; a++) ysr[a] = new float[ni * nk];
    int* occ = new int[bp.nb];

    int off = 0;
    while (yr[idx[off]] < lo) off++;
    int tot = 0;
    int bi = off;
    for (int b = 0; b < bp.nb; b++) {
        float xmax = lo + (b + 1) * (hi - lo) / bp.nb;
        while (yr[idx[bi]] < xmax) {
            for (int a = 0; a < nk-1; a++)
                ysr[a][bi-off] = y[s[a] + idx[bi] * nk];
            bi++;
        }
        int c = bi - off - tot;
        occ[b] = c;
        tot += c;
    }

    int a0 = 0;
    for (int b = 0; b < bp.nb; b++) {
        int a1 = a0 + occ[b];
        for (int a = 0; a < nk - 1; a++)
            ys[a][b] = bin_y(ysr[a], a0, a1, bp);
        a0 = a1;
    }

    delete [] yr;
    for (int a = 0; a < nk-1; a++) delete [] ysr[a];
    delete [] idx;
    delete [] occ;
}

struct l1_args {
    int n;
    float* x;
    float* y;
};

static float l1(float m, void* pv)
{
    l1_args* p = (l1_args*)pv;
    float s = 0.0;
    for (int i = 0; i < p->n; i++) s += fabs(m * p->x[i] - p->y[i]);
    return s;
}

static void l1fit(const float* x, const float* y, int nb, float* m)
{
    l1_args a;
    a.n = nb;
    a.x = new float[nb];
    a.y = new float[nb];
    memcpy(a.x, x, nb * sizeof(float));
    memcpy(a.y, y, nb * sizeof(float));
    float xb[3], yb[3];
    xb[0] = (float)1 / 2.0;
    xb[1] = 2.f;
    xb[2] = 0.f;
    bracket(l1, (void*)&a, &xb[0], &xb[1], &xb[2], &yb[0], &yb[1], &yb[2]);
    int nc;
    float xmin, fmin;
    brent(l1, (void*)&a, xb, 2.0e-3, &xmin, &fmin, &nc);
    *m = xmin;
    delete [] a.x;
    delete [] a.y;
}

static void split_max(const float* y, int ni, int nk, std::vector<float*>& d, std::vector<int>& nd)
{
    for (int k = 0; k < nk; k++) nd[k] = 0;
    for (int i = 0; i < ni; ++i) {
        int km = 0;
        float mx = y[i * nk];
        for (int k = 0; k < nk; k++)
            if (y[i * nk + k] > mx) { mx = y[i * nk + k]; km = k; }
        d[km][nd[km]] = mx;
        nd[km]++;
    }
}

static void drop_low(const float* d, int n, float* df, int* nf)
{
    int hi = int(0.9 * (n + 1));
    float th = (0.1 * d[(hi-1)]);
    int j = 0;
    for (int i = 0; i < n; i++)
        if (d[i] > th) df[j++] = d[i];
    *nf = j;
}

static void apply_m(const float* y, int ni, int nk, const mat& m, float* yc)
{
    mat a(4, 1);
    mat b(4, 1);
    mat mi;
    mi = m.inverse();
    for (int i = 0; i < ni; ++i) {
        for (int k = 0; k < nk; ++k) a.data[k] = y[k + i * nk];
        b = mi * a;
        for (int k = 0; k < nk; ++k) yc[k + i * nk] = b.data[k];
    }
}

static void nonzero(const float* y, float* yo, int nk, int ni, int* nio)
{
    *nio = 0;
    for (int i = 0; i < ni; i++) {
        int ok = 0;
        for (int k = 0; k < nk; k++)
            if (y[i*nk+k] != 0.) { ok = 1; break; }
        if (ok) {
            for (int k = 0; k < nk; k++) yo[(*nio) * nk + k] = y[i*nk+k];
            (*nio)++;
        }
    }
}

static void fit_m(const float* y, int ni, int nk, mat& m, const binpar sp)
{
    float* xr = new float[sp.nb];
    float** ys = new float*[nk - 1];
    for (int r = 0; r < nk - 1; r++) ys[r] = new float[sp.nb];

    float* off = new float[nk * (nk-1)];
    for (int a = 0; a < nk * (nk-1); ++a) off[a] = 0.0;

    for (int r = 0; r < nk; ++r) {
        bin_xy(r, ni, nk, y, xr, ys, sp);
        for (int s = 0; s < nk-1; s++)
            l1fit(xr, ys[s], sp.nb, &off[s + r * (nk - 1)]);
    }

    int a = 0;
    for (int c = 0; c < m.cols; ++c)
        for (int r = 0; r < m.rows; ++r) {
            if (r == c) m.data[c + r * m.cols] = 1.;
            else { m.data[c + r * m.cols] = off[a]; a++; }
        }

    delete [] xr;
    for (int r = 0; r < nk - 1; r++) delete [] ys[r];
    delete [] ys;
    delete [] off;
}

struct ks_args {
    std::vector<float> d1;
    std::vector<float> d2;
};

static float cdf(const float v, const std::vector<float>& d)
{
    int idx = std::distance(d.begin(), std::lower_bound(d.begin(), d.end(), v));
    return float(idx) / d.size();
}

static float ks(float x, void* pv)
{
    ks_args* p = (ks_args*)pv;
    float d = 0.f, fo = 0.f;
    for (int i = 0; i < int(p->d1.size()); i++) {
        float fn = (float)(i + 1) / (p->d1.size());
        float ff = cdf(x * p->d1[i], p->d2);
        float dt = std::max(fabs(fo - ff), fabs(fn - ff));
        if (dt > d) d = dt;
        fo = fn;
    }
    return d;
}

static float scale_d(const float* d1, int n1, const float* d2, int n2)
{
    ks_args a;
    a.d1.resize(n1);
    a.d2.resize(n2);
    memcpy(&(a.d1[0]), d1, n1 * sizeof(float));
    memcpy(&(a.d2[0]), d2, n2 * sizeof(float));
    float xb[3], yb[3];
    xb[0] = (float)1 / 2.0;
    xb[1] = 2.f;
    xb[2] = 0.f;
    bracket(ks, (void*)&a, &xb[0], &xb[1], &xb[2], &yb[0], &yb[1], &yb[2]);
    int nc = 0;
    float xmin, fmin;
    float xtol = 2.0e-3;
    brent(ks, (void*)&a, xb, xtol, &xmin, &fmin, &nc);
    return xmin;
}

static void scale_cols(std::vector<float*>& d, const std::vector<int>& nd, const mat& mu, mat& ms)
{
    int nk = int(nd.size());
    assert(nk > 0);
    std::vector<float> sf(nk, 1.);
    mat mi;
    try {
        int bad = 0;
        for (int k = 0; k < nk; k++)
            if (nd[k] < 100) bad = 1;
        if (bad) {
            throw scale_fail();
        }
        for (int k = 1; k < nk; k++)
            sf[k] = scale_d(d[0], nd[0], d[k], nd[k]);
        mi = mu.inverse();
    }
    catch (scale_fail&) {
        mi.identity_matrix();
    }
    for (int r = 0; r < mi.rows; ++r)
        for (int c = 0; c < mi.cols; ++c)
            mi.data[c + r * mi.cols] /= sf[r];
    ms = mi.inverse();
}

static void scale_m(const float* y, int ni, int nk, mat& mu, mat& mn)
{
    float* yc = new float[ni * nk];
    apply_m(y, ni, nk, mu, yc);

    std::vector<int>    nd(nk);
    std::vector<float*> d(nk);
    for (int k = 0; k < nk; k++) d[k] = new float[ni];
    split_max(yc, ni, nk, d, nd);
    delete [] yc;

    for (int k = 0; k < nk; k++) sort_f(d[k], size_t(nd[k]));

    std::vector<int>    ndf(nk);
    std::vector<float*> df(nk);
    for (int k = 0; k < nk; k++) df[k] = new float[ni];
    for (int k = 0; k < nk; k++) drop_low(d[k], nd[k], df[k], &ndf[k]);
    for (int k = 0; k < nk; k++) delete [] d[k];

    mat ms;
    scale_cols(df, ndf, mu, ms);

    float f = 1.0 / pow(fabs(ms.det()), 1.0 / ms.rows);
    mn = ms * f;

    for (int k = 0; k < nk; k++) delete [] df[k];
}

struct cifdata {
    uint8_t version;
    uint8_t datasize;
    uint16_t firstcycle;
    uint16_t ncycle;
    uint32_t ncluster;
};

typedef union { int8_t* i8; int16_t* i16; int32_t* i32; } encint;

static cifdata* cif_head(FILE* fp)
{
    cifdata* h = (cifdata*)malloc(sizeof(cifdata));
    if (!h) return NULL;
    char str[4] = {0};
    fread(&str, 3, 1, fp);
    if (strncmp(str, "CIF", 3)) { free(h); return NULL; }
    fread(&h->version, 1, 1, fp);
    fread(&h->datasize, 1, 1, fp);
    fread(&h->firstcycle, 2, 1, fp);
    fread(&h->ncycle, 2, 1, fp);
    fread(&h->ncluster, 4, 1, fp);
    return h;
}

static encint cif_raw(FILE* fp, uint32_t nv, uint8_t nb, encint v)
{
    assert(1 == nb || 2 == nb || 4 == nb);
    assert(nv > 0);
    if (nb != 0 && nv > (std::numeric_limits<size_t>::max)() / nb) return v;
    size_t bytes = (size_t)nv * nb;
    if (v.i8 == nullptr) {
        v.i8 = (int8_t*)calloc(nv, nb);
        if (!v.i8) return v;
    }
    if (fread(v.i8, 1, bytes, fp) != bytes) {
        free(v.i8);
        v.i8 = nullptr;
    }
    return v;
}

float* read_cif(const char* root, uint32_t lane, uint32_t tile, uint32_t j,
                uint32_t* ni, int* err)
{
    *err = 0;
    *ni = 0;
    char path[512];
    snprintf(path, sizeof(path), "%s/L00%u/C%u.1/s_%u_%u.cif", root, lane, j, lane, tile);
    FILE* fp = fopen(path, "rb");
    if (!fp) { *err = 1; return nullptr; }
    cifdata* h = cif_head(fp);
    if (!h) { fclose(fp); *err = 2; return nullptr; }

    uint32_t n = h->ncluster;
    uint8_t nb = h->datasize;
    *ni = n;
    encint raw = {.i8 = nullptr};
    raw = cif_raw(fp, 4 * n * h->ncycle, nb, raw);
    fclose(fp);
    if (!raw.i8) { free(h); *err = 3; return nullptr; }

    float* y = new float[n * 4];
    for (uint32_t i = 0; i < n; ++i)
        for (uint32_t k = 0; k < 4; ++k) {
            uint32_t src = k * n + i;
            uint32_t dst = i * 4 + k;
            switch (nb) {
                case 1: y[dst] = (float)raw.i8[src];  break;
                case 2: y[dst] = (float)raw.i16[src]; break;
                case 4: y[dst] = (float)raw.i32[src]; break;
            }
        }
    free(raw.i8);
    free(h);
    return y;
}


float* eye(int n)
{
    float* m = new float[n*n];
    for (int i = 0; i < n*n; i++) m[i] = 0.;
    for (int i = 0; i < n; i++) m[i*n+i] = 1.;
    return m;
}

void fill(float* a, int n, float v)
{
    for (int i = 0; i < n; i++) a[i] = v;
}


void inv(const float* m, float* mi, int n)
{
    int i, j;
    for (i = 0; i < n * n; i++) mi[i] = m[i];
    float nrm = 0.;
    for (i = 0; i < n; i++) nrm += mi[i * n + i];
    nrm /= (float)n;
    for (i = 0; i < n * n; i++) mi[i] /= nrm;

    int* idx = new int[n];
    lu(mi, n, idx);
    float* id = new float[n * n];
    for (i = 0; i < n * n; i++) id[i] = 0.;
    for (i = 0; i < n; i++) id[i * n + i] = 1.;
    float* x = new float[n * n];
    lu_solve(mi, idx, n, id, x, n);
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++)
            mi[i * n + j] = x[i * n + j] / nrm;
    delete [] x;
    delete [] id;
    delete [] idx;
}

int chol(float* a, int n)
{
    for (int j = 0; j < n; j++) {
        if (j > 0) {
            for (int i = j; i < n; i++) {
                float sum = 0.;
                for (int k = 0; k < j; k++) sum += a[i*n+k] * a[j*n+k];
                a[i*n+j] -= sum;
            }
        }
        if (a[j*n+j] <= 0.) {
            return 1;
        }
        float sq = (float)sqrt(a[j*n+j]);
        for (int i = j; i < n; i++) a[i*n+j] /= sq;
    }
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++)
            a[i*n+j] = 0.;
    return 0;
}

int lu(float* a, int n, int* idx, float* d)
{
    float* sc = new float[n];
    *d = 1.0f;
    for (int i = 0; i < n; i++) idx[i] = i;
    for (int i = 0; i < n; i++) {
        float mx = (float)fabs(a[i*n+0]);
        for (int j = 1; j < n; j++) {
            float v = (float)fabs(a[i*n+j]);
            if (v > mx) mx = v;
        }
        if (fabs(mx) < 1.e-20) { delete [] sc; return 1; }
        sc[i] = 1. / mx;
    }
    for (int j = 0; j < n-1; j++) {
        float mx = sc[j] * (float)fabs(a[j*n+j]);
        int imax = j;
        for (int i = j+1; i < n; i++)
            if (sc[i] * (float)fabs(a[i*n+j]) > mx) {
                mx = sc[i] * (float)fabs(a[i*n+j]);
                imax = i;
            }
        if (j != imax) {
            for (int k = 0; k < n; k++) {
                float t = a[imax*n+k];
                a[imax*n+k] = a[j*n+k];
                a[j*n+k] = t;
            }
            *d = -(*d);
            sc[imax] = sc[j];
            int it = idx[imax];
            idx[imax] = idx[j];
            idx[j] = it;
        }
        if (fabs(a[j*n+j]) > 1.e-20) {
            for (int i = j+1; i < n; i++) a[i*n+j] /= a[j*n+j];
            for (int i = j+1; i < n; i++)
                for (int l = j+1; l < n; l++)
                    a[i*n+l] -= a[i*n+j] * a[j*n+l];
        }
    }
    delete [] sc;
    return 0;
}

int lu(float* a, int n, int* idx)
{
    float d;
    return lu(a, n, idx, &d);
}

int lu_solve(float* a, int* idx, int n, float* b, float* x, int n2)
{
    for (int k = 0; k < n2; k++) {
        for (int i = 0; i < n; i++) x[i*n2+k] = b[idx[i]*n2+k];
        int i2 = 0;
        while ((i2+1 < n) && (x[i2*n2+k] == 0.)) i2++;
        for (int i = i2+1; i < n; i++) {
            float sum = 0.;
            for (int j = i2; j < i; j++) sum += a[i*n+j] * x[j*n2+k];
            x[i*n2+k] -= sum;
        }
        for (int i = n-1; i >= 0; i--) {
            float sum = 0.;
            for (int j = i+1; j < n; j++) sum += a[i*n+j] * x[j*n2+k];
            x[i*n2+k] -= sum;
            if (fabs(a[i*n+i]) < 1.e-20) return 1;
            x[i*n2+k] /= a[i*n+i];
        }
    }
    return 0;
}

void mul_rows(float* out, const float* m, const float* y, int nk, int ni)
{
    assert(ni >= 0);
    assert(nk > 0);
    if (m != 0) {
        for (int i = 0; i < ni; i++)
            for (int j = 0; j < nk; j++) {
                out[i*nk+j] = 0.;
                for (int k = 0; k < nk; k++) out[i*nk+j] += m[j*nk+k] * y[i*nk+k];
            }
    } else {
        memcpy(out, y, ni * nk * sizeof(float));
    }
}


static void p_mat(float* P, int n, float p, float q)
{
    for (int i = 0; i < n*n; i++) P[i] = 0.;
    P[0] = 1.f-p-q;
    P[1] = q;
    for (int r = 1; r < n; r++) {
        P[r*n+0] = P[(r-1)*n+0] * p;
        P[r*n+1] = P[(r-1)*n+1] * p + P[(r-1)*n+0] * (1.f-p-q);
        for (int c = 2; c < n; c++)
            P[r*n+c] = P[(r-1)*n+c] * p + P[(r-1)*n+c-1] * (1.f-p-q) + P[(r-1)*n+c-2] * q;
    }
}

std::vector<pwin> pmodel::window(int j, int nj)
{
    std::vector<pwin> w;
    float* P  = new float[nj * nj];
    float* pi = new float[nj * nj];
    p_mat(P, nj, pq.p, pq.q);
    inv(P, pi, nj);
    for (int i = 0; i < nj; i++) {
        float v = pi[(j-1)*nj+i];
        if (fabs(v) > 0.01f) {
            pwin a;
            a.v = v;
            a.j = i;
            w.push_back(a);
        }
    }
    delete [] P;
    delete [] pi;
    return w;
}

void xmats::clear()
{
    for (iterator i = begin(); end() != i; ++i) delete [] *i;
    std::vector<float*>::clear();
}

int xmats::inv()
{
    int code = 0;
    float* mi = new float[nk * nk];
    for (int j = 0; j < int(size()); j++) {
        float* m = at(j);
        if (m != 0) {
            ::inv(m, mi, nk);
            at(j) = mi;
            mi = m;
        } else {
            code = j+1;
        }
    }
    delete [] mi;
    return code;
}

int xmats::apply(const float* y, float* yc, int ns, const int* idx, int nk0, int j, int j0) const
{
    assert(nk0 == nk);
    const float* m = at(j0 + j);
    if (m == nullptr) return j + j0 + 1;
    std::vector<float> t;
    const bool alias = (y == yc);
    if (alias) t.resize(nk0);
    for (int a = 0; a < ns; ++a) {
        const int   i      = idx[a];
        const float* src = &y[i * nk0];
        float* dst = &yc[i * nk0];
        const float* v = src;
        if (alias) {
            memcpy(t.data(), src, sizeof(float) * nk0);
            v = t.data();
        }
        for (int r = 0; r < nk0; ++r) {
            float acc = 0.0f;
            const float* mr = &m[r * nk0];
            for (int k = 0; k < nk0; ++k) acc += mr[k] * v[k];
            dst[r] = acc;
        }
    }
    return 0;
}

template<typename T>
static int quad(size_t n, const T* p)
{
    return std::max_element(p, p + n) - p;
}

template<typename T>
static void mv(size_t n, T* v, const T* m)
{
    T* d = new T[n];
    for (size_t i = 0; i < n; i++) {
        d[i] = 0.0;
        for (size_t j = 0; j < n; j++) d[i] += v[j] * m[j + i*n];
    }
    std::copy(d, d + n, v);
    delete [] d;
}

template<typename T>
static void mtv(size_t n, T* v, const T* m)
{
    T* d = new T[n];
    for (size_t i = 0; i < n; i++) {
        d[i] = 0.0;
        for (size_t j = 0; j < n; j++) d[i] += v[j] * m[i + j*n];
    }
    std::copy(d, d + n, v);
    delete [] d;
}

template<typename T>
static float dist(size_t n, const T* mu, const T* l, const T* li, T* out)
{
    size_t b = quad(n, mu);
    int nd = 0;
    for (size_t i = 0; i < n; i++) {
        if (i == b) continue;
        T* h = new T[n];
        std::fill(h, h + n, 0.0);
        h[b] = 1.0 / sqrt(2.0);
        h[i] = -1.0 / sqrt(2.0);
        double dot = 0.0;
        for (size_t k = 0; k < n; k++) dot += h[k] * mu[k];
        mtv(n, h, l);
        double mag = 0.0;
        for (size_t k = 0; k < n; k++) mag += h[k]*h[k];
        mag = sqrt(mag);
        T d = dot / mag;
        out[nd++] = fabs(d);
        delete [] h;
    }
    T* mt = new T[n];
    std::copy(mu, mu + n, mt);
    mv(n, mt, li);
    double mm = 0.0;
    for (size_t k = 0; k < n; k++) mm += mt[k] * mt[k];
    mm = sqrt(mm);
    delete [] mt;
    return mm;
}

template<typename T>
static T pofd(T d)
{
    return 0.5 * (1.0 + erf(fabs(d)/sqrt(2.0)));
}

qscore::qscore(int ns0, int nk0, float qmax0)
{
    ns = ns0;
    nk = nk0;
    qmax = qmax0;
    z = new float[ns*nk];
    draw();
}

qscore::~qscore()
{
    delete [] z;
}

void qscore::draw(unsigned int seed)
{
    srand(seed);
    randn(z, ns*nk);
}

void qscore::run(float* x, int nk0, float* l, float* qs)
{
    assert(nk == nk0);
    int zero = 1;
    for (int k = 0; k < nk; k++)
        if (x[k] > 0.) zero = 0;

    float* pv = new float[nk];
    if (zero)
        for (int k = 0; k < nk; k++) pv[k] = 1./nk;

    if (!zero) {
        float* dv = new float[nk - 1];
        float* li = new float[nk * nk];
        ::inv(l, li, nk);
        float sn = dist(nk, x, l, li, dv);
        delete [] li;

        if (sn > 3.) {
            int km = 0;
            float mx = x[km];
            for (int k = 1; k < nk; k++)
                if (x[k] > mx) { km = k; mx = x[k]; }
            pv[km] = 1.;
            int a = 0;
            for (int k = 0; k < nk; k++)
                if (k != km) {
                    pv[k] = 1.- pofd(dv[a]);
                    pv[km] -= pv[k];
                    a++;
                }
        } else {
            float* cnt = new float[nk];
            float* z2 = new float[nk*ns];
            for (int s = 0; s < ns; s++)
                for (int k = 0; k < nk; k++) z2[s*nk+k] = x[k];
            for (int r = 0; r < nk; r++)
                for (int c = 0; c < nk; c++) {
                    float f = l[r*nk+c];
                    float* s1 = z + c;
                    float* s2 = z2 + r;
                    for (int s = 0; s < ns*nk; s += nk) s2[s] += f * s1[s];
                }
            for (int k = 0; k < nk; k++) cnt[k] = 0.;
            for (int s = 0; s < ns; s++) {
                int km = 0;
                float mx = z2[s*nk];
                for (int k = 1; k < nk; k++)
                    if (z2[s*nk+k] > mx) { mx = z2[s*nk+k]; km = k; }
                cnt[km] += 1.f;
            }
            for (int k = 0; k < nk; k++) {
                if ((int)cnt[k] == 0) cnt[k] += 1.f;
                if ((int)cnt[k] == ns) cnt[k] -= 1.f;
            }
            for (int k = 0; k < nk; k++) pv[k] = cnt[k] / ns;
            delete [] z2;
            delete [] cnt;
        }
        delete [] dv;
    }

    const float t      = 1.e-6;
    for (int k = 0; k < nk; k++) {
        if (pv[k] < t)           qs[k] = -qmax;
        else if (1.- pv[k] < t)  qs[k] = qmax;
        else                     qs[k] = 10.f * log10(pv[k] / (1.-pv[k]));
        qs[k] = std::max(qs[k], -qmax);
        qs[k] = std::min(qs[k],  qmax);
    }
    delete [] pv;
}

void xmat::set(const float* m0, int nk0)
{
    nk = nk0;
    m = new float[nk * nk];
    memcpy(m, m0, nk * nk * sizeof(float));
}

float* xmat::get()
{
    float* r = new float[nk * nk];
    memcpy(r, m, nk * nk * sizeof(float));
    return r;
}

float* xmat::inv()
{
    float* mi = new float[nk * nk];
    ::inv(m, mi, nk);
    return mi;
}

int xmat::read(const char fn[])
{
    char buf[256];
    FILE* fp = fopen(fn, "r");
    int dim = 4;
    int row = 0;
    if (fp) {
        while (fgets(buf, sizeof(buf), fp)) {
            if (buf[0] == '#') continue;
            if (m == 0) {
                nk = dim;
                m = new float[nk * nk];
            }
            char* end = nullptr;
            double v = strtod(buf, &end);
            if (end == buf) continue;
            if (row < nk * nk) {
                m[row] = (float)v;
                ++row;
            }
        }
        fclose(fp);
    }
    return std::min(dim, row);
}

int xest::est(float* m, const float* y, int ni, int nk)
{
    int nf = 0;
    float* yf = new float[ni * nk];
    filt(yf, &nf, y, ni, nk);

    if (nf < 800) {
        delete [] yf;
        char tmp[10];
        snprintf(tmp, 10, "%d", nf);
        err = "Number of clusters too low: " + std::string(tmp);
        return e_few_n;
    }

    float* yt = new float[nf * nk];
    mat m1(nk, nk);
    mat m2(nk, nk);
    mat mu;

    m1.identity_matrix();
    apply_m(yf, nf, nk, m1, yt);

    binpar sp1;
    sp1.fx_hi = 0.5;
    sp1.fx_lo = 0.1;
    sp1.qy      = 0.1;
    est_xt(m2.data, sp1, yt, nf, nk);
    mu = m1 * m2;

    apply_m(yf, nf, nk, mu, yt);
    binpar sp2;
    sp2.fx_hi = 1.;
    sp2.fx_lo = 0.2;
    sp2.qy      = 0.3;
    est_xt(m2.data, sp2, yt, nf, nk);
    mu = mu * m2;

    int code = norm(m, mu.data, yf, nf, nk);

    delete [] yt;
    delete [] yf;
    return code;
}

int xest::norm(float* mo, const float* m, const float* y, int ni, int nk)
{
    try {
        mat a(nk, nk);
        mat b;
        memcpy(a.data, m, nk * nk * sizeof(float));
        scale_m(y, ni, nk, a, b);
        memcpy(mo, b.data, nk * nk * sizeof(float));
    }
    catch (scale_fail&) {
        err = "Scaling failure of cross-talk matrix";
        return e_scale;
    }
    return e_ok;
}

int xest::est_xt(float* m, const binpar& sp, const float* y, int ni, int nk)
{
    mat a;
    fit_m(y, ni, nk, a, sp);
    memcpy(m, a.data, nk * nk * sizeof(float));
    return 0;
}

void xest::filt(float* yo, int* nio, const float* y, int ni, int nk)
{
    nonzero(y, yo, nk, ni, nio);
}

static void chastity_filter(const std::vector<float*>& y, int* ni, int nk, float c, int npure)
{
    int np = npure;
    if (np > int(y.size())) np = int(y.size());
    int inew = 0;
    std::vector<int> lk(*ni);
    for (int i = 0; i < *ni; i++) {
        lk[i] = -1;
        float pur = 1.;
        for (int j = 0; j < np; j++) {
            float* yij = &(y[j][i*nk]);
            float max1 = 1., max2 = 1.;
            int k1 = -1, k2 = -1;
            for (int k = 0; k < nk; k++)
                if (yij[k] > max1) { max1 = yij[k]; k1 = k; }
            for (int k = 0; k < nk; k++)
                if ((k != k1) && (yij[k] > max2)) { max2 = yij[k]; k2 = k; }
            if ((k1 == -1) || (k2 == -1)) { pur = 0.; break; }
            pur = max1/(max1+max2);
            if (pur < c) break;
        }
        if (pur < c) continue;
        lk[inew] = i;
        inew++;
    }
    *ni = inew;
    for (int j = 0; j < int(y.size()); j++)
        for (int i = 0; i < *ni; i++)
            if (i != lk[i])
                memcpy(&(y[j][i*nk]), &(y[j][lk[i]*nk]), nk*sizeof(float));
}

static void call0(const std::vector<float*>& y, int ni, int nk, int* s)
{
    int nj = (int)y.size();
    for (int j = 0; j < nj; j++)
        for (int i = 0; i < ni; i++) {
            float mx = 0.f;
            int kk = -1;
            for (int k = 0; k < nk; k++)
                if (y[j][i*nk+k] > mx) { mx = y[j][i*nk+k]; kk = k; }
            s[j*ni+i] = kk;
        }
}

static float* est_step(const std::vector<float*>& y, int ni, int* s, int step)
{
    const int   nk     = 4;
    int nj = int(y.size());
    int j1 = std::min(nj, nj - step);
    int j0 = std::max(0, -step);
    float* r = new float[nk * (j1 - j0)];
    float f[nk], nf[nk];
    int cf[nk], cnf[nk];

    for (int j = j0; j < j1; j++) {
        for (int k = 0; k < nk; k++) { f[k] = nf[k] = 0.f; cf[k] = cnf[k] = 0; }
        for (int i = 0; i < ni; i++) {
            if ((s[j*ni+i] == -1) || (s[(j+step)*ni+i] == -1)) continue;
            assert(j < j1);
            for (int k = 0; k < nk; k++) {
                if (s[j*ni+i] == k) continue;
                float v = y[j][i*nk+k];
                if (s[(j+step)*ni+i] == k) { f[k] += v; cf[k] += 1; }
                else { nf[k] += v; cnf[k] += 1; }
            }
        }
        for (int k = 0; k < nk; k++) {
            if (cf[k] > 0) f[k] /= cf[k];
            if (cnf[k] > 0) nf[k] /= cnf[k];
            r[k+(j-j0)*nk] = f[k] - nf[k];
        }
    }
    return r;
}

pest::pest(int nk0) : y(), ni(0), nk(nk0), s(0), nmin(500), jmax(12), jmin(6)
{
    err = "";
}

pest::~pest()
{
    for (int j = 0; j < int(y.size()); j++) delete [] y[j];
    if (s) delete [] s;
}

void pest::set_y(const std::vector<float*>& y0, int ni0, int nj)
{
    ni = ni0;
    if ((nj < 0) || (nj > (int)(y0.size()))) nj = y0.size();
    for (int j = 0; j < nj; j++) {
        float* a = new float[ni * nk];
        memcpy(a, y0[j], ni * nk * sizeof(float));
        y.push_back(a);
    }
    s = new int[ni * y.size()];
    call0(y, ni, nk, s);
}

void pest::chastity(float c, int npure)
{
    chastity_filter(y, &ni, nk, c, npure);
    call0(y, ni, nk, s);
}

void pest::norm()
{
    for (int j = 0; j < (int)y.size(); j++)
        for (int i = 0; i < ni; i++) {
            float z = 1.;
            for (int k = 0; k < nk; k++)
                if (y[j][i*nk+k] > z) z = y[j][i*nk+k];
            for (int k = 0; k < nk; k++) y[j][i*nk+k] /= z;
        }
}

float* pest::est_cyc(int step)
{
    return est_step(y, ni, s, step);
}

int pest::est_cyc(float** pc, float** qc)
{
    if (ni < nmin) {
        *pc = 0;
        *qc = 0;
        err = "Not enough clusters to estimate phasing";
        return e_few_n;
    }
    norm();
    *pc = est_cyc(-1);
    *qc = est_cyc(1);
    return e_ok;
}

int pest::est(float* p, float* q, const float* pc, const float* qc)
{
    *p = 0.;
    *q = 0.;
    int nj = jmax;
    if (nj > int(y.size())) nj = int(y.size());
    if (nj < jmin) {
        err = "Not enough cycles available to estimate phasing";
        return e_few_j;
    }
    float g, b;
    float* xj = new float[nj];
    float* yj = new float[nj];
    for (int j = 1; j < nj - 1; j++) {
        xj[j-1] = float(j+2);
        yj[j-1] = avg(&pc[j*nk], nk);
    }
    linreg(xj, yj, nj - 2, &g, &b);
    *p = g;
    for (int j = 1; j < nj - 1; j++) {
        xj[j-1] = float(j+1);
        yj[j-1] = avg(&qc[j*nk], nk);
    }
    linreg(xj, yj, nj - 2, &g, &b);
    *q = g;
    delete [] xj;
    delete [] yj;
    return e_ok;
}

int pest::est(float* p, float* q)
{
    float* pc = 0;
    float* qc = 0;
    int code = est_cyc(&pc, &qc);
    if (code == e_ok) code = est(p, q, pc, qc);
    delete [] pc;
    delete [] qc;
    return code;
}

static std::vector<float> avg_w(const std::vector<float*>& y, const std::vector<float*>& e, int ni, int nk)
{
    assert(y.size() == e.size());
    std::vector<int>   c(y.size());
    std::vector<float> w(y.size());
    for (int l = 0; l < int(c.size()); l++) { w[l] = 0.; c[l] = 0; }
    for (int i = 0; i < ni; i++)
        for (int l = 0; l < int(c.size()); l++)
            if (vmin(&e[l][i*nk], nk) > 0.) {
                c[l]++;
                for (int k = 0; k < nk; k++) w[l] += y[l][i*nk+k];
            }
    for (int l = 0; l < int(c.size()); l++)
        if (c[l] > 0) w[l] /= c[l];
    return w;
}

static void cov(float* cv, int nk, int i, const std::vector<pwin>& pw,
                const std::vector<float*>& mi, const std::vector<float*>& e)
{
    int i2 = i * nk;
    fill(cv, nk*nk);
    for (int l = 0; l < int(pw.size()); l++) {
        float w2 = pw[l].v * pw[l].v;
        float* el = e[l];
        float* ml = mi[l];
        for (int a = 0; a < nk; a++)
            for (int b = 0; b < nk; b++)
                for (int k = 0; k < nk; k++)
                    cv[a*nk+b] += w2 * ml[a*nk+k] * ml[b*nk+k] * el[i2+k] * el[i2+k];
    }
}

static void prob(const std::vector<float*>& y, const std::vector<float*>& e,
                 const std::vector<float*>& mi, const std::vector<pwin>& pw,
                 float* x, float* qs, int ni, int nk)
{
    float* cv = new float[nk*nk];
    qscore* pi = new qscore(bcfg::nmc, nk,
                                                            bcfg::qmax);
    for (int i = 0; i < ni; i++) {
        cov(cv, nk, i, pw, mi, e);
        if (vmax(cv, nk*nk) > 0.)
            chol(cv, nk);
        pi->run(&x[i*nk], nk, cv, &qs[i*nk]);
    }
    delete [] cv;
    delete pi;
}

static void argmax(const float* x, int ni, int nk, const unsigned char* base, unsigned char* s)
{
    assert(nk > 0);
    assert(ni >= 0);
    for (int i = 0; i < ni; i++) {
        s[i] = 'A';
        int kk = -1;
        float mx = 0.;
        for (int k = 0; k < nk; k++)
            if (x[i*nk+k] > mx) { mx = x[i*nk+k]; kk = k; }
        if (kk >= 0) s[i] = base[kk];
    }
}

static void adj(const float* x, int ni, int nk, const unsigned char* base, float* qs, unsigned char* s)
{
    (void)x;
    for (int i = 0; i < ni; i++) {
        if (s[i] == 'N') {
            for (int k = 0; k < nk; k++) qs[i*nk+k] = -5;
            continue;
        }
        int kx = -1;
        for (int k = 0; k < nk; k++)
            if (s[i] == base[k]) kx = k;
        assert(kx >= 0);
        while (vmax(&qs[i*nk], nk) > qs[i*nk + kx]) {
            int kq = 0;
            float mq = qs[i*nk];
            for (int k = 1; k < nk; k++)
                if (qs[i*nk+k] > mq) { mq = qs[i*nk+k]; kq = k; }
            float pp = 1 - 1./(1. + pow(10., qs[i*nk+kq]/10.))
                     + 1.- 1./(1. + pow(10., qs[i*nk+kx]/10.));
            float sc = 10.f * log10((pp/2.) / (1. - (pp/2.)));
            qs[i*nk+kq] = sc;
            qs[i*nk+kx] = sc;
        }
    }
}

caller::caller(int nj0) : nj(nj0), nk(bcfg::nb) {}

void caller::set_p(const pmodel& p)
{
    pm = p;
}

int caller::ws(int nj0)
{
    int n = nj0;
    if (n == 0) n = nj;
    assert(n > 0);
    int w = 0;
    for (int j = n - 1; (j >= n-5) && (j >= 0); j--) {
        std::vector<pwin> pw = pm.window(j+1, n);
        int len = int(pw.size());
        int dist = std::max(j - pw[0].j, pw[len-1].j - j);
        if (2 * dist + 1 > w) w = 2 * dist + 1;
    }
    return w;
}

void caller::xtalk(float** y, const xmats& mi, float** yc, const int* idx, int ns,
                            int nk0, int j, int j0)
{
    mi.apply(y[j], yc[j], ns, idx, nk0, j, j0);
}

void caller::dephase(float** yc, float** e, std::vector<float*>& mi, int ni, int nk0, int j,
                              float* x, float* qs, int nw, int j0)
{
    int j1 = j0 + nw - 1;
    int njt = std::max(j0 + nw, nj);
    assert(j0 <= j);
    assert(j1 >= j);

    std::vector<pwin> pw0 = pm.window(j+1, njt);
    std::vector<pwin> pw;
    for (int l = 0; l < int(pw0.size()); l++)
        if ((pw0[l].j >= j0) && (pw0[l].j <= j1))
            pw.push_back(pw0[l]);

    int jc = 0;
    for (int l = 0; l < int(pw.size()); l++)
        if (j == pw[l].j) jc = l;

    cycbuf yw;
    cycbuf ew;
    std::vector<float*> mw;
    for (int l = 0; l < int(pw.size()); l++) {
        float* a = new float[ni*nk0];
        float* b = new float[ni*nk0];
        memcpy(a, yc[pw[l].j-j0], ni*nk0*sizeof(float));
        memcpy(b, e [pw[l].j-j0], ni*nk0*sizeof(float));
        yw.push_back(a);
        ew.push_back(b);
        mw.push_back(mi[pw[l].j]);
    }

    std::vector<float> w = avg_w(yw, ew, ni, nk0);
    for (int l = 0; l < int(pw.size()); l++)
        if (w[l] > 0.)
            pw[l].v *= (w[jc] / w[l]);

    for (int i = 0; i < ni*nk0; i++) x[i] = 0.f;
    for (int l = 0; l < int(pw.size()); l++)
        for (int i = 0; i < ni*nk0; i++)
            x[i] += pw[l].v * yw[l][i];

    prob(yw, ew, mw, pw, x, qs, ni, nk0);
}

void caller::call(float** yc, float** e, std::vector<float*>& mi, const int* idx, int ns, int ni,
                           int nk0, int j, unsigned char* s, float* qs, float* x, int nw, int j0)
{
    if (ns <= 0) return;
#ifndef NDEBUG
    for (int t = 0; t < ns; ++t) { assert(idx[t] >= 0 && idx[t] < ni); }
#endif
    const size_t rb = sizeof(float) * nk0;

    std::vector<std::vector<float>> ycs(nw, std::vector<float>(ns * nk0));
    std::vector<std::vector<float>> es (nw, std::vector<float>(ns * nk0));
    std::vector<float*> ycb(nw), eb(nw);
    for (int l = 0; l < nw; ++l) { ycb[l] = ycs[l].data(); eb[l] = es[l].data(); }

    for (int t = 0; t < ns; ++t) {
        const int   i      = idx[t];
        for (int l = 0; l < nw; ++l) {
            memcpy(&ycb[l][t*nk0], &yc[l][i*nk0], rb);
            memcpy(&eb [l][t*nk0], &e [l][i*nk0], rb);
        }
    }

    std::vector<float>         xb(ns * nk0, 0.f);
    std::vector<float>         qb(ns * nk0, 0.f);
    std::vector<unsigned char> sb(ns);

    if (usep) {
        dephase(ycb.data(), eb.data(), mi, ns, nk0, j, xb.data(), qb.data(), nw, j0);
    } else {
        int jr = j - j0;
        memcpy(xb.data(), ycb[jr], ns * nk0 * sizeof(float));
        std::fill(qb.begin(), qb.end(), 1.0f);
    }

    argmax(xb.data(), ns, nk0, acgt, sb.data());
    adj(xb.data(), ns, nk0, acgt, qb.data(), sb.data());

    for (int t = 0; t < ns; ++t) {
        const int   i      = idx[t];
        s[j * ni + i] = sb[t];
        memcpy(&qs[i * nk0], &qb[t * nk0], rb);
        memcpy(&x [i * nk0], &xb[t * nk0], rb);
    }
}

std::vector<tile> read_tiles(const std::string& cfg, const std::string& root)
{
    std::vector<tile> tiles;
    std::ifstream in(cfg);
    if (!in) {
        exit(1);
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        tile tc;
        char mb[500] = "", pb[500] = "";
        int got = sscanf(line.c_str(), "%d,%d,%[^,],%s", &tc.lane, &tc.id, mb, pb);
        if (got < 2) {
            continue;
        }
        std::string ms(mb), ps(pb);
        tc.mpath = (ms.empty() || ms == "auto") ? "" : ms;
        tc.ppath = (ps.empty() || ps == "auto") ? "" : ps;
        tc.root = root;
        tc.n = 0;
        tc.off = 0;
        tiles.push_back(tc);
    }
    return tiles;
}

void init1(std::vector<tile>& tiles)
{
    int off = 0;
    for (auto& tc : tiles) {
        uint32_t ni = 0;
        int err = 0;
        float* y = read_cif(tc.root.c_str(), tc.lane, tc.id, 1, &ni, &err);
        if (y) delete[] y;

        tc.n = (int)ni;
        tc.off = off;
        off += tc.n;


        tc.mf = false;
        if (!tc.mpath.empty()) {
            tc.m = new xmat();
            if (tc.m->read(tc.mpath.c_str())) {
                tc.mf = true;
            } else {
                fprintf(stderr, "Warning: could not load matrix %s, will estimate\n", tc.mpath.c_str());
                delete tc.m;
                tc.m = nullptr;
            }
        }

        tc.pf = false;
        if (!tc.ppath.empty()) {
            std::ifstream f(tc.ppath);
            if (f) {
                f >> tc.pq.p >> tc.pq.q;
                tc.pf = true;
            } else {
                fprintf(stderr, "Warning: could not open phasing %s, will estimate\n", tc.ppath.c_str());
            }
        }

        fprintf(stderr, "Tile %d_%04d: %d clusters (offset=%d, matrix=%s, phasing=%s)\n",
                tc.lane, tc.id, tc.n, tc.off,
                tc.mf ? "file" : "ESTIMATE",
                tc.pf ? "file" : "ESTIMATE");
    }
}

void est_m(tile& tc, const std::vector<std::vector<float>>& y, int ni, int nk, int j, logbook* logger)
{
    if (tc.mf) return;
    char msg[512];
    xest me;
    float* m = new float[nk * nk];
    int code = me.est(m, y[j].data(), ni, nk);

    if (code == xest::e_ok) {
        sprintf(msg, "Tile %d_%04d: matrix estimated\n"
                "  [%.4f %.4f %.4f %.4f]\n"
                "  [%.4f %.4f %.4f %.4f]\n"
                "  [%.4f %.4f %.4f %.4f]\n"
                "  [%.4f %.4f %.4f %.4f]",
                tc.lane, tc.id,
                m[0],  m[1],  m[2],  m[3],
                m[4],  m[5],  m[6],  m[7],
                m[8],  m[9],  m[10], m[11],
                m[12], m[13], m[14], m[15]);
        logger->info(msg);
    } else {
        sprintf(msg, "Tile %d_%04d: matrix estimation failed (code=%d), using identity",
                tc.lane, tc.id, code);
        logger->info(msg);
        for (int r = 0; r < nk; r++)
            for (int s = 0; s < nk; s++)
                m[r * nk + s] = (r == s) ? 1.0f : 0.0f;
    }
    tc.me = m;
    tc.m = new xmat();
    tc.m->set(m, nk);
}

void est_pq(tile& tc, std::vector<std::vector<float>>& y, int ni, int nk, int nj,
            logbook* logger)
{
    if (tc.pf) return;
    char msg[512];

    std::vector<float*> yp(nj);
    for (int j = 0; j < nj; j++) yp[j] = const_cast<float*>(y[j].data());

    std::vector<float*> yc(nj, nullptr);
    bool own = false;

    if (tc.m != nullptr) {
        float* mi = tc.m->inv();
        if (mi) {
            own = true;
            for (int j = 0; j < nj; j++) {
                yc[j] = new float[ni * nk];
                mul_rows(yc[j], mi, yp[j], nk, ni);
                std::vector<float>().swap(y[j]);
                yp[j] = nullptr;
            }
            delete[] mi;
            yp = yc;
        }
    }

    pest pe(nk);
    pe.set_y(yp, ni, nj);
    const float chas   = 0.6f;
    const int   npure  = std::min(25, nj);
    pe.chastity(chas, npure);

    float p = 0.0f, q = 0.0f;
    int code = pe.est(&p, &q);

    if (code == pest::e_ok) {
        tc.pq.p = p;
        tc.pq.q = q;
        sprintf(msg, "Tile %d_%04d: phasing=%.6f, prephasing=%.6f (PF=%d)",
                tc.lane, tc.id, p, q, pe.n());
        logger->info(msg);
    } else {
        sprintf(msg, "Tile %d_%04d: phasing estimation failed (code=%d), using 0/0",
                tc.lane, tc.id, code);
        logger->info(msg);
        tc.pq.p = 0.0;
        tc.pq.q = 0.0;
    }

    if (own)
        for (int j = 0; j < nj; j++) delete[] yc[j];
}

static void make_caller(const tile& tc, const rates& pq, int nj, int nk,
                        const fflags& flags,
                        caller*& bc, xmats*& mi, int& ws)
{
    bc = new caller(nj);
    bc->use_p(flags.use_phasing_correction);
    bc->set_p(pmodel(pq));

    mi = new xmats(nk);
    for (int j = 0; j < nj; j++)
        mi->push_back(tc.m ? tc.m->get() : eye(nk));
    mi->inv();

    ws = bc->ws();
}

void init2(std::vector<tile>& tiles, int nj, int nk, logbook* logger, const fflags& flags)
{
    char msg[256];
    for (auto& tc : tiles) {
        make_caller(tc, tc.pq, nj, nk, flags, tc.bc, tc.mi, tc.ws);
        sprintf(msg, "Tile %d_%04d: READY ws=%d, phasing=%.4f/%.4f",
                tc.lane, tc.id, tc.ws, tc.pq.p, tc.pq.q);
        logger->info(msg);
    }
}

void build_seg(const tile& tc, const rates& pq, int nj, int nk,
               const fflags& flags,
               caller*& bc, xmats*& mi, int& ws)
{
    make_caller(tc, pq, nj, nk, flags, bc, mi, ws);
}

void free_tiles(std::vector<tile>& tiles)
{
    for (auto& tc : tiles) {
        delete tc.m;   tc.m = nullptr;
        delete tc.bc;  tc.bc = nullptr;
        delete tc.mi;  tc.mi = nullptr;
        if (tc.me) { delete[] tc.me; tc.me = nullptr; }
    }
}
