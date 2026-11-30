#pragma once

#include <cstdint>
#include <string>
#include <vector>

class logbook;
struct fflags;
struct binpar;

namespace bcfg {
    const int   nb          = 4;
    const float qmax         = 40.;
    const int   nmc      = 250;
}

struct rates {
    float p = 0.;
    float q = 0.;
};

struct pwin {
    float v = 0.;
    int   j = 0;
};

class pmodel {
    rates pq;
public:
    pmodel() {}
    pmodel(const rates& a) : pq(a) {}
    std::vector<pwin> window(int j, int nj);
};

class xmats : public std::vector<float*> {
    int nk;
public:
    xmats(int nk0 = 0) : nk(nk0) {}
    ~xmats() { clear(); }
    void clear();
    int inv();
    int apply(const float* y, float* yc, int ns, const int* idx, int nk0, int j, int j0 = 0) const;
};

class qscore {
    int ns, nk;
    float qmax;
    float* z;
public:
    qscore(int ns0, int nk0, float qmax0 = 40.);
    ~qscore();
    void run(float* x, int nk0, float* l, float* qs);
    void draw(unsigned int seed = 0);
};

const unsigned char acgt[4] = {'A', 'C', 'G', 'T'};


class cycbuf : public std::vector<float*> {
public:
    ~cycbuf() { for (auto& p : *this) { delete [] p; p = 0; } }
};

float* read_cif(const char* root, uint32_t lane, uint32_t tile, uint32_t j,
                uint32_t* ni, int* err);

float* eye(int n);
void fill(float* a, int n, float v = 0.);

void inv(const float* m, float* mi, int n);
int chol(float* a, int n);
int lu(float* a, int n, int* idx);
int lu(float* a, int n, int* idx, float* d);
int lu_solve(float* a, int* idx, int n, float* b, float* x, int n2 = 1);
void mul_rows(float* out, const float* m, const float* y, int nk, int ni = 1);

class xmat {
    float* m = nullptr;
    int    nk = 4;
public:
    ~xmat() { delete [] m; }
    void set(const float* m0, int nk0 = 4);
    int read(const char fn[]);
    float* get();
    float* inv();
};

class xest {
    std::string err;
public:
    enum err_code { e_ok, e_few_n, e_scale };
    int est(float* m, const float* y, int ni, int nk = 4);
    void filt(float* yo, int* nio, const float* y, int ni, int nk);
    int norm(float* mo, const float* m, const float* y, int ni, int nk);
    int est_xt(float* m, const binpar& sp, const float* y, int ni, int nk);
    const char* msg() { return err.c_str(); }
};

class pest {
    std::vector<float*> y;
    int ni;
    int nk;
    int* s;
    int nmin;
    int jmax;
    int jmin;
    std::string err;
    void norm();
public:
    enum err_code { e_ok, e_few_n, e_few_j };
    pest(int nk0 = 4);
    ~pest();
    void set_y(const std::vector<float*>& y0, int ni0, int nj = -1);
    int n() { return ni; }
    void chastity(float c = 0.6, int npure = 12);
    float* est_cyc(int step = 1);
    int est_cyc(float** pc, float** qc);
    int est(float* p, float* q, const float* pc, const float* qc);
    int est(float* p, float* q);
    const char* msg() { return err.c_str(); }
};

class caller {
    int nj;
    pmodel pm;
    int nk;
    bool usep = true;
    void dephase(float** yc, float** e, std::vector<float*>& mi, int ni, int nk0, int j,
                 float* x, float* qs, int nw, int j0);
public:
    caller(int nj0 = 1);
    void use_p(bool v) { usep = v; }
    void set_p(const pmodel& p);
    int ws(int nj0 = 0);
    void xtalk(float** y, const xmats& mi, float** yc, const int* idx, int ns,
               int nk0, int j, int j0 = 0);
    void call(float** yc, float** e, std::vector<float*>& mi, const int* idx, int ns, int ni,
              int nk0, int j, unsigned char* s, float* qs, float* x, int nw, int j0 = 0);
};

struct tile {
    int lane;
    int id;
    std::string mpath;
    std::string ppath;
    std::string root;

    int n;
    int off;

    xmat* m = nullptr;
    float* me = nullptr;
    rates pq;
    caller* bc = nullptr;
    xmats* mi = nullptr;
    int ws = 0;

    bool mf = false;
    bool pf = false;
};

struct origin {
    int tile_idx;
    int intra_tile_idx;
};

struct samp {
    int local_idx;
    int intra_tile_idx;
};

struct seg {
    int start = 0;
    int len   = 0;
    int maxws = 0;
    std::vector<caller*>   bc;
    std::vector<xmats*>       mi;
    std::vector<int>                ws;
    std::vector<std::vector<bool>>  cor;
    unsigned char* seq = nullptr;

    void init(int ntiles, int nobj) {
        bc.assign(ntiles, nullptr);
        mi.assign(ntiles, nullptr);
        ws.assign(ntiles, 0);
        cor.assign(ntiles, std::vector<bool>(len, false));
        seq = new unsigned char[(size_t)nobj * len]();
    }
    void release() {
        for (auto* b : bc) delete b;
        for (auto* m : mi) delete m;
        bc.clear(); mi.clear();
        delete[] seq; seq = nullptr;
    }
};

std::vector<tile> read_tiles(const std::string& cfg, const std::string& root);
void init1(std::vector<tile>& tiles);
void est_m(tile& tc, const std::vector<std::vector<float>>& y, int ni, int nk, int j, logbook* logger);
void est_pq(tile& tc, std::vector<std::vector<float>>& y, int ni, int nk, int nj,
            logbook* logger);
void init2(std::vector<tile>& tiles, int nj, int nk, logbook* logger, const fflags& flags);
void build_seg(const tile& tc, const rates& pq, int nj, int nk,
               const fflags& flags,
               caller*& bc, xmats*& mi, int& ws);
void free_tiles(std::vector<tile>& tiles);
